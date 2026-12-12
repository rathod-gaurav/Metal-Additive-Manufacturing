#pragma once
// =====================================================================================
//  failsafe : plug-and-play checkpoint / restart for long-running time-stepping codes
// -------------------------------------------------------------------------------------
//  Generic part (no deal.II dependency):
//    * Record        - a named, typed key/value bag that is written to disk with a CRC32
//    * Checkpointer  - decides WHEN to save, writes atomically, rotates old files,
//                      finds the newest *valid* checkpoint, catches scheduler signals,
//                      enforces a wall-clock budget, honours a STOP file
//    * PvdLog        - a ParaView .pvd collection that is valid on disk at every moment
//                      and can be restored from a checkpoint
//
//  Exit codes understood by run_failsafe.sh:
//     0  EXIT_DONE              finished normally
//     3  EXIT_PHYSICS_FAILURE   solver gave up (e.g. dt < dt_min): do NOT retry blindly
//    85  EXIT_RESUBMIT          checkpointed because walltime is ending: resubmit
//    86  EXIT_USER_STOP         checkpointed because the user asked to stop: do not resubmit
//   other                       crash: restart from the newest valid checkpoint
//
//  Environment variables read at run time:
//    FAILSAFE_STOP_AFTER=<s>     checkpoint + exit(85) after this many seconds of run time
//    FAILSAFE_FRESH=1            ignore existing checkpoints (they are archived, not deleted)
//    FAILSAFE_DEBUG_CRASH_AT=<n> SIGKILL yourself at step n (fire drill for the restart path)
// =====================================================================================

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <csignal>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <variant>
#include <vector>

#include <fcntl.h>
#include <sys/file.h>
#include <sys/stat.h>
#include <unistd.h>

namespace failsafe {

constexpr int EXIT_DONE            = 0;
constexpr int EXIT_PHYSICS_FAILURE = 3;
constexpr int EXIT_RESUBMIT        = 85;
constexpr int EXIT_USER_STOP       = 86;

namespace fs = std::filesystem;

// -------------------------------------------------------------------------------------
namespace detail {

inline volatile std::sig_atomic_t g_signal = 0;

extern "C" inline void on_signal(int sig) {
    if (sig == SIGINT && g_signal == SIGINT) { // second Ctrl-C: die immediately
        std::signal(SIGINT, SIG_DFL);
        std::raise(SIGINT);
        return;
    }
    g_signal = sig;
}

inline std::uint32_t crc32(const char* data, std::size_t n) {
    static std::uint32_t table[256];
    static bool init = false;
    if (!init) {
        for (std::uint32_t i = 0; i < 256; ++i) {
            std::uint32_t c = i;
            for (int k = 0; k < 8; ++k) c = (c & 1) ? 0xEDB88320u ^ (c >> 1) : c >> 1;
            table[i] = c;
        }
        init = true;
    }
    std::uint32_t crc = 0xFFFFFFFFu;
    for (std::size_t i = 0; i < n; ++i)
        crc = table[(crc ^ static_cast<unsigned char>(data[i])) & 0xFFu] ^ (crc >> 8);
    return crc ^ 0xFFFFFFFFu;
}

// write -> fsync -> rename -> fsync(dir): the file at `path` is always either the old
// complete version or the new complete version, never a half-written one.
inline void write_file_atomic(const fs::path& path, const std::string& bytes) {
    fs::path tmp = path;
    tmp += ".tmp";
    int fd = ::open(tmp.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
    if (fd < 0) throw std::runtime_error("failsafe: cannot open " + tmp.string() + ": " + std::strerror(errno));
    std::size_t off = 0;
    while (off < bytes.size()) {
        ssize_t w = ::write(fd, bytes.data() + off, bytes.size() - off);
        if (w < 0) {
            if (errno == EINTR) continue;
            int e = errno; ::close(fd);
            throw std::runtime_error("failsafe: write failed for " + tmp.string() + ": " + std::strerror(e));
        }
        off += static_cast<std::size_t>(w);
    }
    if (::fsync(fd) != 0 && errno != EINVAL) {
        int e = errno; ::close(fd);
        throw std::runtime_error("failsafe: fsync failed for " + tmp.string() + ": " + std::strerror(e));
    }
    ::close(fd);
    fs::rename(tmp, path);
    int dfd = ::open(path.parent_path().empty() ? "." : path.parent_path().c_str(), O_RDONLY | O_DIRECTORY);
    if (dfd >= 0) { ::fsync(dfd); ::close(dfd); }
}

inline std::string read_file(const fs::path& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("failsafe: cannot read " + path.string());
    std::ostringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

inline std::string now_string() {
    std::time_t t = std::time(nullptr);
    char buf[64];
    std::strftime(buf, sizeof(buf), "%Y-%m-%d %H:%M:%S", std::localtime(&t));
    return buf;
}

// little binary writer / bounds-checked reader
struct Out {
    std::string b;
    template <class T> void pod(const T& v) { b.append(reinterpret_cast<const char*>(&v), sizeof(T)); }
    void str(const std::string& s) { pod<std::uint64_t>(s.size()); b.append(s); }
    template <class T> void vec(const std::vector<T>& v) {
        pod<std::uint64_t>(v.size());
        if (!v.empty()) b.append(reinterpret_cast<const char*>(v.data()), v.size() * sizeof(T));
    }
};
struct In {
    const std::string& b;
    std::size_t p = 0;
    void need(std::size_t n) const {
        if (n > b.size() || p > b.size() - n) throw std::runtime_error("failsafe: truncated record");
    }
    template <class T> T pod() { need(sizeof(T)); T v; std::memcpy(&v, b.data() + p, sizeof(T)); p += sizeof(T); return v; }
    std::string str() { auto n = pod<std::uint64_t>(); need(n); std::string s = b.substr(p, n); p += n; return s; }
    template <class T> std::vector<T> vec() {
        auto n = pod<std::uint64_t>();
        if (n > (b.size() - p) / sizeof(T)) throw std::runtime_error("failsafe: truncated record");
        std::vector<T> v(n);
        if (n) std::memcpy(v.data(), b.data() + p, n * sizeof(T));
        p += n * sizeof(T);
        return v;
    }
};

} // namespace detail

// =====================================================================================
//  Record : everything you need to resume, by name
// =====================================================================================
class Record {
  public:
    using Value = std::variant<double, std::int64_t, std::uint64_t, std::string,
                               std::vector<double>, std::vector<std::int64_t>,
                               std::vector<std::uint64_t>, std::vector<std::string>>;

    template <class T> void set(const std::string& key, const T& v) { data_[key] = to_value(v); }
    void set(const std::string& key, const char* v) { data_[key] = std::string(v); }

    bool has(const std::string& key) const { return data_.count(key) != 0; }

    template <class T> T get(const std::string& key) const {
        auto it = data_.find(key);
        if (it == data_.end()) throw std::runtime_error("failsafe: checkpoint has no entry '" + key + "'");
        return from_value<T>(it->second, key);
    }
    template <class T> T get_or(const std::string& key, const T& fallback) const {
        return has(key) ? get<T>(key) : fallback;
    }

    const std::map<std::string, Value>& entries() const { return data_; }

    // ---- on-disk format: magic | u64 payload size | u32 crc32(payload) | payload ----
    std::string serialize() const {
        detail::Out o;
        o.pod<std::uint64_t>(data_.size());
        for (const auto& [k, v] : data_) {
            o.str(k);
            o.pod<std::uint8_t>(static_cast<std::uint8_t>(v.index()));
            std::visit([&](const auto& x) {
                using X = std::decay_t<decltype(x)>;
                if constexpr (std::is_arithmetic_v<X>) o.pod(x);
                else if constexpr (std::is_same_v<X, std::string>) o.str(x);
                else if constexpr (std::is_same_v<X, std::vector<std::string>>) {
                    o.pod<std::uint64_t>(x.size());
                    for (const auto& s : x) o.str(s);
                } else o.vec(x);
            }, v);
        }
        detail::Out h;
        h.b.append(kMagic, 8);
        h.pod<std::uint64_t>(o.b.size());
        h.pod<std::uint32_t>(detail::crc32(o.b.data(), o.b.size()));
        return h.b + o.b;
    }

    static Record deserialize(const std::string& bytes) {
        if (bytes.size() < 20 || std::memcmp(bytes.data(), kMagic, 8) != 0)
            throw std::runtime_error("failsafe: not a checkpoint file (bad magic)");
        detail::In hin{bytes, 8};
        const auto n   = hin.pod<std::uint64_t>();
        const auto crc = hin.pod<std::uint32_t>();
        if (bytes.size() - 20 != n) throw std::runtime_error("failsafe: checkpoint is truncated");
        if (detail::crc32(bytes.data() + 20, n) != crc) throw std::runtime_error("failsafe: checkpoint CRC mismatch (corrupt)");
        const std::string payload = bytes.substr(20);
        detail::In in{payload};
        Record r;
        const auto count = in.pod<std::uint64_t>();
        for (std::uint64_t i = 0; i < count; ++i) {
            std::string k = in.str();
            switch (in.pod<std::uint8_t>()) {
                case 0: r.data_[k] = in.pod<double>(); break;
                case 1: r.data_[k] = in.pod<std::int64_t>(); break;
                case 2: r.data_[k] = in.pod<std::uint64_t>(); break;
                case 3: r.data_[k] = in.str(); break;
                case 4: r.data_[k] = in.vec<double>(); break;
                case 5: r.data_[k] = in.vec<std::int64_t>(); break;
                case 6: r.data_[k] = in.vec<std::uint64_t>(); break;
                case 7: {
                    auto m = in.pod<std::uint64_t>();
                    std::vector<std::string> v;
                    for (std::uint64_t j = 0; j < m; ++j) v.push_back(in.str());
                    r.data_[k] = std::move(v);
                    break;
                }
                default: throw std::runtime_error("failsafe: unknown entry type in checkpoint");
            }
        }
        return r;
    }

  private:
    static constexpr const char* kMagic = "FSAFE001";
    std::map<std::string, Value> data_;

    template <class T> static Value to_value(const T& v) {
        if constexpr (std::is_same_v<T, bool>) return std::uint64_t(v);
        else if constexpr (std::is_floating_point_v<T>) return double(v);
        else if constexpr (std::is_integral_v<T> && std::is_signed_v<T>) return std::int64_t(v);
        else if constexpr (std::is_integral_v<T>) return std::uint64_t(v);
        else if constexpr (std::is_same_v<T, std::string>) return v;
        else if constexpr (std::is_same_v<T, std::vector<std::string>>) return v;
        else {
            using E = typename T::value_type;
            if constexpr (std::is_floating_point_v<E>) return std::vector<double>(v.begin(), v.end());
            else if constexpr (std::is_signed_v<E>) return std::vector<std::int64_t>(v.begin(), v.end());
            else return std::vector<std::uint64_t>(v.begin(), v.end());
        }
    }

    template <class T> static T scalar_from(const Value& v, const std::string& key) {
        if (auto p = std::get_if<double>(&v)) {
            if constexpr (std::is_floating_point_v<T>) return T(*p);
            else throw std::runtime_error("failsafe: entry '" + key + "' is floating point, asked for integer");
        }
        if (auto p = std::get_if<std::int64_t>(&v)) return T(*p);
        if (auto p = std::get_if<std::uint64_t>(&v)) return T(*p);
        throw std::runtime_error("failsafe: entry '" + key + "' is not a scalar");
    }

    template <class T> static T from_value(const Value& v, const std::string& key) {
        if constexpr (std::is_arithmetic_v<T>) return scalar_from<T>(v, key);
        else if constexpr (std::is_same_v<T, std::string>) {
            if (auto p = std::get_if<std::string>(&v)) return *p;
            throw std::runtime_error("failsafe: entry '" + key + "' is not a string");
        } else if constexpr (std::is_same_v<T, std::vector<std::string>>) {
            if (auto p = std::get_if<std::vector<std::string>>(&v)) return *p;
            throw std::runtime_error("failsafe: entry '" + key + "' is not a string list");
        } else {
            return std::visit([&](const auto& x) -> T {
                using X = std::decay_t<decltype(x)>;
                if constexpr (std::is_same_v<X, std::vector<double>> || std::is_same_v<X, std::vector<std::int64_t>> ||
                              std::is_same_v<X, std::vector<std::uint64_t>>)
                    return T(x.begin(), x.end());
                else throw std::runtime_error("failsafe: entry '" + key + "' is not a numeric array");
            }, v);
        }
    }
};

// Print every "param/..." entry whose value differs between the checkpoint and the
// current run. Returns the number of differences (the caller decides whether to abort).
inline int report_param_changes(const Record& saved, const Record& current) {
    int n = 0;
    for (const auto& [k, v] : current.entries()) {
        if (k.rfind("param/", 0) != 0) continue;
        auto it = saved.entries().find(k);
        if (it == saved.entries().end()) continue;
        if (it->second != v) {
            std::cout << "[failsafe] WARNING: parameter '" << k.substr(6) << "' differs from the checkpoint" << std::endl;
            ++n;
        }
    }
    return n;
}

// =====================================================================================
//  Checkpointer
// =====================================================================================
struct Config {
    std::string  dir                = "checkpoint"; // where ckpt-*.bin, LATEST, STOP live
    unsigned int every_n_steps      = 10;           // save every n accepted steps (0 = off)
    double       every_seconds      = 1800.0;       // ...and at least this often in wall time (0 = off)
    unsigned int keep               = 3;            // how many checkpoints to keep on disk
    double       stop_after_seconds = -1.0;         // <0: read FAILSAFE_STOP_AFTER, 0: no budget
    bool         handle_signals     = true;         // catch USR1/USR2/XCPU/TERM/INT
};

class Checkpointer {
  public:
    explicit Checkpointer(Config cfg = Config{})
        : cfg_(std::move(cfg)), dir_(cfg_.dir), t0_(Clock::now()), last_save_(t0_) {
        fs::create_directories(dir_);
        acquire_lock();
        if (cfg_.stop_after_seconds < 0) {
            const char* e = std::getenv("FAILSAFE_STOP_AFTER");
            cfg_.stop_after_seconds = e ? std::atof(e) : 0.0;
        }
        if (const char* e = std::getenv("FAILSAFE_DEBUG_CRASH_AT")) debug_crash_at_ = std::strtoull(e, nullptr, 10);
        if (cfg_.handle_signals) install_signal_handlers();
        std::cout << "[failsafe] checkpoint dir: " << dir_ << " | every " << cfg_.every_n_steps << " steps / "
                  << cfg_.every_seconds << " s | keep " << cfg_.keep;
        if (cfg_.stop_after_seconds > 0) std::cout << " | stop after " << cfg_.stop_after_seconds << " s";
        std::cout << std::endl;
    }

    ~Checkpointer() {
        if (lock_fd_ >= 0) { ::flock(lock_fd_, LOCK_UN); ::close(lock_fd_); }
    }
    Checkpointer(const Checkpointer&) = delete;
    Checkpointer& operator=(const Checkpointer&) = delete;

    // Newest checkpoint that passes the CRC check; corrupt ones are renamed *.corrupt.
    // Returns nothing on a fresh start (or when FAILSAFE_FRESH=1).
    std::optional<Record> load_latest() {
        if (const char* e = std::getenv("FAILSAFE_FRESH"); e && std::string(e) == "1") {
            archive_old_checkpoints();
            return std::nullopt;
        }
        for (const auto& [step, path] : list_checkpoints()) {
            try {
                Record r = Record::deserialize(detail::read_file(path));
                std::cout << "[failsafe] restarting from " << path.filename().string() << " (step " << step << ")" << std::endl;
                return r;
            } catch (const std::exception& e) {
                std::cout << "[failsafe] skipping " << path.filename().string() << ": " << e.what() << std::endl;
                fs::path bad = path;
                bad += ".corrupt";
                std::error_code ec;
                fs::rename(path, bad, ec);
            }
        }
        std::cout << "[failsafe] no checkpoint found: fresh start" << std::endl;
        return std::nullopt;
    }

    // Call once per ACCEPTED step. True if this step should be checkpointed.
    bool should_save(std::uint64_t step) {
        if (debug_crash_at_ && step == debug_crash_at_) {
            std::cout << "[failsafe] FAILSAFE_DEBUG_CRASH_AT=" << step << ": killing myself (SIGKILL)" << std::endl;
            ::kill(::getpid(), SIGKILL);
        }
        if (stop_requested()) return true;
        if (cfg_.every_n_steps && step % cfg_.every_n_steps == 0) return true;
        if (cfg_.every_seconds > 0 && seconds_since(last_save_) >= cfg_.every_seconds) return true;
        return false;
    }

    void save(Record rec, std::uint64_t step) {
        const auto t_start = Clock::now();
        rec.set("failsafe/step", step);
        rec.set("failsafe/saved_at", detail::now_string());
        const std::string bytes = rec.serialize();
        const fs::path path = dir_ / file_name(step);
        detail::write_file_atomic(path, bytes);

        std::ostringstream latest;
        latest << "step=" << step << "\nfile=" << path.filename().string() << "\nsaved_at=" << detail::now_string() << "\n";
        detail::write_file_atomic(dir_ / "LATEST", latest.str());
        rotate();

        last_save_ = Clock::now();
        std::cout << "[failsafe] checkpoint step " << step << " -> " << path.string() << " ("
                  << std::fixed << std::setprecision(1) << bytes.size() / 1048576.0 << " MB, "
                  << std::setprecision(2) << seconds_since(t_start) << " s)" << std::defaultfloat << std::endl;
    }

    // Signal received, time budget exhausted, or STOP file present. Sticky once true.
    bool stop_requested() {
        if (!reason_.empty()) return true;
        if (detail::g_signal) {
            const int s = detail::g_signal;
            const bool resubmit = (s == SIGUSR1 || s == SIGUSR2 || s == SIGXCPU);
            set_reason("signal " + std::string(strsignal(s)), resubmit);
        } else if (cfg_.stop_after_seconds > 0 && seconds_since(t0_) >= cfg_.stop_after_seconds) {
            set_reason("wall-clock budget of " + std::to_string(cfg_.stop_after_seconds) + " s used", true);
        } else if (fs::exists(dir_ / "STOP")) {
            std::error_code ec;
            fs::remove(dir_ / "STOP", ec);
            set_reason("STOP file", false);
        }
        return !reason_.empty();
    }

    int exit_code() const { return resubmit_ ? EXIT_RESUBMIT : EXIT_USER_STOP; }
    const std::string& stop_reason() const { return reason_; }
    double elapsed_seconds() const { return seconds_since(t0_); }
    const fs::path& dir() const { return dir_; }
    const Config& config() const { return cfg_; }

  private:
    using Clock = std::chrono::steady_clock;
    Config cfg_;
    fs::path dir_;
    Clock::time_point t0_, last_save_;
    std::string reason_;
    bool resubmit_ = false;
    int lock_fd_ = -1;
    std::uint64_t debug_crash_at_ = 0;

    static double seconds_since(Clock::time_point t) {
        return std::chrono::duration<double>(Clock::now() - t).count();
    }
    static std::string file_name(std::uint64_t step) {
        std::ostringstream s;
        s << "ckpt-" << std::setw(10) << std::setfill('0') << step << ".bin";
        return s.str();
    }
    void set_reason(const std::string& r, bool resubmit) {
        reason_ = r;
        resubmit_ = resubmit;
        std::cout << "[failsafe] stop requested (" << r << "): will checkpoint and exit with code "
                  << exit_code() << std::endl;
    }

    // newest first
    std::vector<std::pair<std::uint64_t, fs::path>> list_checkpoints() const {
        std::vector<std::pair<std::uint64_t, fs::path>> v;
        for (const auto& e : fs::directory_iterator(dir_)) {
            const std::string n = e.path().filename().string();
            if (n.size() == 19 && n.rfind("ckpt-", 0) == 0 && n.substr(15) == ".bin")
                v.emplace_back(std::stoull(n.substr(5, 10)), e.path());
        }
        std::sort(v.begin(), v.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
        return v;
    }

    void rotate() const {
        auto v = list_checkpoints();
        for (std::size_t i = std::max<std::size_t>(cfg_.keep, 1); i < v.size(); ++i) {
            std::error_code ec;
            fs::remove(v[i].second, ec);
        }
    }

    void archive_old_checkpoints() const {
        auto v = list_checkpoints();
        if (v.empty()) return;
        std::time_t t = std::time(nullptr);
        char buf[32];
        std::strftime(buf, sizeof(buf), "old-%Y%m%d-%H%M%S", std::localtime(&t));
        const fs::path arch = dir_ / buf;
        fs::create_directories(arch);
        for (const auto& [s, p] : v) fs::rename(p, arch / p.filename());
        std::error_code ec;
        fs::remove(dir_ / "LATEST", ec);
        std::cout << "[failsafe] FAILSAFE_FRESH=1: moved " << v.size() << " old checkpoint(s) to " << arch << std::endl;
    }

    // Stops two runs (e.g. a resubmitted job and a forgotten one) from writing the
    // same checkpoint directory at once.
    void acquire_lock() {
        lock_fd_ = ::open((dir_ / ".lock").c_str(), O_RDWR | O_CREAT, 0644);
        if (lock_fd_ < 0) return;
        if (::flock(lock_fd_, LOCK_EX | LOCK_NB) != 0) {
            if (errno == EWOULDBLOCK)
                throw std::runtime_error("failsafe: another process is already using " + dir_.string());
            std::cout << "[failsafe] note: file locking not supported here (" << std::strerror(errno) << ")" << std::endl;
        }
    }

    static void install_signal_handlers() {
        struct sigaction sa;
        std::memset(&sa, 0, sizeof(sa));
        sa.sa_handler = detail::on_signal;
        sigemptyset(&sa.sa_mask);
        sa.sa_flags = SA_RESTART;
        for (int s : {SIGUSR1, SIGUSR2, SIGXCPU, SIGTERM, SIGINT}) sigaction(s, &sa, nullptr);
    }
};

// =====================================================================================
//  PvdLog : .pvd collection that is rewritten (atomically) on every add, so a killed
//  job always leaves a file ParaView can open, and that can be restored on restart.
// =====================================================================================
class PvdLog {
  public:
    explicit PvdLog(std::string path) : path_(std::move(path)) {}

    void add(double timestep_value, const std::string& file) {
        steps_.push_back(timestep_value);
        files_.push_back(file);
        write();
    }
    void store(Record& r, const std::string& key = "pvd") const {
        r.set(key + "/steps", steps_);
        r.set(key + "/files", files_);
    }
    void restore(const Record& r, const std::string& key = "pvd") {
        steps_ = r.get_or<std::vector<double>>(key + "/steps", {});
        files_ = r.get_or<std::vector<std::string>>(key + "/files", {});
        write();
    }
    void write() const {
        std::ostringstream o;
        o << "<?xml version=\"1.0\"?>\n<VTKFile type=\"Collection\" version=\"0.1\" "
             "byte_order=\"LittleEndian\" compressor=\"vtkZLibDataCompressor\">\n  <Collection>\n";
        for (std::size_t i = 0; i < files_.size(); ++i)
            o << "    <DataSet timestep=\"" << std::setprecision(17) << steps_[i] << "\" group=\"\" part=\"0\" file=\""
              << files_[i] << "\"/>\n";
        o << "  </Collection>\n</VTKFile>\n";
        detail::write_file_atomic(path_, o.str());
    }

  private:
    fs::path path_;
    std::vector<double> steps_;
    std::vector<std::string> files_;
};

} // namespace failsafe
