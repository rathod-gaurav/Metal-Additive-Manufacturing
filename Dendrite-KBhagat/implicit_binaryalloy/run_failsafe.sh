#!/bin/bash
#SBATCH --partition=compphys2026 # default "shared", if not specified
#SBATCH --time=7-00:00:00       # run time in days-hh:mm:ss
#SBATCH --nodes=1               # require 1 nodes
#SBATCH --ntasks-per-node=1     # cpus per node (by default, "ntasks"="cpus")
#SBATCH --mem=16000             # RAM per node in megabytes
#SBATCH --job-name=binaryalloy  # resubmitted jobs keep this name
#SBATCH --error=job.%J.err
#SBATCH --output=job.%J.out
#SBATCH --signal=B:USR1@1800    # SIGUSR1 to this script 30 min before the walltime
# =====================================================================================
#  Failsafe driver: build once, run, and keep the simulation alive until it finishes.
#    * crash (segfault, OOM kill, exception, ...) -> restart from the newest checkpoint
#      in the same allocation, as long as each attempt makes progress
#    * walltime about to end -> the code checkpoints and exits 85 -> this script
#      submits the next job, which resumes from that checkpoint
#    * exit 3 (dt < dt_min) or 86 (user stop) -> stop, nothing is resubmitted
#
#  Submit:          sbatch run_failsafe.sh
#  Stop cleanly:    touch checkpoint/STOP             (checkpoint, exit, no resubmit)
#  Checkpoint now
#  and resubmit:    scancel --signal=USR1 --batch <jobid>
#  Start over:      FAILSAFE_FRESH=1 sbatch run_failsafe.sh   (old checkpoints archived)
# =====================================================================================

# ---------------- user settings ----------------
EXE=./build/main
CKPT_DIR=checkpoint           # must match fs_cfg.dir in main.cpp
MAX_JOBS=20                   # max number of chained jobs (7 days each)
MAX_CRASH_RESTARTS=5          # restarts after crashes within one job
SAFETY_MARGIN=1200            # s before walltime at which the code stops on its own
                              # (backup in case SIGUSR1 never arrives; must exceed the
                              # length of one timestep + one checkpoint write)
MIN_USEFUL_TIME=600           # don't relaunch with less time than this; resubmit instead
# -----------------------------------------------

cd "${SLURM_SUBMIT_DIR:-$PWD}" || exit 1
SCRIPT="${SLURM_SUBMIT_DIR:-$PWD}/run_failsafe.sh"
CHAIN=${FAILSAFE_CHAIN:-0}
LOG="$CKPT_DIR/failsafe_driver.log"
mkdir -p "$CKPT_DIR"

log() { echo "[driver $(date '+%F %T')] job ${SLURM_JOB_ID:-local} chain $CHAIN: $*" | tee -a "$LOG"; }

# Load modules and dealii directory
if command -v module >/dev/null 2>&1; then
    module load gcc/13.2.0
    module load cmake/3.27.9-gcc-13.2.0
    module load openmpi/5.0.3-gcc-13.2.0
    module load openblas/0.3.26-gcc-13.2.0-nsrzk5g
fi
export DEAL_II_DIR=/software/groups/rudraraju_group/libs/dealii-9.7.1

# Build only in the first job of a chain, so the code cannot change under a running
# simulation (a different binary might not be able to read its own checkpoints).
if [ "$CHAIN" -eq 0 ] || [ ! -x "$EXE" ]; then
    cmake -DCMAKE_BUILD_TYPE=Release -B build . && cmake --build build -j4 || { log "build failed"; exit 1; }
fi

# seconds left in this allocation ("" if unknown)
time_left() {
    [ -n "$SLURM_JOB_ID" ] && command -v squeue >/dev/null 2>&1 || return
    local t; t=$(squeue -h -j "$SLURM_JOB_ID" -o %L 2>/dev/null | tr -d ' ')
    case "$t" in ""|UNLIMITED|NOT_SET|INVALID) return ;; esac
    local d=0 h=0 m=0 s=0
    if [[ $t == *-* ]]; then d=${t%%-*}; t=${t#*-}; fi
    IFS=: read -r -a p <<< "$t"
    case ${#p[@]} in
        3) h=${p[0]}; m=${p[1]}; s=${p[2]} ;;
        2) m=${p[0]}; s=${p[1]} ;;
        1) s=${p[0]} ;;
    esac
    echo $(( 10#$d*86400 + 10#$h*3600 + 10#$m*60 + 10#$s ))
}

latest_step() { sed -n 's/^step=//p' "$CKPT_DIR/LATEST" 2>/dev/null || true; }

resubmit() {
    if [ "$CHAIN" -ge "$MAX_JOBS" ]; then log "reached MAX_JOBS=$MAX_JOBS, not resubmitting"; return; fi
    if [ -z "$SLURM_JOB_ID" ]; then log "(not under SLURM) would resubmit now"; return; fi
    # afterany: the new job cannot start until this one has fully ended, so two jobs
    # never write the same checkpoint folder at the same time
    local out
    out=$(sbatch --dependency=afterany:"$SLURM_JOB_ID" --export=ALL,FAILSAFE_CHAIN=$((CHAIN+1)),FAILSAFE_FRESH=0 "$SCRIPT")
    log "resubmitted: $out"
}

# forward scheduler signals to the simulation (it checkpoints at the end of the step)
PID=""
GOT_SIG=0
SIG_NAME=""
forward() {
    GOT_SIG=1; SIG_NAME=$1
    if [ -n "$PID" ]; then log "received SIG$1, forwarding to simulation (pid $PID)"; kill -"$1" "$PID" 2>/dev/null
    else log "received SIG$1 while no simulation is running"; fi
}
trap 'forward USR1' USR1
trap 'forward TERM' TERM
trap 'forward INT'  INT

restarts=0
no_progress=0
while :; do
    # a signal that arrived while nothing was running (e.g. during the pause after a crash)
    case "$SIG_NAME" in
        USR1)     log "walltime warning arrived between launches: resubmitting"; resubmit; exit 0 ;;
        TERM|INT) log "job cancelled between launches"; exit 0 ;;
    esac
    left=$(time_left)
    if [ -n "$left" ]; then
        if [ "$left" -lt "$MIN_USEFUL_TIME" ]; then log "only ${left}s left, resubmitting instead of relaunching"; resubmit; exit 0; fi
        export FAILSAFE_STOP_AFTER=$(( left - SAFETY_MARGIN > 60 ? left - SAFETY_MARGIN : 60 ))
    fi
    before=$(latest_step)
    log "launching $EXE (last checkpoint step: ${before:-none}, stop after: ${FAILSAFE_STOP_AFTER:-no limit} s)"

    "$EXE" &
    PID=$!
    # `wait` returns early when a trapped signal arrives: keep waiting for the real exit
    rc=0
    while :; do
        GOT_SIG=0
        wait "$PID"; w=$?
        [ "$w" -ne 127 ] && rc=$w
        [ "$GOT_SIG" -eq 1 ] || break
    done
    PID=""
    unset FAILSAFE_FRESH        # only the very first launch may start fresh
    after=$(latest_step)
    log "simulation exited with code $rc (last checkpoint step: ${after:-none})"

    case $rc in
        0)  log "simulation finished"; exit 0 ;;
        85) if [ "$SIG_NAME" = TERM ] || [ "$SIG_NAME" = INT ]; then log "job was cancelled, not resubmitting"; exit 0; fi
            resubmit; exit 0 ;;
        86) log "stopped on request (STOP file or SIGTERM), not resubmitting"; exit 0 ;;
        3)  log "solver gave up (dt < dt_min): needs your attention, not retrying"; exit 3 ;;
        *)  if [ -n "$SIG_NAME" ]; then log "job cancelled/killed (SIG$SIG_NAME), not restarting"; exit "$rc"; fi
            if [ "${after:-0}" = "${before:-0}" ]; then no_progress=$((no_progress+1)); else no_progress=0; fi
            restarts=$((restarts+1))
            if [ "$no_progress" -ge 2 ]; then
                log "crashed twice without reaching a new checkpoint: looks deterministic, giving up"; exit "$rc"
            fi
            if [ "$restarts" -gt "$MAX_CRASH_RESTARTS" ]; then
                log "too many crashes in this job ($MAX_CRASH_RESTARTS), giving up"; exit "$rc"
            fi
            log "crash (code $rc): restart $restarts/$MAX_CRASH_RESTARTS from the newest checkpoint"
            sleep 5 ;;
    esac
done
