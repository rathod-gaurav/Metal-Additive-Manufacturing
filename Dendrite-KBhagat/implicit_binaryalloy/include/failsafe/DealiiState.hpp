#pragma once
// =====================================================================================
//  failsafe/DealiiState.hpp : store / restore an adaptively refined serial deal.II mesh
//  and any number of solution vectors in a failsafe::Record.
//
//  Two layers of protection for the mesh:
//    1. "exact"  : the Triangulation is boost-serialized, so the reloaded mesh has the
//                  same internal cell ordering -> same DoF numbering -> the restarted
//                  run is bit-for-bit identical to an uninterrupted one.
//    2. "replay" : if (1) cannot be read (e.g. the cluster's deal.II module changed
//                  between jobs), the mesh is rebuilt from the coarse grid by refining
//                  exactly the ancestors of the saved active cells (CellId based).
//                  Same mesh and same field values; results then agree with an
//                  uninterrupted run to round-off instead of bit-for-bit.
//
//  Fields are stored per active cell (keyed by CellId), so they are restored correctly
//  in both modes regardless of how DoFs end up numbered.
//
//  Usage (see Checkpointing.tpp for a full example):
//    save:    failsafe::store_mesh_and_fields(rec, dof_handler, {{"sol_n", &sol_n}});
//    restore: failsafe::restore_mesh(rec, triangulation, dof_handler, [&]{ make_grid(); });
//             setup_system_dofs();                       // your usual DoF setup
//             failsafe::restore_fields(rec, dof_handler, {{"sol_n", &sol_n}});
// =====================================================================================

#include "Failsafe.hpp"

#include <deal.II/base/config.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/grid/cell_id.h>
#include <deal.II/grid/tria.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/vector.h>

#include <boost/archive/binary_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>

#include <functional>
#include <set>
#include <unordered_map>

namespace failsafe {

using FieldList      = std::vector<std::pair<std::string, dealii::Vector<double>*>>;
using ConstFieldList = std::vector<std::pair<std::string, const dealii::Vector<double>*>>;

template <int dim, int spacedim>
void store_mesh_and_fields(Record& rec, const dealii::DoFHandler<dim, spacedim>& dof_handler,
                           const ConstFieldList& fields,
                           const std::string& prefix = "mesh") {
    const auto& tria = dof_handler.get_triangulation();

    // (1) exact copy of the triangulation
    {
        std::ostringstream os(std::ios::binary);
        {
            boost::archive::binary_oarchive oa(os);
            oa << tria;
        }
        rec.set(prefix + "/tria_blob", os.str());
        rec.set(prefix + "/dealii_version", std::string(DEAL_II_PACKAGE_VERSION));
    }

    // (2) active cell ids + centres (for replay and for verification)
    const unsigned int dpc = dof_handler.get_fe().n_dofs_per_cell();
    std::vector<std::string> ids;
    std::vector<double> centers;
    ids.reserve(tria.n_active_cells());
    centers.reserve(tria.n_active_cells() * spacedim);
    std::vector<std::vector<double>> values(fields.size());
    for (auto& v : values) v.reserve(tria.n_active_cells() * dpc);

    dealii::Vector<double> local(dpc);
    for (const auto& cell : dof_handler.active_cell_iterators()) {
        ids.push_back(cell->id().to_string());
        const auto c = cell->center();
        for (int d = 0; d < spacedim; ++d) centers.push_back(c[d]);
        for (std::size_t f = 0; f < fields.size(); ++f) {
            cell->get_dof_values(*fields[f].second, local);
            values[f].insert(values[f].end(), local.begin(), local.end());
        }
    }
    rec.set(prefix + "/active_cell_ids", ids);
    rec.set(prefix + "/active_cell_centers", centers);
    rec.set(prefix + "/n_coarse_cells", tria.n_cells(0));
    rec.set(prefix + "/dofs_per_cell", dpc);
    rec.set(prefix + "/n_dofs", dof_handler.n_dofs());
    for (std::size_t f = 0; f < fields.size(); ++f) rec.set("field/" + fields[f].first, values[f]);
}

namespace detail {

template <int dim, int spacedim>
bool active_cells_match(const dealii::Triangulation<dim, spacedim>& tria, const std::vector<std::string>& ids,
                        bool require_same_order) {
    if (tria.n_active_cells() != ids.size()) return false;
    if (require_same_order) {
        std::size_t i = 0;
        for (const auto& cell : tria.active_cell_iterators())
            if (cell->id().to_string() != ids[i++]) return false;
        return true;
    }
    std::set<std::string> want(ids.begin(), ids.end());
    for (const auto& cell : tria.active_cell_iterators())
        if (!want.count(cell->id().to_string())) return false;
    return true;
}

template <int dim, int spacedim>
void replay_refinement(dealii::Triangulation<dim, spacedim>& tria, const std::vector<std::string>& ids) {
    std::set<dealii::CellId> targets, ancestors;
    for (const auto& s : ids) {
        const dealii::CellId id(s);
        targets.insert(id);
        const auto ci = id.get_child_indices();
        for (unsigned int l = 0; l < ci.size(); ++l)
            ancestors.insert(dealii::CellId(id.get_coarse_cell_id(), std::vector<std::uint8_t>(ci.begin(), ci.begin() + l)));
    }
    for (unsigned int pass = 0; pass < 64; ++pass) {
        bool refined = false;
        for (const auto& cell : tria.active_cell_iterators()) {
            const auto id = cell->id();
            if (targets.count(id)) continue;
            if (!ancestors.count(id))
                throw std::runtime_error("failsafe: mesh replay found a cell (" + id.to_string() +
                                         ") that is not in the checkpoint: did the coarse grid change?");
            cell->set_refine_flag();
            refined = true;
        }
        if (!refined) return;
        tria.prepare_coarsening_and_refinement();
        tria.execute_coarsening_and_refinement();
    }
    throw std::runtime_error("failsafe: mesh replay did not converge");
}

} // namespace detail

// Restores the triangulation (and re-attaches the DoFHandler). `make_coarse_grid` must
// rebuild exactly the coarse mesh your code started from; it is only used if the exact
// copy cannot be read. Returns "exact" or "replay".
template <int dim, int spacedim>
std::string restore_mesh(const Record& rec, dealii::Triangulation<dim, spacedim>& tria,
                         dealii::DoFHandler<dim, spacedim>& dof_handler,
                         const std::function<void()>& make_coarse_grid, const std::string& prefix = "mesh") {
    const auto ids = rec.get<std::vector<std::string>>(prefix + "/active_cell_ids");
    std::string mode;

    if (rec.has(prefix + "/tria_blob") &&
        rec.get<std::string>(prefix + "/dealii_version") == std::string(DEAL_II_PACKAGE_VERSION)) {
        try {
            std::istringstream is(rec.get<std::string>(prefix + "/tria_blob"), std::ios::binary);
            boost::archive::binary_iarchive ia(is);
            ia >> tria;
            if (detail::active_cells_match(tria, ids, true)) mode = "exact";
        } catch (const std::exception& e) {
            std::cout << "[failsafe] exact mesh restore failed (" << e.what() << "), replaying refinement" << std::endl;
        }
    }
    if (mode.empty()) {
        tria.clear();
        make_coarse_grid();
        if (tria.n_cells(0) != rec.get<unsigned int>(prefix + "/n_coarse_cells"))
            throw std::runtime_error("failsafe: coarse grid has a different number of cells than the checkpoint");
        detail::replay_refinement(tria, ids);
        if (!detail::active_cells_match(tria, ids, false))
            throw std::runtime_error("failsafe: replayed mesh does not match the checkpoint");
        mode = "replay";
    }

    // geometry sanity check: catches a changed domain size / element count
    const auto centers = rec.get<std::vector<double>>(prefix + "/active_cell_centers");
    std::unordered_map<std::string, std::size_t> index;
    for (std::size_t i = 0; i < ids.size(); ++i) index[ids[i]] = i;
    for (const auto& cell : tria.active_cell_iterators()) {
        const std::size_t i = index.at(cell->id().to_string());
        const auto c = cell->center();
        for (int d = 0; d < spacedim; ++d)
            if (std::abs(c[d] - centers[i * spacedim + d]) > 1e-9 * (1.0 + std::abs(centers[i * spacedim + d])))
                throw std::runtime_error("failsafe: cell geometry differs from the checkpoint: did the domain change?");
    }

    dof_handler.reinit(tria);
    std::cout << "[failsafe] mesh restored (" << mode << "): " << tria.n_active_cells() << " active cells" << std::endl;
    if (mode == "replay")
        std::cout << "[failsafe] note: DoF numbering may differ from the original run, so results will match "
                     "an uninterrupted run to round-off rather than bit-for-bit" << std::endl;
    return mode;
}

// Call after distribute_dofs (your setup_system_dofs). Values are restored exactly as
// saved, including hanging-node DoFs. Pass `constraints` only if you want them
// re-applied; that changes hanging-node values at round-off level, so leave it out if you
// want bit-for-bit reproducibility.
template <int dim, int spacedim>
void restore_fields(const Record& rec, const dealii::DoFHandler<dim, spacedim>& dof_handler,
                    const FieldList& fields,
                    const dealii::AffineConstraints<double>* constraints = nullptr,
                    const std::string& prefix = "mesh") {
    const auto ids = rec.get<std::vector<std::string>>(prefix + "/active_cell_ids");
    const unsigned int dpc = dof_handler.get_fe().n_dofs_per_cell();
    if (dpc != rec.get<unsigned int>(prefix + "/dofs_per_cell"))
        throw std::runtime_error("failsafe: finite element changed since the checkpoint (dofs per cell differ)");
    if (dof_handler.n_dofs() != rec.get<std::uint64_t>(prefix + "/n_dofs"))
        throw std::runtime_error("failsafe: number of DoFs differs from the checkpoint");

    std::unordered_map<std::string, std::size_t> index;
    for (std::size_t i = 0; i < ids.size(); ++i) index[ids[i]] = i;

    dealii::Vector<double> local(dpc);
    for (const auto& [name, vec] : fields) {
        const auto values = rec.get<std::vector<double>>("field/" + name);
        if (values.size() != ids.size() * dpc)
            throw std::runtime_error("failsafe: field '" + name + "' has the wrong size in the checkpoint");
        if (vec->size() != dof_handler.n_dofs()) vec->reinit(dof_handler.n_dofs());
        for (const auto& cell : dof_handler.active_cell_iterators()) {
            const std::size_t i = index.at(cell->id().to_string());
            std::copy(values.begin() + i * dpc, values.begin() + (i + 1) * dpc, local.begin());
            cell->set_dof_values(local, *vec);
        }
        if (constraints) constraints->distribute(*vec);
    }
}

} // namespace failsafe
