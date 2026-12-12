#pragma once
// failsafe checkpoint / restart for BinaryAlloy.
// This is the only problem-specific part: it lists WHAT must be saved to resume.
// For another code, copy this file and change the lists marked (1)-(3).

template<unsigned int Nsd, unsigned int BfOrder>
failsafe::Record BinaryAlloy<Nsd,BfOrder>::current_params() const {
    //(3) parameters worth flagging if they change between restarts (warning only)
    failsafe::Record p;
    p.set("param/x_ll", x_ll_);           p.set("param/x_ul", x_ul_);
    p.set("param/n_elements", n_elements_);
    p.set("param/max_level", max_level_); p.set("param/min_level", min_level_);
    p.set("param/supersaturation", supersaturation_);
    p.set("param/NT", NT_);               p.set("param/epsilon_NR", epsilon_NR_);
    p.set("param/dt_max", dt_max_);       p.set("param/dt_min", dt_min_);
    return p;
}

template<unsigned int Nsd, unsigned int BfOrder>
void BinaryAlloy<Nsd,BfOrder>::save_checkpoint(const unsigned int timestep, const double t){
    failsafe::Record rec = current_params();

    //(1) scalar state of the time loop
    rec.set("timestep", timestep);
    rec.set("t", t);
    rec.set("dt", dt_);

    //(2) mesh + every vector needed to take the next step
    failsafe::store_mesh_and_fields(rec, dof_handler, {{"sol_n", &sol_n}});

    pvd_.store(rec); //list of .vtu files written so far
    ckpt_->save(rec, timestep);
}

template<unsigned int Nsd, unsigned int BfOrder>
bool BinaryAlloy<Nsd,BfOrder>::restore_checkpoint(){
    std::optional<failsafe::Record> rec = ckpt_->load_latest();
    if(!rec){ return false; }

    failsafe::report_param_changes(*rec, current_params());

    //(2) mesh, then DoFs, then vectors (in this order)
    failsafe::restore_mesh(*rec, triangulation, dof_handler, [this]{ make_grid(); });
    setup_system_dofs();
    failsafe::restore_fields(*rec, dof_handler, {{"sol_n", &sol_n}}); //exact saved values: do NOT re-distribute constraints
    sol_k = sol_n;

    //(1) scalar state of the time loop
    t_start_    = rec->get<double>("t");
    dt_         = rec->get<double>("dt");
    first_step_ = rec->get<unsigned int>("timestep") + 1;

    pvd_.restore(*rec);

    std::cout << "Resuming at timestep " << first_step_ << " | t = " << t_start_ << " | dt = " << dt_
              << " | DoFs = " << dof_handler.n_dofs() << std::endl;
    return true;
}
