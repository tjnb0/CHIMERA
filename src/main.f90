program main
    use mhd_config
    use mhd_init
    use mhd_change_states
    use mhd_driver
    use mhd_probes
    use mhd_tracer
    use mhd_write_h5

    implicit none

    ! For trimmed output tensors
    integer :: actual_nsnap
    real(kind=8), dimension(:,:,:), allocatable :: rho_trim, P_trim, Bx_trim, By_trim, Vx_trim, Vy_trim
    real(kind=8), dimension(:,:,:), allocatable :: cme_fraction_trim
    real(kind=8), dimension(:), allocatable :: time_trim
    real(kind=8), dimension(:), allocatable :: tracer_boundary_net_trim
    real(kind=8), dimension(:), allocatable :: tracer_boundary_xlo_trim
    real(kind=8), dimension(:), allocatable :: tracer_boundary_xhi_trim
    real(kind=8), dimension(:), allocatable :: tracer_boundary_ylo_trim
    real(kind=8), dimension(:), allocatable :: tracer_boundary_yhi_trim
    real(kind=8) :: tracer_initial_mass
    character(len=512) :: full_h5_path

    ! Get desired problem, output path, and filename
    call get_user_options()

    ! Setup simulation
    call initialize_variables()
    call initialize_tracer_storage()
    call initialize_grid()

    ! Set initial conditions for desired problem
    call initialize_problem()
    call initialize_problem_tracer()
    call configure_probe_preset_from_runtime()
    call initialize_probe_storage()

    ! Ensure gamma is written to HDF5
    gamma_actual = gamma

    ! Calculate initial conserved variables
    call get_conserved(rho, vx, vy, P, Bx, By, gamma, vol, N, N, Mass, Momx, Momy, Energy)
    call sync_tracer_conserved_from_fraction()
    tracer_initial_mass = sum(Q_cme)

    ! Cleanup
    if (allocated(X))    deallocate(X)
    if (allocated(Y))    deallocate(Y)
    if (allocated(xlin)) deallocate(xlin)
    if (allocated(xlin_node)) deallocate(xlin_node)
    if (allocated(Az))   deallocate(Az)

    call run_simulation()

    ! ----------------------------------------------------------------
    ! Trim arrays to the actual number of snapshots written and output.
    ! ----------------------------------------------------------------
    actual_nsnap = outputCount - 1
    allocate(rho_trim(actual_nsnap, N, N))
    allocate(P_trim(actual_nsnap, N, N))
    allocate(Bx_trim(actual_nsnap, N, N))
    allocate(By_trim(actual_nsnap, N, N))
    allocate(Vx_trim(actual_nsnap, N, N))
    allocate(Vy_trim(actual_nsnap, N, N))
    allocate(time_trim(actual_nsnap))
    rho_trim  = rho_all(1:actual_nsnap, :, :)
    P_trim    = P_all(1:actual_nsnap, :, :)
    Bx_trim   = Bx_all(1:actual_nsnap, :, :)
    By_trim   = By_all(1:actual_nsnap, :, :)
    Vx_trim   = Vx_all(1:actual_nsnap, :, :)
    Vy_trim   = Vy_all(1:actual_nsnap, :, :)
    time_trim = time_all(1:actual_nsnap)
    if (tracer_enabled) then
        allocate(cme_fraction_trim(actual_nsnap, N, N))
        allocate(tracer_boundary_net_trim(actual_nsnap))
        allocate(tracer_boundary_xlo_trim(actual_nsnap))
        allocate(tracer_boundary_xhi_trim(actual_nsnap))
        allocate(tracer_boundary_ylo_trim(actual_nsnap))
        allocate(tracer_boundary_yhi_trim(actual_nsnap))
        cme_fraction_trim = cme_fraction_all(1:actual_nsnap, :, :)
        tracer_boundary_net_trim = tracer_boundary_net_all(1:actual_nsnap)
        tracer_boundary_xlo_trim = tracer_boundary_xlo_all(1:actual_nsnap)
        tracer_boundary_xhi_trim = tracer_boundary_xhi_all(1:actual_nsnap)
        tracer_boundary_ylo_trim = tracer_boundary_ylo_all(1:actual_nsnap)
        tracer_boundary_yhi_trim = tracer_boundary_yhi_all(1:actual_nsnap)
    end if

    full_h5_path = trim(out_path) // trim(h5_filename)
    if (tracer_enabled) then
        call write_prims_to_hdf5(full_h5_path, rho_trim, P_trim, Bx_trim, By_trim, &
                                 Vx_trim, Vy_trim, time_trim, gamma_actual,         &
                                 M_s_actual, beta_actual, cme_fraction_dat=cme_fraction_trim, &
                                 tracer_enabled_flag=tracer_enabled,                             &
                                 cme_inflow_fraction_val=cme_inflow_fraction,                    &
                                 tracer_pre_min_val=tracer_preclip_min, tracer_pre_max_val=tracer_preclip_max, &
                                 tracer_post_min_val=tracer_postclip_min, tracer_post_max_val=tracer_postclip_max, &
                                 tracer_mass_correction_val=tracer_mass_correction,             &
                                 initial_tracer_mass_val=tracer_initial_mass,                   &
                                 tracer_boundary_net_dat=tracer_boundary_net_trim,              &
                                 tracer_boundary_xlo_dat=tracer_boundary_xlo_trim,              &
                                 tracer_boundary_xhi_dat=tracer_boundary_xhi_trim,              &
                                 tracer_boundary_ylo_dat=tracer_boundary_ylo_trim,              &
                                 tracer_boundary_yhi_dat=tracer_boundary_yhi_trim)
    else
        call write_prims_to_hdf5(full_h5_path, rho_trim, P_trim, Bx_trim, By_trim, &
                                 Vx_trim, Vy_trim, time_trim, gamma_actual,         &
                                 M_s_actual, beta_actual, tracer_enabled_flag=tracer_enabled, &
                                 cme_inflow_fraction_val=0.0d0,                               &
                                 tracer_pre_min_val=0.0d0, tracer_pre_max_val=0.0d0,          &
                                 tracer_post_min_val=0.0d0, tracer_post_max_val=0.0d0,        &
                                 tracer_mass_correction_val=0.0d0)
    end if

    if (probes_enabled .and. probe_sample_count > 0) then
        call write_probe_hdf5(trim(out_path) // "probes.h5", probe_time(1:probe_sample_count), &
                              probe_sensor_x, probe_sensor_y, probe_signals(1:probe_sample_count, :, :, :), &
                              trim(probe_preset_name))
    end if

    if (allocated(cme_fraction_trim)) deallocate(cme_fraction_trim)
    if (allocated(tracer_boundary_net_trim)) deallocate(tracer_boundary_net_trim)
    if (allocated(tracer_boundary_xlo_trim)) deallocate(tracer_boundary_xlo_trim)
    if (allocated(tracer_boundary_xhi_trim)) deallocate(tracer_boundary_xhi_trim)
    if (allocated(tracer_boundary_ylo_trim)) deallocate(tracer_boundary_ylo_trim)
    if (allocated(tracer_boundary_yhi_trim)) deallocate(tracer_boundary_yhi_trim)
    deallocate(rho_trim, P_trim, Bx_trim, By_trim, Vx_trim, Vy_trim, time_trim)

end program main
