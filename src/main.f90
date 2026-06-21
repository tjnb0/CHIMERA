program main
    use mhd_config
    use mhd_init
    use mhd_change_states
    use mhd_driver
    use mhd_write_h5

    implicit none

    ! For trimmed output tensors
    integer :: actual_nsnap
    real(kind=8), dimension(:,:,:), allocatable :: rho_trim, P_trim, Bx_trim, By_trim, Vx_trim, Vy_trim
    real(kind=8), dimension(:), allocatable :: time_trim
    character(len=512) :: full_h5_path

    ! Get desired problem, output path, and filename
    call get_user_options()

    ! Setup simulation
    call initialize_variables()
    call initialize_grid()

    ! Set initial conditions for desired problem
    call initialize_problem()

    ! Ensure gamma is written to HDF5
    gamma_actual = gamma

    ! Calculate initial conserved variables
    call get_conserved(rho, vx, vy, P, Bx, By, gamma, vol, N, N, Mass, Momx, Momy, Energy)

    ! Cleanup
    if (allocated(X))    deallocate(X)
    if (allocated(Y))    deallocate(Y)
    if (allocated(xlin)) deallocate(xlin)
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

    full_h5_path = trim(out_path) // trim(h5_filename)
    call write_prims_to_hdf5(full_h5_path, rho_trim, P_trim, Bx_trim, By_trim, &
                             Vx_trim, Vy_trim, time_trim, gamma_actual,         &
                             M_s_actual, beta_actual)

    deallocate(rho_trim, P_trim, Bx_trim, By_trim, Vx_trim, Vy_trim, time_trim)

end program main
