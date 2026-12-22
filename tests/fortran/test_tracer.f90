program test_tracer
    use mhd_config
    use mhd_init
    use mhd_bc
    use mhd_flux
    use mhd_driver
    use mhd_change_states
    use mhd_derivatives
    use mhd_tracer
    implicit none

    integer, parameter :: default_n = 64
    real(8), parameter :: tol = 1.0d-11
    real(8), parameter :: loose_tol = 5.0d-10
    integer :: n_pass, n_fail

    n_pass = 0
    n_fail = 0

    call configure_solver(default_n)

    call test_flux_consistency(n_pass, n_fail)
    call test_constant_fraction_preservation(n_pass, n_fail)
    call test_periodic_conservative_advection_resolution(n_pass, n_fail)
    call test_inflow_outflow_transport(n_pass, n_fail)
    call test_low_face_transport(n_pass, n_fail)
    call test_rk3_stage_updates(n_pass, n_fail)
    call test_clipping_thresholds(n_pass, n_fail)
    call test_exact_dynamic_passivity(n_pass, n_fail)

    write(*, '(A, I0, A, I0, A)') "tracer: ", n_pass, " passed, ", n_fail, " failed"
    if (n_fail > 0) stop 1

contains

    subroutine release_solver_storage()
        if (allocated(xlin)) deallocate(xlin)
        if (allocated(xlin_node)) deallocate(xlin_node)
        if (allocated(X)) deallocate(X)
        if (allocated(Y)) deallocate(Y)

        if (allocated(rho_all)) deallocate(rho_all, P_all, Bx_all, By_all, Vx_all, Vy_all, time_all)

        if (allocated(rho)) deallocate(rho, vx, vy, P, Bmag)
        if (allocated(inv_rho)) deallocate(inv_rho)
        if (allocated(v_x)) deallocate(v_x, v_y)
        if (allocated(Az)) deallocate(Az)
        if (allocated(b_x)) deallocate(b_x, b_y, Bx, By)
        if (allocated(Mass)) deallocate(Mass, Momx, Momy, Energy)

        if (allocated(rho_dx)) deallocate(rho_dx, rho_dy, vx_dx, vx_dy, vy_dx, vy_dy, P_dx, P_dy, Bx_dx, Bx_dy, By_dx, By_dy)
        if (allocated(rho_XL)) deallocate(rho_XL, rho_XR, rho_YL, rho_YR, vx_XL, vx_XR, vx_YL, vx_YR, vy_XL, vy_XR, vy_YL, vy_YR)
        if (allocated(P_XL)) deallocate(P_XL, P_XR, P_YL, P_YR, Bx_XL, Bx_XR, Bx_YL, Bx_YR, By_XL, By_XR, By_YL, By_YR)

        if (allocated(flux_Mass_X)) deallocate(flux_Mass_X, flux_Mass_Y, flux_Momx_X, flux_Momx_Y, flux_Momy_X, flux_Momy_Y)
        if (allocated(flux_Energy_X)) deallocate(flux_Energy_X, flux_Energy_Y, flux_By_X, flux_Bx_Y)

        if (allocated(c0_sq)) deallocate(c0_sq, ca_sq, cf, divB)
        if (allocated(rho_pad)) deallocate(rho_pad, vx_pad, vy_pad, P_pad, Bx_pad, By_pad)
        if (allocated(rho_ambient)) deallocate(rho_ambient, vx_ambient, vy_ambient, P_ambient, Bx_ambient, By_ambient)

        call release_tracer_storage()
    end subroutine release_solver_storage


    subroutine configure_solver(n_in)
        integer, intent(in) :: n_in

        call release_solver_storage()
        N = n_in
        Nsnap_max = int(tEnd / tOut) + 2
        call initialize_variables()
        call initialize_tracer_storage()
        call initialize_grid()
    end subroutine configure_solver


    subroutine reset_solver_state()
        tracer_enabled = .false.
        call clear_prescribed_boundary_state()
        call clear_prescribed_tracer_state()
        call reset_tracer_arrays()
        rho = 0.0d0
        vx = 0.0d0
        vy = 0.0d0
        P = 0.0d0
        Bx = 0.0d0
        By = 0.0d0
        b_x = 0.0d0
        b_y = 0.0d0
        if (allocated(Bmag)) Bmag = 0.0d0
        if (allocated(Az)) Az = 0.0d0
        if (allocated(inv_rho)) inv_rho = 0.0d0
        Mass = 0.0d0
        Momx = 0.0d0
        Momy = 0.0d0
        Energy = 0.0d0
        rho_all = 0.0d0
        P_all = 0.0d0
        Bx_all = 0.0d0
        By_all = 0.0d0
        Vx_all = 0.0d0
        Vy_all = 0.0d0
        time_all = 0.0d0
        gamma = 5.0d0 / 3.0d0
        problem_type = 6
    end subroutine reset_solver_state


    subroutine reset_tracer_arrays()
        Q_cme = 0.0d0
        cme_fraction = 0.0d0
        cme_fraction_all = 0.0d0
        flux_Q_cme_X = 0.0d0
        flux_Q_cme_Y = 0.0d0
        if (allocated(tracer_boundary_net_all)) tracer_boundary_net_all = 0.0d0
        if (allocated(tracer_boundary_xlo_all)) tracer_boundary_xlo_all = 0.0d0
        if (allocated(tracer_boundary_xhi_all)) tracer_boundary_xhi_all = 0.0d0
        if (allocated(tracer_boundary_ylo_all)) tracer_boundary_ylo_all = 0.0d0
        if (allocated(tracer_boundary_yhi_all)) tracer_boundary_yhi_all = 0.0d0
        call reset_tracer_diagnostics()
    end subroutine reset_tracer_arrays


    subroutine set_uniform_state(rho0, pth0, vx0, vy0, bx0, by0)
        real(8), intent(in) :: rho0, pth0, vx0, vy0, bx0, by0
        real(8) :: P0

        P0 = pth0 + 0.5d0 * (bx0*bx0 + by0*by0)
        rho = rho0
        vx = vx0
        vy = vy0
        P = P0
        Bx = bx0
        By = by0
        b_x = bx0
        b_y = by0
        if (allocated(Bmag)) Bmag = sqrt(Bx*Bx + By*By)
        if (allocated(Az)) Az = 0.0d0
    end subroutine set_uniform_state


    subroutine test_flux_consistency(n_pass, n_fail)
        integer, intent(inout) :: n_pass, n_fail
        integer :: solver_id, i_c
        real(8), parameter :: c_values(3) = (/0.0d0, 0.25d0, 1.0d0/)
        real(8) :: c0
        real(8) :: rho_l(1,1), rho_r(1,1), vx_l(1,1), vx_r(1,1), vy_l(1,1), vy_r(1,1)
        real(8) :: p_l(1,1), p_r(1,1), bx_l(1,1), bx_r(1,1), by_l(1,1), by_r(1,1)
        real(8) :: flux_mass_x(1,1), flux_mass_y(1,1), flux_momx(1,1), flux_momy(1,1)
        real(8) :: flux_energy(1,1), flux_by(1,1), flux_q_x(1,1), flux_q_y(1,1)
        real(8) :: c_xl(1,1), c_xr(1,1), c_yl(1,1), c_yr(1,1)
        character(len=96) :: label

        rho_l = 1.2d0
        rho_r = 2.0d0
        vx_l = 0.8d0
        vx_r = -0.3d0
        vy_l = 0.15d0
        vy_r = -0.05d0
        bx_l = 0.5d0
        bx_r = 0.45d0
        by_l = 0.2d0
        by_r = 0.3d0
        p_l = 1.30d0
        p_r = 1.15d0

        do i_c = 1, size(c_values)
            c0 = c_values(i_c)
            c_xl = c0
            c_xr = c0
            c_yl = c0
            c_yr = c0

            do solver_id = RIEMANN_RUSANOV, RIEMANN_HLLD
                call compute_fluxes_with_solver(solver_id, rho_l, rho_r, vx_l, vx_r, vy_l, vy_r, p_l, p_r, &
                                                bx_l, bx_r, by_l, by_r, gamma, 1, 1, flux_mass_x, flux_momx, &
                                                flux_momy, flux_energy, flux_by)
                flux_mass_y = 0.0d0
                call compute_tracer_fluxes_from_mass_flux(flux_mass_x, flux_mass_y, c_xl, c_xr, c_yl, c_yr, &
                                                          flux_q_x, flux_q_y)
                write(label, '(A, F5.2)') "flux consistency x, C0=", c0
                call check_solver_flux(trim(label), solver_id, abs(flux_q_x(1,1) - c0*flux_mass_x(1,1)) < tol, n_pass, n_fail)

                call compute_fluxes_with_solver(solver_id, rho_l, rho_r, vy_l, vy_r, vx_l, vx_r, p_l, p_r, &
                                                by_l, by_r, bx_l, bx_r, gamma, 1, 1, flux_mass_y, flux_momx, &
                                                flux_momy, flux_energy, flux_by)
                flux_mass_x = 0.0d0
                call compute_tracer_fluxes_from_mass_flux(flux_mass_x, flux_mass_y, c_xl, c_xr, c_yl, c_yr, &
                                                          flux_q_x, flux_q_y)
                write(label, '(A, F5.2)') "flux consistency y, C0=", c0
                call check_solver_flux(trim(label), solver_id, abs(flux_q_y(1,1) - c0*flux_mass_y(1,1)) < tol, n_pass, n_fail)
            end do
        end do
    end subroutine test_flux_consistency


    subroutine test_constant_fraction_preservation(n_pass, n_fail)
        integer, intent(inout) :: n_pass, n_fail
        real(8), parameter :: c_values(3) = (/0.0d0, 0.25d0, 1.0d0/)
        real(8) :: max_err, c0
        integer :: ix, iy, i_c

        call configure_solver(default_n)

        do i_c = 1, size(c_values)
            c0 = c_values(i_c)
            call reset_solver_state()
            BC_xlo = BC_PERIODIC; BC_xhi = BC_PERIODIC
            BC_ylo = BC_PERIODIC; BC_yhi = BC_PERIODIC
            tracer_enabled = .true.

            do iy = 1, N
                do ix = 1, N
                    rho(ix, iy) = 1.0d0 + 0.25d0*sin(twoPi*X(ix, iy)) + 0.10d0*cos(twoPi*Y(ix, iy))
                    vx(ix, iy) = 0.40d0 + 0.15d0*sin(twoPi*X(ix, iy))
                    vy(ix, iy) = -0.20d0 + 0.10d0*cos(twoPi*Y(ix, iy))
                    Bx(ix, iy) = 0.40d0
                    By(ix, iy) = 0.15d0
                    P(ix, iy) = 1.00d0 + 0.5d0*(Bx(ix, iy)**2 + By(ix, iy)**2)
                end do
            end do
            b_x = Bx
            b_y = By
            if (allocated(Bmag)) Bmag = sqrt(Bx*Bx + By*By)
            cme_fraction = c0

            call get_conserved(rho, vx, vy, P, Bx, By, gamma, vol, N, N, Mass, Momx, Momy, Energy)
            call sync_tracer_conserved_from_fraction()
            call run_simulation(verbose=.false., t_stop=0.05d0)
            call sync_cell_cme_fraction_from_conserved()

            max_err = maxval(abs(cme_fraction - c0))
            write(*, '(A, F5.2, A, ES12.5)') "  DIAG  constant fraction C0=", c0, ", max_err=", max_err
            call check_with_scalar("constant fraction preserved", c0, max_err < loose_tol, n_pass, n_fail)
        end do
    end subroutine test_constant_fraction_preservation


    subroutine test_periodic_conservative_advection_resolution(n_pass, n_fail)
        integer, intent(inout) :: n_pass, n_fail
        integer, parameter :: resolutions(3) = (/32, 64, 128/)
        real(8), parameter :: x0 = 0.82d0, y0 = 0.30d0, sigma = 0.05d0
        real(8), parameter :: vx0 = 1.0d0, vy0 = 0.15d0, t_stop = 0.25d0
        real(8) :: rel_mass_err(3), centroid_err(3), l1_err(3), l2_err(3), cmin(3), cmax(3)
        real(8) :: initial_mass, final_mass, cx, cy, expected_x, expected_y
        real(8), allocatable :: c_exact(:, :)
        real(8) :: dx_err, dy_err
        integer :: i_res, ix, iy

        do i_res = 1, size(resolutions)
            call configure_solver(resolutions(i_res))
            call reset_solver_state()
            BC_xlo = BC_PERIODIC; BC_xhi = BC_PERIODIC
            BC_ylo = BC_PERIODIC; BC_yhi = BC_PERIODIC
            tracer_enabled = .true.
            call set_uniform_state(1.0d0, 1.0d0, vx0, vy0, 0.5d0, 0.0d0)
            allocate(c_exact(N, N))

            do iy = 1, N
                do ix = 1, N
                    cme_fraction(ix, iy) = exp(-0.5d0 * (periodic_dist(X(ix, iy), x0)**2 + (Y(ix, iy) - y0)**2) / sigma**2)
                end do
            end do

            call get_conserved(rho, vx, vy, P, Bx, By, gamma, vol, N, N, Mass, Momx, Momy, Energy)
            call sync_tracer_conserved_from_fraction()
            initial_mass = sum(Q_cme)

            call run_simulation(verbose=.false., t_stop=t_stop)
            call sync_cell_cme_fraction_from_conserved()

            final_mass = sum(Q_cme)
            rel_mass_err(i_res) = abs(final_mass - initial_mass) / max(initial_mass, 1.0d-16)

            call periodic_centroid(Q_cme, cx, cy)
            expected_x = modulo(x0 + vx0 * t_stop, 1.0d0)
            expected_y = modulo(y0 + vy0 * t_stop, 1.0d0)
            dx_err = periodic_dist(cx, expected_x)
            dy_err = cy - expected_y
            centroid_err(i_res) = sqrt(dx_err*dx_err + dy_err*dy_err)

            do iy = 1, N
                do ix = 1, N
                    c_exact(ix, iy) = exp(-0.5d0 * (periodic_dist(X(ix, iy), expected_x)**2 + (Y(ix, iy) - expected_y)**2) / sigma**2)
                end do
            end do

            l1_err(i_res) = sum(abs(cme_fraction - c_exact)) * vol
            l2_err(i_res) = sqrt(sum((cme_fraction - c_exact)**2) * vol)
            cmin(i_res) = minval(cme_fraction)
            cmax(i_res) = maxval(cme_fraction)
            deallocate(c_exact)

            write(*, '(A, I0, A, ES12.5, A, ES12.5, A, ES12.5, A, ES12.5)') &
                "  DIAG  periodic N=", N, ", rel_mass_err=", rel_mass_err(i_res), &
                ", centroid_err=", centroid_err(i_res), ", L1=", l1_err(i_res), ", L2=", l2_err(i_res)

            call check("periodic tracer: mass conserved", rel_mass_err(i_res) < 1.0d-10, n_pass, n_fail)
            call check("periodic tracer: bounded below", cmin(i_res) >= -5.0d-10, n_pass, n_fail)
            call check("periodic tracer: bounded above", cmax(i_res) <= 1.0d0 + 5.0d-10, n_pass, n_fail)
            call check("periodic tracer: centroid follows analytic translation", centroid_err(i_res) < 8.0d-2, n_pass, n_fail)
        end do

        call check("periodic tracer: centroid error decreases with resolution", centroid_err(3) <= centroid_err(2) + 1.0d-12 .and. &
                   centroid_err(2) <= centroid_err(1) + 1.0d-12, n_pass, n_fail)
        call check("periodic tracer: L1 error decreases with resolution", l1_err(3) <= l1_err(2) + 1.0d-12 .and. &
                   l1_err(2) <= l1_err(1) + 1.0d-12, n_pass, n_fail)
        call check("periodic tracer: L2 error decreases with resolution", l2_err(3) <= l2_err(2) + 1.0d-12 .and. &
                   l2_err(2) <= l2_err(1) + 1.0d-12, n_pass, n_fail)

        call configure_solver(default_n)
    end subroutine test_periodic_conservative_advection_resolution


    subroutine test_inflow_outflow_transport(n_pass, n_fail)
        integer, intent(inout) :: n_pass, n_fail
        real(8) :: flux_zero, flux_nonzero, rho_face, c_face, ghost_val
        real(8) :: initial_mass, final_mass, xhi_mean, closure_err
        real(8) :: c_pad_local(N+2, N+2), c_local(N, N), c_ambient_local(N, N)
        integer :: ix, iy

        call configure_solver(default_n)

        call compute_xhi_tracer_flux(BC_INFLOW, 0.0d0, flux_zero, rho_face, c_face, ghost_val)
        call check("tracer inflow: xhi ghost uses prescribed fraction", abs(ghost_val - 0.0d0) < tol, n_pass, n_fail)
        call check("tracer inflow: xhi face fraction uses prescribed state", abs(c_face - 0.0d0) < tol, n_pass, n_fail)
        call check("tracer inflow: zero ambient fraction gives zero inflow flux", abs(flux_zero) < tol, n_pass, n_fail)

        call compute_xhi_tracer_flux(BC_INFLOW, 0.35d0, flux_nonzero, rho_face, c_face, ghost_val)
        call check("tracer inflow: ambient fraction changes boundary flux", abs(flux_nonzero - flux_zero) > 1.0d-10, n_pass, n_fail)
        call check("tracer inflow: positive ambient tracer enters through xhi", flux_nonzero < -1.0d-10, n_pass, n_fail)

        call compute_xhi_tracer_flux(BC_FIXED, 0.20d0, flux_nonzero, rho_face, c_face, ghost_val)
        call check("tracer fixed: prescribed state reaches xhi face", abs(c_face - 0.20d0) < tol, n_pass, n_fail)

        BC_xlo = BC_OUTFLOW; BC_xhi = BC_INFLOW
        BC_ylo = BC_PERIODIC; BC_yhi = BC_OUTFLOW
        c_local = 0.40d0
        do iy = 1, N
            do ix = 1, N
                c_ambient_local(ix, iy) = 0.01d0*dble(ix) + 0.02d0*dble(iy)
            end do
        end do
        call fill_ghost_cells(c_local, c_pad_local, f_ambient=c_ambient_local)
        call check("tracer mixed corner: xhi/ylo corner uses prescribed wrapped state", &
                   abs(c_pad_local(N+2, 1) - c_ambient_local(N, N)) < tol, n_pass, n_fail)
        call check("tracer mixed corner: xhi interior ghost uses prescribed state", &
                   abs(c_pad_local(N+2, 2) - c_ambient_local(N, 1)) < tol, n_pass, n_fail)

        call reset_solver_state()
        BC_xlo = BC_OUTFLOW; BC_xhi = BC_INFLOW
        BC_ylo = BC_PERIODIC; BC_yhi = BC_PERIODIC
        tracer_enabled = .true.
        call set_uniform_state(1.0d0, 1.0d0, -1.0d0, 0.0d0, 1.0d0, 0.0d0)
        call set_uniform_prescribed_boundary_state(1.0d0, -1.0d0, 0.0d0, 1.5d0, 1.0d0, 0.0d0)
        call set_uniform_prescribed_tracer_fraction(0.0d0)

        do iy = 1, N
            do ix = 1, N
                cme_fraction(ix, iy) = exp(-0.5d0 * (((X(ix, iy) - 0.10d0) / 0.04d0)**2 + ((Y(ix, iy) - 0.50d0) / 0.05d0)**2))
            end do
        end do

        call get_conserved(rho, vx, vy, P, Bx, By, gamma, vol, N, N, Mass, Momx, Momy, Energy)
        call sync_tracer_conserved_from_fraction()
        initial_mass = sum(Q_cme)
        call run_simulation(verbose=.false., t_stop=0.20d0)
        call sync_cell_cme_fraction_from_conserved()
        final_mass = sum(Q_cme)
        xhi_mean = sum(cme_fraction(N-1:N, :)) / dble(2 * N)
        closure_err = abs((final_mass - initial_mass) - tracer_boundary_net_change)

        write(*, '(A, ES12.5, A, ES12.5)') "  DIAG  open boundary budget closure=", closure_err, &
                                           ", net_boundary_change=", tracer_boundary_net_change
        call check("tracer open boundaries: mass can leave through xlo outflow", final_mass < initial_mass - 1.0d-6, n_pass, n_fail)
        call check("tracer open boundaries: ambient inflow remains tracer free", xhi_mean < 1.0d-6, n_pass, n_fail)
        call check("tracer open boundaries: budget closes", closure_err < 5.0d-11 * max(initial_mass, 1.0d0), n_pass, n_fail)
    end subroutine test_inflow_outflow_transport


    subroutine test_low_face_transport(n_pass, n_fail)
        integer, intent(inout) :: n_pass, n_fail
        real(8), parameter :: c0 = 0.35d0, duration = 0.05d0
        real(8) :: speed, expected, ambient_c
        integer :: direction

        call configure_solver(default_n)
        do direction = -1, 1, 2
            call reset_solver_state()
            BC_xlo = BC_INFLOW; BC_xhi = BC_OUTFLOW
            BC_ylo = BC_FIXED;  BC_yhi = BC_OUTFLOW
            tracer_enabled = .true.
            speed = 0.4d0 * direction
            ! On reverse flow the donor is the interior, even with tracer-free ghosts.
            ambient_c = merge(c0, 0.0d0, speed > 0.0d0)
            call set_uniform_state(1.0d0, 1.0d0, speed, 0.5d0*speed, 0.0d0, 0.0d0)
            call set_uniform_prescribed_boundary_state(1.0d0, speed, 0.5d0*speed, 1.0d0, 0.0d0, 0.0d0)
            call set_uniform_prescribed_tracer_fraction(ambient_c)
            cme_fraction = c0
            call get_conserved(rho, vx, vy, P, Bx, By, gamma, vol, N, N, Mass, Momx, Momy, Energy)
            call sync_tracer_conserved_from_fraction()
            call run_simulation(verbose=.false., t_stop=duration)
            call sync_cell_cme_fraction_from_conserved()

            expected = c0 * speed * duration * N * dx
            call check("low-face tracer: constant fraction", maxval(abs(cme_fraction-c0)) < tol, n_pass, n_fail)
            call check("low-face tracer: xlo signed transport", abs(tracer_boundary_xlo_change-expected) < tol, n_pass, n_fail)
            call check("low-face tracer: ylo signed transport", abs(tracer_boundary_ylo_change-0.5d0*expected) < tol, n_pass, n_fail)
            call check("low-face tracer: net transport", abs(tracer_boundary_net_change) < tol, n_pass, n_fail)
        end do
    end subroutine test_low_face_transport


    subroutine test_rk3_stage_updates(n_pass, n_fail)
        integer, intent(inout) :: n_pass, n_fail
        real(8), parameter :: dt_local = 0.05d0
        real(8) :: expected(N, N), q_ref(N, N), q_trial(N, N)
        integer :: ix, iy

        call configure_solver(default_n)
        call reset_solver_state()
        tracer_enabled = .true.
        Mass = 2.0d0

        do iy = 1, N
            do ix = 1, N
                Q_cme(ix, iy) = 0.10d0 + 5.0d-4*dble(ix) + 7.5d-4*dble(iy)
                flux_Q_cme_X(ix, iy) = 1.0d-2 * sin(twoPi * dble(ix) / dble(N))
                flux_Q_cme_Y(ix, iy) = -8.0d-3 * cos(twoPi * dble(iy) / dble(N))
            end do
        end do

        expected = Q_cme
        call update_conserved(expected, flux_Q_cme_X, flux_Q_cme_Y, dx, dt_local, N, N)
        call update_tracer_state(dt_local)
        call check("rk3 tracer: stage update uses conservative operator", maxval(abs(Q_cme - expected)) < tol, n_pass, n_fail)

        q_ref = 0.40d0
        q_trial = 0.22d0
        Q_cme = q_trial
        expected = 0.75d0 * q_ref + 0.25d0 * q_trial
        call blend_tracer_state(q_ref, 0.75d0, 0.25d0)
        call check("rk3 tracer: stage-2 blend coefficients", maxval(abs(Q_cme - expected)) < tol, n_pass, n_fail)

        q_trial = 0.18d0
        Q_cme = q_trial
        expected = (1.0d0 / 3.0d0) * q_ref + (2.0d0 / 3.0d0) * q_trial
        call blend_tracer_state(q_ref, 1.0d0 / 3.0d0, 2.0d0 / 3.0d0)
        call check("rk3 tracer: stage-3 blend coefficients", maxval(abs(Q_cme - expected)) < tol, n_pass, n_fail)
    end subroutine test_rk3_stage_updates


    subroutine test_clipping_thresholds(n_pass, n_fail)
        integer, intent(inout) :: n_pass, n_fail
        real(8) :: mass_safe

        call configure_solver(8)
        call reset_solver_state()
        tracer_enabled = .true.
        Mass = 1.0d0
        Q_cme = 0.50d0
        flux_Q_cme_X = 0.0d0
        flux_Q_cme_Y = 0.0d0

        mass_safe = max(Mass(1, 1), rho_floor * vol)
        Q_cme(1, 1) = -0.5d0 * tracer_roundoff_tol * mass_safe
        Q_cme(2, 1) = (1.0d0 + 0.5d0 * tracer_roundoff_tol) * mass_safe
        Q_cme(1, 2) = -2.0d0 * tracer_roundoff_tol * mass_safe
        Q_cme(2, 2) = (1.0d0 + 2.0d0 * tracer_roundoff_tol) * mass_safe

        call update_tracer_state(0.0d0)
        call sync_cell_cme_fraction_from_conserved()

        write(*, '(A, ES12.5, A, ES12.5, A, ES12.5)') "  DIAG  clipping pre_min=", tracer_preclip_min, &
                                                       ", post_max=", tracer_postclip_max, ", mass_correction=", tracer_mass_correction
        call check("tracer clipping: negative roundoff clips to zero", abs(Q_cme(1, 1)) < tol, n_pass, n_fail)
        call check("tracer clipping: positive roundoff clips to unity", abs(Q_cme(2, 1) - mass_safe) < tol, n_pass, n_fail)
        call check("tracer clipping: larger undershoot remains visible", abs(cme_fraction(1, 2) + 2.0d0*tracer_roundoff_tol) < tol, n_pass, n_fail)
        call check("tracer clipping: larger overshoot remains visible", abs(cme_fraction(2, 2) - (1.0d0 + 2.0d0*tracer_roundoff_tol)) < tol, n_pass, n_fail)
        call check("tracer clipping: symmetric roundoff correction preserves total tracer mass", abs(tracer_mass_correction) < tol, n_pass, n_fail)
        call check("tracer clipping: diagnostics record pre-clipping undershoot", abs(tracer_preclip_min + 2.0d0*tracer_roundoff_tol) < tol, n_pass, n_fail)
        call check("tracer clipping: diagnostics record post-clipping overshoot", abs(tracer_postclip_max - (1.0d0 + 2.0d0*tracer_roundoff_tol)) < tol, n_pass, n_fail)

        call configure_solver(default_n)
    end subroutine test_clipping_thresholds


    subroutine test_exact_dynamic_passivity(n_pass, n_fail)
        integer, intent(inout) :: n_pass, n_fail
        integer :: n_snap
        real(8), allocatable :: mass_on(:,:), momx_on(:,:), momy_on(:,:), energy_on(:,:), bx_on(:,:), by_on(:,:)
        real(8), allocatable :: rho_hist_on(:,:,:), p_hist_on(:,:,:), bx_hist_on(:,:,:), by_hist_on(:,:,:), vx_hist_on(:,:,:), vy_hist_on(:,:,:)
        real(8), allocatable :: time_hist_on(:)

        call configure_solver(default_n)
        call reset_solver_state()
        problem_type = 6
        call initialize_problem()
        call initialize_problem_tracer()
        call get_conserved(rho, vx, vy, P, Bx, By, gamma, vol, N, N, Mass, Momx, Momy, Energy)
        call sync_tracer_conserved_from_fraction()
        call run_simulation(verbose=.false., t_stop=0.25d0)

        n_snap = outputCount - 1
        allocate(mass_on(N, N), momx_on(N, N), momy_on(N, N), energy_on(N, N), bx_on(N, N), by_on(N, N))
        allocate(rho_hist_on(n_snap, N, N), p_hist_on(n_snap, N, N), bx_hist_on(n_snap, N, N), by_hist_on(n_snap, N, N))
        allocate(vx_hist_on(n_snap, N, N), vy_hist_on(n_snap, N, N), time_hist_on(n_snap))

        mass_on = Mass
        momx_on = Momx
        momy_on = Momy
        energy_on = Energy
        bx_on = b_x
        by_on = b_y
        rho_hist_on = rho_all(1:n_snap, :, :)
        p_hist_on = P_all(1:n_snap, :, :)
        bx_hist_on = Bx_all(1:n_snap, :, :)
        by_hist_on = By_all(1:n_snap, :, :)
        vx_hist_on = Vx_all(1:n_snap, :, :)
        vy_hist_on = Vy_all(1:n_snap, :, :)
        time_hist_on = time_all(1:n_snap)

        call configure_solver(default_n)
        call reset_solver_state()
        problem_type = 6
        call initialize_problem()
        call initialize_problem_tracer()
        tracer_enabled = .false.
        cme_fraction = 0.0d0
        Q_cme = 0.0d0
        call get_conserved(rho, vx, vy, P, Bx, By, gamma, vol, N, N, Mass, Momx, Momy, Energy)
        call run_simulation(verbose=.false., t_stop=0.25d0)

        call check("tracer passivity: conserved mass exactly matches tracer-disabled run", all(Mass == mass_on), n_pass, n_fail)
        call check("tracer passivity: conserved momx exactly matches tracer-disabled run", all(Momx == momx_on), n_pass, n_fail)
        call check("tracer passivity: conserved momy exactly matches tracer-disabled run", all(Momy == momy_on), n_pass, n_fail)
        call check("tracer passivity: conserved energy exactly matches tracer-disabled run", all(Energy == energy_on), n_pass, n_fail)
        call check("tracer passivity: face-centered bx exactly matches tracer-disabled run", all(b_x == bx_on), n_pass, n_fail)
        call check("tracer passivity: face-centered by exactly matches tracer-disabled run", all(b_y == by_on), n_pass, n_fail)
        call check("tracer passivity: rho snapshots exactly match tracer-disabled run", all(rho_all(1:n_snap, :, :) == rho_hist_on), n_pass, n_fail)
        call check("tracer passivity: P snapshots exactly match tracer-disabled run", all(P_all(1:n_snap, :, :) == p_hist_on), n_pass, n_fail)
        call check("tracer passivity: Bx snapshots exactly match tracer-disabled run", all(Bx_all(1:n_snap, :, :) == bx_hist_on), n_pass, n_fail)
        call check("tracer passivity: By snapshots exactly match tracer-disabled run", all(By_all(1:n_snap, :, :) == by_hist_on), n_pass, n_fail)
        call check("tracer passivity: Vx snapshots exactly match tracer-disabled run", all(Vx_all(1:n_snap, :, :) == vx_hist_on), n_pass, n_fail)
        call check("tracer passivity: Vy snapshots exactly match tracer-disabled run", all(Vy_all(1:n_snap, :, :) == vy_hist_on), n_pass, n_fail)
        call check("tracer passivity: snapshot times exactly match tracer-disabled run", all(time_all(1:n_snap) == time_hist_on), n_pass, n_fail)

        deallocate(mass_on, momx_on, momy_on, energy_on, bx_on, by_on)
        deallocate(rho_hist_on, p_hist_on, bx_hist_on, by_hist_on, vx_hist_on, vy_hist_on, time_hist_on)
    end subroutine test_exact_dynamic_passivity


    subroutine compute_xhi_tracer_flux(xhi_bc, ambient_c_val, tracer_flux_xhi, rho_xhi, c_xhi, ghost_val)
        integer, intent(in) :: xhi_bc
        real(8), intent(in) :: ambient_c_val
        real(8), intent(out) :: tracer_flux_xhi, rho_xhi, c_xhi, ghost_val

        real(8) :: rho_f(N, N), vx_f(N, N), vy_f(N, N), P_f(N, N), Bx_f(N, N), By_f(N, N), c_f(N, N)
        real(8) :: rho_a(N, N), vx_a(N, N), vy_a(N, N), P_a(N, N), Bx_a(N, N), By_a(N, N), c_a(N, N)
        real(8) :: rho_pad_l(N+2, N+2), c_pad_l(N+2, N+2), vx_pad_l(N+2, N+2), vy_pad_l(N+2, N+2)
        real(8) :: P_pad_l(N+2, N+2), Bx_pad_l(N+2, N+2), By_pad_l(N+2, N+2)
        real(8) :: rho_dx_l(N, N), rho_dy_l(N, N), c_dx_l(N, N), c_dy_l(N, N)
        real(8) :: vx_dx_l(N, N), vx_dy_l(N, N), vy_dx_l(N, N), vy_dy_l(N, N)
        real(8) :: P_dx_l(N, N), P_dy_l(N, N), Bx_dx_l(N, N), Bx_dy_l(N, N), By_dx_l(N, N), By_dy_l(N, N)
        real(8) :: rho_XL_l(N, N), rho_XR_l(N, N), rho_YL_l(N, N), rho_YR_l(N, N)
        real(8) :: c_XL_l(N, N), c_XR_l(N, N), c_YL_l(N, N), c_YR_l(N, N)
        real(8) :: vx_XL_l(N, N), vx_XR_l(N, N), vx_YL_l(N, N), vx_YR_l(N, N)
        real(8) :: vy_XL_l(N, N), vy_XR_l(N, N), vy_YL_l(N, N), vy_YR_l(N, N)
        real(8) :: P_XL_l(N, N), P_XR_l(N, N), P_YL_l(N, N), P_YR_l(N, N)
        real(8) :: Bx_XL_l(N, N), Bx_XR_l(N, N), Bx_YL_l(N, N), Bx_YR_l(N, N)
        real(8) :: By_XL_l(N, N), By_XR_l(N, N), By_YL_l(N, N), By_YR_l(N, N)
        real(8) :: flux_mass_l(N, N), flux_momx_l(N, N), flux_momy_l(N, N), flux_energy_l(N, N), flux_by_l(N, N)
        real(8) :: flux_q_x(N, N), flux_q_y(N, N)

        BC_xlo = BC_OUTFLOW; BC_xhi = xhi_bc
        BC_ylo = BC_PERIODIC; BC_yhi = BC_PERIODIC

        rho_f = 1.0d0
        vx_f = 0.0d0
        vy_f = 0.0d0
        P_f = 1.5d0
        Bx_f = 1.0d0
        By_f = 0.0d0
        c_f = 0.40d0

        rho_a = 1.0d0
        vx_a = -1.0d0
        vy_a = 0.0d0
        P_a = 1.5d0
        Bx_a = 1.0d0
        By_a = 0.0d0
        c_a = ambient_c_val

        if (xhi_bc == BC_INFLOW .or. xhi_bc == BC_FIXED) then
            call fill_ghost_cells(rho_f, rho_pad_l, f_ambient=rho_a)
            call fill_ghost_cells(vx_f,  vx_pad_l,  f_ambient=vx_a)
            call fill_ghost_cells(vy_f,  vy_pad_l,  f_ambient=vy_a)
            call fill_ghost_cells(P_f,   P_pad_l,   f_ambient=P_a)
            call fill_ghost_cells(Bx_f,  Bx_pad_l,  f_ambient=Bx_a)
            call fill_ghost_cells(By_f,  By_pad_l,  f_ambient=By_a)
            call fill_ghost_cells(c_f,   c_pad_l,   f_ambient=c_a)
        else
            call fill_ghost_cells(rho_f, rho_pad_l)
            call fill_ghost_cells(vx_f,  vx_pad_l)
            call fill_ghost_cells(vy_f,  vy_pad_l)
            call fill_ghost_cells(P_f,   P_pad_l)
            call fill_ghost_cells(Bx_f,  Bx_pad_l)
            call fill_ghost_cells(By_f,  By_pad_l)
            call fill_ghost_cells(c_f,   c_pad_l)
        end if

        ghost_val = c_pad_l(N+2, 2)

        call compute_gradients(rho_pad_l, 1.0d0, N, N, rho_dx_l, rho_dy_l)
        call compute_gradients(vx_pad_l,  1.0d0, N, N, vx_dx_l,  vx_dy_l)
        call compute_gradients(vy_pad_l,  1.0d0, N, N, vy_dx_l,  vy_dy_l)
        call compute_gradients(P_pad_l,   1.0d0, N, N, P_dx_l,   P_dy_l)
        call compute_gradients(Bx_pad_l,  1.0d0, N, N, Bx_dx_l,  Bx_dy_l)
        call compute_gradients(By_pad_l,  1.0d0, N, N, By_dx_l,  By_dy_l)
        call compute_gradients(c_pad_l,   1.0d0, N, N, c_dx_l,   c_dy_l)

        call apply_slope_limiter(rho_pad_l, 1.0d0, N, N, rho_dx_l, rho_dy_l)
        call apply_slope_limiter(vx_pad_l,  1.0d0, N, N, vx_dx_l,  vx_dy_l)
        call apply_slope_limiter(vy_pad_l,  1.0d0, N, N, vy_dx_l,  vy_dy_l)
        call apply_slope_limiter(P_pad_l,   1.0d0, N, N, P_dx_l,   P_dy_l)
        call apply_slope_limiter(Bx_pad_l,  1.0d0, N, N, Bx_dx_l,  Bx_dy_l)
        call apply_slope_limiter(By_pad_l,  1.0d0, N, N, By_dx_l,  By_dy_l)
        call apply_slope_limiter(c_pad_l,   1.0d0, N, N, c_dx_l,   c_dy_l)

        if (xhi_bc == BC_INFLOW .or. xhi_bc == BC_FIXED) then
            call reconstruction(rho_f, rho_dx_l, rho_dy_l, 1.0d0, N, N, rho_XL_l, rho_XR_l, rho_YL_l, rho_YR_l, .true., rho_a)
            call reconstruction(vx_f,  vx_dx_l,  vx_dy_l,  1.0d0, N, N, vx_XL_l,  vx_XR_l,  vx_YL_l,  vx_YR_l,  .false., vx_a)
            call reconstruction(vy_f,  vy_dx_l,  vy_dy_l,  1.0d0, N, N, vy_XL_l,  vy_XR_l,  vy_YL_l,  vy_YR_l,  .false., vy_a)
            call reconstruction(P_f,   P_dx_l,   P_dy_l,   1.0d0, N, N, P_XL_l,   P_XR_l,   P_YL_l,   P_YR_l,   .true., P_a)
            call reconstruction(Bx_f,  Bx_dx_l,  Bx_dy_l,  1.0d0, N, N, Bx_XL_l,  Bx_XR_l,  Bx_YL_l,  Bx_YR_l,  .false., Bx_a)
            call reconstruction(By_f,  By_dx_l,  By_dy_l,  1.0d0, N, N, By_XL_l,  By_XR_l,  By_YL_l,  By_YR_l,  .false., By_a)
            call reconstruction(c_f,   c_dx_l,   c_dy_l,   1.0d0, N, N, c_XL_l,   c_XR_l,   c_YL_l,   c_YR_l,   .false., c_a)
        else
            call reconstruction(rho_f, rho_dx_l, rho_dy_l, 1.0d0, N, N, rho_XL_l, rho_XR_l, rho_YL_l, rho_YR_l, .true.)
            call reconstruction(vx_f,  vx_dx_l,  vx_dy_l,  1.0d0, N, N, vx_XL_l,  vx_XR_l,  vx_YL_l,  vx_YR_l,  .false.)
            call reconstruction(vy_f,  vy_dx_l,  vy_dy_l,  1.0d0, N, N, vy_XL_l,  vy_XR_l,  vy_YL_l,  vy_YR_l,  .false.)
            call reconstruction(P_f,   P_dx_l,   P_dy_l,   1.0d0, N, N, P_XL_l,   P_XR_l,   P_YL_l,   P_YR_l,   .true.)
            call reconstruction(Bx_f,  Bx_dx_l,  Bx_dy_l,  1.0d0, N, N, Bx_XL_l,  Bx_XR_l,  Bx_YL_l,  Bx_YR_l,  .false.)
            call reconstruction(By_f,  By_dx_l,  By_dy_l,  1.0d0, N, N, By_XL_l,  By_XR_l,  By_YL_l,  By_YR_l,  .false.)
            call reconstruction(c_f,   c_dx_l,   c_dy_l,   1.0d0, N, N, c_XL_l,   c_XR_l,   c_YL_l,   c_YR_l,   .false.)
        end if

        call compute_fluxes_with_solver(riemann_solver, rho_XL_l, rho_XR_l, vx_XL_l, vx_XR_l, vy_XL_l, vy_XR_l, &
                                        P_XL_l, P_XR_l, Bx_XL_l, Bx_XR_l, By_XL_l, By_XR_l, gamma, N, N, &
                                        flux_mass_l, flux_momx_l, flux_momy_l, flux_energy_l, flux_by_l)
        call compute_tracer_fluxes_from_mass_flux(flux_mass_l, flux_mass_l, c_XL_l, c_XR_l, c_YL_l, c_YR_l, &
                                                  flux_q_x, flux_q_y)
        tracer_flux_xhi = flux_q_x(N, 1)
        rho_xhi = rho_XR_l(N, 1)
        c_xhi = c_XR_l(N, 1)
    end subroutine compute_xhi_tracer_flux


    subroutine periodic_centroid(q_field, cx, cy)
        real(8), intent(in) :: q_field(N, N)
        real(8), intent(out) :: cx, cy

        real(8) :: weight_sum, cos_x, sin_x, cos_y, sin_y, theta
        integer :: ix, iy

        weight_sum = sum(q_field)
        if (weight_sum <= 0.0d0) then
            cx = 0.0d0
            cy = 0.0d0
            return
        end if

        cos_x = 0.0d0
        sin_x = 0.0d0
        cos_y = 0.0d0
        sin_y = 0.0d0
        do iy = 1, N
            do ix = 1, N
                theta = twoPi * X(ix, iy)
                cos_x = cos_x + q_field(ix, iy) * cos(theta)
                sin_x = sin_x + q_field(ix, iy) * sin(theta)
                theta = twoPi * Y(ix, iy)
                cos_y = cos_y + q_field(ix, iy) * cos(theta)
                sin_y = sin_y + q_field(ix, iy) * sin(theta)
            end do
        end do

        cx = atan2(sin_x, cos_x) / twoPi
        cy = atan2(sin_y, cos_y) / twoPi
        if (cx < 0.0d0) cx = cx + 1.0d0
        if (cy < 0.0d0) cy = cy + 1.0d0
    end subroutine periodic_centroid


    real(8) function periodic_dist(x, x0)
        real(8), intent(in) :: x, x0
        periodic_dist = x - x0
        if (periodic_dist > 0.5d0) periodic_dist = periodic_dist - 1.0d0
        if (periodic_dist < -0.5d0) periodic_dist = periodic_dist + 1.0d0
    end function periodic_dist


    subroutine check_solver_flux(label, solver_id, passed, n_pass, n_fail)
        character(len=*), intent(in) :: label
        integer, intent(in) :: solver_id
        logical, intent(in) :: passed
        integer, intent(inout) :: n_pass, n_fail
        character(len=96) :: name

        select case (solver_id)
        case (RIEMANN_RUSANOV)
            name = trim(label) // " (Rusanov)"
        case (RIEMANN_HLLE)
            name = trim(label) // " (HLLE)"
        case (RIEMANN_HLLD)
            name = trim(label) // " (HLLD)"
        case default
            name = trim(label) // " (Unknown)"
        end select
        call check(name, passed, n_pass, n_fail)
    end subroutine check_solver_flux


    subroutine check_with_scalar(label, scalar, passed, n_pass, n_fail)
        character(len=*), intent(in) :: label
        real(8), intent(in) :: scalar
        logical, intent(in) :: passed
        integer, intent(inout) :: n_pass, n_fail
        character(len=96) :: name

        write(name, '(A, F5.2)') trim(label) // ", C0=", scalar
        call check(trim(name), passed, n_pass, n_fail)
    end subroutine check_with_scalar


    subroutine check(name, passed, n_pass, n_fail)
        character(len=*), intent(in) :: name
        logical, intent(in) :: passed
        integer, intent(inout) :: n_pass, n_fail

        if (passed) then
            write(*, '(A, A)') "  PASS  ", trim(name)
            n_pass = n_pass + 1
        else
            write(*, '(A, A)') "  FAIL  ", trim(name)
            n_fail = n_fail + 1
        end if
    end subroutine check

end program test_tracer
