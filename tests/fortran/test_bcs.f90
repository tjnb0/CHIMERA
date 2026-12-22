program test_bcs
    use mhd_config
    use mhd_bc
    use mhd_init
    use mhd_derivatives
    use mhd_flux
    use mhd_change_states
    use mhd_field_ops
    use mhd_driver
    implicit none

    integer, parameter :: nx = 16
    integer, parameter :: ny = 16
    real(8), parameter :: tol = 1.0d-12
    real(8), parameter :: flux_tol = 1.0d-8

    integer :: n_pass, n_fail

    n_pass = 0
    n_fail = 0
    N = nx

    call test_ghost_cells(n_pass, n_fail)
    call test_xhi_inflow_flux(n_pass, n_fail)
    call test_uniform_freestream(n_pass, n_fail)
    call test_transverse_inflow(n_pass, n_fail)
    call test_open_corner_flux(n_pass, n_fail)

    write(*, '(A, I0, A, I0, A)') &
        "bcs: ", n_pass, " passed, ", n_fail, " failed"
    if (n_fail > 0) stop 1

contains

    subroutine test_ghost_cells(n_pass, n_fail)
        integer, intent(inout) :: n_pass, n_fail
        real(8) :: f(nx, ny), f_pad(nx+2, ny+2), ambient(nx, ny)
        integer :: i, j, ierr

        do j = 1, ny
            do i = 1, nx
                f(i,j) = dble(i) + 100.0d0*dble(j)
                ambient(i,j) = 1000.0d0 + 10.0d0*dble(i) + dble(j)
            end do
        end do

        BC_xlo = BC_PERIODIC;  BC_xhi = BC_PERIODIC
        BC_ylo = BC_PERIODIC;  BC_yhi = BC_PERIODIC
        call fill_ghost_cells(f, f_pad)
        call check("periodic: left ghost = right col",   &
                   maxval(abs(f_pad(1, 2:ny+1) - f(nx, 1:ny))) < tol, n_pass, n_fail)
        call check("periodic: right ghost = left col",   &
                   maxval(abs(f_pad(nx+2, 2:ny+1) - f(1, 1:ny))) < tol, n_pass, n_fail)
        call check("periodic: bottom ghost = top row",   &
                   maxval(abs(f_pad(2:nx+1, 1) - f(1:nx, ny))) < tol, n_pass, n_fail)
        call check("periodic: top ghost = bottom row",   &
                   maxval(abs(f_pad(2:nx+1, ny+2) - f(1:nx, 1))) < tol, n_pass, n_fail)
        call check("periodic: lower-left corner",        &
                   abs(f_pad(1, 1) - f(nx, ny)) < tol, n_pass, n_fail)

        BC_xlo = BC_OUTFLOW;  BC_xhi = BC_OUTFLOW
        BC_ylo = BC_OUTFLOW;  BC_yhi = BC_OUTFLOW
        call fill_ghost_cells(f, f_pad)
        call check("outflow: left ghost = left col",     &
                   maxval(abs(f_pad(1, 2:ny+1) - f(1, 1:ny))) < tol, n_pass, n_fail)
        call check("outflow: right ghost = right col",   &
                   maxval(abs(f_pad(nx+2, 2:ny+1) - f(nx, 1:ny))) < tol, n_pass, n_fail)
        call check("outflow: bottom ghost = bottom row", &
                   maxval(abs(f_pad(2:nx+1, 1) - f(1:nx, 1))) < tol, n_pass, n_fail)
        call check("outflow: top ghost = top row",       &
                   maxval(abs(f_pad(2:nx+1, ny+2) - f(1:nx, ny))) < tol, n_pass, n_fail)
        call check("outflow: lower-left corner = f(1,1)",   &
                   abs(f_pad(1, 1) - f(1, 1)) < tol, n_pass, n_fail)
        call check("outflow: upper-right corner = f(N,N)",  &
                   abs(f_pad(nx+2, ny+2) - f(nx, ny)) < tol, n_pass, n_fail)

        BC_xlo = BC_OUTFLOW;  BC_xhi = BC_INFLOW
        BC_ylo = BC_PERIODIC; BC_yhi = BC_PERIODIC
        call fill_ghost_cells(f, f_pad, f_ambient=ambient)
        call check("inflow: xhi ghost = prescribed state", &
                   maxval(abs(f_pad(nx+2, 2:ny+1) - ambient(nx, 1:ny))) < tol, n_pass, n_fail)
        call check("inflow: xlo ghost = nearest interior", &
                   maxval(abs(f_pad(1, 2:ny+1) - f(1, 1:ny))) < tol, n_pass, n_fail)
        call check("inflow: ylo wraps periodically",       &
                   maxval(abs(f_pad(2:nx+1, 1) - f(1:nx, ny))) < tol, n_pass, n_fail)
        call check("inflow: yhi wraps periodically",       &
                   maxval(abs(f_pad(2:nx+1, ny+2) - f(1:nx, 1))) < tol, n_pass, n_fail)
        call check("inflow: mixed lower-left corner",      &
                   abs(f_pad(1, 1) - f(1, ny)) < tol, n_pass, n_fail)
        call check("inflow: mixed lower-right corner",     &
                   abs(f_pad(nx+2, 1) - ambient(nx, ny)) < tol, n_pass, n_fail)
        call check("inflow: mixed upper-left corner",      &
                   abs(f_pad(1, ny+2) - f(1, 1)) < tol, n_pass, n_fail)
        call check("inflow: mixed upper-right corner",     &
                   abs(f_pad(nx+2, ny+2) - ambient(nx, 1)) < tol, n_pass, n_fail)
        call check("inflow: interior unchanged",           &
                   maxval(abs(f_pad(2:nx+1, 2:ny+1) - f(1:nx, 1:ny))) < tol, n_pass, n_fail)

        BC_xlo = BC_OUTFLOW;  BC_xhi = BC_FIXED
        BC_ylo = BC_PERIODIC; BC_yhi = BC_PERIODIC
        call fill_ghost_cells(f, f_pad, f_ambient=ambient)
        call check("fixed: xhi ghost = prescribed state",  &
                   maxval(abs(f_pad(nx+2, 2:ny+1) - ambient(nx, 1:ny))) < tol, n_pass, n_fail)
        call check("fixed: upper-right corner uses ambient", &
                   abs(f_pad(nx+2, ny+2) - ambient(nx, 1)) < tol, n_pass, n_fail)

        BC_xlo = BC_OUTFLOW;  BC_xhi = BC_INFLOW
        BC_ylo = BC_PERIODIC; BC_yhi = BC_PERIODIC
        call fill_ghost_cells(f, f_pad, ierr=ierr)
        call check("inflow without ambient reports error", ierr /= 0, n_pass, n_fail)

        BC_xlo = BC_OUTFLOW;  BC_xhi = BC_FIXED
        BC_ylo = BC_PERIODIC; BC_yhi = BC_PERIODIC
        call fill_ghost_cells(f, f_pad, ierr=ierr)
        call check("fixed without ambient reports error", ierr /= 0, n_pass, n_fail)
    end subroutine test_ghost_cells


    subroutine test_xhi_inflow_flux(n_pass, n_fail)
        integer, intent(inout) :: n_pass, n_fail
        real(8) :: flux_out, flux_rho2, flux_rho3, flux_v2
        real(8) :: rho_face, vx_face

        call compute_xhi_flux(BC_OUTFLOW, 1.0d0, 0.0d0, flux_out, rho_face, vx_face)
        call compute_xhi_flux(BC_INFLOW,  2.0d0, -1.0d0, flux_rho2, rho_face, vx_face)
        call check("flux: xhi right rho uses prescribed state", abs(rho_face - 2.0d0) < tol, n_pass, n_fail)
        call check("flux: xhi right vx uses prescribed state",  abs(vx_face + 1.0d0) < tol, n_pass, n_fail)
        call check("flux: negative vx enters through xhi", flux_rho2 < -flux_tol, n_pass, n_fail)
        call check("flux: inflow differs from zero-gradient outflow", abs(flux_rho2 - flux_out) > flux_tol, n_pass, n_fail)

        call compute_xhi_flux(BC_INFLOW, 3.0d0, -1.0d0, flux_rho3, rho_face, vx_face)
        call check("flux: changing prescribed density changes xhi flux", abs(flux_rho3 - flux_rho2) > flux_tol, n_pass, n_fail)

        call compute_xhi_flux(BC_INFLOW, 2.0d0, -2.0d0, flux_v2, rho_face, vx_face)
        call check("flux: changing prescribed velocity changes xhi flux", abs(flux_v2 - flux_rho2) > flux_tol, n_pass, n_fail)
        call check("flux: zero-gradient outflow baseline is near zero", abs(flux_out) < flux_tol, n_pass, n_fail)
    end subroutine test_xhi_inflow_flux


    subroutine compute_xhi_flux(xhi_bc, ambient_rho_val, ambient_vx_val, flux_mass_xhi, rho_xhi, vx_xhi)
        integer, intent(in) :: xhi_bc
        real(8), intent(in) :: ambient_rho_val, ambient_vx_val
        real(8), intent(out) :: flux_mass_xhi, rho_xhi, vx_xhi

        real(8) :: rho_f(nx, ny), vx_f(nx, ny), vy_f(nx, ny)
        real(8) :: P_f(nx, ny), Bx_f(nx, ny), By_f(nx, ny)
        real(8) :: rho_a(nx, ny), vx_a(nx, ny), vy_a(nx, ny)
        real(8) :: P_a(nx, ny), Bx_a(nx, ny), By_a(nx, ny)
        real(8) :: rho_pad_l(nx+2, ny+2), vx_pad_l(nx+2, ny+2), vy_pad_l(nx+2, ny+2)
        real(8) :: P_pad_l(nx+2, ny+2), Bx_pad_l(nx+2, ny+2), By_pad_l(nx+2, ny+2)
        real(8) :: rho_dx_l(nx, ny), rho_dy_l(nx, ny), vx_dx_l(nx, ny), vx_dy_l(nx, ny)
        real(8) :: vy_dx_l(nx, ny), vy_dy_l(nx, ny), P_dx_l(nx, ny), P_dy_l(nx, ny)
        real(8) :: Bx_dx_l(nx, ny), Bx_dy_l(nx, ny), By_dx_l(nx, ny), By_dy_l(nx, ny)
        real(8) :: rho_XL_l(nx, ny), rho_XR_l(nx, ny), rho_YL_l(nx, ny), rho_YR_l(nx, ny)
        real(8) :: vx_XL_l(nx, ny), vx_XR_l(nx, ny), vx_YL_l(nx, ny), vx_YR_l(nx, ny)
        real(8) :: vy_XL_l(nx, ny), vy_XR_l(nx, ny), vy_YL_l(nx, ny), vy_YR_l(nx, ny)
        real(8) :: P_XL_l(nx, ny), P_XR_l(nx, ny), P_YL_l(nx, ny), P_YR_l(nx, ny)
        real(8) :: Bx_XL_l(nx, ny), Bx_XR_l(nx, ny), Bx_YL_l(nx, ny), Bx_YR_l(nx, ny)
        real(8) :: By_XL_l(nx, ny), By_XR_l(nx, ny), By_YL_l(nx, ny), By_YR_l(nx, ny)
        real(8) :: flux_Mass_l(nx, ny), flux_Momx_l(nx, ny), flux_Momy_l(nx, ny)
        real(8) :: flux_Energy_l(nx, ny), flux_By_l(nx, ny)
        real(8), parameter :: gamma_t = 5.0d0 / 3.0d0
        real(8), parameter :: P_tot = 1.5d0

        BC_xlo = BC_OUTFLOW;  BC_xhi = xhi_bc
        BC_ylo = BC_PERIODIC; BC_yhi = BC_PERIODIC

        rho_f = 1.0d0
        vx_f  = 0.0d0
        vy_f  = 0.0d0
        P_f   = P_tot
        Bx_f  = 1.0d0
        By_f  = 0.0d0

        rho_a = ambient_rho_val
        vx_a  = ambient_vx_val
        vy_a  = 0.0d0
        P_a   = P_tot
        Bx_a  = 1.0d0
        By_a  = 0.0d0

        if (xhi_bc == BC_INFLOW .or. xhi_bc == BC_FIXED) then
            call fill_ghost_cells(rho_f, rho_pad_l, f_ambient=rho_a)
            call fill_ghost_cells(vx_f,  vx_pad_l,  f_ambient=vx_a)
            call fill_ghost_cells(vy_f,  vy_pad_l,  f_ambient=vy_a)
            call fill_ghost_cells(P_f,   P_pad_l,   f_ambient=P_a)
            call fill_ghost_cells(Bx_f,  Bx_pad_l,  f_ambient=Bx_a)
            call fill_ghost_cells(By_f,  By_pad_l,  f_ambient=By_a)
        else
            call fill_ghost_cells(rho_f, rho_pad_l)
            call fill_ghost_cells(vx_f,  vx_pad_l)
            call fill_ghost_cells(vy_f,  vy_pad_l)
            call fill_ghost_cells(P_f,   P_pad_l)
            call fill_ghost_cells(Bx_f,  Bx_pad_l)
            call fill_ghost_cells(By_f,  By_pad_l)
        end if

        call compute_gradients(rho_pad_l, 1.0d0, nx, ny, rho_dx_l, rho_dy_l)
        call compute_gradients(vx_pad_l,  1.0d0, nx, ny, vx_dx_l,  vx_dy_l)
        call compute_gradients(vy_pad_l,  1.0d0, nx, ny, vy_dx_l,  vy_dy_l)
        call compute_gradients(P_pad_l,   1.0d0, nx, ny, P_dx_l,   P_dy_l)
        call compute_gradients(Bx_pad_l,  1.0d0, nx, ny, Bx_dx_l,  Bx_dy_l)
        call compute_gradients(By_pad_l,  1.0d0, nx, ny, By_dx_l,  By_dy_l)

        call apply_slope_limiter(rho_pad_l, 1.0d0, nx, ny, rho_dx_l, rho_dy_l)
        call apply_slope_limiter(vx_pad_l,  1.0d0, nx, ny, vx_dx_l,  vx_dy_l)
        call apply_slope_limiter(vy_pad_l,  1.0d0, nx, ny, vy_dx_l,  vy_dy_l)
        call apply_slope_limiter(P_pad_l,   1.0d0, nx, ny, P_dx_l,   P_dy_l)
        call apply_slope_limiter(Bx_pad_l,  1.0d0, nx, ny, Bx_dx_l,  Bx_dy_l)
        call apply_slope_limiter(By_pad_l,  1.0d0, nx, ny, By_dx_l,  By_dy_l)

        if (xhi_bc == BC_INFLOW .or. xhi_bc == BC_FIXED) then
            call reconstruction(rho_f, rho_dx_l, rho_dy_l, 1.0d0, nx, ny, rho_XL_l, rho_XR_l, rho_YL_l, rho_YR_l, .true.,  rho_a)
            call reconstruction(vx_f,  vx_dx_l,  vx_dy_l,  1.0d0, nx, ny, vx_XL_l,  vx_XR_l,  vx_YL_l,  vx_YR_l,  .false., vx_a)
            call reconstruction(vy_f,  vy_dx_l,  vy_dy_l,  1.0d0, nx, ny, vy_XL_l,  vy_XR_l,  vy_YL_l,  vy_YR_l,  .false., vy_a)
            call reconstruction(P_f,   P_dx_l,   P_dy_l,   1.0d0, nx, ny, P_XL_l,   P_XR_l,   P_YL_l,   P_YR_l,   .true.,  P_a)
            call reconstruction(Bx_f,  Bx_dx_l,  Bx_dy_l,  1.0d0, nx, ny, Bx_XL_l,  Bx_XR_l,  Bx_YL_l,  Bx_YR_l,  .false., Bx_a)
            call reconstruction(By_f,  By_dx_l,  By_dy_l,  1.0d0, nx, ny, By_XL_l,  By_XR_l,  By_YL_l,  By_YR_l,  .false., By_a)
        else
            call reconstruction(rho_f, rho_dx_l, rho_dy_l, 1.0d0, nx, ny, rho_XL_l, rho_XR_l, rho_YL_l, rho_YR_l, .true.)
            call reconstruction(vx_f,  vx_dx_l,  vx_dy_l,  1.0d0, nx, ny, vx_XL_l,  vx_XR_l,  vx_YL_l,  vx_YR_l,  .false.)
            call reconstruction(vy_f,  vy_dx_l,  vy_dy_l,  1.0d0, nx, ny, vy_XL_l,  vy_XR_l,  vy_YL_l,  vy_YR_l,  .false.)
            call reconstruction(P_f,   P_dx_l,   P_dy_l,   1.0d0, nx, ny, P_XL_l,   P_XR_l,   P_YL_l,   P_YR_l,   .true.)
            call reconstruction(Bx_f,  Bx_dx_l,  Bx_dy_l,  1.0d0, nx, ny, Bx_XL_l,  Bx_XR_l,  Bx_YL_l,  Bx_YR_l,  .false.)
            call reconstruction(By_f,  By_dx_l,  By_dy_l,  1.0d0, nx, ny, By_XL_l,  By_XR_l,  By_YL_l,  By_YR_l,  .false.)
        end if

        call compute_fluxes(rho_XL_l, rho_XR_l, vx_XL_l, vx_XR_l, vy_XL_l, vy_XR_l, P_XL_l, P_XR_l, &
                            Bx_XL_l, Bx_XR_l, By_XL_l, By_XR_l, gamma_t, nx, ny, flux_Mass_l,      &
                            flux_Momx_l, flux_Momy_l, flux_Energy_l, flux_By_l)

        flux_mass_xhi = flux_Mass_l(nx, 1)
        rho_xhi = rho_XR_l(nx, 1)
        vx_xhi  = vx_XR_l(nx, 1)
    end subroutine compute_xhi_flux


    subroutine test_uniform_freestream(n_pass, n_fail)
        integer, intent(inout) :: n_pass, n_fail
        real(8), parameter :: rho0 = 1.25d0
        real(8), parameter :: pth0 = 1.0d0
        real(8), parameter :: vx0 = -1.0d0
        real(8), parameter :: vy0 = 0.0d0
        real(8), parameter :: Bx0 = 0.5d0
        real(8), parameter :: By0 = 0.0d0
        real(8), parameter :: t_stop = 0.05d0
        real(8) :: P0, pth_err, rho_err, vx_err, vy_err, Bx_err, By_err
        real(8) :: pth(nx, ny)

        P0 = pth0 + 0.5d0 * (Bx0*Bx0 + By0*By0)

        problem_type = 6
        call initialize_variables()
        call initialize_grid()

        gamma = 5.0d0 / 3.0d0
        BC_xlo = BC_OUTFLOW;  BC_xhi = BC_INFLOW
        BC_ylo = BC_PERIODIC; BC_yhi = BC_PERIODIC

        rho = rho0
        vx  = vx0
        vy  = vy0
        P   = P0
        Bx  = Bx0
        By  = By0
        b_x = Bx0
        b_y = By0
        if (allocated(Bmag)) Bmag = sqrt(Bx*Bx + By*By)
        if (allocated(Az))   Az = 0.0d0

        call set_uniform_prescribed_boundary_state(rho0, vx0, vy0, P0, Bx0, By0)
        call get_conserved(rho, vx, vy, P, Bx, By, gamma, vol, N, N, Mass, Momx, Momy, Energy)
        call run_simulation(verbose=.false., t_stop=t_stop)
        call average_face_to_cell_B(b_x, b_y, N, N, Bx, By)
        call get_primitive(Mass, Momx, Momy, Energy, Bx, By, gamma, vol, N, N, rho, vx, vy, P)

        pth = P - 0.5d0 * (Bx*Bx + By*By)
        rho_err = maxval(abs(rho - rho0))
        pth_err = maxval(abs(pth - pth0))
        vx_err  = maxval(abs(vx - vx0))
        vy_err  = maxval(abs(vy - vy0))
        Bx_err  = maxval(abs(Bx - Bx0))
        By_err  = maxval(abs(By - By0))

        call check("free-stream: density preserved",          rho_err < 5.0d-12, n_pass, n_fail)
        call check("free-stream: thermal pressure preserved", pth_err < 5.0d-12, n_pass, n_fail)
        call check("free-stream: vx preserved",               vx_err  < 5.0d-12, n_pass, n_fail)
        call check("free-stream: vy preserved",               vy_err  < 5.0d-12, n_pass, n_fail)
        call check("free-stream: Bx preserved",               Bx_err  < 5.0d-12, n_pass, n_fail)
        call check("free-stream: By preserved",               By_err  < 5.0d-12, n_pass, n_fail)
    end subroutine test_uniform_freestream


    subroutine test_transverse_inflow(n_pass, n_fail)
        integer, intent(inout) :: n_pass, n_fail
        real(8) :: change_x(nx,ny)
        integer :: axis

        ! An interior shear meets an aligned, uniform inlet. The first column
        ! has a different induction flux from the second, including at the seam.
        do axis = 1, 2
            rho = 1.0d0
            P = 1.5d0
            if (axis == 1) then
                BC_xlo = BC_INFLOW; BC_xhi = BC_OUTFLOW
                BC_ylo = BC_PERIODIC; BC_yhi = BC_PERIODIC
                Bx = 1.0d0; By = 0.0d0
                vx = 0.5d0; vy = 0.1d0 * sin(twoPi * Y)
                call set_uniform_prescribed_boundary_state(1.0d0, 0.5d0, 0.0d0, 1.5d0, 1.0d0, 0.0d0)
            else
                BC_ylo = BC_INFLOW; BC_yhi = BC_OUTFLOW
                BC_xlo = BC_PERIODIC; BC_xhi = BC_PERIODIC
                By = 1.0d0; Bx = 0.0d0
                vy = 0.5d0; vx = 0.1d0 * sin(twoPi * X)
                call set_uniform_prescribed_boundary_state(1.0d0, 0.0d0, 0.5d0, 1.5d0, 0.0d0, 1.0d0)
            end if
            b_x = Bx; b_y = By
            call get_conserved(rho, vx, vy, P, Bx, By, gamma, vol, N, N, Mass, Momx, Momy, Energy)
            call run_simulation(verbose=.false., t_stop=0.005d0)
            call check("inlet shear: solenoidal including boundary cells", maxval(abs(divB)) < tol, n_pass, n_fail)
            if (axis == 1) then
                change_x = b_y
                call check("inlet shear: xlo responds independently", maxval(abs(b_y(1,:)-b_y(2,:))) > flux_tol, n_pass, n_fail)
            else
                call check("inlet shear: ylo responds independently", maxval(abs(b_x(:,1)-b_x(:,2))) > flux_tol, n_pass, n_fail)
                call check("inlet shear: axes agree", maxval(abs(transpose(b_x)-change_x)) < tol, n_pass, n_fail)
            end if
        end do
    end subroutine test_transverse_inflow


    subroutine test_open_corner_flux(n_pass, n_fail)
        integer, intent(inout) :: n_pass, n_fail
        real(8) :: left(ny), bottom(nx), flux_left(ny), flux_bottom(nx)
        real(8), parameter :: ratio = 0.125d0

        BC_xlo = BC_OUTFLOW; BC_xhi = BC_OUTFLOW
        BC_ylo = BC_OUTFLOW; BC_yhi = BC_OUTFLOW
        b_x = 0.0d0; b_y = 0.0d0
        left = 0.0d0; bottom = 0.0d0
        flux_By_X = 0.0d0; flux_Bx_Y = 0.0d0
        flux_left = 0.0d0; flux_bottom = 0.0d0
        flux_left(1) = 2.0d0
        flux_bottom(1) = -1.0d0
        ! Only Ez(0,0), Ez(0,1) and Ez(1,0) are nonzero: -1.5, -0.5, -0.25.
        call constrained_transport(b_x, b_y, flux_By_X, flux_Bx_Y, dx, ratio*dx, nx, ny, &
                                   left, bottom, flux_left, flux_bottom)
        call compute_divB(b_x, b_y, dx, nx, ny, divB, left, bottom)
        call average_face_to_cell_B(b_x, b_y, nx, ny, Bx, By, left, bottom)
        call check("open corner: low normal fields", abs(left(1)+ratio) < tol .and. &
                   abs(bottom(1)-1.25d0*ratio) < tol, n_pass, n_fail)
        call check("open corner: both faces enter cell average", abs(Bx(1,1)+0.625d0*ratio) < tol .and. &
                   abs(By(1,1)-0.875d0*ratio) < tol, n_pass, n_fail)
        call check("open corner: divergence cancels", maxval(abs(divB)) < tol, n_pass, n_fail)
    end subroutine test_open_corner_flux


    subroutine check(name, passed, n_pass, n_fail)
        character(len=*), intent(in)    :: name
        logical,          intent(in)    :: passed
        integer,          intent(inout) :: n_pass, n_fail
        if (passed) then
            write(*, '(A, A)') "  PASS  ", name
            n_pass = n_pass + 1
        else
            write(*, '(A, A)') "  FAIL  ", name
            n_fail = n_fail + 1
        end if
    end subroutine check

end program test_bcs
