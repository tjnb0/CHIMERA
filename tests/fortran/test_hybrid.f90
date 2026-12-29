module hybrid_fixture
    use mhd_init
    use mhd_hybrid, only: hybrid_plan, face_fluxes
    use mhd_flux, only: compute_fluxes_with_solver
    use, intrinsic :: ieee_arithmetic, only: ieee_quiet_nan
    implicit none
    integer, parameter :: disabled=0, zero=1, full=2, global=3, moving=4, shift=5, invalid=6, external_flux=7
    integer :: mode, calls, flux_calls
    real(8), parameter :: tol = 1.0d-11
contains

    function state() result(u)
        real(8) :: u(N,N,6)
        u(:,:,1) = Mass;   u(:,:,2) = Momx; u(:,:,3) = Momy
        u(:,:,4) = Energy; u(:,:,5) = b_x;  u(:,:,6) = b_y
    end function state

    subroutine selector(step, plan)
        integer, intent(in) :: step
        type(hybrid_plan), intent(out) :: plan

        calls = calls + 1
        if (step /= calls .or. dt <= 0.0d0) error stop "selector must run once per CFL step"
        if (.not. all(abs(divB) < tol)) error stop "selector must see current CT divergence"
        select case (mode)
        case (global)
            plan%base = RIEMANN_HLLE
        case (zero, full, moving, external_flux)
            plan%alternate = RIEMANN_HLLE
            allocate(plan%weights(N,N,2))
            plan%weights = merge(1.0d0, 0.0d0, mode == full)
            if (mode == moving .or. mode == external_flux) then
                ! A smooth periodic band crossing the seam, sampled on the two high faces.
                plan%weights(:,:,1) = 0.5d0*(1.0d0 + cos(twoPi*(X + 0.5d0*dx - 3*t)))
                plan%weights(:,:,2) = 0.5d0*(1.0d0 + cos(twoPi*(X - 3*t)))
                if (bc_xhi /= BC_PERIODIC) then
                    plan%base = RIEMANN_HLLE
                    plan%alternate = RIEMANN_HLLD
                    plan%weights(N,:,1) = 0.d0
                end if
                if (mode == external_flux) then
                    plan%alternate = RIEMANN_HLLD
                    plan%provider => external_hlle
                end if
            end if
        case (shift, invalid)
            ! Synthetic periodic translation preserves totals, positivity and face divergence.
            plan%proposal = cshift(state(), 1, dim=1)
            if (mode == invalid) then
                associate (u => plan%proposal)
                    select case (mod(step-1,5))
                    case (0) ! Negative thermal energy at fixed total energy
                        u(2,1,4) = u(2,1,4) + u(1,1,4)
                        u(1,1,4) = 0.0d0
                    case (1) ! Nonzero divergence at fixed mean field
                        u(1,1,5) = u(1,1,5) + 1.0d-4
                        u(2,1,5) = u(2,1,5) - 1.0d-4
                    case (2)
                        u(1,1,1) = -1.0d0
                    case (3)
                        u(1,1,4) = u(1,1,4) + vol
                    case (4)
                        u(1,1,2) = ieee_value(0.0d0, ieee_quiet_nan)
                    end select
                end associate
            end if
        case default
            error stop "unexpected selector invocation"
        end select
    end subroutine selector

    ! A mock provider with a native oracle for both face orientations.
    subroutine external_hlle(stage, axis, faces, weight, flux)
        integer, intent(in) :: stage, axis
        real(8), intent(in) :: faces(:,:,:), weight(:,:)
        real(8), intent(out) :: flux(:,:,:)
        real(8) :: q(N,N,12)
        if (stage /= 1 + mod(flux_calls,6)/2 .or. axis /= 1 + mod(flux_calls,2)) error stop "stage or axis"
        if (.not. any(weight > 0.0d0)) error stop "provider received empty mask"
        flux_calls = flux_calls + 1
        q = faces
        call compute_fluxes_with_solver(RIEMANN_HLLE, q(:,:,1),q(:,:,7),q(:,:,2),q(:,:,8),q(:,:,3),q(:,:,9), &
            q(:,:,4),q(:,:,10),q(:,:,5),q(:,:,11),q(:,:,6),q(:,:,12),gamma,N,N, &
            flux(:,:,1),flux(:,:,2),flux(:,:,3),flux(:,:,4),flux(:,:,5))
    end subroutine external_hlle
end module hybrid_fixture


program test_hybrid
    use hybrid_fixture
    use mhd_driver, only: run_simulation
    use mhd_hybrid, only: hybrid_stats
    use mhd_change_states, only: get_conserved
    use mhd_tracer
    implicit none
    type(hybrid_stats) :: report
    real(8), allocatable :: initial(:,:,:), native(:,:,:), selected(:,:,:), mixed(:,:,:)
    real(8), parameter :: finish = 0.03d0
    integer :: passed

    passed = 0
    N = 16
    problem_type = 1
    Nsnap_max = 5
    call initialize_variables()
    call initialize_tracer_storage()
    call initialize_grid()

    call evolve(disabled)
    native = state()
    call evolve(zero)
    call check("zero weights recover native evolution exactly", all(state() == native))
    call evolve(global)
    selected = state()
    call check("global HLLE changes the nonuniform flow", any(selected /= native))
    call evolve(full)
    call check("unit weights recover global HLLE exactly", all(state() == selected))

    call evolve(moving)
    mixed = state()
    call check("moving band differs from both endpoints", any(mixed /= native) .and. any(mixed /= selected))
    call check("periodic face sharing conserves totals", all(abs(sum(sum(mixed-initial,dim=1),dim=1)) < tol))
    call check("mixed CT update remains solenoidal", all(abs(divB) < tol))
    call check("mixed flow stays admissible", all(rho > 0.0d0) .and. all(P > 0.5d0*(Bx*Bx + By*By)))
    call check_blend()
    call evolve(moving, with_tracer=.true.)
    call check("tracer uses blended mass flux", all(abs(Q_cme / Mass - 0.25d0) < tol))
    call check("tracer remains passive", all(state() == mixed))
    call evolve(external_flux)
    call check("external provider runs on both axes at all stages", flux_calls == 6*calls)
    call check("packed faces reproduce the native HLLE band", all(abs(state() - mixed) < tol))

    call evolve(shift)
    call check("step proposals accepted", report%accepted == calls .and. report%rejected == 0)
    call check("all six fields replaced", all(state() == cshift(initial, calls, dim=1)))
    call check("accepted proposals skip the flux loop", all(flux_Mass_X == -999.0d0))
    call check("snapshots continue during bypass", outputCount == 4 .and. abs(time_all(3)-finish) < tol)
    call evolve(invalid)
    call check("invalid proposals rejected", calls >= 5 .and. report%rejected == calls .and. report%accepted == 0)
    call check("failed proposals leave no state behind", all(state() == native))
    call check_open()
    print '(A,I0,A)', "hybrid: ", passed, " passed, 0 failed"

contains
    subroutine check_blend()
        ! Reuse the final stage's reconstructed x faces. Test the five channels
        ! together against independent native calls, including exact endpoints.
        type(hybrid_plan) :: plan
        real(8) :: a(N,N,5), b(N,N,5), f(N,N,5)
        integer :: k
        call compute_fluxes_with_solver(RIEMANN_RUSANOV, rho_XL,rho_XR,vx_XL,vx_XR,vy_XL,vy_XR, &
             P_XL,P_XR,Bx_XL,Bx_XR,By_XL,By_XR,gamma,N,N,a(:,:,1),a(:,:,2),a(:,:,3),a(:,:,4),a(:,:,5))
        call compute_fluxes_with_solver(RIEMANN_HLLD, rho_XL,rho_XR,vx_XL,vx_XR,vy_XL,vy_XR, &
             P_XL,P_XR,Bx_XL,Bx_XR,By_XL,By_XR,gamma,N,N,b(:,:,1),b(:,:,2),b(:,:,3),b(:,:,4),b(:,:,5))
        plan%base = RIEMANN_RUSANOV
        plan%alternate = RIEMANN_HLLD
        allocate(plan%weights(N,N,2))
        plan%weights = 0.25d0
        plan%weights(1,:,1) = 0.d0
        plan%weights(N,:,1) = 1.d0
        call face_fluxes(plan, 3, 1, rho_XL,rho_XR,vx_XL,vx_XR,vy_XL,vy_XR, &
             P_XL,P_XR,Bx_XL,Bx_XR,By_XL,By_XR,f(:,:,1),f(:,:,2),f(:,:,3),f(:,:,4),f(:,:,5))
        do k = 1, 5
            associate (w => plan%weights(:,:,1))
                if (.not. all(abs(f(:,:,k) - ((1.d0-w)*a(:,:,k) + w*b(:,:,k))) < tol)) error stop "wrong flux weight"
            end associate
        end do
        call check("base and alternate endpoints in the same stage", all(f(1,:,:) == a(1,:,:)) .and. all(f(N,:,:) == b(N,:,:)))
    end subroutine

    subroutine check_open()
        mode = moving
        calls = 0
        bc_xlo = BC_INFLOW; bc_xhi = BC_OUTFLOW
        bc_ylo = BC_PERIODIC; bc_yhi = BC_PERIODIC
        rho = 1.d0; P = 1.5d0; vx = 0.5d0; vy = 0.1d0*sin(twoPi*Y)
        Bx = 1.d0; By = 0.d0; b_x = Bx; b_y = By
        call set_uniform_prescribed_boundary_state(1.d0,0.5d0,0.d0,1.5d0,1.d0,0.d0)
        call get_conserved(rho,vx,vy,P,Bx,By,gamma,vol,N,N,Mass,Momx,Momy,Energy)
        tracer_enabled = .true.
        call reset_tracer_diagnostics()
        call set_uniform_prescribed_tracer_fraction(0.25d0)
        cme_fraction = 0.25d0
        call sync_tracer_conserved_from_fraction()
        call run_simulation(verbose=.false., t_stop=0.005d0, choose=selector)
        call check("mixed inlet shear stays solenoidal including low faces", maxval(abs(divB)) < tol)
        call check("open tracer budget closes", abs(sum(Q_cme) - 0.25d0 - tracer_boundary_net_change) < tol)
    end subroutine

    subroutine evolve(choice, with_tracer)
        integer, intent(in) :: choice
        logical, optional, intent(in) :: with_tracer
        mode = choice
        calls = 0
        flux_calls = 0
        call initialize_problem()
        call initialize_problem_tracer()
        if (present(with_tracer)) tracer_enabled = with_tracer
        if (tracer_enabled) cme_fraction = 0.25d0
        call get_conserved(rho, vx, vy, P, Bx, By, gamma, vol, N, N, Mass, Momx, Momy, Energy)
        call sync_tracer_conserved_from_fraction()
        initial = state()
        divB = -999.0d0
        flux_Mass_X = -999.0d0
        time_all = -1.0d0
        if (mode == disabled) then
            call run_simulation(verbose=.false., t_stop=finish)
        else
            call run_simulation(verbose=.false., t_stop=finish, choose=selector, stats=report)
            if (calls < 2 .or. calls /= report%steps) error stop "selector step count mismatch"
        end if
    end subroutine evolve

    subroutine check(label, ok)
        character(*), intent(in) :: label
        logical, intent(in) :: ok
        if (.not. ok) then
            print '(A,A)', "  FAIL  ", label
            error stop 1
        end if
        passed = passed + 1
        print '(A,A)', "  PASS  ", label
    end subroutine check
end program test_hybrid
