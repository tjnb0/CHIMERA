program test_pressure_guard
    use mhd_init
    use mhd_change_states, only: get_conserved
    use mhd_tracer
    use mhd_hybrid, only: hybrid_plan, hybrid_stats
    use mhd_driver, only: run_simulation, pressure_guard
    use mhd_flux, only: constrained_transport
    use, intrinsic :: ieee_arithmetic, only: ieee_quiet_nan
    implicit none
    type(pressure_guard) :: guard
    type(hybrid_stats) :: stats
    real(8), allocatable :: vortex(:,:,:), control(:,:,:), incoming(:,:,:), direct(:,:,:)
    real(8) :: delta
    integer :: solver, calls, passed
    logical :: propose

    passed = 0
    N = 64
    problem_type = 1
    Nsnap_max = ceiling((1.d0/12.d0)/tOut) + 2
    call initialize_variables()
    call initialize_tracer_storage()
    call initialize_grid()
    call initialize_problem()
    call initialize_problem_tracer()
    call get_conserved(rho,vx,vy,P,Bx,By,gamma,vol,N,N,Mass,Momx,Momy,Energy)
    vortex = state()
    propose = .false.
    delta = 0.08d0*dx
    call advance(vortex, RIEMANN_HLLD, 0.0001d0, .false.)
    control = state()
    call check_vortex()

    ! The first CT update takes |By| from 1 to 1.02 on the plateau edge.
    ! The fluid energy is unchanged. Doubling p moves the first failure to
    ! the second Euler candidate, before the 3/4, 1/4 SSP blend.
    call reversal(0.01d0, 'euler1', 4)
    call check('raw thermal pressure at CT overshoot', &
        abs(guard%last_pressure - (0.01d0 - (1.02d0**2 - 1.d0)/3.d0)) < 1.d-13)
    call reversal(0.02d0, 'euler2', 5)

    ! A positive uniform cell pressure below the scalar face threshold
    ! survives all slope reductions and timestep halvings.
    incoming = 0.d0
    incoming(:,:,1) = vol
    incoming(:,:,4) = 1.5d0*5.d-9*vol
    call advance(incoming, RIEMANN_HLLD, delta, .true.)
    call check('bounded exhaustion', guard%failed .and. guard%attempts == 7 .and. guard%rejected == 7 &
        .and. guard%stage_evaluations == 7 .and. guard%last_reason == 'face_floor')
    call check('no accepted step or output after exhaustion', stats%steps == 0 .and. calls == 1 .and. &
        t == 0.d0 .and. outputCount == 1 .and. all(time_all == -1.d0) .and. all(state() == incoming))
    call advance(incoming, RIEMANN_HLLE, delta, .true.)
    call check('no duplicate HLLE retry', guard%failed .and. guard%attempts == 6)
    call advance(incoming, RIEMANN_HLLD, 1.d-12, .true.)
    call check('respect dt lower bound', guard%failed .and. guard%attempts == 3)
    call check_vortex()

    incoming = vortex
    incoming(2,2,4) = 0.d0
    call reject_input('pressure')
    incoming = vortex
    incoming(2,2,1) = 0.d0
    call reject_input('density')
    incoming = vortex
    incoming(2,2,2) = 51.d0*incoming(2,2,1)
    call reject_input('speed')
    incoming = vortex
    incoming(2,2,4) = ieee_value(0.d0,ieee_quiet_nan)
    call reject_input('nonfinite')
    incoming = 0.d0
    incoming(:,:,1) = vol
    incoming(:,:,4) = (0.5d0 + 1.5d-11)*vol
    incoming(:,:,6) = 1.d0
    call reject_input('relative_floor')
    incoming = vortex
    bc_xlo = BC_OUTFLOW
    call reject_input('unsupported')
    bc_xlo = BC_PERIODIC
    tracer_enabled = .true.
    call reject_input('unsupported')
    tracer_enabled = .false.
    propose = .true.
    call advance(vortex, RIEMANN_HLLD, delta, .true.)
    call check('unsupported proposal cannot replace state', guard%failed .and. guard%last_phase == 'selection' &
        .and. guard%attempts == 0 .and. all(state() == vortex))
    propose = .false.
    call check_field_loop()
    call check_induction_flux()
    print '(A,I0,A)', 'pressure guard: ', passed, ' passed, 0 failed'

contains
    function state() result(a)
        real(8) :: a(N,N,6)
        a(:,:,1) = Mass; a(:,:,2) = Momx; a(:,:,3) = Momy
        a(:,:,4) = Energy; a(:,:,5) = b_x; a(:,:,6) = b_y
    end function

    subroutine choose(step, plan)
        integer, intent(in) :: step
        type(hybrid_plan), intent(out) :: plan
        calls = calls + 1
        if (step /= calls) error stop 'repeated selector'
        plan%base = solver
        if (propose) plan%proposal = cshift(state(), 1, dim=1)
    end subroutine

    subroutine advance(a, method, duration, guarded)
        real(8), intent(in) :: a(:,:,:), duration
        integer, intent(in) :: method
        logical, intent(in) :: guarded
        Mass = a(:,:,1); Momx = a(:,:,2); Momy = a(:,:,3)
        Energy = a(:,:,4); b_x = a(:,:,5); b_y = a(:,:,6)
        solver = method
        calls = 0
        time_all = -1.d0
        if (guarded) then
            call run_simulation(.false., duration, choose, stats, guard)
        else
            call run_simulation(.false., duration, choose, stats)
        end if
    end subroutine

    subroutine check_vortex()
        call advance(vortex, RIEMANN_HLLD, 0.0001d0, .true.)
        call check('smooth HLLD vortex matches ordinary step', all(state() == control) .and. .not. guard%failed &
            .and. guard%attempts == 1 .and. guard%rejected == 0 .and. guard%state_checks == 6)
    end subroutine

    subroutine check_field_loop()
        real(8) :: initial_x(N,N), initial_y(N,N), initial, previous, magnetic, return_error
        integer :: k

        ! Sample the vector potential on corners for the periodic weak loop.
        problem_type = 3
        X = spread(xlin_node(2:), dim=2, ncopies=N)
        Y = spread(xlin_node(2:), dim=1, ncopies=N)
        call initialize_problem()
        X = spread(xlin, dim=2, ncopies=N)
        Y = spread(xlin, dim=1, ncopies=N)
        call get_conserved(rho,vx,vy,P,Bx,By,gamma,vol,N,N,Mass,Momx,Momy,Energy)
        initial_x = Bx; initial_y = By
        initial = sum(Bx**2 + By**2)
        previous = initial
        incoming = state()
        bc_yhi = BC_OUTFLOW
        call reject_input('unsupported')
        bc_yhi = BC_PERIODIC

        ! Check the native grid. Averaging before squaring can hide late growth.
        do k = 1, 12
            call advance(incoming, RIEMANN_HLLD, 1.d0/12.d0, .true.)
            if (guard%failed .or. guard%rejected /= 0 .or. abs(t-1.d0/12.d0) > 1.d-12) &
                error stop 'guarded field-loop transit incomplete or retried'
            magnetic = sum(Bx**2 + By**2)
            if (magnetic > previous*(1.d0+1.d-12)) error stop 'field-loop magnetic energy grew'
            if (maxval(abs(divB)) > 1.d-11) error stop 'field-loop divergence'
            previous = magnetic
            incoming = state()
        end do
        ! A dissipative update that erases the loop must also fail.
        return_error = sqrt(sum((Bx-initial_x)**2+(By-initial_y)**2)/initial)
        call check('guarded HLLD transports the 64-square loop without growth', &
            magnetic > 0.85d0*initial .and. return_error < 0.25d0)
    end subroutine

    subroutine check_induction_flux()
        real(8) :: cell(N,N), face(N,N), flow(N,N), low_x(N), low_y(N)
        integer :: i

        ! For a 1D state the transverse face EMF equals the cell EMF.
        ! The corner must recover the normal Riemann EMF, including at seams.
        do i = 1, N
            cell(i,:) = mod(i, 5)
            face(i,:) = mod(i, 7)
            flow(i,:) = mod(i, 3) - 1
        end do
        low_x = 0.d0; low_y = 0.d0
        b_x = 0.d0; b_y = 0.d0
        call constrained_transport(b_x, b_y, -face, cell, dx, dx/16, N, N, &
                                   low_x, low_y, -face(N,:), cell(:,N), flow, flow, cell)
        call check('periodic CT preserves the x induction flux', all(b_x == 0.d0) .and. &
            all(b_y == (face-cshift(face,-1,dim=1))/16))
        cell = transpose(cell); face = transpose(face); flow = transpose(flow)
        b_x = 0.d0; b_y = 0.d0
        call constrained_transport(b_x, b_y, -cell, face, dx, dx/16, N, N, &
                                   low_x, low_y, -cell(N,:), face(:,N), flow, flow, cell)
        call check('periodic CT preserves the y induction flux', all(b_y == 0.d0) .and. &
            all(b_x == (cshift(face,-1,dim=2)-face)/16))
    end subroutine

    subroutine reversal(gas, phase, stages)
        real(8), intent(in) :: gas
        character(*), intent(in) :: phase
        integer, intent(in) :: stages
        incoming = vortex
        incoming(:,:,1) = vol; incoming(:,:,2) = 0.5d0*vol; incoming(:,:,3) = 0.d0
        incoming(:,:,4) = (0.625d0 + 1.5d0*gas)*vol
        incoming(:,:,5) = 0.d0; incoming(:,:,6) = 1.d0
        incoming(N/2+1:,:,6) = -1.d0
        call advance(incoming, RIEMANN_HLLE, delta, .false.)
        direct = state()
        call advance(incoming, RIEMANN_HLLD, delta, .true.)
        call check('reject raw '//phase, guard%last_phase == phase .and. guard%last_reason == 'pressure' &
            .and. guard%last_pressure < 0.d0 .and. guard%stage_evaluations == stages .and. guard%state_checks == stages+3)
        call check('retry once from original input', .not. guard%failed .and. calls == 1 .and. stats%steps == 1 &
            .and. guard%attempts == 2 .and. guard%rejected == 1 .and. guard%recoveries == 1)
        call check('same-dt HLLE equality, including CT faces', all(state() == direct) .and. t == delta &
            .and. outputCount == 2 .and. time_all(1) == delta .and. minval(P_all(1,:,:)) > 0.d0)
        call check('periodic conservation and divergence', all(abs(sum(sum(state()-incoming,dim=1),dim=1)) < 1.d-11) &
            .and. maxval(abs(divB)) < 1.d-11)
    end subroutine

    subroutine reject_input(reason)
        character(*), intent(in) :: reason
        call advance(incoming, RIEMANN_HLLD, delta, .true.)
        call check('reject input '//reason, guard%failed .and. guard%last_phase == 'input' .and. &
            guard%last_reason == reason .and. calls == 0 .and. stats%steps == 0 .and. guard%attempts == 0)
    end subroutine

    subroutine check(label, ok)
        character(*), intent(in) :: label
        logical, intent(in) :: ok
        if (.not. ok) then
            print '(2A)', '  FAIL  ', label
            error stop 1
        end if
        passed = passed + 1
        print '(2A)', '  PASS  ', label
    end subroutine
end program test_pressure_guard
