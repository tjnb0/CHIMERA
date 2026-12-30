module mhd_driver
    use mhd_config
    use mhd_init
    use mhd_field_ops
    use mhd_change_states
    use mhd_derivatives
    use mhd_flux
    use mhd_bc
    use mhd_tracer
    use mhd_probes
    use mhd_hybrid
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

    implicit none
    private
    public run_simulation, pressure_guard

    ! Passing this report opts a periodic global solve into whole-step recovery.
    ! On failure t and the conserved state describe the last accepted step.
    type pressure_guard
        logical :: failed = .false.
        integer :: attempts = 0, rejected = 0, recoveries = 0
        integer :: first_order_steps = 0, shortened_steps = 0
        integer :: stage_evaluations = 0, state_checks = 0
        character(16) :: last_phase = '', last_reason = ''
        real(8) :: last_pressure = 0.d0
    end type

contains

    logical function valid_state(guard, phase)
        type(pressure_guard), intent(inout), optional :: guard
        character(*), intent(in) :: phase
        real(8) :: density, magnetic, kinetic, thermal, total, minimum, u, v
        integer :: ix, iy
        character(16) :: reason

        valid_state = .true.
        if (.not. present(guard)) return
        guard%state_checks = guard%state_checks + 1
        ! Check only synchronized fluid and CT states. Both pressure formulas
        ! must be admissible before get_primitive can apply either floor.
        call average_face_to_cell_B(b_x, b_y, N, N, Bx, By)
        minimum = huge(1.d0)
        reason = ''
        rows: do iy = 1, N
            do ix = 1, N
                density = Mass(ix,iy)/vol
                if (.not. ieee_is_finite(density) .or. density <= rho_floor) then
                    reason = 'density'
                    exit rows
                end if
                magnetic = 0.5d0*(Bx(ix,iy)**2 + By(ix,iy)**2)
                thermal = (gamma-1.d0)*((Energy(ix,iy) - &
                    0.5d0*(Momx(ix,iy)**2 + Momy(ix,iy)**2)/Mass(ix,iy))/vol - magnetic)
                u = Momx(ix,iy)/(density*vol)
                v = Momy(ix,iy)/(density*vol)
                kinetic = 0.5d0*density*(u*u + v*v)
                total = (Energy(ix,iy)/vol - kinetic - magnetic)*(gamma-1.d0) + magnetic
                if (.not. ieee_is_finite(thermal) .or. .not. ieee_is_finite(total)) then
                    reason = 'nonfinite'
                else if (sqrt(Momx(ix,iy)**2 + Momy(ix,iy)**2)/Mass(ix,iy) > 50.d0) then
                    reason = 'speed'
                else if (thermal > P_floor .and. (total-magnetic < P_floor .or. &
                         total < magnetic + e_floor_frac*(kinetic+magnetic) .or. &
                         thermal < e_floor_frac*(kinetic+magnetic))) then
                    reason = 'relative_floor'
                end if
                if (reason /= '') exit rows
                minimum = min(minimum, thermal)
            end do
        end do rows
        if (reason == '' .and. minimum <= P_floor) reason = 'pressure'
        valid_state = reason == ''
        if (.not. valid_state) then
            guard%last_phase = phase
            guard%last_reason = reason
            guard%last_pressure = merge(minimum, 0.d0, reason == 'pressure')
        end if
    end function valid_state

    subroutine run_simulation(verbose, t_stop, choose, stats, guard)
        logical, intent(in), optional :: verbose
        real(8), intent(in), optional :: t_stop

        procedure(choose_step), optional :: choose
        type(hybrid_stats), intent(out), optional :: stats
        type(pressure_guard), intent(out), optional :: guard
        type(hybrid_plan) :: plan
        type(hybrid_stats) :: report
        logical :: do_verbose, replaced, first_order, accepted, field_loop_ct
        real(8) :: t_goal
        real(8) :: bx_lo(N), by_lo(N), bx_lo_0(N), by_lo_0(N)
        integer :: actual_pct
        real(8) :: tracer_xlo_stage1, tracer_xhi_stage1, tracer_ylo_stage1, tracer_yhi_stage1
        real(8) :: tracer_xlo_stage2, tracer_xhi_stage2, tracer_ylo_stage2, tracer_yhi_stage2
        real(8) :: tracer_xlo_stage3, tracer_xhi_stage3, tracer_ylo_stage3, tracer_yhi_stage3
        real(kind=8), allocatable :: Mass_0(:,:), Momx_0(:,:), Momy_0(:,:), Energy_0(:,:)
        real(kind=8), allocatable :: bx_0(:,:), by_0(:,:)
        real(kind=8), allocatable :: Q_cme_0(:,:)

        do_verbose = .true.
        if (present(verbose)) do_verbose = verbose

        t_goal = tEnd
        if (present(t_stop)) t_goal = t_stop

        allocate(Mass_0(N,N), Momx_0(N,N), Momy_0(N,N), Energy_0(N,N))
        allocate(bx_0(N,N), by_0(N,N))
        allocate(Q_cme_0(N,N))

        ! b_x/b_y store the high faces. The open problems start with uniform
        ! B, but the two low normal faces must subsequently evolve independently.
        bx_lo = b_x(1,:)
        by_lo = b_y(:,1)

        t              = 0.0d0
        outputCount    = 1
        timeStampCount = 1
        first_order = .false.
        ! Use the paired face and corner corrections at every stage and retry
        ! of a guarded periodic field loop. Other solves retain their original CT.
        field_loop_ct = present(guard) .and. problem_type == 3

        if (present(guard)) then
            if (present(stats)) stats = report
            if ((problem_type /= 1 .and. problem_type /= 3) .or. &
                any([bc_xlo,bc_xhi,bc_ylo,bc_yhi] /= BC_PERIODIC) .or. &
                prescribed_bc_state_is_set .or. tracer_enabled .or. probes_enabled .or. &
                gamma /= 5.d0/3.d0 .or. .not. useSlopeLimiting .or. slope_limiter /= LIMITER_MC .or. &
                .not. fallback_2_MOOD .or. courant_fac /= 0.3d0) then
                guard%failed = .true.
                guard%last_phase = 'input'
                guard%last_reason = 'unsupported'
                return
            end if
            if (.not. valid_state(guard, 'input')) then
                guard%failed = .true.
                return
            end if
        end if

        if (probes_enabled) then
            call average_face_to_cell_B(b_x, b_y, N, N, Bx, By, bx_lo, by_lo)
            call get_primitive(Mass, Momx, Momy, Energy, Bx, By, gamma, vol, N, N, rho, vx, vy, P)
            call record_probe_sample(t, rho, P - 0.5d0 * (Bx*Bx + By*By), vx, vy, Bx, By)
        end if

        do while (t < t_goal)

            call average_face_to_cell_B(b_x, b_y, N, N, Bx, By, bx_lo, by_lo)
            call get_primitive(Mass, Momx, Momy, Energy, Bx, By, &
                               gamma, vol, N, N, rho, vx, vy, P)
            inv_rho = 1.0d0 / rho

            c0_sq = gamma * (P - 0.5d0 * (Bx*Bx + By*By)) * inv_rho
            ca_sq = (Bx*Bx + By*By) * inv_rho
            cf    = sqrt(c0_sq + ca_sq)
            where (rho < 1.0d-3) cf = min(cf, 50.0d0)
            dt = courant_fac * minval(dx / (cf + sqrt(vx*vx + vy*vy)))

            if (t + dt > outputCount * tOut) dt = outputCount * tOut - t
            if (t + dt > t_goal) dt = t_goal - t
            dt = max(dt, 1.0d-12)

            ! Choose once, using u^n and the actual output-clipped interval.
            replaced = .false.
            if (present(choose)) then
                if (report%steps == 0) call compute_divB(b_x, b_y, dx, N, N, divB, bx_lo, by_lo)
                call choose(report%steps + 1, plan)
                if (plan%cancel) exit
                if (present(guard) .and. (allocated(plan%weights) .or. allocated(plan%proposal) .or. &
                                           associated(plan%provider))) then
                    guard%failed = .true.
                    guard%last_phase = 'selection'
                    guard%last_reason = 'unsupported'
                    exit
                end if
                call prepare_step(plan, report, replaced)
            end if
            if (present(guard)) then
                call guarded_step()
                if (guard%failed) exit
            else if (.not. replaced) then
                call rk_step()
            end if
            report%steps = report%steps + 1

            t = t + dt

            call average_face_to_cell_B(b_x, b_y, N, N, Bx, By, bx_lo, by_lo)
            call get_primitive(Mass, Momx, Momy, Energy, Bx, By, gamma, vol, N, N, rho, vx, vy, P)

            if (probes_enabled) then
                call record_probe_sample(t, rho, P - 0.5d0 * (Bx*Bx + By*By), vx, vy, Bx, By)
            end if

            call compute_divB(b_x, b_y, dx, N, N, divB, bx_lo, by_lo)

            if (t >= outputCount * tOut .or. t >= t_goal) then
                rho_all(outputCount, :, :) = rho
                P_all(outputCount, :, :)   = P - 0.5d0*(Bx*Bx + By*By)
                Bx_all(outputCount, :, :)  = Bx
                By_all(outputCount, :, :)  = By
                Vx_all(outputCount, :, :)  = vx
                Vy_all(outputCount, :, :)  = vy
                if (tracer_enabled) call record_tracer_snapshot(outputCount)
                time_all(outputCount)      = t
                outputCount = outputCount + 1
            end if

            if (do_verbose .and. problem_type /= 5) then
                if (t >= timeStampCount * outInterval .and. t < t_goal + 1.0d-8) then
                    actual_pct = nint(100.0d0 * min(timeStampCount * outInterval, t_goal) / t_goal)
                    print '(I3, A, 2X, A, F7.3, 2X, A, ES12.4)', &
                        actual_pct, '%:', 't =', t, ', avg(|divB|) =', sum(abs(divB)) / dble(N*N)
                    timeStampCount = timeStampCount + 1
                end if
            end if

        end do

        call average_face_to_cell_B(b_x, b_y, N, N, Bx, By, bx_lo, by_lo)
        call get_primitive(Mass, Momx, Momy, Energy, Bx, By, &
                           gamma, vol, N, N, rho, vx, vy, P)

        deallocate(Mass_0, Momx_0, Momy_0, Energy_0, bx_0, by_0, Q_cme_0)
        if (present(stats)) stats = report
    contains
        subroutine guarded_step()
            integer :: requested, level
            real(8) :: proposed
            requested = plan%base
            proposed = dt
            accepted = .false.
            ! Requested solver, HLLE, piecewise-constant HLLE, then up to four
            ! halvings of the latter. Never repeat the identical HLLE trial.
            do level = 1, 7
                if (level == 2 .and. requested == RIEMANN_HLLE) cycle
                if (level > 3) dt = 0.5d0*dt
                if (.not. (dt >= 1.d-12)) exit
                if (level > 1) plan%base = RIEMANN_HLLE
                first_order = level >= 3
                guard%attempts = guard%attempts + 1
                call rk_step()
                if (accepted) then
                    if (level > 1) guard%recoveries = guard%recoveries + 1
                    if (first_order) guard%first_order_steps = guard%first_order_steps + 1
                    if (dt < proposed) guard%shortened_steps = guard%shortened_steps + 1
                    exit
                end if
                guard%rejected = guard%rejected + 1
                Mass = Mass_0; Momx = Momx_0; Momy = Momy_0; Energy = Energy_0
                b_x = bx_0; b_y = by_0; bx_lo = bx_lo_0; by_lo = by_lo_0
                call average_face_to_cell_B(b_x, b_y, N, N, Bx, By, bx_lo, by_lo)
                call get_primitive(Mass, Momx, Momy, Energy, Bx, By, gamma, vol, N, N, rho, vx, vy, P)
                inv_rho = 1.d0/rho
            end do
            plan%base = requested
            first_order = .false.
            guard%failed = .not. accepted
            if (guard%failed) dt = proposed
        end subroutine guarded_step

        logical function build_fluxes(stage)
            integer, intent(in) :: stage
            logical :: floor_hit
            build_fluxes = .true.
            if (present(guard)) then
                guard%stage_evaluations = guard%stage_evaluations + 1
                call compute_stage_fluxes(plan, stage, first_order, field_loop_ct, floor_hit)
                if (floor_hit) then
                    guard%last_reason = 'face_floor'
                    write(guard%last_phase, '(A,I1)') 'faces', stage
                    guard%last_pressure = 0.d0
                    build_fluxes = .false.
                end if
            else
                call compute_stage_fluxes(plan, stage, first_order, field_loop_ct)
            end if
        end function build_fluxes

        subroutine rk_step()
            accepted = .false.
            Mass_0   = Mass;   Momx_0 = Momx; Momy_0 = Momy
            Energy_0 = Energy; bx_0   = b_x;  by_0   = b_y
            bx_lo_0 = bx_lo; by_lo_0 = by_lo
            if (tracer_enabled) Q_cme_0 = Q_cme

            if (.not. build_fluxes(1)) return
            call update_conserved(Mass,   flux_Mass_X,   flux_Mass_Y,   dx, dt, N, N)
            call update_conserved(Momx,   flux_Momx_X,   flux_Momx_Y,   dx, dt, N, N)
            call update_conserved(Momy,   flux_Momy_X,   flux_Momy_Y,   dx, dt, N, N)
            call update_conserved(Energy, flux_Energy_X, flux_Energy_Y, dx, dt, N, N)
            if (.not. present(guard)) call apply_conserved_floors(Mass, Momx, Momy, Energy, Bx, By, vol, gamma, N, N)
            call finish_stage(plan%base, bx_lo, by_lo, field_loop_ct, &
                              tracer_xlo_stage1, tracer_xhi_stage1, tracer_ylo_stage1, tracer_yhi_stage1)
            if (.not. valid_state(guard, 'euler1')) return

            call average_face_to_cell_B(b_x, b_y, N, N, Bx, By, bx_lo, by_lo)
            call get_primitive(Mass, Momx, Momy, Energy, Bx, By, &
                               gamma, vol, N, N, rho, vx, vy, P)
            inv_rho = 1.0d0 / rho

            if (.not. build_fluxes(2)) return
            call update_conserved(Mass,   flux_Mass_X,   flux_Mass_Y,   dx, dt, N, N)
            call update_conserved(Momx,   flux_Momx_X,   flux_Momx_Y,   dx, dt, N, N)
            call update_conserved(Momy,   flux_Momy_X,   flux_Momy_Y,   dx, dt, N, N)
            call update_conserved(Energy, flux_Energy_X, flux_Energy_Y, dx, dt, N, N)
            if (.not. present(guard)) call apply_conserved_floors(Mass, Momx, Momy, Energy, Bx, By, vol, gamma, N, N)
            call finish_stage(plan%base, bx_lo, by_lo, field_loop_ct, &
                              tracer_xlo_stage2, tracer_xhi_stage2, tracer_ylo_stage2, tracer_yhi_stage2)
            if (.not. valid_state(guard, 'euler2')) return

            Mass   = 0.75d0*Mass_0   + 0.25d0*Mass
            Momx   = 0.75d0*Momx_0   + 0.25d0*Momx
            Momy   = 0.75d0*Momy_0   + 0.25d0*Momy
            Energy = 0.75d0*Energy_0 + 0.25d0*Energy
            b_x    = 0.75d0*bx_0     + 0.25d0*b_x
            b_y    = 0.75d0*by_0     + 0.25d0*b_y
            bx_lo  = 0.75d0*bx_lo_0  + 0.25d0*bx_lo
            by_lo  = 0.75d0*by_lo_0  + 0.25d0*by_lo
            if (tracer_enabled) call blend_tracer_state(Q_cme_0, 0.75d0, 0.25d0)
            if (present(guard)) then
                if (.not. valid_state(guard, 'blend2')) return
            else
                call apply_conserved_floors(Mass, Momx, Momy, Energy, Bx, By, vol, gamma, N, N)
            end if

            call average_face_to_cell_B(b_x, b_y, N, N, Bx, By, bx_lo, by_lo)
            call get_primitive(Mass, Momx, Momy, Energy, Bx, By, &
                               gamma, vol, N, N, rho, vx, vy, P)
            inv_rho = 1.0d0 / rho

            if (.not. build_fluxes(3)) return
            call update_conserved(Mass,   flux_Mass_X,   flux_Mass_Y,   dx, dt, N, N)
            call update_conserved(Momx,   flux_Momx_X,   flux_Momx_Y,   dx, dt, N, N)
            call update_conserved(Momy,   flux_Momy_X,   flux_Momy_Y,   dx, dt, N, N)
            call update_conserved(Energy, flux_Energy_X, flux_Energy_Y, dx, dt, N, N)
            if (.not. present(guard)) call apply_conserved_floors(Mass, Momx, Momy, Energy, Bx, By, vol, gamma, N, N)
            call finish_stage(plan%base, bx_lo, by_lo, field_loop_ct, &
                              tracer_xlo_stage3, tracer_xhi_stage3, tracer_ylo_stage3, tracer_yhi_stage3)
            if (.not. valid_state(guard, 'euler3')) return

            Mass   = (1.0d0/3.0d0)*Mass_0   + (2.0d0/3.0d0)*Mass
            Momx   = (1.0d0/3.0d0)*Momx_0   + (2.0d0/3.0d0)*Momx
            Momy   = (1.0d0/3.0d0)*Momy_0   + (2.0d0/3.0d0)*Momy
            Energy = (1.0d0/3.0d0)*Energy_0 + (2.0d0/3.0d0)*Energy
            b_x    = (1.0d0/3.0d0)*bx_0     + (2.0d0/3.0d0)*b_x
            b_y    = (1.0d0/3.0d0)*by_0     + (2.0d0/3.0d0)*b_y
            bx_lo  = (1.0d0/3.0d0)*bx_lo_0  + (2.0d0/3.0d0)*bx_lo
            by_lo  = (1.0d0/3.0d0)*by_lo_0  + (2.0d0/3.0d0)*by_lo
            if (tracer_enabled) call blend_tracer_state(Q_cme_0, 1.0d0/3.0d0, 2.0d0/3.0d0)
            if (tracer_enabled) then
                call accumulate_tracer_boundary_budget((tracer_xlo_stage1 + tracer_xlo_stage2 + 4.0d0*tracer_xlo_stage3) / 6.0d0, &
                                                       (tracer_xhi_stage1 + tracer_xhi_stage2 + 4.0d0*tracer_xhi_stage3) / 6.0d0, &
                                                       (tracer_ylo_stage1 + tracer_ylo_stage2 + 4.0d0*tracer_ylo_stage3) / 6.0d0, &
                                                       (tracer_yhi_stage1 + tracer_yhi_stage2 + 4.0d0*tracer_yhi_stage3) / 6.0d0)
            end if
            if (present(guard)) then
                if (.not. valid_state(guard, 'blend3')) return
            else
                call apply_conserved_floors(Mass, Momx, Momy, Energy, Bx, By, vol, gamma, N, N)
            end if
            accepted = .true.
        end subroutine rk_step
    end subroutine run_simulation


    subroutine finish_stage(solver, bx_lo, by_lo, field_loop_ct, xlo_change, xhi_change, ylo_change, yhi_change)
        logical, intent(in) :: field_loop_ct
        integer, intent(in) :: solver
        real(8), intent(inout) :: bx_lo(N), by_lo(N)
        real(8), intent(out) :: xlo_change, xhi_change, ylo_change, yhi_change
        real(8) :: mass_xlo(N), mass_ylo(N), flux_by_xlo(N), flux_bx_ylo(N)

        ! Use the same low-face Riemann solve for fluid, induction and tracer.
        ! The primitive fields and tracer fractions still hold the stage inputs.
        call apply_xlo_ylo_boundary_corrections(solver, mass_xlo, mass_ylo, flux_by_xlo, flux_bx_ylo)
        if (field_loop_ct) then
            call constrained_transport(b_x, b_y, flux_By_X, flux_Bx_Y, dx, dt, N, N, &
                                       bx_lo, by_lo, flux_by_xlo, flux_bx_ylo, &
                                       flux_Mass_X, flux_Mass_Y, vy*Bx-vx*By)
        else
            call constrained_transport(b_x, b_y, flux_By_X, flux_Bx_Y, dx, dt, N, N, &
                                       bx_lo, by_lo, flux_by_xlo, flux_bx_ylo)
        end if
        ! Complete both sides of the tracer balance before roundoff clipping.
        call apply_tracer_boundary_fluxes(dt, mass_xlo, mass_ylo, xlo_change, xhi_change, ylo_change, yhi_change)
        if (tracer_enabled) call update_tracer_state(dt)
    end subroutine finish_stage


    subroutine apply_xlo_ylo_boundary_corrections(solver, mass_xlo, mass_ylo, flux_by_xlo, flux_bx_ylo)
        integer, intent(in) :: solver
        real(8), intent(out) :: mass_xlo(N), mass_ylo(N), flux_by_xlo(N), flux_bx_ylo(N)

        mass_xlo = 0.0d0; mass_ylo = 0.0d0
        flux_by_xlo = 0.0d0; flux_bx_ylo = 0.0d0
        if (bc_xlo == BC_OUTFLOW) then
            block
                real(8) :: halfB2_1(N), en_1(N)
                halfB2_1 = 0.5d0*(Bx(1,:)**2 + By(1,:)**2)
                en_1 = (P(1,:) - halfB2_1)/(gamma - 1.0d0) &
                     + 0.5d0*rho(1,:)*(vx(1,:)**2 + vy(1,:)**2) + halfB2_1
                flux_by_xlo = vx(1,:)*By(1,:) - vy(1,:)*Bx(1,:)
                mass_xlo = rho(1,:)*vx(1,:)
                Mass(1,:)   = Mass(1,:)   + dt*dx * mass_xlo
                Momx(1,:)   = Momx(1,:)   + dt*dx * (rho(1,:)*vx(1,:)**2 &
                              + P(1,:) - Bx(1,:)**2)
                Momy(1,:)   = Momy(1,:)   + dt*dx * (rho(1,:)*vx(1,:)*vy(1,:) &
                              - Bx(1,:)*By(1,:))
                Energy(1,:) = Energy(1,:) + dt*dx * ((en_1 + P(1,:))*vx(1,:) &
                              - Bx(1,:)*(Bx(1,:)*vx(1,:) + By(1,:)*vy(1,:)))
            end block
        else if (bc_xlo == BC_FIXED .or. bc_xlo == BC_INFLOW) then
            block
                real(8) :: rho_L(1, N), rho_R(1, N), vx_L(1, N), vx_R(1, N), vy_L(1, N), vy_R(1, N)
                real(8) :: P_L(1, N), P_R(1, N), Bx_L(1, N), Bx_R(1, N), By_L(1, N), By_R(1, N)
                real(8) :: flux_mass(1, N), flux_momx(1, N), flux_momy(1, N), flux_energy(1, N), flux_by(1, N)

                rho_L(1, :) = rho_ambient(1, :)
                rho_R(1, :) = rho(1, :)
                vx_L(1, :) = vx_ambient(1, :)
                vx_R(1, :) = vx(1, :)
                vy_L(1, :) = vy_ambient(1, :)
                vy_R(1, :) = vy(1, :)
                P_L(1, :) = P_ambient(1, :)
                P_R(1, :) = P(1, :)
                Bx_L(1, :) = Bx_ambient(1, :)
                Bx_R(1, :) = Bx(1, :)
                By_L(1, :) = By_ambient(1, :)
                By_R(1, :) = By(1, :)

                call compute_fluxes_with_solver(solver, rho_L, rho_R, vx_L, vx_R, vy_L, vy_R, P_L, P_R, &
                                                Bx_L, Bx_R, By_L, By_R, gamma, 1, N, flux_mass, flux_momx, flux_momy, &
                                                flux_energy, flux_by)

                flux_by_xlo = flux_by(1, :)
                mass_xlo = flux_mass(1, :)
                Mass(1, :) = Mass(1, :) + dt * dx * mass_xlo
                Momx(1, :) = Momx(1, :) + dt * dx * flux_momx(1, :)
                Momy(1, :) = Momy(1, :) + dt * dx * flux_momy(1, :)
                Energy(1, :) = Energy(1, :) + dt * dx * flux_energy(1, :)
            end block
        end if

        if (bc_ylo == BC_OUTFLOW) then
            block
                real(8) :: halfB2_1(N), en_1(N)
                halfB2_1 = 0.5d0*(Bx(:,1)**2 + By(:,1)**2)
                en_1 = (P(:,1) - halfB2_1)/(gamma - 1.0d0) &
                     + 0.5d0*rho(:,1)*(vx(:,1)**2 + vy(:,1)**2) + halfB2_1
                flux_bx_ylo = vy(:,1)*Bx(:,1) - vx(:,1)*By(:,1)
                mass_ylo = rho(:,1)*vy(:,1)
                Mass(:,1)   = Mass(:,1)   + dt*dx * mass_ylo
                Momy(:,1)   = Momy(:,1)   + dt*dx * (rho(:,1)*vy(:,1)**2 &
                              + P(:,1) - By(:,1)**2)
                Momx(:,1)   = Momx(:,1)   + dt*dx * (rho(:,1)*vy(:,1)*vx(:,1) &
                              - By(:,1)*Bx(:,1))
                Energy(:,1) = Energy(:,1) + dt*dx * ((en_1 + P(:,1))*vy(:,1) &
                              - By(:,1)*(By(:,1)*vy(:,1) + Bx(:,1)*vx(:,1)))
            end block
        else if (bc_ylo == BC_FIXED .or. bc_ylo == BC_INFLOW) then
            block
                real(8) :: rho_L(N, 1), rho_R(N, 1), vx_L(N, 1), vx_R(N, 1), vy_L(N, 1), vy_R(N, 1)
                real(8) :: P_L(N, 1), P_R(N, 1), Bx_L(N, 1), Bx_R(N, 1), By_L(N, 1), By_R(N, 1)
                real(8) :: flux_mass(N, 1), flux_momy(N, 1), flux_momx(N, 1), flux_energy(N, 1), flux_bx(N, 1)

                rho_L(:, 1) = rho_ambient(:, 1)
                rho_R(:, 1) = rho(:, 1)
                vx_L(:, 1) = vy_ambient(:, 1)
                vx_R(:, 1) = vy(:, 1)
                vy_L(:, 1) = vx_ambient(:, 1)
                vy_R(:, 1) = vx(:, 1)
                P_L(:, 1) = P_ambient(:, 1)
                P_R(:, 1) = P(:, 1)
                Bx_L(:, 1) = By_ambient(:, 1)
                Bx_R(:, 1) = By(:, 1)
                By_L(:, 1) = Bx_ambient(:, 1)
                By_R(:, 1) = Bx(:, 1)

                call compute_fluxes_with_solver(solver, rho_L, rho_R, vx_L, vx_R, vy_L, vy_R, P_L, P_R, &
                                                Bx_L, Bx_R, By_L, By_R, gamma, N, 1, flux_mass, flux_momy, flux_momx, &
                                                flux_energy, flux_bx)

                flux_bx_ylo = flux_bx(:, 1)
                mass_ylo = flux_mass(:, 1)
                Mass(:, 1) = Mass(:, 1) + dt * dx * mass_ylo
                Momy(:, 1) = Momy(:, 1) + dt * dx * flux_momy(:, 1)
                Momx(:, 1) = Momx(:, 1) + dt * dx * flux_momx(:, 1)
                Energy(:, 1) = Energy(:, 1) + dt * dx * flux_energy(:, 1)
            end block
        end if
    end subroutine apply_xlo_ylo_boundary_corrections


    subroutine compute_stage_fluxes(plan, stage, first_order, field_loop_ct, floor_hit)
        type(hybrid_plan), intent(in) :: plan
        integer, intent(in) :: stage
        logical, intent(in) :: first_order, field_loop_ct
        logical, intent(out), optional :: floor_hit

        if (present(floor_hit)) floor_hit = .false.
        if (prescribed_bc_state_is_set) then
            call fill_ghost_cells(rho, rho_pad, f_ambient=rho_ambient)
            call fill_ghost_cells(vx,  vx_pad,  f_ambient=vx_ambient)
            call fill_ghost_cells(vy,  vy_pad,  f_ambient=vy_ambient)
            call fill_ghost_cells(P,   P_pad,   f_ambient=P_ambient)
            call fill_ghost_cells(Bx,  Bx_pad,  f_ambient=Bx_ambient)
            call fill_ghost_cells(By,  By_pad,  f_ambient=By_ambient)
        else
            call fill_ghost_cells(rho, rho_pad)
            call fill_ghost_cells(vx,  vx_pad)
            call fill_ghost_cells(vy,  vy_pad)
            call fill_ghost_cells(P,   P_pad)
            call fill_ghost_cells(Bx,  Bx_pad)
            call fill_ghost_cells(By,  By_pad)
        end if

        if (first_order) then
            rho_dx = 0.d0; rho_dy = 0.d0
            vx_dx  = 0.d0; vx_dy  = 0.d0
            vy_dx  = 0.d0; vy_dy  = 0.d0
            P_dx   = 0.d0; P_dy   = 0.d0
            Bx_dx  = 0.d0; Bx_dy  = 0.d0
            By_dx  = 0.d0; By_dy  = 0.d0
        else
            call compute_gradients(rho_pad, dx, N, N, rho_dx, rho_dy)
            call compute_gradients(vx_pad,  dx, N, N, vx_dx,  vx_dy)
            call compute_gradients(vy_pad,  dx, N, N, vy_dx,  vy_dy)
            call compute_gradients(P_pad,   dx, N, N, P_dx,   P_dy)
            call compute_gradients(Bx_pad,  dx, N, N, Bx_dx,  Bx_dy)
            call compute_gradients(By_pad,  dx, N, N, By_dx,  By_dy)

            if (useSlopeLimiting) then
                call apply_slope_limiter(rho_pad, dx, N, N, rho_dx, rho_dy)
                call apply_slope_limiter(vx_pad,  dx, N, N, vx_dx,  vx_dy)
                call apply_slope_limiter(vy_pad,  dx, N, N, vy_dx,  vy_dy)
                call apply_slope_limiter(P_pad,   dx, N, N, P_dx,   P_dy)
                call apply_slope_limiter(Bx_pad,  dx, N, N, Bx_dx,  Bx_dy)
                call apply_slope_limiter(By_pad,  dx, N, N, By_dx,  By_dy)
            end if
        end if

        if (prescribed_bc_state_is_set) then
            call reconstruction(rho, rho_dx, rho_dy, dx, N, N, rho_XL, rho_XR, rho_YL, rho_YR, .true.,  rho_ambient)
            call reconstruction(vx,  vx_dx,  vx_dy,  dx, N, N, vx_XL,  vx_XR,  vx_YL,  vx_YR,  .false., vx_ambient)
            call reconstruction(vy,  vy_dx,  vy_dy,  dx, N, N, vy_XL,  vy_XR,  vy_YL,  vy_YR,  .false., vy_ambient)
            call reconstruction(P,   P_dx,   P_dy,   dx, N, N, P_XL,   P_XR,   P_YL,   P_YR,   .true.,  P_ambient)
            call reconstruction(Bx,  Bx_dx,  Bx_dy,  dx, N, N, Bx_XL,  Bx_XR,  Bx_YL,  Bx_YR,  .false., Bx_ambient)
            call reconstruction(By,  By_dx,  By_dy,  dx, N, N, By_XL,  By_XR,  By_YL,  By_YR,  .false., By_ambient)
        else
            call reconstruction(rho, rho_dx, rho_dy, dx, N, N, rho_XL, rho_XR, rho_YL, rho_YR, .true., floor_hit=floor_hit)
            call reconstruction(vx,  vx_dx,  vx_dy,  dx, N, N, vx_XL,  vx_XR,  vx_YL,  vx_YR,  .false.)
            call reconstruction(vy,  vy_dx,  vy_dy,  dx, N, N, vy_XL,  vy_XR,  vy_YL,  vy_YR,  .false.)
            call reconstruction(P,   P_dx,   P_dy,   dx, N, N, P_XL,   P_XR,   P_YL,   P_YR,   .true., floor_hit=floor_hit)
            call reconstruction(Bx,  Bx_dx,  Bx_dy,  dx, N, N, Bx_XL,  Bx_XR,  Bx_YL,  Bx_YR,  .false.)
            call reconstruction(By,  By_dx,  By_dy,  dx, N, N, By_XL,  By_XR,  By_YL,  By_YR,  .false.)
        end if

        if (present(floor_hit)) then
            if (floor_hit) return
        end if
        call thermal_pressure_check(N, N,   &
            P_XL,  P_XR,  P_YL,  P_YR,      &
            Bx_XL, Bx_XR, Bx_YL, Bx_YR,     &
            By_XL, By_XR, By_YL, By_YR,     &
            rho_XL, rho_XR, rho_YL, rho_YR, &
            vx_XL,  vx_XR,  vx_YL,  vx_YR,  &
            vy_XL,  vy_XR,  vy_YL,  vy_YR,  &
            rho, vx, vy, P, Bx, By)

        if (field_loop_ct) then
            ! CT stores one normal B per face. Reconstructing it independently
            ! from each cell can feed magnetic energy into a translating loop
            ! even while div(B) stays small. Match both states after fallback,
            ! changing total pressure only by the change in magnetic pressure.
            call match_normal(b_x, Bx_XL, By_XL, P_XL, floor_hit)
            call match_normal(b_x, Bx_XR, By_XR, P_XR, floor_hit)
            call match_normal(b_y, By_YL, Bx_YL, P_YL, floor_hit)
            call match_normal(b_y, By_YR, Bx_YR, P_YR, floor_hit)
            if (floor_hit) return
        end if

        call face_fluxes(plan, stage, 1, rho_XL, rho_XR, vx_XL, vx_XR, vy_XL, vy_XR, P_XL, P_XR, &
                            Bx_XL, Bx_XR, By_XL, By_XR, flux_Mass_X,   &
                            flux_Momx_X, flux_Momy_X, flux_Energy_X, flux_By_X)

        call face_fluxes(plan, stage, 2, rho_YL, rho_YR, vy_YL, vy_YR, vx_YL, vx_YR, P_YL, P_YR, &
                            By_YL, By_YR, Bx_YL, Bx_YR, flux_Mass_Y,   &
                            flux_Momy_Y, flux_Momx_Y, flux_Energy_Y, flux_Bx_Y)
        if (tracer_enabled) call compute_tracer_stage_fluxes(flux_Mass_X, flux_Mass_Y)
    end subroutine compute_stage_fluxes

    subroutine match_normal(face, bn, bt, pt, floor_hit)
        real(8), intent(in) :: face(N,N), bt(N,N)
        real(8), intent(inout) :: bn(N,N), pt(N,N)
        logical, intent(inout) :: floor_hit
        real(8) :: thermal, magnetic
        integer :: i, j

        do j = 1, N
            do i = 1, N
                magnetic = 0.5d0 * (face(i,j)**2 + bt(i,j)**2)
                if (bn(i,j) /= face(i,j)) then
                    thermal = pt(i,j) - 0.5d0 * (bn(i,j)**2 + bt(i,j)**2)
                    pt(i,j) = thermal + magnetic
                    bn(i,j) = face(i,j)
                end if
                thermal = pt(i,j) - magnetic
                if (.not. ieee_is_finite(thermal) .or. thermal < P_floor) floor_hit = .true.
            end do
        end do
    end subroutine match_normal

end module mhd_driver
