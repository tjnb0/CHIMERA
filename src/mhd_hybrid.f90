! Optional coupling at two locations: one proposal per complete step, or
! one shared flux per face at each SSP-RK3 stage. No selection policy here.
module mhd_hybrid
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use mhd_config
    use mhd_init, only: Mass, Momx, Momy, Energy, b_x, b_y, gamma, dx, vol, divB
    use mhd_field_ops, only: compute_divB, average_face_to_cell_B
    use mhd_flux, only: compute_fluxes_with_solver
    use mhd_tracer, only: tracer_enabled
    implicit none
    private
    public :: hybrid_plan, hybrid_stats, choose_step, prepare_step, face_fluxes

    abstract interface
        ! Last index of faces is (rho,vn,vt,Ptotal,Bn,Bt) for left then right.
        ! Supply (mass,normal momentum,tangential momentum,energy,Bt) per face.
        subroutine flux_provider(stage, axis, faces, weight, flux)
            integer, intent(in) :: stage, axis
            real(8), intent(in) :: faces(:,:,:), weight(:,:)
            real(8), intent(out) :: flux(:,:,:)
        end subroutine
    end interface

    type hybrid_plan
        integer :: base = riemann_solver, alternate = riemann_solver
        real(8), allocatable :: weights(:,:,:)   ! (N,N,2), high x and y faces
        real(8), allocatable :: proposal(:,:,:)  ! (N,N,6), integrated U and high B
        procedure(flux_provider), pointer, nopass :: provider => null()
        logical :: cancel = .false.
    end type

    type hybrid_stats
        integer :: steps = 0, accepted = 0, rejected = 0
    end type

    abstract interface
        ! Read the current mhd_init fields at t, after dt clipping. Write only plan.
        subroutine choose_step(step, plan)
            import hybrid_plan
            integer, intent(in) :: step
            type(hybrid_plan), intent(out) :: plan
        end subroutine
    end interface

contains

    subroutine prepare_step(plan, report, replaced)
        type(hybrid_plan), intent(in) :: plan
        type(hybrid_stats), intent(inout) :: report
        logical, intent(out) :: replaced

        replaced = .false.
        if (.not. valid_solver(plan%base)) error stop "invalid base solver"
        if (associated(plan%provider) .and. .not. allocated(plan%weights)) error stop "provider needs face weights"
        if (allocated(plan%weights)) then
            if (allocated(plan%proposal)) error stop "choose either face fluxes or a complete step"
            if (.not. valid_solver(plan%alternate)) error stop "invalid alternate solver"
            associate (w => plan%weights)
                if (any(shape(w) /= [N,N,2]) .or. any(lbound(w) /= 1)) error stop "invalid face weight shape"
                if (.not. all(ieee_is_finite(w))) error stop "nonfinite face weight"
                if (any(w < 0.d0 .or. w > 1.d0)) error stop "face weights outside [0,1]"
                if (bc_xhi /= BC_PERIODIC .and. any(w(N,:,1) /= 0.d0)) error stop "open x face needs base flux"
                if (bc_yhi /= BC_PERIODIC .and. any(w(:,N,2) /= 0.d0)) error stop "open y face needs base flux"
            end associate
        end if
        if (.not. allocated(plan%proposal)) return
        if (tracer_enabled .or. any([bc_xlo,bc_xhi,bc_ylo,bc_yhi] /= BC_PERIODIC)) &
            error stop "complete step proposals require periodic boundaries and no tracer"
        if (any(shape(plan%proposal) /= [N,N,6]) .or. any(lbound(plan%proposal) /= 1)) &
            error stop "invalid complete step shape"
        ! Never write a partial state. On rejection the base solver starts from u^n.
        if (.not. admissible(plan%proposal)) then
            report%rejected = report%rejected + 1
            return
        end if
        associate (u => plan%proposal)
            Mass = u(:,:,1); Momx = u(:,:,2); Momy = u(:,:,3); Energy = u(:,:,4)
            b_x = u(:,:,5); b_y = u(:,:,6)
        end associate
        replaced = .true.
        report%accepted = report%accepted + 1
    end subroutine

    logical function valid_solver(id)
        integer, intent(in) :: id
        valid_solver = any(id == [RIEMANN_RUSANOV,RIEMANN_HLLE,RIEMANN_HLLD])
    end function

    ! Basic periodic admissibility, before primitive recovery can mask bad pressure.
    ! The tolerances below are numerical guards in code units.
    logical function admissible(u)
        real(8), intent(in) :: u(N,N,6)
        real(8), allocatable :: cx(:,:), cy(:,:), work(:,:)
        real(8), parameter :: tol = 1.d-10
        admissible = .false.
        if (.not. all(ieee_is_finite(u))) return
        if (any(u(:,:,1) < vol*rho_floor)) return
        if (.not. balanced(Mass,1) .or. .not. balanced(Momx,2) .or. .not. balanced(Momy,3) .or. &
            .not. balanced(Energy,4) .or. .not. balanced(b_x,5) .or. .not. balanced(b_y,6)) return

        allocate(cx(N,N), cy(N,N), work(N,N))
        call average_face_to_cell_B(u(:,:,5), u(:,:,6), N, N, cx, cy)
        work = 0.5d0*((u(:,:,2)**2 + u(:,:,3)**2)/(u(:,:,1)*vol) + cx**2 + cy**2)
        if (.not. all(ieee_is_finite(work))) return
        if (.not. all((gamma-1.d0)*(u(:,:,4)/vol-work) >= max(P_floor, e_floor_frac*work))) return
        call compute_divB(u(:,:,5), u(:,:,6), dx, N, N, work)
        admissible = all(abs(work-divB) <= tol)
    contains
        logical function balanced(old, k)
            real(8), intent(in) :: old(:,:)
            integer, intent(in) :: k
            balanced = abs(sum(u(:,:,k)-old)) <= tol*max(1.d0,sum(abs(old)))
        end function
    end function

    ! Called in the normal/tangential coordinate frame for both directions.
    subroutine face_fluxes(plan, stage, axis, rl, rr, ul, ur, vl, vr, pl, pr, bl, br, cl, cr, fm, fn, ft, fe, fb)
        type(hybrid_plan), intent(in) :: plan
        integer, intent(in) :: stage, axis
        real(8), intent(inout) :: rl(N,N), rr(N,N), pl(N,N), pr(N,N)
        real(8), intent(in) :: ul(N,N), ur(N,N), vl(N,N), vr(N,N), bl(N,N), br(N,N), cl(N,N), cr(N,N)
        real(8), intent(out) :: fm(N,N), fn(N,N), ft(N,N), fe(N,N), fb(N,N)
        real(8), allocatable :: alt(:,:,:), faces(:,:,:)
        logical :: mixed, need_base

        mixed = allocated(plan%weights)
        if (mixed) mixed = any(plan%weights(:,:,axis) > 0.d0)
        need_base = .true.
        if (mixed) need_base = any(plan%weights(:,:,axis) < 1.d0)
        if (need_base) call compute_fluxes_with_solver(plan%base, rl,rr,ul,ur,vl,vr,pl,pr,bl,br,cl,cr, &
                                                       gamma,N,N, fm,fn,ft,fe,fb)
        if (.not. mixed) return

        allocate(alt(N,N,5))
        associate (w => plan%weights(:,:,axis))
            if (associated(plan%provider)) then
                allocate(faces(N,N,12))
                faces(:,:,1) = rl; faces(:,:,2) = ul; faces(:,:,3) = vl
                faces(:,:,4) = pl; faces(:,:,5) = bl; faces(:,:,6) = cl
                faces(:,:,7) = rr; faces(:,:,8) = ur; faces(:,:,9) = vr
                faces(:,:,10) = pr; faces(:,:,11) = br; faces(:,:,12) = cr
                call plan%provider(stage, axis, faces, w, alt)
            else
                call compute_fluxes_with_solver(plan%alternate, rl,rr,ul,ur,vl,vr,pl,pr,bl,br,cl,cr, gamma,N,N, &
                                                 alt(:,:,1),alt(:,:,2),alt(:,:,3),alt(:,:,4),alt(:,:,5))
            end if
            call blend(fm,1)
            call blend(fn,2)
            call blend(ft,3)
            call blend(fe,4)
            call blend(fb,5)
        end associate
    contains
        subroutine blend(f, k)
            real(8), intent(inout) :: f(N,N)
            integer, intent(in) :: k
            associate (w => plan%weights(:,:,axis), a => alt(:,:,k))
                if (any(w > 0.d0 .and. .not. ieee_is_finite(a))) error stop "nonfinite selected flux"
                ! Endpoints must not depend on the unused method, even via 0*NaN.
                where (w == 1.d0)
                    f = a
                elsewhere (w > 0.d0)
                    f = (1.d0-w)*f + w*a
                end where
            end associate
        end subroutine
    end subroutine
end module mhd_hybrid
