module mhd_tracer
    use mhd_config
    use mhd_init, only: N, Nsnap_max, dx, vol, problem_type, rho, Mass, vx, vy, &
                        wind_density_contrast, wind_ambient_rho
    use mhd_bc, only: fill_ghost_cells
    use mhd_derivatives, only: compute_gradients, apply_slope_limiter, reconstruction
    use mhd_flux, only: update_conserved

    implicit none
    private

    logical, public :: tracer_enabled = .false.
    logical, public :: tracer_bc_state_is_set = .false.
    real(8), public :: cme_inflow_fraction = 0.0d0
    real(8), parameter, public :: tracer_roundoff_tol = 1.0d-12

    real(8), public :: tracer_preclip_min = 0.0d0
    real(8), public :: tracer_preclip_max = 0.0d0
    real(8), public :: tracer_postclip_min = 0.0d0
    real(8), public :: tracer_postclip_max = 0.0d0
    real(8), public :: tracer_mass_correction = 0.0d0
    real(8), public :: tracer_boundary_net_change = 0.0d0
    real(8), public :: tracer_boundary_xlo_change = 0.0d0
    real(8), public :: tracer_boundary_xhi_change = 0.0d0
    real(8), public :: tracer_boundary_ylo_change = 0.0d0
    real(8), public :: tracer_boundary_yhi_change = 0.0d0

    real(8), allocatable, public :: Q_cme(:,:)                ! cell-integrated tracer mass = rho*C*vol
    real(8), allocatable, public :: cme_fraction(:,:)         ! cell-centred mass fraction C_cme
    real(8), allocatable, public :: cme_fraction_all(:,:,:)   ! output snapshots
    real(8), allocatable, public :: tracer_boundary_net_all(:)
    real(8), allocatable, public :: tracer_boundary_xlo_all(:)
    real(8), allocatable, public :: tracer_boundary_xhi_all(:)
    real(8), allocatable, public :: tracer_boundary_ylo_all(:)
    real(8), allocatable, public :: tracer_boundary_yhi_all(:)

    real(8), allocatable, public :: flux_Q_cme_X(:,:), flux_Q_cme_Y(:,:)

    real(8), allocatable :: cme_pad(:,:)
    real(8), allocatable :: cme_dx(:,:), cme_dy(:,:)
    real(8), allocatable :: cme_XL(:,:), cme_XR(:,:)
    real(8), allocatable :: cme_YL(:,:), cme_YR(:,:)
    real(8), allocatable :: cme_fraction_ambient(:,:)

    logical :: tracer_diag_initialized = .false.

    public :: initialize_tracer_storage
    public :: release_tracer_storage
    public :: initialize_problem_tracer
    public :: reset_tracer_diagnostics
    public :: clear_prescribed_tracer_state
    public :: set_uniform_prescribed_tracer_fraction
    public :: sync_tracer_conserved_from_fraction
    public :: sync_cell_cme_fraction_from_conserved
    public :: compute_tracer_stage_fluxes
    public :: compute_tracer_fluxes_from_mass_flux
    public :: compute_tracer_boundary_budget
    public :: accumulate_tracer_boundary_budget
    public :: update_tracer_state
    public :: blend_tracer_state
    public :: clip_tracer_roundoff_local
    public :: apply_tracer_xlo_ylo_boundary_corrections
    public :: record_tracer_snapshot

contains

    subroutine initialize_tracer_storage()
        if (.not. allocated(Q_cme)) allocate(Q_cme(N, N))
        if (.not. allocated(cme_fraction)) allocate(cme_fraction(N, N))
        if (.not. allocated(cme_pad)) allocate(cme_pad(N+2, N+2))
        if (.not. allocated(cme_dx)) allocate(cme_dx(N, N), cme_dy(N, N))
        if (.not. allocated(cme_XL)) allocate(cme_XL(N, N), cme_XR(N, N))
        if (.not. allocated(cme_YL)) allocate(cme_YL(N, N), cme_YR(N, N))
        if (.not. allocated(flux_Q_cme_X)) allocate(flux_Q_cme_X(N, N), flux_Q_cme_Y(N, N))
        if (.not. allocated(cme_fraction_ambient)) allocate(cme_fraction_ambient(N, N))
        if (.not. allocated(cme_fraction_all)) allocate(cme_fraction_all(Nsnap_max, N, N))
        if (.not. allocated(tracer_boundary_net_all)) allocate(tracer_boundary_net_all(Nsnap_max))
        if (.not. allocated(tracer_boundary_xlo_all)) allocate(tracer_boundary_xlo_all(Nsnap_max))
        if (.not. allocated(tracer_boundary_xhi_all)) allocate(tracer_boundary_xhi_all(Nsnap_max))
        if (.not. allocated(tracer_boundary_ylo_all)) allocate(tracer_boundary_ylo_all(Nsnap_max))
        if (.not. allocated(tracer_boundary_yhi_all)) allocate(tracer_boundary_yhi_all(Nsnap_max))

        Q_cme = 0.0d0
        cme_fraction = 0.0d0
        cme_pad = 0.0d0
        cme_dx = 0.0d0
        cme_dy = 0.0d0
        cme_XL = 0.0d0
        cme_XR = 0.0d0
        cme_YL = 0.0d0
        cme_YR = 0.0d0
        flux_Q_cme_X = 0.0d0
        flux_Q_cme_Y = 0.0d0
        cme_fraction_ambient = 0.0d0
        cme_fraction_all = 0.0d0
        tracer_boundary_net_all = 0.0d0
        tracer_boundary_xlo_all = 0.0d0
        tracer_boundary_xhi_all = 0.0d0
        tracer_boundary_ylo_all = 0.0d0
        tracer_boundary_yhi_all = 0.0d0

        call clear_prescribed_tracer_state()
        call reset_tracer_diagnostics()
    end subroutine initialize_tracer_storage


    subroutine release_tracer_storage()
        if (allocated(Q_cme)) deallocate(Q_cme)
        if (allocated(cme_fraction)) deallocate(cme_fraction)
        if (allocated(cme_fraction_all)) deallocate(cme_fraction_all)
        if (allocated(tracer_boundary_net_all)) deallocate(tracer_boundary_net_all)
        if (allocated(tracer_boundary_xlo_all)) deallocate(tracer_boundary_xlo_all)
        if (allocated(tracer_boundary_xhi_all)) deallocate(tracer_boundary_xhi_all)
        if (allocated(tracer_boundary_ylo_all)) deallocate(tracer_boundary_ylo_all)
        if (allocated(tracer_boundary_yhi_all)) deallocate(tracer_boundary_yhi_all)
        if (allocated(flux_Q_cme_X)) deallocate(flux_Q_cme_X)
        if (allocated(flux_Q_cme_Y)) deallocate(flux_Q_cme_Y)
        if (allocated(cme_pad)) deallocate(cme_pad)
        if (allocated(cme_dx)) deallocate(cme_dx)
        if (allocated(cme_dy)) deallocate(cme_dy)
        if (allocated(cme_XL)) deallocate(cme_XL)
        if (allocated(cme_XR)) deallocate(cme_XR)
        if (allocated(cme_YL)) deallocate(cme_YL)
        if (allocated(cme_YR)) deallocate(cme_YR)
        if (allocated(cme_fraction_ambient)) deallocate(cme_fraction_ambient)
    end subroutine release_tracer_storage


    subroutine reset_tracer_diagnostics()
        tracer_preclip_min = 0.0d0
        tracer_preclip_max = 0.0d0
        tracer_postclip_min = 0.0d0
        tracer_postclip_max = 0.0d0
        tracer_mass_correction = 0.0d0
        tracer_boundary_net_change = 0.0d0
        tracer_boundary_xlo_change = 0.0d0
        tracer_boundary_xhi_change = 0.0d0
        tracer_boundary_ylo_change = 0.0d0
        tracer_boundary_yhi_change = 0.0d0
        if (allocated(tracer_boundary_net_all)) tracer_boundary_net_all = 0.0d0
        if (allocated(tracer_boundary_xlo_all)) tracer_boundary_xlo_all = 0.0d0
        if (allocated(tracer_boundary_xhi_all)) tracer_boundary_xhi_all = 0.0d0
        if (allocated(tracer_boundary_ylo_all)) tracer_boundary_ylo_all = 0.0d0
        if (allocated(tracer_boundary_yhi_all)) tracer_boundary_yhi_all = 0.0d0
        tracer_diag_initialized = .false.
    end subroutine reset_tracer_diagnostics


    subroutine clear_prescribed_tracer_state()
        tracer_bc_state_is_set = .false.
        cme_inflow_fraction = 0.0d0
        if (allocated(cme_fraction_ambient)) cme_fraction_ambient = 0.0d0
    end subroutine clear_prescribed_tracer_state


    subroutine set_uniform_prescribed_tracer_fraction(c_in)
        real(8), intent(in) :: c_in

        if (allocated(cme_fraction_ambient)) cme_fraction_ambient = c_in
        cme_inflow_fraction = c_in
        tracer_bc_state_is_set = .true.
    end subroutine set_uniform_prescribed_tracer_fraction


    subroutine initialize_problem_tracer()
        real(8) :: rho_cloud
        real(8) :: blend(N, N), rho_cme_local(N, N)

        tracer_enabled = .false.
        Q_cme = 0.0d0
        cme_fraction = 0.0d0
        cme_fraction_all = 0.0d0
        flux_Q_cme_X = 0.0d0
        flux_Q_cme_Y = 0.0d0
        call clear_prescribed_tracer_state()
        call reset_tracer_diagnostics()

        select case (problem_type)
        case (6)
            tracer_enabled = .true.
            rho_cloud = wind_density_contrast * wind_ambient_rho
            if (abs(rho_cloud - wind_ambient_rho) > 1.0d-14) then
                blend = (rho - wind_ambient_rho) / (rho_cloud - wind_ambient_rho)
                blend = min(1.0d0, max(0.0d0, blend))
            else
                blend = 0.0d0
            end if
            rho_cme_local = blend * rho_cloud
            where (rho > rho_floor)
                cme_fraction = rho_cme_local / rho
            elsewhere
                cme_fraction = 0.0d0
            end where
            call set_uniform_prescribed_tracer_fraction(0.0d0)
        case default
            tracer_enabled = .false.
            cme_fraction = 0.0d0
        end select
    end subroutine initialize_problem_tracer


    subroutine sync_tracer_conserved_from_fraction()
        if (tracer_enabled) then
            Q_cme = Mass * cme_fraction
            call update_diag_from_fraction(cme_fraction)
        else
            Q_cme = 0.0d0
            cme_fraction = 0.0d0
            call reset_tracer_diagnostics()
        end if
    end subroutine sync_tracer_conserved_from_fraction


    subroutine sync_cell_cme_fraction_from_conserved()
        real(8) :: mass_safe(N, N)

        if (.not. tracer_enabled) then
            cme_fraction = 0.0d0
            return
        end if

        mass_safe = max(Mass, rho_floor * vol)
        cme_fraction = Q_cme / mass_safe
    end subroutine sync_cell_cme_fraction_from_conserved


    subroutine compute_tracer_stage_fluxes(flux_mass_x, flux_mass_y)
        real(8), intent(in) :: flux_mass_x(N, N), flux_mass_y(N, N)

        if (.not. tracer_enabled) then
            flux_Q_cme_X = 0.0d0
            flux_Q_cme_Y = 0.0d0
            return
        end if

        call sync_cell_cme_fraction_from_conserved()

        if (tracer_bc_state_is_set) then
            call fill_ghost_cells(cme_fraction, cme_pad, f_ambient=cme_fraction_ambient)
        else
            call fill_ghost_cells(cme_fraction, cme_pad)
        end if

        call compute_gradients(cme_pad, dx, N, N, cme_dx, cme_dy)
        if (useSlopeLimiting) then
            call apply_slope_limiter(cme_pad, dx, N, N, cme_dx, cme_dy)
        end if

        if (tracer_bc_state_is_set) then
            call reconstruction(cme_fraction, cme_dx, cme_dy, dx, N, N, cme_XL, cme_XR, cme_YL, cme_YR, &
                                .false., cme_fraction_ambient)
        else
            call reconstruction(cme_fraction, cme_dx, cme_dy, dx, N, N, cme_XL, cme_XR, cme_YL, cme_YR, &
                                .false.)
        end if

        call compute_tracer_fluxes_from_mass_flux(flux_mass_x, flux_mass_y, cme_XL, cme_XR, cme_YL, cme_YR, &
                                                  flux_Q_cme_X, flux_Q_cme_Y)
    end subroutine compute_tracer_stage_fluxes


    subroutine compute_tracer_fluxes_from_mass_flux(flux_mass_x, flux_mass_y, c_xl, c_xr, c_yl, c_yr, &
                                                    flux_q_x, flux_q_y)
        real(8), intent(in) :: flux_mass_x(:, :), flux_mass_y(:, :)
        real(8), intent(in) :: c_xl(:, :), c_xr(:, :), c_yl(:, :), c_yr(:, :)
        real(8), intent(out) :: flux_q_x(size(flux_mass_x, 1), size(flux_mass_x, 2))
        real(8), intent(out) :: flux_q_y(size(flux_mass_y, 1), size(flux_mass_y, 2))

        flux_q_x = 0.5d0 * flux_mass_x * (c_xl + c_xr)
        where (flux_mass_x > 0.0d0) flux_q_x = flux_mass_x * c_xl
        where (flux_mass_x < 0.0d0) flux_q_x = flux_mass_x * c_xr

        flux_q_y = 0.5d0 * flux_mass_y * (c_yl + c_yr)
        where (flux_mass_y > 0.0d0) flux_q_y = flux_mass_y * c_yl
        where (flux_mass_y < 0.0d0) flux_q_y = flux_mass_y * c_yr
    end subroutine compute_tracer_fluxes_from_mass_flux


    subroutine compute_tracer_boundary_budget(dt_stage, xlo_change, xhi_change, ylo_change, yhi_change)
        real(8), intent(in) :: dt_stage
        real(8), intent(out) :: xlo_change, xhi_change, ylo_change, yhi_change

        xlo_change = 0.0d0
        xhi_change = 0.0d0
        ylo_change = 0.0d0
        yhi_change = 0.0d0

        if (.not. tracer_enabled) return

        if (bc_xlo == BC_OUTFLOW) then
            xlo_change = dt_stage * dx * sum(rho(1, 1:N) * cme_fraction(1, 1:N) * vx(1, 1:N))
        end if

        if (bc_xhi /= BC_PERIODIC) then
            xhi_change = -dt_stage * dx * sum(flux_Q_cme_X(N, 1:N))
        end if

        if (bc_ylo == BC_OUTFLOW) then
            ylo_change = dt_stage * dx * sum(rho(1:N, 1) * cme_fraction(1:N, 1) * vy(1:N, 1))
        end if

        if (bc_yhi /= BC_PERIODIC) then
            yhi_change = -dt_stage * dx * sum(flux_Q_cme_Y(1:N, N))
        end if
    end subroutine compute_tracer_boundary_budget


    subroutine accumulate_tracer_boundary_budget(xlo_change, xhi_change, ylo_change, yhi_change)
        real(8), intent(in) :: xlo_change, xhi_change, ylo_change, yhi_change

        if (.not. tracer_enabled) return

        tracer_boundary_xlo_change = tracer_boundary_xlo_change + xlo_change
        tracer_boundary_xhi_change = tracer_boundary_xhi_change + xhi_change
        tracer_boundary_ylo_change = tracer_boundary_ylo_change + ylo_change
        tracer_boundary_yhi_change = tracer_boundary_yhi_change + yhi_change
        tracer_boundary_net_change = tracer_boundary_net_change + xlo_change + xhi_change + ylo_change + yhi_change
    end subroutine accumulate_tracer_boundary_budget


    subroutine update_tracer_state(dt_stage)
        real(8), intent(in) :: dt_stage

        if (.not. tracer_enabled) return

        call update_conserved(Q_cme, flux_Q_cme_X, flux_Q_cme_Y, dx, dt_stage, N, N)
        call apply_tracer_roundoff_clipping()
    end subroutine update_tracer_state


    subroutine apply_tracer_xlo_ylo_boundary_corrections(dt_stage)
        real(8), intent(in) :: dt_stage

        if (.not. tracer_enabled) return

        if (bc_xlo == BC_OUTFLOW) then
            Q_cme(1, 1:N) = Q_cme(1, 1:N) + dt_stage * dx * rho(1, 1:N) * cme_fraction(1, 1:N) * vx(1, 1:N)
        end if

        if (bc_ylo == BC_OUTFLOW) then
            Q_cme(1:N, 1) = Q_cme(1:N, 1) + dt_stage * dx * rho(1:N, 1) * cme_fraction(1:N, 1) * vy(1:N, 1)
        end if

        call apply_tracer_roundoff_clipping()
    end subroutine apply_tracer_xlo_ylo_boundary_corrections


    subroutine blend_tracer_state(Q_ref, coeff_ref, coeff_trial)
        real(8), intent(in) :: Q_ref(N, N)
        real(8), intent(in) :: coeff_ref, coeff_trial

        if (.not. tracer_enabled) return

        Q_cme = coeff_ref * Q_ref + coeff_trial * Q_cme
        call apply_tracer_roundoff_clipping()
    end subroutine blend_tracer_state


    subroutine apply_tracer_roundoff_clipping()
        real(8) :: pre_min, pre_max, post_min, post_max, delta_mass

        if (.not. tracer_enabled) return

        call clip_tracer_roundoff_local(Q_cme, Mass, vol, pre_min, pre_max, post_min, post_max, delta_mass)

        if (.not. tracer_diag_initialized) then
            tracer_preclip_min = pre_min
            tracer_preclip_max = pre_max
            tracer_postclip_min = post_min
            tracer_postclip_max = post_max
            tracer_diag_initialized = .true.
        else
            tracer_preclip_min = min(tracer_preclip_min, pre_min)
            tracer_preclip_max = max(tracer_preclip_max, pre_max)
            tracer_postclip_min = min(tracer_postclip_min, post_min)
            tracer_postclip_max = max(tracer_postclip_max, post_max)
        end if
        tracer_mass_correction = tracer_mass_correction + delta_mass
    end subroutine apply_tracer_roundoff_clipping


    subroutine clip_tracer_roundoff_local(Q_field, Mass_field, vol_local, pre_min, pre_max, post_min, post_max, &
                                          delta_mass)
        real(8), intent(inout) :: Q_field(:, :)
        real(8), intent(in) :: Mass_field(:, :)
        real(8), intent(in) :: vol_local
        real(8), intent(out) :: pre_min, pre_max, post_min, post_max, delta_mass

        integer :: ix, iy
        real(8) :: mass_safe, c_pre, c_post, q_before

        pre_min = huge(1.0d0)
        pre_max = -huge(1.0d0)
        post_min = huge(1.0d0)
        post_max = -huge(1.0d0)
        delta_mass = 0.0d0

        do iy = 1, size(Q_field, 2)
            do ix = 1, size(Q_field, 1)
                mass_safe = max(Mass_field(ix, iy), rho_floor * vol_local)
                q_before = Q_field(ix, iy)
                c_pre = q_before / mass_safe
                pre_min = min(pre_min, c_pre)
                pre_max = max(pre_max, c_pre)

                if (c_pre < 0.0d0 .and. c_pre >= -tracer_roundoff_tol) Q_field(ix, iy) = 0.0d0
                if (c_pre > 1.0d0 .and. c_pre <= 1.0d0 + tracer_roundoff_tol) Q_field(ix, iy) = mass_safe

                delta_mass = delta_mass + (Q_field(ix, iy) - q_before)
                c_post = Q_field(ix, iy) / mass_safe
                post_min = min(post_min, c_post)
                post_max = max(post_max, c_post)
            end do
        end do
    end subroutine clip_tracer_roundoff_local


    subroutine update_diag_from_fraction(c_field)
        real(8), intent(in) :: c_field(:, :)
        real(8) :: c_min, c_max

        c_min = minval(c_field)
        c_max = maxval(c_field)

        if (.not. tracer_diag_initialized) then
            tracer_preclip_min = c_min
            tracer_preclip_max = c_max
            tracer_postclip_min = c_min
            tracer_postclip_max = c_max
            tracer_diag_initialized = .true.
        else
            tracer_preclip_min = min(tracer_preclip_min, c_min)
            tracer_preclip_max = max(tracer_preclip_max, c_max)
            tracer_postclip_min = min(tracer_postclip_min, c_min)
            tracer_postclip_max = max(tracer_postclip_max, c_max)
        end if
    end subroutine update_diag_from_fraction


    subroutine record_tracer_snapshot(i_snap)
        integer, intent(in) :: i_snap

        if (.not. tracer_enabled) return

        call sync_cell_cme_fraction_from_conserved()
        cme_fraction_all(i_snap, :, :) = cme_fraction
        tracer_boundary_net_all(i_snap) = tracer_boundary_net_change
        tracer_boundary_xlo_all(i_snap) = tracer_boundary_xlo_change
        tracer_boundary_xhi_all(i_snap) = tracer_boundary_xhi_change
        tracer_boundary_ylo_all(i_snap) = tracer_boundary_ylo_change
        tracer_boundary_yhi_all(i_snap) = tracer_boundary_yhi_change
        call update_diag_from_fraction(cme_fraction)
    end subroutine record_tracer_snapshot

end module mhd_tracer
