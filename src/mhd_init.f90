module mhd_init
    use mhd_config
    use mhd_field_ops
    use, intrinsic :: ieee_arithmetic, only: ieee_positive_inf, ieee_value

    !----------------------------------------------------------------------------
    ! Purpose: Declare and allocate all variables (mesh, time, fluid, field, etc)
    !          One subroutine allocate all the arrays and set up the square grid
    !----------------------------------------------------------------------------

    implicit none

    ! Mesh and time variables (mesh, coords, time steps, etc.)
    integer :: outputCount                           ! Counter for the # of outputs written
    integer :: timeStampCount                        ! Counter for time stamp outputs
    integer :: i, j, io                              ! Loop indices and I/O number
    real(8) :: dx                                    ! Grid cell size (unif. in x and y)
    real(8) :: vol                                   ! Cell volume (dx * dx for 2D)
    real(8) :: t                                     ! Current simulation time
    real(8) :: dt                                    ! Current time step size
    real(8) :: gamma                                 ! Ratio of specific heats for ideal MHD
    real(8) :: domain_min = default_domain_min       ! Square-domain lower bound in x and y
    real(8) :: domain_max = default_domain_max       ! Square-domain upper bound in x and y
    real(8) :: domain_length = default_domain_max - default_domain_min
    real(8), allocatable :: xlin(:)                  ! Cell-centered x-coordinates 
    real(8), allocatable :: xlin_node(:)             ! Node-centered x-coordinates
    real(8), allocatable :: X(:,:), Y(:,:)           ! Cell-centered grid coordinates

    ! Final output storage
    integer :: Nsnap_max = int(default_tEnd / tOut) + 2
    integer :: Nsnap
    real(8), allocatable :: rho_all(:,:,:), P_all(:,:,:)
    real(8), allocatable :: Bx_all(:,:,:), By_all(:,:,:)
    real(8), allocatable :: Vx_all(:,:,:), Vy_all(:,:,:)
    real(8), allocatable :: time_all(:)
    real(8) :: gamma_actual, beta_actual, M_s_actual    
    character(len=64) :: wind_case_name = "not_applicable"
    character(len=64) :: wind_case_argument = ""
    logical :: wind_case_argument_is_explicit = .false.
    logical :: wind_case_metadata_active = .false.
    logical :: wind_pressure_equilibrium = .false.
    real(8) :: wind_cloud_center_x = 0.0d0
    real(8) :: wind_cloud_center_y = 0.0d0
    real(8) :: wind_cloud_center_x_local = 0.0d0
    real(8) :: wind_cloud_center_y_local = 0.0d0
    real(8) :: wind_cloud_radius = 0.0d0
    real(8) :: wind_interface_width = 0.0d0
    real(8) :: wind_density_contrast = 0.0d0
    real(8) :: wind_ambient_rho = 0.0d0
    real(8) :: wind_ambient_pth = 0.0d0
    real(8) :: wind_ambient_vx = 0.0d0
    real(8) :: wind_ambient_vy = 0.0d0
    real(8) :: wind_ambient_bx = 0.0d0
    real(8) :: wind_ambient_by = 0.0d0
    real(8) :: wind_cloud_vx = 0.0d0
    real(8) :: wind_cloud_vy = 0.0d0
    real(8) :: wind_sonic_mach = 0.0d0
    real(8) :: wind_alfven_mach = 0.0d0
    real(8) :: wind_fast_mach = 0.0d0
    real(8) :: wind_beta = 0.0d0
    real(8) :: wind_ram_pressure = 0.0d0
    real(8) :: wind_cloud_crushing_time = 0.0d0
    real(8) :: wind_cells_per_radius = 0.0d0
    real(8) :: wind_final_time = default_tEnd
    real(8) :: wind_probe_center_x = 0.0d0
    real(8) :: wind_probe_center_y = 0.0d0
    real(8) :: cme_surrogate_u_sw = -1.0d0
    real(8) :: cme_surrogate_delta_u = -1.0d0
    real(8) :: cme_surrogate_chi = -1.0d0
    real(8) :: cme_surrogate_beta = -1.0d0
    real(8) :: cme_surrogate_impact_b = 0.0d0
    real(8) :: cme_surrogate_t_final = -1.0d0
    real(8) :: cme_surrogate_domain_min_override = 0.0d0
    real(8) :: cme_surrogate_domain_max_override = 0.0d0
    real(8) :: cme_surrogate_x_cme0_override = 0.0d0
    real(8) :: cme_surrogate_probe_x_center_override = 0.0d0
    real(8) :: cme_surrogate_probe_y_center_override = 0.0d0
    logical :: cme_surrogate_impact_b_is_set = .false.
    logical :: cme_surrogate_domain_min_is_set = .false.
    logical :: cme_surrogate_domain_max_is_set = .false.
    logical :: cme_surrogate_x_cme0_is_set = .false.
    logical :: cme_surrogate_probe_x_center_is_set = .false.
    logical :: cme_surrogate_probe_y_center_is_set = .false.

    ! Fluid and field variables (fluid, Bfield, potential, conserved vars, etc)
    real(8), allocatable :: rho(:,:)                 ! Cell-centered mass density 
    real(8), allocatable :: inv_rho(:,:)             ! 1 div. by rho
    real(8), allocatable :: v_x(:,:)                 ! Face-centered x-velocity 
    real(8), allocatable :: v_y(:,:)                 ! Face-centered y-velocity 
    real(8), allocatable :: vx(:,:)                  ! Cell-centered x-velocity 
    real(8), allocatable :: vy(:,:)                  ! Cell-centered y-velocity 
    real(8), allocatable :: P(:,:)                   ! Cell-centered gas pressure 
    real(8), allocatable :: Bmag(:,:)                ! Cell-centered B-field magnitude
    real(8), allocatable :: Az(:,:)                  ! Magnetic vector potential (z-comp.)
    real(8), allocatable :: b_x(:,:), b_y(:,:)       ! Face-centered B-field components
    real(8), allocatable :: Bx(:,:), By(:,:)         ! Cell-centered B-field components
    real(8), allocatable :: Mass(:,:), Energy(:,:)   ! Conserved vars: mass and energy
    real(8), allocatable :: Momx(:,:), Momy(:,:)     ! Conserved var : momenta

    ! Gradient components (x and y) of primitive vars 
    real(8), allocatable :: rho_dx(:,:), rho_dy(:,:) ! density 
    real(8), allocatable :: vx_dx(:,:), vx_dy(:,:)   ! vx
    real(8), allocatable :: vy_dx(:,:), vy_dy(:,:)   ! vy
    real(8), allocatable :: P_dx(:,:), P_dy(:,:)     ! pressure
    real(8), allocatable :: Bx_dx(:,:), Bx_dy(:,:)   ! Bx
    real(8), allocatable :: By_dx(:,:), By_dy(:,:)   ! By

    ! Reconstructed primitive boundary values (left/right in x and y)
    real(8), allocatable :: rho_XL(:,:), rho_XR(:,:) ! density (x)
    real(8), allocatable :: rho_YL(:,:), rho_YR(:,:) ! density (y)
    real(8), allocatable :: vx_XL(:,:), vx_XR(:,:)   ! vx (x)
    real(8), allocatable :: vx_YL(:,:), vx_YR(:,:)   ! vy (x)
    real(8), allocatable :: vy_XL(:,:), vy_XR(:,:)   ! vx (y)
    real(8), allocatable :: vy_YL(:,:), vy_YR(:,:)   ! vy (y)
    real(8), allocatable :: P_XL(:,:), P_XR(:,:)     ! pressure (x)
    real(8), allocatable :: P_YL(:,:), P_YR(:,:)     ! pressure (y)
    real(8), allocatable :: Bx_XL(:,:), Bx_XR(:,:)   ! Bx (x)
    real(8), allocatable :: Bx_YL(:,:), Bx_YR(:,:)   ! By (x)
    real(8), allocatable :: By_XL(:,:), By_XR(:,:)   ! Bx (y)
    real(8), allocatable :: By_YL(:,:), By_YR(:,:)   ! By (y)

    ! Flux arrays for conserved vars (x and y)
    real(8), allocatable :: flux_Mass_X(:,:)         ! mass through X face
    real(8), allocatable :: flux_Mass_Y(:,:)         ! mass through Y face
    real(8), allocatable :: flux_Momx_X(:,:)         ! x momentum through X face
    real(8), allocatable :: flux_Momx_Y(:,:)         ! x momentum through Y face
    real(8), allocatable :: flux_Momy_X(:,:)         ! y momentum through X face
    real(8), allocatable :: flux_Momy_Y(:,:)         ! y momentum through Y face
    real(8), allocatable :: flux_Energy_X(:,:)       ! energy through X face
    real(8), allocatable :: flux_Energy_Y(:,:)       ! energy through Y face
    real(8), allocatable :: flux_By_X(:,:)           ! By through X face
    real(8), allocatable :: flux_Bx_Y(:,:)           ! Bx through Y face

    ! Wave speeds and divergence
    real(8), allocatable :: c0_sq(:,:)               ! Local sound speed (squared)
    real(8), allocatable :: ca_sq(:,:)               ! Local Alfven speed (squared)
    real(8), allocatable :: cf(:,:)                  ! Local fast magnetosonic speed
    real(8), allocatable :: divB(:,:)                ! Magnetic field divergence

    ! Ghost-cell padded arrays (N+2) x (N+2) for open/outflow boundary conditions.
    ! Interior [2:N+1, 2:N+1] holds the physical domain; rows/columns 1 and N+2
    ! are ghost cells filled each timestep by fill_ghost_cells() in mhd_bc.
    real(8), allocatable :: rho_pad(:,:), vx_pad(:,:), vy_pad(:,:)
    real(8), allocatable :: P_pad(:,:),   Bx_pad(:,:), By_pad(:,:)

    ! Prescribed primitive boundary state for BC_FIXED / BC_INFLOW.
    real(8), allocatable :: rho_ambient(:,:), vx_ambient(:,:), vy_ambient(:,:)
    real(8), allocatable :: P_ambient(:,:),   Bx_ambient(:,:), By_ambient(:,:)
    logical :: prescribed_bc_state_is_set = .false.

    
contains


    pure function lower_case(text) result(lowered)
        character(len=*), intent(in) :: text
        character(len=len(text)) :: lowered
        integer :: idx, code

        lowered = text
        do idx = 1, len(text)
            code = iachar(lowered(idx:idx))
            if (code >= iachar('A') .and. code <= iachar('Z')) then
                lowered(idx:idx) = achar(code + 32)
            end if
        end do
    end function lower_case


    subroutine apply_default_runtime_configuration()
        domain_min = default_domain_min
        domain_max = default_domain_max
        domain_length = domain_max - domain_min
        tEnd = default_tEnd
        outInterval = 0.01d0 * tEnd
        Nsnap_max = int(tEnd / tOut) + 2
        target_M_s = -1.0d0
        target_beta = -1.0d0
        probe_preset_argument = ""
        cme_surrogate_u_sw = -1.0d0
        cme_surrogate_delta_u = -1.0d0
        cme_surrogate_chi = -1.0d0
        cme_surrogate_beta = -1.0d0
        cme_surrogate_impact_b = 0.0d0
        cme_surrogate_t_final = -1.0d0
        cme_surrogate_domain_min_override = 0.0d0
        cme_surrogate_domain_max_override = 0.0d0
        cme_surrogate_x_cme0_override = 0.0d0
        cme_surrogate_probe_x_center_override = 0.0d0
        cme_surrogate_probe_y_center_override = 0.0d0
        cme_surrogate_impact_b_is_set = .false.
        cme_surrogate_domain_min_is_set = .false.
        cme_surrogate_domain_max_is_set = .false.
        cme_surrogate_x_cme0_is_set = .false.
        cme_surrogate_probe_x_center_is_set = .false.
        cme_surrogate_probe_y_center_is_set = .false.
        call clear_wind_tunnel_metadata()
    end subroutine apply_default_runtime_configuration


    subroutine clear_wind_tunnel_metadata()
        wind_case_name = "not_applicable"
        wind_case_argument = ""
        wind_case_argument_is_explicit = .false.
        wind_case_metadata_active = .false.
        wind_pressure_equilibrium = .false.
        wind_cloud_center_x = 0.0d0
        wind_cloud_center_y = 0.0d0
        wind_cloud_center_x_local = 0.0d0
        wind_cloud_center_y_local = 0.0d0
        wind_cloud_radius = 0.0d0
        wind_interface_width = 0.0d0
        wind_density_contrast = 0.0d0
        wind_ambient_rho = 0.0d0
        wind_ambient_pth = 0.0d0
        wind_ambient_vx = 0.0d0
        wind_ambient_vy = 0.0d0
        wind_ambient_bx = 0.0d0
        wind_ambient_by = 0.0d0
        wind_cloud_vx = 0.0d0
        wind_cloud_vy = 0.0d0
        wind_sonic_mach = 0.0d0
        wind_alfven_mach = 0.0d0
        wind_fast_mach = 0.0d0
        wind_beta = 0.0d0
        wind_ram_pressure = 0.0d0
        wind_cloud_crushing_time = 0.0d0
        wind_cells_per_radius = 0.0d0
        wind_final_time = default_tEnd
        wind_probe_center_x = 0.0d0
        wind_probe_center_y = 0.0d0
    end subroutine clear_wind_tunnel_metadata


    subroutine set_square_domain_and_runtime(domain_min_in, domain_max_in, t_end_in)
        real(8), intent(in) :: domain_min_in, domain_max_in, t_end_in

        if (domain_max_in <= domain_min_in) then
            print *, "ERROR: domain_max must exceed domain_min for square-domain setup"
            stop
        end if
        if (t_end_in <= 0.0d0) then
            print *, "ERROR: final_time must be positive for square-domain setup"
            stop
        end if

        domain_min = domain_min_in
        domain_max = domain_max_in
        domain_length = domain_max - domain_min
        tEnd = t_end_in
        outInterval = 0.01d0 * tEnd
        Nsnap_max = int(tEnd / tOut) + 2
    end subroutine set_square_domain_and_runtime


    real(8) function safe_divide_or_inf(numerator, denominator)
        real(8), intent(in) :: numerator, denominator

        if (abs(denominator) > 1.0d-14) then
            safe_divide_or_inf = numerator / denominator
        else if (abs(numerator) <= 1.0d-14) then
            safe_divide_or_inf = 0.0d0
        else
            safe_divide_or_inf = ieee_value(0.0d0, ieee_positive_inf)
        end if
    end function safe_divide_or_inf


    subroutine finalize_wind_case_metadata()
        real(8) :: gamma_case, b2, speed_rel, cs_w, va_sq, va, cax_sq, cf_sq, discrim

        gamma_case = 5.0d0 / 3.0d0
        b2 = wind_ambient_bx * wind_ambient_bx + wind_ambient_by * wind_ambient_by
        speed_rel = sqrt((wind_ambient_vx - wind_cloud_vx)**2 + (wind_ambient_vy - wind_cloud_vy)**2)
        cs_w = sqrt(gamma_case * wind_ambient_pth / max(wind_ambient_rho, 1.0d-16))
        va_sq = b2 / max(wind_ambient_rho, 1.0d-16)
        va = sqrt(max(va_sq, 0.0d0))
        cax_sq = wind_ambient_bx * wind_ambient_bx / max(wind_ambient_rho, 1.0d-16)
        discrim = (cs_w * cs_w + va_sq)**2 - 4.0d0 * cs_w * cs_w * cax_sq
        cf_sq = 0.5d0 * (cs_w * cs_w + va_sq + sqrt(max(discrim, 0.0d0)))

        wind_sonic_mach = safe_divide_or_inf(speed_rel, cs_w)
        wind_alfven_mach = safe_divide_or_inf(speed_rel, va)
        wind_fast_mach = safe_divide_or_inf(speed_rel, sqrt(max(cf_sq, 0.0d0)))
        wind_beta = safe_divide_or_inf(2.0d0 * wind_ambient_pth, b2)
        wind_ram_pressure = wind_ambient_rho * speed_rel * speed_rel
        wind_cloud_crushing_time = safe_divide_or_inf(sqrt(max(wind_density_contrast, 0.0d0)) * wind_cloud_radius, speed_rel)
        wind_cells_per_radius = safe_divide_or_inf(wind_cloud_radius, domain_length / dble(N))
        wind_final_time = tEnd
        wind_case_metadata_active = .true.
    end subroutine finalize_wind_case_metadata


    subroutine configure_fractional_wind_case(case_name_in, domain_min_in, domain_max_in, &
                                              rho_in, pth_in, vx_in, vy_in, bx_in, by_in, chi_in, &
                                              x_frac_in, y_frac_in, radius_frac_in, width_frac_in, &
                                              cloud_vx_in, cloud_vy_in, t_end_in)
        character(len=*), intent(in) :: case_name_in
        real(8), intent(in) :: domain_min_in, domain_max_in
        real(8), intent(in) :: rho_in, pth_in, vx_in, vy_in, bx_in, by_in, chi_in
        real(8), intent(in) :: x_frac_in, y_frac_in, radius_frac_in, width_frac_in
        real(8), intent(in) :: cloud_vx_in, cloud_vy_in, t_end_in

        call set_square_domain_and_runtime(domain_min_in, domain_max_in, t_end_in)

        wind_case_name = trim(case_name_in)
        wind_pressure_equilibrium = .true.
        wind_density_contrast = chi_in
        wind_ambient_rho = rho_in
        wind_ambient_pth = pth_in
        wind_ambient_vx = vx_in
        wind_ambient_vy = vy_in
        wind_ambient_bx = bx_in
        wind_ambient_by = by_in
        wind_cloud_center_x_local = x_frac_in * domain_length
        wind_cloud_center_y_local = y_frac_in * domain_length
        wind_cloud_center_x = domain_min + wind_cloud_center_x_local
        wind_cloud_center_y = domain_min + wind_cloud_center_y_local
        wind_cloud_radius = radius_frac_in * domain_length
        wind_interface_width = width_frac_in * domain_length
        wind_cloud_vx = cloud_vx_in
        wind_cloud_vy = cloud_vy_in
        call finalize_wind_case_metadata()
    end subroutine configure_fractional_wind_case


    subroutine configure_cme_surrogate_case()
        real(8), parameter :: rho_w = 1.0d0
        real(8), parameter :: pth_w = 1.0d0
        real(8), parameter :: domain_min0 = -5.0d0
        real(8), parameter :: domain_max0 = 5.0d0
        real(8), parameter :: x_cme0 = -2.0d0
        real(8), parameter :: probe_center_x0 = 2.0d0
        real(8), parameter :: probe_center_y0 = 0.0d0
        real(8), parameter :: radius0 = 0.30d0
        real(8), parameter :: interface_width0 = 0.06d0
        real(8), parameter :: t_final0 = 10.0d0
        real(8) :: u_sw, delta_u, chi, beta_w, impact_b, u_cme, bmag, t_final_case
        real(8) :: domain_min_case, domain_max_case, x_cme0_case
        real(8) :: probe_center_x_case, probe_center_y_case

        u_sw = merge(cme_surrogate_u_sw, 0.6d0, cme_surrogate_u_sw > 0.0d0)
        delta_u = merge(cme_surrogate_delta_u, 0.9d0, cme_surrogate_delta_u > 0.0d0)
        chi = merge(cme_surrogate_chi, 12.0d0, cme_surrogate_chi > 0.0d0)
        beta_w = merge(cme_surrogate_beta, 2.0d0, cme_surrogate_beta > 0.0d0)
        impact_b = 0.0d0
        if (cme_surrogate_impact_b_is_set) impact_b = cme_surrogate_impact_b
        t_final_case = merge(cme_surrogate_t_final, t_final0, cme_surrogate_t_final > 0.0d0)
        domain_min_case = merge(cme_surrogate_domain_min_override, domain_min0, cme_surrogate_domain_min_is_set)
        domain_max_case = merge(cme_surrogate_domain_max_override, domain_max0, cme_surrogate_domain_max_is_set)
        x_cme0_case = merge(cme_surrogate_x_cme0_override, x_cme0, cme_surrogate_x_cme0_is_set)
        probe_center_x_case = merge(cme_surrogate_probe_x_center_override, probe_center_x0, cme_surrogate_probe_x_center_is_set)
        probe_center_y_case = merge(cme_surrogate_probe_y_center_override, probe_center_y0, cme_surrogate_probe_y_center_is_set)

        if (u_sw <= 0.0d0) then
            print *, "ERROR: wind_u_sw must be positive for cme_surrogate_v1"
            stop
        end if
        if (delta_u <= 0.0d0) then
            print *, "ERROR: wind_delta_u must be positive for cme_surrogate_v1"
            stop
        end if
        if (chi <= 1.0d0) then
            print *, "ERROR: wind_chi must exceed 1.0 for cme_surrogate_v1"
            stop
        end if
        if (beta_w <= 0.0d0) then
            print *, "ERROR: wind_beta must be positive for cme_surrogate_v1"
            stop
        end if
        if (impact_b < -0.5d0 .or. impact_b > 0.5d0) then
            print *, "ERROR: wind_b must lie within [-0.5, 0.5] for cme_surrogate_v1"
            stop
        end if
        if (t_final_case <= 0.0d0) then
            print *, "ERROR: wind_t_final must be positive for cme_surrogate_v1"
            stop
        end if

        u_cme = u_sw + delta_u
        bmag = sqrt(2.0d0 * pth_w / beta_w)

        call set_square_domain_and_runtime(domain_min_case, domain_max_case, t_final_case)

        if (x_cme0_case <= domain_min .or. x_cme0_case >= domain_max) then
            print *, "ERROR: wind_x_cme0 must lie inside the cme_surrogate_v1 domain"
            stop
        end if
        if (probe_center_x_case - radius0 < domain_min .or. probe_center_x_case + radius0 > domain_max) then
            print *, "ERROR: probe_x_center must keep the full cme_surrogate_v1 sensor grid inside the domain"
            stop
        end if
        if (probe_center_y_case - radius0 < domain_min .or. probe_center_y_case + radius0 > domain_max) then
            print *, "ERROR: probe_y_center must keep the full cme_surrogate_v1 sensor grid inside the domain"
            stop
        end if

        wind_case_name = "cme_surrogate_v1"
        wind_pressure_equilibrium = .true.
        wind_density_contrast = chi
        wind_ambient_rho = rho_w
        wind_ambient_pth = pth_w
        wind_ambient_vx = u_sw
        wind_ambient_vy = 0.0d0
        wind_ambient_bx = bmag
        wind_ambient_by = 0.0d0
        wind_cloud_center_x = x_cme0_case
        wind_cloud_center_y = impact_b * radius0
        wind_cloud_center_x_local = wind_cloud_center_x - domain_min
        wind_cloud_center_y_local = wind_cloud_center_y - domain_min
        wind_cloud_radius = radius0
        wind_interface_width = interface_width0
        wind_cloud_vx = u_cme
        wind_cloud_vy = 0.0d0
        wind_probe_center_x = probe_center_x_case
        wind_probe_center_y = probe_center_y_case

        call finalize_wind_case_metadata()
    end subroutine configure_cme_surrogate_case


    subroutine configure_problem6_case_from_requested_name()
        character(len=64) :: requested_case
        real(8) :: cs_w, bmag

        requested_case = trim(adjustl(lower_case(wind_case_argument)))
        if (len_trim(requested_case) == 0) requested_case = "baseline"

        cs_w = sqrt((5.0d0 / 3.0d0) * 1.0d0 / 1.0d0)

        select case (trim(requested_case))
            case ("baseline")
                call configure_fractional_wind_case("baseline", 0.0d0, 1.0d0, 1.0d0, 1.0d0, -1.5d0, 0.0d0, 1.0d0, 0.0d0, &
                                                    8.0d0, 0.65d0, 0.50d0, 0.10d0, 0.02d0, 0.0d0, 0.0d0, default_tEnd)

            case ("baseline_shifted_origin_test")
                call configure_fractional_wind_case("baseline_shifted_origin_test", -2.0d0, -1.0d0, 1.0d0, 1.0d0, -1.5d0, 0.0d0, 1.0d0, 0.0d0, &
                                                    8.0d0, 0.65d0, 0.50d0, 0.10d0, 0.02d0, 0.0d0, 0.0d0, default_tEnd)

            case ("large_baseline")
                call configure_fractional_wind_case("large_baseline", -2.0d0, 2.0d0, 1.0d0, 1.0d0, -1.5d0, 0.0d0, 1.0d0, 0.0d0, &
                                                    8.0d0, 0.75d0, 0.50d0, 0.05d0, 0.01d0, 0.0d0, 0.0d0, 2.0d0)

            case ("large_subsonic")
                call configure_fractional_wind_case("large_subsonic", -2.0d0, 2.0d0, 1.0d0, 1.0d0, -0.5d0 * cs_w, 0.0d0, 1.0d0, 0.0d0, &
                                                    8.0d0, 0.75d0, 0.50d0, 0.05d0, 0.01d0, 0.0d0, 0.0d0, 2.0d0)

            case ("large_supersonic")
                call configure_fractional_wind_case("large_supersonic", -2.0d0, 2.0d0, 1.0d0, 1.0d0, -2.0d0 * cs_w, 0.0d0, 1.0d0, 0.0d0, &
                                                    8.0d0, 0.75d0, 0.50d0, 0.05d0, 0.01d0, 0.0d0, 0.0d0, 2.0d0)

            case ("large_low_chi")
                call configure_fractional_wind_case("large_low_chi", -2.0d0, 2.0d0, 1.0d0, 1.0d0, -1.5d0, 0.0d0, 1.0d0, 0.0d0, &
                                                    2.0d0, 0.75d0, 0.50d0, 0.05d0, 0.01d0, 0.0d0, 0.0d0, 2.0d0)

            case ("large_high_chi")
                call configure_fractional_wind_case("large_high_chi", -2.0d0, 2.0d0, 1.0d0, 1.0d0, -1.5d0, 0.0d0, 1.0d0, 0.0d0, &
                                                    32.0d0, 0.75d0, 0.50d0, 0.05d0, 0.01d0, 0.0d0, 0.0d0, 2.0d0)

            case ("large_strong_field")
                bmag = sqrt(2.0d0 * 1.0d0 / 0.5d0)
                call configure_fractional_wind_case("large_strong_field", -2.0d0, 2.0d0, 1.0d0, 1.0d0, -1.5d0, 0.0d0, bmag, 0.0d0, &
                                                    8.0d0, 0.75d0, 0.50d0, 0.05d0, 0.01d0, 0.0d0, 0.0d0, 2.0d0)

            case ("large_weak_field")
                bmag = sqrt(2.0d0 * 1.0d0 / 8.0d0)
                call configure_fractional_wind_case("large_weak_field", -2.0d0, 2.0d0, 1.0d0, 1.0d0, -1.5d0, 0.0d0, bmag, 0.0d0, &
                                                    8.0d0, 0.75d0, 0.50d0, 0.05d0, 0.01d0, 0.0d0, 0.0d0, 2.0d0)

            case ("large_static_control")
                call configure_fractional_wind_case("large_static_control", -2.0d0, 2.0d0, 1.0d0, 1.0d0, 0.0d0, 0.0d0, 1.0d0, 0.0d0, &
                                                    8.0d0, 0.75d0, 0.50d0, 0.05d0, 0.01d0, 0.0d0, 0.0d0, 2.0d0)

            case ("large_magnetic_parallel")
                call configure_fractional_wind_case("large_magnetic_parallel", -2.0d0, 2.0d0, 1.0d0, 1.0d0, -1.5d0, 0.0d0, -1.0d0, 0.0d0, &
                                                    8.0d0, 0.75d0, 0.50d0, 0.05d0, 0.01d0, 0.0d0, 0.0d0, 2.0d0)

            case ("large_hydrodynamic_control")
                call configure_fractional_wind_case("large_hydrodynamic_control", -2.0d0, 2.0d0, 1.0d0, 1.0d0, -1.5d0, 0.0d0, 0.0d0, 0.0d0, &
                                                    8.0d0, 0.75d0, 0.50d0, 0.05d0, 0.01d0, 0.0d0, 0.0d0, 2.0d0)

            case ("cme_surrogate_v1")
                call configure_cme_surrogate_case()

            case default
                print *, "ERROR: Unknown wind_case='", trim(wind_case_argument), "'"
                print *, "Valid wind_case values: baseline, baseline_shifted_origin_test, large_baseline, large_subsonic, large_supersonic, large_low_chi, large_high_chi, large_strong_field, large_weak_field, large_static_control, large_magnetic_parallel, large_hydrodynamic_control, cme_surrogate_v1"
                stop
        end select
    end subroutine configure_problem6_case_from_requested_name


    subroutine initialize_variables()
        ! 
        ! Allocate all arrays in sim. All 1D are size N, all 2D are size NxN 
        ! 

        ! Allocate 1D coordinate arrays for mesh (cell centers and nodes)
        allocate(xlin(N))
        allocate(xlin_node(N+1))

        ! Allocate 2D grid arrays for cell centers
        allocate(X(N,N), Y(N,N))

        ! Allocate magnetic field and potential arrays
        allocate(Az(N,N))               ! Magnetic vector potential (z-component)
        allocate(b_x(N,N), b_y(N,N))    ! Face-centered B-field 
        allocate(Bx(N,N), By(N,N))      ! Cell-centered B-field 

        ! Allocate conserved variable arrays (mass, momentum, energy)
        allocate(Mass(N,N), Momx(N,N), Momy(N,N), Energy(N,N))

        ! Allocate primitive variable arrays (cell- and face-centered)
        allocate(rho(N,N), vx(N,N), vy(N,N), P(N,N), Bmag(N,N))
        allocate(v_x(N,N), v_y(N,N))

        ! Allocate gradient arrays for primitive vars
        allocate(rho_dx(N,N), rho_dy(N,N))    ! Density gradients
        allocate(vx_dx(N,N), vx_dy(N,N))      ! x-velocity gradients
        allocate(vy_dx(N,N), vy_dy(N,N))      ! y-velocity gradients
        allocate(P_dx(N,N), P_dy(N,N))        ! Pressure gradients
        allocate(Bx_dx(N,N), Bx_dy(N,N))      ! Bx gradients
        allocate(By_dx(N,N), By_dy(N,N))      ! By gradients

        ! Allocate arrays for reconstructed boundary values (left/right in x and y)
        allocate(rho_XL(N,N), rho_XR(N,N), rho_YL(N,N), rho_YR(N,N))
        allocate(vx_XL(N,N), vx_XR(N,N), vx_YL(N,N), vx_YR(N,N))
        allocate(vy_XL(N,N), vy_XR(N,N), vy_YL(N,N), vy_YR(N,N))
        allocate(P_XL(N,N), P_XR(N,N), P_YL(N,N), P_YR(N,N))
        allocate(Bx_XL(N,N), Bx_XR(N,N), Bx_YL(N,N), Bx_YR(N,N))
        allocate(By_XL(N,N), By_XR(N,N), By_YL(N,N), By_YR(N,N))

        ! Allocate flux arrays for all conserved variables in both x and y directions
        allocate(flux_Mass_X(N,N), flux_Mass_Y(N,N))
        allocate(flux_Momx_X(N,N), flux_Momx_Y(N,N))
        allocate(flux_Momy_X(N,N), flux_Momy_Y(N,N))
        allocate(flux_Energy_X(N,N), flux_Energy_Y(N,N))
        allocate(flux_By_X(N,N), flux_Bx_Y(N,N))

        ! Allocate arrays for wave speeds and divergence
        allocate(c0_sq(N,N))  ! Local sound speed
        allocate(ca_sq(N,N))  ! Local Alfven speed
        allocate(cf(N,N))     ! Local fast magnetosonic speed
        allocate(divB(N,N))   ! Magnetic field divergence

        ! Allocate ghost-cell padded arrays for open boundary conditions
        allocate(rho_pad(N+2,N+2), vx_pad(N+2,N+2), vy_pad(N+2,N+2))
        allocate(P_pad(N+2,N+2),   Bx_pad(N+2,N+2), By_pad(N+2,N+2))

        ! Allocate prescribed boundary-state arrays
        allocate(rho_ambient(N,N), vx_ambient(N,N), vy_ambient(N,N))
        allocate(P_ambient(N,N),   Bx_ambient(N,N), By_ambient(N,N))
        call clear_prescribed_boundary_state()

        ! Allocate final output arrays
        allocate(rho_all(Nsnap_max, N, N))
        allocate(P_all(Nsnap_max, N, N))
        allocate(Bx_all(Nsnap_max, N, N))
        allocate(By_all(Nsnap_max, N, N))
        allocate(Vx_all(Nsnap_max, N, N))
        allocate(Vy_all(Nsnap_max, N, N))
        allocate(time_all(Nsnap_max))

    end subroutine initialize_variables


    subroutine initialize_grid()
        !
        ! Build the uniform square mesh used by the current solver.
        !
        dx = domain_length / dble(N)                                      ! cell width
        vol = dx * dx                                                     ! cell area
        xlin = [(domain_min + (dble(i) - 0.5d0) * dx, i = 1, N)]         ! cell centres
        xlin_node = [(domain_min + dble(i - 1) * dx, i = 1, N + 1)]      ! cell faces / boundaries

        X = spread(xlin, dim=2, ncopies=N)     ! x cell centre
        Y = spread(xlin, dim=1, ncopies=N)     ! y cell centre
    end subroutine initialize_grid


    subroutine clear_prescribed_boundary_state()
        prescribed_bc_state_is_set = .false.
        if (allocated(rho_ambient)) rho_ambient = 0.0d0
        if (allocated(vx_ambient))  vx_ambient  = 0.0d0
        if (allocated(vy_ambient))  vy_ambient  = 0.0d0
        if (allocated(P_ambient))   P_ambient   = 0.0d0
        if (allocated(Bx_ambient))  Bx_ambient  = 0.0d0
        if (allocated(By_ambient))  By_ambient  = 0.0d0
    end subroutine clear_prescribed_boundary_state


    subroutine set_uniform_prescribed_boundary_state(rho_in, vx_in, vy_in, P_in, Bx_in, By_in)
        real(8), intent(in) :: rho_in, vx_in, vy_in, P_in, Bx_in, By_in

        rho_ambient = rho_in
        vx_ambient  = vx_in
        vy_ambient  = vy_in
        P_ambient   = P_in
        Bx_ambient  = Bx_in
        By_ambient  = By_in
        prescribed_bc_state_is_set = .true.
    end subroutine set_uniform_prescribed_boundary_state


    subroutine get_user_options()
    !
    !   Parse command-line arguments.
    !
    !   Usage: ./chimera <problem_type> <N> <seed> [output_path] [h5_filename]
    !
    !   Required:
    !       problem_type : 1=Orszag-Tang, 2=KH, 3=Field Loop, 4=Rotor,
    !                      5=MC, 6=Ram-pressure wind tunnel
    !       N            : grid size (N x N cells, must be >= 4)
    !       seed         : random seed for Monte Carlo (ignored for problems 1-4)
    !
    !   Optional:
    !       output_path  : default './outputs/'
    !       h5_filename  : default 'primitive_snaps.h5'
    !
        character(len=256) :: arg_str, key_name, value_str
        integer :: nargs, istat, arg_idx, legacy_extra_count, eq_pos

        call apply_default_runtime_configuration()
        nargs = command_argument_count()

        if (nargs < 3) then
            print *, "ERROR: Usage: ./chimera <problem_type> <N> <seed> [output_path] [h5_filename] [key=value ...]"
            print *, "  problem_type : 1=Orszag-Tang 2=KH 3=Field-Loop 4=Rotor 5=MC 6=Wind-Tunnel"
            print *, "  N            : grid size (integer >= 4)"
            print *, "  seed         : random seed (integer)"
            print *, "  output_path  : optional (default: './outputs/')"
            print *, "  h5_filename  : optional (default: 'primitive_snaps.h5')"
            print *, "  wind_case    : optional key=value selector for problem_type=6"
            print *, "  wind_t_final : optional key=value final time override for cme_surrogate_v1"
            print *, "  probe_preset : optional key=value selector for native-timestep virtual probes"
            print *, "  wind_u_sw / wind_delta_u / wind_chi / wind_beta / wind_b : optional cme_surrogate_v1 overrides"
            print *, "  wind_domain_min / wind_domain_max / wind_x_cme0 : optional cme_surrogate_v1 geometry overrides"
            print *, "  probe_x_center / probe_y_center : optional cme_surrogate_v1 probe-center overrides"
            print *, "  target_M_s / target_beta : optional key=value overrides for problem_type=5"
            stop
        end if

        ! Arg 1: problem_type
        call get_command_argument(1, arg_str)
        read(arg_str, *, iostat=istat) problem_type
        if (istat /= 0 .or. problem_type < 1 .or. problem_type > 6) then
            print *, "ERROR: problem_type must be 1-6, got: '", trim(arg_str), "'"
            stop
        end if

        ! Arg 2: N (grid size)
        call get_command_argument(2, arg_str)
        read(arg_str, *, iostat=istat) N
        if (istat /= 0 .or. N < 4) then
            print *, "ERROR: N must be an integer >= 4, got: '", trim(arg_str), "'"
            stop
        end if

        ! Arg 3: seed
        call get_command_argument(3, arg_str)
        read(arg_str, *, iostat=istat) seed
        if (istat /= 0) then
            print *, "ERROR: Invalid seed: '", trim(arg_str), "'"
            stop
        end if

        ! Arg 4: output path (optional)
        if (nargs >= 4) then
            call get_command_argument(4, out_path)
            out_path = trim(adjustl(out_path))
        else
            out_path = "./outputs/"
        end if

        ! Arg 5: HDF5 filename (optional)
        if (nargs >= 5) then
            call get_command_argument(5, h5_filename)
        else
            h5_filename = "primitive_snaps.h5"
        end if

        if (nargs >= 6) then
            legacy_extra_count = nargs - 5
            call get_command_argument(6, arg_str)

            if (problem_type == 5 .and. index(trim(arg_str), "=") == 0) then
                if (legacy_extra_count > 2) then
                    print *, "ERROR: Legacy problem_type=5 positional overrides accept at most two extra numeric arguments"
                    stop
                end if

                read(arg_str, *, iostat=istat) target_M_s
                if (istat /= 0) then
                    print *, "ERROR: Invalid legacy target_M_s override: '", trim(arg_str), "'"
                    stop
                end if

                if (nargs >= 7) then
                    call get_command_argument(7, arg_str)
                    read(arg_str, *, iostat=istat) target_beta
                    if (istat /= 0) then
                        print *, "ERROR: Invalid legacy target_beta override: '", trim(arg_str), "'"
                        stop
                    end if
                end if
            else
                do arg_idx = 6, nargs
                    call get_command_argument(arg_idx, arg_str)
                    arg_str = trim(adjustl(arg_str))
                    eq_pos = index(arg_str, "=")
                    if (eq_pos <= 1 .or. eq_pos >= len_trim(arg_str)) then
                        print *, "ERROR: Optional argument '", trim(arg_str), "' must use key=value syntax"
                        stop
                    end if

                    key_name = lower_case(trim(adjustl(arg_str(1:eq_pos-1))))
                    value_str = trim(adjustl(arg_str(eq_pos+1:len_trim(arg_str))))

                    select case (trim(key_name))
                        case ("wind_case")
                            if (problem_type /= 6) then
                                print *, "ERROR: wind_case is only valid for problem_type=6"
                                stop
                            end if
                            wind_case_argument = ""
                            wind_case_argument(1:min(len(wind_case_argument), len_trim(value_str))) = &
                                value_str(1:min(len(wind_case_argument), len_trim(value_str)))
                            wind_case_argument_is_explicit = .true.

                        case ("probe_preset")
                            probe_preset_argument = ""
                            probe_preset_argument(1:min(len(probe_preset_argument), len_trim(value_str))) = &
                                value_str(1:min(len(probe_preset_argument), len_trim(value_str)))

                        case ("wind_u_sw")
                            if (problem_type /= 6) then
                                print *, "ERROR: wind_u_sw is only valid for problem_type=6"
                                stop
                            end if
                            read(value_str, *, iostat=istat) cme_surrogate_u_sw
                            if (istat /= 0) then
                                print *, "ERROR: Invalid wind_u_sw value: '", trim(value_str), "'"
                                stop
                            end if

                        case ("wind_delta_u")
                            if (problem_type /= 6) then
                                print *, "ERROR: wind_delta_u is only valid for problem_type=6"
                                stop
                            end if
                            read(value_str, *, iostat=istat) cme_surrogate_delta_u
                            if (istat /= 0) then
                                print *, "ERROR: Invalid wind_delta_u value: '", trim(value_str), "'"
                                stop
                            end if

                        case ("wind_chi")
                            if (problem_type /= 6) then
                                print *, "ERROR: wind_chi is only valid for problem_type=6"
                                stop
                            end if
                            read(value_str, *, iostat=istat) cme_surrogate_chi
                            if (istat /= 0) then
                                print *, "ERROR: Invalid wind_chi value: '", trim(value_str), "'"
                                stop
                            end if

                        case ("wind_beta")
                            if (problem_type /= 6) then
                                print *, "ERROR: wind_beta is only valid for problem_type=6"
                                stop
                            end if
                            read(value_str, *, iostat=istat) cme_surrogate_beta
                            if (istat /= 0) then
                                print *, "ERROR: Invalid wind_beta value: '", trim(value_str), "'"
                                stop
                            end if

                        case ("wind_b")
                            if (problem_type /= 6) then
                                print *, "ERROR: wind_b is only valid for problem_type=6"
                                stop
                            end if
                            read(value_str, *, iostat=istat) cme_surrogate_impact_b
                            if (istat /= 0) then
                                print *, "ERROR: Invalid wind_b value: '", trim(value_str), "'"
                                stop
                            end if
                            cme_surrogate_impact_b_is_set = .true.

                        case ("wind_t_final")
                            if (problem_type /= 6) then
                                print *, "ERROR: wind_t_final is only valid for problem_type=6"
                                stop
                            end if
                            read(value_str, *, iostat=istat) cme_surrogate_t_final
                            if (istat /= 0) then
                                print *, "ERROR: Invalid wind_t_final value: '", trim(value_str), "'"
                                stop
                            end if

                        case ("wind_domain_min")
                            if (problem_type /= 6) then
                                print *, "ERROR: wind_domain_min is only valid for problem_type=6"
                                stop
                            end if
                            read(value_str, *, iostat=istat) cme_surrogate_domain_min_override
                            if (istat /= 0) then
                                print *, "ERROR: Invalid wind_domain_min value: '", trim(value_str), "'"
                                stop
                            end if
                            cme_surrogate_domain_min_is_set = .true.

                        case ("wind_domain_max")
                            if (problem_type /= 6) then
                                print *, "ERROR: wind_domain_max is only valid for problem_type=6"
                                stop
                            end if
                            read(value_str, *, iostat=istat) cme_surrogate_domain_max_override
                            if (istat /= 0) then
                                print *, "ERROR: Invalid wind_domain_max value: '", trim(value_str), "'"
                                stop
                            end if
                            cme_surrogate_domain_max_is_set = .true.

                        case ("wind_x_cme0")
                            if (problem_type /= 6) then
                                print *, "ERROR: wind_x_cme0 is only valid for problem_type=6"
                                stop
                            end if
                            read(value_str, *, iostat=istat) cme_surrogate_x_cme0_override
                            if (istat /= 0) then
                                print *, "ERROR: Invalid wind_x_cme0 value: '", trim(value_str), "'"
                                stop
                            end if
                            cme_surrogate_x_cme0_is_set = .true.

                        case ("probe_x_center")
                            if (problem_type /= 6) then
                                print *, "ERROR: probe_x_center is only valid for problem_type=6"
                                stop
                            end if
                            read(value_str, *, iostat=istat) cme_surrogate_probe_x_center_override
                            if (istat /= 0) then
                                print *, "ERROR: Invalid probe_x_center value: '", trim(value_str), "'"
                                stop
                            end if
                            cme_surrogate_probe_x_center_is_set = .true.

                        case ("probe_y_center")
                            if (problem_type /= 6) then
                                print *, "ERROR: probe_y_center is only valid for problem_type=6"
                                stop
                            end if
                            read(value_str, *, iostat=istat) cme_surrogate_probe_y_center_override
                            if (istat /= 0) then
                                print *, "ERROR: Invalid probe_y_center value: '", trim(value_str), "'"
                                stop
                            end if
                            cme_surrogate_probe_y_center_is_set = .true.

                        case ("target_m_s")
                            if (problem_type /= 5) then
                                print *, "ERROR: target_M_s is only valid for problem_type=5"
                                stop
                            end if
                            read(value_str, *, iostat=istat) target_M_s
                            if (istat /= 0) then
                                print *, "ERROR: Invalid target_M_s value: '", trim(value_str), "'"
                                stop
                            end if

                        case ("target_beta")
                            if (problem_type /= 5) then
                                print *, "ERROR: target_beta is only valid for problem_type=5"
                                stop
                            end if
                            read(value_str, *, iostat=istat) target_beta
                            if (istat /= 0) then
                                print *, "ERROR: Invalid target_beta value: '", trim(value_str), "'"
                                stop
                            end if

                        case default
                            print *, "ERROR: Unknown optional argument key: '", trim(key_name), "'"
                            stop
                    end select
                end do
            end if
        end if

        if (problem_type == 6) call configure_problem6_case_from_requested_name()

    end subroutine get_user_options


    subroutine initialize_problem()
    !
    !   Setup the initial conditions for the desired problem
    !
        call clear_prescribed_boundary_state()

        select case (problem_type)
            case (1)
                gamma = 5.0d0/3.0d0 ! Specific heats ratio
                call setup_OT_vortex()

            case (2)
                gamma = 1.4d0
                call setup_KH_instab()

            case (3)
                gamma = 5.0d0/3.0d0
                call setup_FL_advec()

            case(4)
                gamma = 1.4d0
                call setup_rotor()
                     
            case(5)
                call setup_Monte_Carlo()

            case(6)
                gamma = 5.0d0/3.0d0
                if (.not. wind_case_metadata_active) call configure_problem6_case_from_requested_name()
                call setup_ram_pressure_wind_tunnel()
            
            case default
                print *, 'ERROR: Unrecognized problem_type in initialize_problem'
                stop
        end select

    end subroutine initialize_problem


    !--------------------------
    !--- Orszag-Tang vortex ---
    !--------------------------
    ! From: ATHENA - Princeton
    !
    subroutine setup_OT_vortex()   
        
        BC_xlo = BC_PERIODIC;  BC_xhi = BC_PERIODIC
        BC_ylo = BC_PERIODIC;  BC_yhi = BC_PERIODIC

        rho = 25.0d0 / (36.0d0 * pi) ! uniform density
        P   =  5.0d0 / (12.0d0 * pi) ! uniform gas pressure
        vx  = -sin(twopi * Y)        ! inital x velocity 
        vy  =  sin(twopi * X)        ! inital y velocity
        Az = cos(fourPi * X) / (fourPi * sqrt(fourPi)) + &
                cos(twopi  * Y) / (twopi * sqrt(fourPi))

        call compute_curl_2d(Az, dx, N, N, b_x, b_y)
        call average_face_to_cell_B(b_x, b_y, N, N, Bx, By)
        P = P + 0.5d0 * (Bx*Bx + By*By)
    end subroutine setup_OT_vortex


    !------------------------------------
    !--- Kelvin-Helmholtz Instability ---
    !------------------------------------
    ! From: ATHENA - Princeton
    !
    subroutine setup_KH_instab()
        integer :: ix, iy
        real(8) :: x0, y0, sigma, amp
        
        BC_xlo = BC_PERIODIC;  BC_xhi = BC_PERIODIC
        BC_ylo = BC_PERIODIC;  BC_yhi = BC_PERIODIC

        P  = 2.5d0    ! Constant pressure
        Bx = 0.0d0    ! Uniform magnetic field
        By = 0.0d0    ! Uniform magnetic field
        do iy = 1, N
            do ix = 1, N
                ! Density and x-velocity shear
                if (abs(Y(ix, iy) - boxsize/2.d0) <= 0.25d0 * boxsize) then
                    rho(ix, iy) = 2.0d0
                    vx(ix, iy)  = 0.5d0
                else
                    rho(ix, iy) = 1.0d0
                    vx(ix, iy)  = -0.5d0
                end if

                ! Single Gaussian perturbation at middle of lower interface 
                sigma = 0.05d0 * boxsize  ! Width of the perturbation
                x0 = boxsize / 2.d0       ! Center at x = boxsize/2
                y0 = 0.25d0 * boxsize     ! Lower interface
                amp = 0.5d0               ! Amplitude of perturbation 
                vy(ix, iy) = amp * exp(-((X(ix, iy)-x0)**2 + (Y(ix, iy)-y0)**2) &
                            / (2.d0 * sigma**2))
            end do
        end do
        if (allocated(Bmag)) Bmag = sqrt(Bx**2 + By**2)
        if (allocated(Az))   Az = 0.d0
        b_x = 0.0d0;  b_y = 0.0d0       ! face-centred B: B=0 everywhere for KH
    end subroutine setup_KH_instab


    !----------------------------
    !--- Field Loop Advection ---
    !----------------------------
    ! From: FLASH - Rochester
    !
    subroutine setup_FL_advec()
        integer :: ix, iy
        real(8) :: x0, y0, r0, r, A0

        BC_xlo = BC_PERIODIC;  BC_xhi = BC_PERIODIC
        BC_ylo = BC_PERIODIC;  BC_yhi = BC_PERIODIC

        r0 = 0.3d0 * boxsize ! Field loop radius
        A0 = 1.0d-3          ! Field loop amplitude
        rho = 1.0d0;        P  = 1.0d0
        vx  = -2.0d0;        vy = -1.0d0
        x0 = boxsize/2.0d0; y0 = boxsize/2.0d0
        do iy = 1, N
            do ix = 1, N
                ! Build vector potential field Az for centered difference later
                r = sqrt( (X(ix, iy) - x0)**2 + (Y(ix, iy) - y0)**2 )
                if (r < r0) then
                    Az(ix, iy) = A0 * (r0 - r)
                else
                    Az(ix, iy) = 0.0d0
                end if
            end do
        end do

        ! Compute B = curl(Az)
        call compute_curl_2d(Az, dx, N, N, b_x, b_y)
        call average_face_to_cell_B(b_x, b_y, N, N, Bx, By)
        P = P + 0.5d0 * (Bx*Bx + By*By)

        ! Set magnetic field magnitude array
        if (allocated(Bmag)) Bmag = sqrt(Bx**2 + By**2)
    end subroutine setup_FL_advec
    

    !-------------------
    !--- MHD Rotor -----
    !-------------------
    ! From: FLASH - Rochester
    !
    subroutine setup_rotor()
        integer :: ix, iy
        real(8) :: x0, y0, r0, r, rx, ry, r1, u0, f

        BC_xlo = BC_OUTFLOW;  BC_xhi = BC_OUTFLOW
        BC_ylo = BC_OUTFLOW;  BC_yhi = BC_OUTFLOW

        rho = 1.0d0
        x0    = boxsize/2.d0;          y0  = boxsize/2.d0
        r0    = 0.1d0  * boxsize;      r1  = 0.115d0 * boxsize
        u0    = 2.0d0;                 P   = 1.0d0            
        Bx    = 5.0d0 / sqrt(4.d0*pi); By  = 0.0d0 
        vx    = 0.0d0;                 vy  = 0.0d0

        do iy = 1, N
            do ix = 1, N
                rx = X(ix,iy) - x0
                ry = Y(ix,iy) - y0
                r  = sqrt(rx*rx + ry*ry)

                if (r <= r0) then
                    ! Core: constant density, solid-body rotation
                    rho(ix,iy) = 10.0d0
                    if (r0 > 0.d0) then
                        vx(ix,iy) = -u0 * (ry / r0)
                        vy(ix,iy) =  u0 * (rx / r0)
                    else
                        vx(ix,iy) = 0.d0
                        vy(ix,iy) = 0.d0
                    end if

                else if (r < r1) then
                    ! Linear taper between r0 and r1
                    f = (r1 - r) / (r1 - r0)   ! f ->1 at r=r0, ->0 at r=r1
                    rho(ix,iy) = 1.0d0 + 9.0d0 * f
                    ! Taper both magnitude and 1/r to preserve angular profile
                    if (r > 0.d0) then
                        vx(ix,iy) = -f * u0 * (ry / r)
                        vy(ix,iy) =  f * u0 * (rx / r)
                    else
                        vx(ix,iy) = 0.d0
                        vy(ix,iy) = 0.d0
                    end if
                end if
            end do
        end do
        P = P + 0.5d0 * (Bx*Bx + By*By)

        if (allocated(Bmag)) Bmag = sqrt(Bx**2 + By**2)
        if (allocated(Az))   Az   = 0.d0
        b_x = Bx;  b_y = 0.0d0          ! face-centred B must match cell-centred initial state
    end subroutine setup_rotor


    !----------------------------------------
    !--- Ram-Pressure Wind-Tunnel Prototype --
    !----------------------------------------
    subroutine setup_ram_pressure_wind_tunnel()
        integer :: ix, iy
        real(8) :: P_tot_w, r, blend
        real(8) :: rho_cloud
        real(8) :: x_local, y_local

        if (trim(wind_case_name) == "cme_surrogate_v1") then
            BC_xlo = BC_INFLOW;  BC_xhi = BC_OUTFLOW
        else
            BC_xlo = BC_OUTFLOW; BC_xhi = BC_INFLOW
        end if
        BC_ylo = BC_PERIODIC; BC_yhi = BC_PERIODIC

        P_tot_w = wind_ambient_pth + 0.5d0 * (wind_ambient_bx*wind_ambient_bx + wind_ambient_by*wind_ambient_by)
        rho_cloud = wind_density_contrast * wind_ambient_rho

        do iy = 1, N
            do ix = 1, N
                x_local = (dble(ix) - 0.5d0) * dx
                y_local = (dble(iy) - 0.5d0) * dx
                r = sqrt((x_local - wind_cloud_center_x_local)**2 + (y_local - wind_cloud_center_y_local)**2)
                blend = 0.5d0 * (1.0d0 - tanh((r - wind_cloud_radius) / wind_interface_width))

                rho(ix, iy) = wind_ambient_rho + blend * (rho_cloud - wind_ambient_rho)
                vx(ix, iy)  = wind_ambient_vx + blend * (wind_cloud_vx - wind_ambient_vx)
                vy(ix, iy)  = wind_ambient_vy + blend * (wind_cloud_vy - wind_ambient_vy)
                Bx(ix, iy)  = wind_ambient_bx
                By(ix, iy)  = wind_ambient_by
                P(ix, iy)   = P_tot_w
            end do
        end do

        b_x = wind_ambient_bx
        b_y = wind_ambient_by
        if (allocated(Bmag)) Bmag = sqrt(Bx**2 + By**2)
        if (allocated(Az))   Az   = 0.0d0

        call set_uniform_prescribed_boundary_state(wind_ambient_rho, wind_ambient_vx, wind_ambient_vy, P_tot_w, wind_ambient_bx, wind_ambient_by)

        gamma_actual = gamma
        M_s_actual = wind_sonic_mach
        beta_actual = wind_beta
    end subroutine setup_ram_pressure_wind_tunnel


    !-------------------
    !--- Monte Carlo ---
    !-------------------
    ! Produces a randomized sample based on parameterizing mach number (M_s),
    ! plasma beta, and gamma. These are uniformly sampled from predefined bounds.
    ! Uses Gaussian Random Field (GRF) approach following Rosofsky & Huerta (2023)
    ! to generate smooth, divergence-free initial conditions.
    !
    subroutine setup_Monte_Carlo()
        integer :: rng_size
        integer, allocatable :: rng_seed(:)
        
        ! Physics parameters (to be sampled and passed to setup routines)
        real(8) :: gamma_val, M_s, beta_val
        real(8) :: V_0, B_0, c_s, V_A, M_A

        ! Initialize RNG with seed
        call random_seed(size=rng_size)
        allocate(rng_seed(rng_size))
        rng_seed(1) = seed
        do i = 2, rng_size
            rng_seed(i) = 1103515245 * rng_seed(i-1) + 12345
            rng_seed(i) = mod(rng_seed(i), 2**30)
        end do
        call random_seed(put=rng_seed)
        deallocate(rng_seed)

        ! Sample physics parameters: (gamma, M_s, beta) -> (V_0, B_0, c_s, ...)
        call sample_physics_parameters(gamma_val, M_s, beta_val, V_0, B_0, c_s, V_A, M_A)

        ! Generate initial conditions via Gaussian Random Fields
        call setup_GRF_fields(gamma_val, V_0, B_0)

    end subroutine setup_Monte_Carlo


    !-------------------------------------
    !--- Sample Physics Parameters -------
    !-------------------------------------
    ! Samples fundamental dimensionless parameters and computes derived scales
    ! 
    ! Outputs:
    !   - gamma_val : Specific heat ratio
    !   - M_s       : Sonic Mach number (V_0 / c_s)
    !   - beta_val  : Plasma beta (2*P_gas / B^2)
    !   - V_0       : Velocity scale [derived]
    !   - B_0       : Magnetic field scale [derived]
    !   - c_s       : Sound speed [derived]
    !   - V_A       : Alfven speed [derived]
    !   - M_A       : Alfven Mach number [derived]
    !
    subroutine sample_physics_parameters(gamma_val, M_s, beta_val, V_0, B_0, c_s, V_A, M_A)
        real(8), intent(out) :: gamma_val, M_s, beta_val
        real(8), intent(out) :: V_0, B_0, c_s, V_A, M_A
        
        real(8) :: rho_mean, P_mean
        real(8) :: rand_vals(3)
        

        ! STEP 1: Sample primary dimensionless parameters
        !
        call random_number(rand_vals)
        
        ! Gamma: specific heat ratio
        gamma_val = 1.2d0 + 0.5d0 * rand_vals(1)  ! Range: Unif(1.2, 1.7)
        !   - gamma ~ 5/3 ~ 1.67: Monatomic gas
        !   - gamma ~ 1.4: Diatomic gas
        !   - gamma ~ 1.2: Approaching isothermal
        
        ! Sonic Mach number: M_s = V_0 / c_s
        ! rand_vals(2) is always consumed to keep RNG state consistent across calls.
        if (target_M_s > 0.0d0) then
            M_s = target_M_s                                   ! stress-test override
        else
            M_s = 10.0d0**(log10(0.2d0) + (log10(2.0d0) - log10(0.2d0)) * rand_vals(2))
            M_s = min(max(M_s, 0.2d0), 2.0d0)
            ! Sample log10(M_s) uniformly in [log10(0.2), log10(2.0)]
            !   - ~33% in [0.2, 0.55)  : Subsonic
            !   - ~33% in [0.55, 1.7)  : Transonic/sonic
            !   - ~33% in [1.7, 2.0]   : Supersonic
        end if

        ! Plasma beta: beta = 2*P_gas / B^2
        ! rand_vals(3) is always consumed to keep RNG state consistent across calls.
        if (target_beta > 0.0d0) then
            beta_val = target_beta                             ! stress-test override
        else
            beta_val = 10.0d0**(log10(0.5d0) + (log10(5.0d0) - log10(0.5d0)) * rand_vals(3))
            beta_val = min(max(beta_val, 0.5d0), 5.0d0)
            ! Sample log10(beta) uniformly in [log10(0.5), log10(5.0)]
            !   - ~33% in [0.5, 0.7)   : Moderately to strongly magnetized
            !   - ~33% in [0.7, 2.2)   : Moderate magnetization (near equipartition)
            !   - ~33% in [2.2, 5.0]   : Weakly magnetized (gas pressure dominated)
        end if
        
        ! STEP 2: Fix normalized base state
        rho_mean = 1.0d0
        P_mean   = 1.0d0
        
        ! STEP 3: Derive physical scales from dimensionless parameters
        !
        ! Sound speed: c_s = sqrt(gamma * P / rho)
        c_s = sqrt(gamma_val * P_mean / rho_mean)
        
        ! Velocity scale: V_0 = M_s * c_s
        V_0 = M_s * c_s
        
        ! Magnetic field scale: B_0 = sqrt(2 * P / beta)
        B_0 = sqrt(2.0d0 * P_mean / beta_val)
        
        ! Alfven speed: V_A = B_0 / sqrt(rho)
        V_A = B_0 / sqrt(rho_mean)
        
        ! Alfven Mach number (derived): M_A = V_0 / V_A = M_s * sqrt(gamma * beta / 2)
        M_A = V_0 / (V_A + 1.0d-10)  ! Avoid division by zero

        ! STEP 4: Print sampled parameters        
        !print *, "=========================================="
        !print *, "Sampled Physics Parameters"
        !print *, "=========================================="
        !print *, "Primary Parameters (sampled):"
        !print *, "  gamma            =", gamma_val
        !print *, "  M_s (sonic Mach) =", M_s
        !print *, "  beta (plasma)    =", beta_val
        !print *, ""
        !print *, "Derived Scales:"
        !print *, "  c_s (sound speed)    =", c_s
        !print *, "  V_0 (velocity scale) =", V_0
        !print *, "  B_0 (B-field scale)  =", B_0
        !print *, "  V_A (Alfven speed)   =", V_A
        !print *, "  M_A (Alfven Mach)    =", M_A
        !print *, "=========================================="
        
    end subroutine sample_physics_parameters


    !---------------------------------------
    !--- Gaussian Random Field Generator ---
    !---------------------------------------
    ! Generates a single Gaussian Random Field on [0, boxsize]^2 using the
    ! radial basis function (RBF) kernel in Fourier space to enforce periodic BCs.
    !
    ! Method follows Rosofsky & Huerta (2023), Sec. 4.1:
    !   k_l(x1, x2) = exp(-||x1 - x2||^2 / (2 * l^2))
    !
    ! In Fourier space the RBF kernel has a Gaussian power spectrum:
    !   S(k) = exp(-0.5 * l^2 * |k|^2)
    ! where k is the physical wavenumber vector (rad / length unit).
    !
    ! The GRF is sampled by:
    !   1. Drawing independent complex Gaussian noise at each (kx, ky).
    !   2. Multiplying by sqrt(S(k)) to impose the RBF power spectrum.
    !   3. Inverse DFT back to real space (only the real part is kept).
    !
    ! Implementation note:
    !   The IDFT is computed as a sum of cosine/sine modes rather than
    !   calling an external FFT library, keeping the module self-contained.
    !   For grids with N > ~64 consider replacing the inner loops with a
    !   call to an FFT library (e.g. FFTW or MKL) for O(N^2 log N) scaling.
    !
    ! Inputs:
    !   l_scale  : RBF kernel length scale (controls spatial smoothness)
    !   field    : Output NxN real-valued GRF
    !
    subroutine generate_GRF(l_scale, field)
        real(8), intent(in)  :: l_scale
        real(8), intent(out) :: field(N, N)

        ! Fourier-space coefficient arrays (real and imaginary parts)
        real(8), allocatable :: fhat_re(:,:), fhat_im(:,:)

        ! Local scalars - all declared before any executable statements
        real(8) :: kx_val, ky_val, k_sq, S_k
        real(8) :: rand_u1, rand_u2, gauss_re, gauss_im
        real(8) :: phase_arg, norm_re
        integer :: ix, iy, kx_idx, ky_idx, kx_signed, ky_signed

        allocate(fhat_re(N, N), fhat_im(N, N))

        ! ----------------------------------------------------------------
        ! Step 1: Build spectral coefficients fhat(kx, ky)
        !
        ! Array layout: index 1..N maps to signed wavenumber 0..N/2-1, -N/2..-1
        ! (standard DFT ordering). Physical wavenumber:
        !   kx_phys = 2*pi * kx_signed / boxsize
        ! ----------------------------------------------------------------
        do ky_idx = 1, N
            do kx_idx = 1, N

                kx_signed = kx_idx - 1
                ky_signed = ky_idx - 1
                if (kx_signed > N/2) kx_signed = kx_signed - N
                if (ky_signed > N/2) ky_signed = ky_signed - N

                kx_val = twopi * dble(kx_signed) / boxsize
                ky_val = twopi * dble(ky_signed) / boxsize
                k_sq   = kx_val**2 + ky_val**2

                ! sqrt(S(k)): scale amplitudes so power ~ exp(-l^2*k^2/2)
                S_k = exp(-0.5d0 * l_scale**2 * k_sq)

                ! Box-Muller: two uniform samples -> complex Gaussian N(0,1)+iN(0,1)
                call random_number(rand_u1)
                call random_number(rand_u2)
                rand_u1  = max(rand_u1, 1.0d-15)
                gauss_re = sqrt(-2.0d0 * log(rand_u1)) * cos(twopi * rand_u2)
                gauss_im = sqrt(-2.0d0 * log(rand_u1)) * sin(twopi * rand_u2)

                fhat_re(kx_idx, ky_idx) = S_k * gauss_re
                fhat_im(kx_idx, ky_idx) = S_k * gauss_im

            end do
        end do

        ! ----------------------------------------------------------------
        ! Step 2: Enforce Hermitian symmetry so IDFT gives a real field.
        ! Zero and Nyquist modes must be purely real.
        ! ----------------------------------------------------------------
        fhat_im(1,     1)     = 0.0d0
        fhat_im(N/2+1, 1)     = 0.0d0
        fhat_im(1,     N/2+1) = 0.0d0
        fhat_im(N/2+1, N/2+1) = 0.0d0

        ! ----------------------------------------------------------------
        ! Step 3: Inverse DFT -> real-space field
        !
        ! f(ix,iy) = (1/N^2) * Re[ sum_{kx,ky} fhat(kx,ky)
        !                          * exp(i*2*pi*((kx-1)*(ix-1)+(ky-1)*(iy-1))/N) ]
        !
        ! NOTE: This is O(N^4). For large N replace with an FFT call, e.g.:
        !   fhat_cmplx = cmplx(fhat_re, fhat_im)
        !   call ifft2d(fhat_cmplx, field)   ! via FFTW dzfft2d / c_dfftw_plan
        ! ----------------------------------------------------------------
        field = 0.0d0
        do iy = 1, N
            do ix = 1, N
                norm_re = 0.0d0
                do ky_idx = 1, N
                    do kx_idx = 1, N
                        phase_arg = twopi * ( dble((kx_idx-1)*(ix-1)) &
                                            + dble((ky_idx-1)*(iy-1)) ) / dble(N)
                        norm_re = norm_re &
                                + fhat_re(kx_idx, ky_idx) * cos(phase_arg) &
                                - fhat_im(kx_idx, ky_idx) * sin(phase_arg)
                    end do
                end do
                field(ix, iy) = norm_re / dble(N*N)
            end do
        end do

        ! ----------------------------------------------------------------
        ! Step 4: Remove DC offset so the field has zero mean
        ! ----------------------------------------------------------------
        field = field - sum(field) / dble(N*N)

        deallocate(fhat_re, fhat_im)

    end subroutine generate_GRF


    !----------------------------------------------
    !--- Gaussian Random Field Initial Conditions --
    !----------------------------------------------
    ! Generates smooth, divergence-free MHD initial conditions following
    ! Rosofsky & Huerta (2023), Sec. 4.1.
    !
    ! Procedure:
    !   1. Sample two independent GRFs using the RBF kernel with l = l_scale
    !   2. Use GRF_1 as the vorticity stream function psi:
    !        v = c_psi * curl(psi) = c_psi * (d_psi/dy, -d_psi/dx)
    !      This guarantees div(v) = 0 identically.
    !   3. Use GRF_2 as the magnetic vector potential Az:
    !        B = c_A * curl(Az) = c_A * (dAz/dy, -dAz/dx)
    !      This guarantees div(B) = 0 identically.
    !   4. Scale v and B by c_psi = 0.1 and c_A = 0.005 (Rosofsky & Huerta values),
    !      then additionally rescale to match target V_0 and B_0 from physics sampling.
    !   5. Set uniform thermodynamic base state with small GRF perturbations.
    !
    subroutine setup_GRF_fields(gamma_val, V_0, B_0)
        real(8), intent(in) :: gamma_val, V_0, B_0

        real(8), allocatable :: psi(:,:), A_pot(:,:), grf_rho(:,:), grf_P(:,:)

        real(8), parameter :: c_psi = 0.05d0
        real(8), parameter :: c_A   = 0.001d0
        real(8), parameter :: rho_mean      = 1.0d0
        real(8), parameter :: P_mean        = 1.0d0
        real(8), parameter :: rho_pert_amp  = 0.1d0
        real(8), parameter :: P_pert_amp    = 0.05d0
        real(8), parameter :: target_cf_max = 3.0d0   ! max fast speed (tune with courant_fac)

        real(8) :: v_rms, B_rms, c_s_avg, P_avg
        real(8) :: c_s_loc, c_a_loc, c_f_loc, v_loc, total_max, scale
        real(8) :: l_scale, runif
        integer :: ix, iy, ixp, ixm, iyp, iym

        BC_xlo = BC_PERIODIC;  BC_xhi = BC_PERIODIC
        BC_ylo = BC_PERIODIC;  BC_yhi = BC_PERIODIC
        gamma = gamma_val

        allocate(psi(N,N), A_pot(N,N), grf_rho(N,N), grf_P(N,N))

        ! Step 1: Generate GRFs
        call random_number(runif)
        l_scale = 0.15d0 + 0.1d0 * runif
        call generate_GRF(l_scale, psi)
        call generate_GRF(l_scale, A_pot)
        call generate_GRF(l_scale, grf_rho)
        call generate_GRF(l_scale, grf_P)

        ! Step 2: Divergence-free velocity from stream function psi
        do iy = 1, N
            do ix = 1, N
                ixp = mod(ix,    N) + 1
                ixm = mod(ix-2+N, N) + 1
                iyp = mod(iy,    N) + 1
                iym = mod(iy-2+N, N) + 1
                vx(ix,iy) =  c_psi * (psi(ix,iyp) - psi(ix,iym)) / (2.0d0*dx)
                vy(ix,iy) = -c_psi * (psi(ixp,iy) - psi(ixm,iy)) / (2.0d0*dx)
            end do
        end do

        ! Step 3: Scale velocity to target V_0
        v_rms = sqrt(sum(vx**2 + vy**2) / dble(N*N))
        if (v_rms > 1.0d-10) then
            vx = vx * (V_0 / v_rms)
            vy = vy * (V_0 / v_rms)
        end if

        ! Step 4: Divergence-free B from magnetic potential
        Az = c_A * A_pot
        call compute_curl_2d(Az, dx, N, N, b_x, b_y)
        call average_face_to_cell_B(b_x, b_y, N, N, Bx, By)

        ! Step 5: Scale B to target B_0
        B_rms = sqrt(sum(Bx**2 + By**2) / dble(N*N))
        if (B_rms > 1.0d-10) then
            Az = Az * (B_0 / B_rms)
            Bx = Bx * (B_0 / B_rms)
            By = By * (B_0 / B_rms)
            ! Also rescale face-centered fields so CT stays consistent
            b_x = b_x * (B_0 / B_rms)
            b_y = b_y * (B_0 / B_rms)
        else
            Az = 0.0d0
            Bx = 0.1d0 * B_0
            By = 0.0d0
        end if
        if (allocated(Bmag)) Bmag = sqrt(Bx**2 + By**2)

        ! Step 6: Set rho and P BEFORE the speed cap (they're needed for c_s)
        if (maxval(abs(grf_rho)) > 1.0d-10) &
            grf_rho = grf_rho / maxval(abs(grf_rho))
        if (maxval(abs(grf_P)) > 1.0d-10) &
            grf_P = grf_P / maxval(abs(grf_P))

        rho = max(rho_mean * (1.0d0 + rho_pert_amp * grf_rho), 0.1d0)
        P   = max(P_mean   * (1.0d0 + P_pert_amp   * grf_P),   0.1d0)

        ! Step 7: Speed cap - only rescale VELOCITY, not B
        !   B contributes to c_f but is already set to the physically correct
        !   scale via beta. Squashing it here would break the sampled beta.
        total_max = 0.0d0
        do iy = 1, N
            do ix = 1, N
                c_s_loc   = sqrt(gamma * P(ix,iy) / rho(ix,iy))
                c_a_loc   = sqrt((Bx(ix,iy)**2 + By(ix,iy)**2) / rho(ix,iy))
                c_f_loc   = sqrt(c_s_loc**2 + c_a_loc**2)
                v_loc     = sqrt(vx(ix,iy)**2 + vy(ix,iy)**2)
                total_max = max(total_max, c_f_loc + v_loc)
            end do
        end do

        if (total_max > target_cf_max) then
            scale = target_cf_max / total_max
            vx = vx * scale
            vy = vy * scale
            ! B is NOT rescaled here - beta is a sampled physics parameter
        end if

        ! Step 8: Diagnostics
        v_rms   = sqrt(sum(vx**2 + vy**2) / dble(N*N))
        B_rms   = sqrt(sum(Bx**2 + By**2) / dble(N*N))
        P_avg   = sum(P) / dble(N*N)
        c_s_avg = sqrt(gamma * P_avg / (sum(rho) / dble(N*N)))

        gamma_actual = gamma
        M_s_actual   = v_rms  / (c_s_avg + 1.0d-16)
        beta_actual  = 2.0d0 * P_avg / (B_rms**2 + 1.0d-16)

        !print *, ""
        !print *, "GRF Initial Conditions - Realized Values:"
        !print *, "  gamma =", gamma_actual
        !print *, "  M_s   =", M_s_actual
        !print *, "  beta  =", beta_actual
        !print *, "  l_scale (RBF) =", l_scale
        !print *, ""
        !print *, "Field Statistics:"
        !print *, "  rho: min/mean/max =", minval(rho), sum(rho)/dble(N*N), maxval(rho)
        !print *, "  |v|: RMS/max      =", v_rms, maxval(sqrt(vx**2 + vy**2))
        !print *, "  |B|: RMS/max      =", B_rms, maxval(Bmag)
        !print *, ""

        ! Convert to total pressure for setup
        P = P + 0.5d0*(Bx*Bx + By*By)
        deallocate(psi, A_pot, grf_rho, grf_P)

    end subroutine setup_GRF_fields


end module mhd_init
