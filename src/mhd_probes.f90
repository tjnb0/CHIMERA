module mhd_probes
    use mhd_config, only: problem_type, probe_preset_argument
    use mhd_init, only: N, domain_min, domain_max, dx, wind_case_name, wind_cloud_radius, &
                        wind_probe_center_x, wind_probe_center_y
    use mhd_tracer, only: tracer_enabled, cme_fraction, sync_cell_cme_fraction_from_conserved

    implicit none
    private

    integer, parameter, public :: probe_sensor_count_x = 5
    integer, parameter, public :: probe_sensor_count_y = 5
    integer, parameter, public :: probe_channel_count = 7

    logical, public :: probes_enabled = .false.
    integer, public :: probe_sample_count = 0
    character(len=64), public :: probe_preset_name = "none"

    real(8), allocatable, public :: probe_sensor_x(:,:), probe_sensor_y(:,:)
    real(8), allocatable, public :: probe_time(:)
    real(8), allocatable, public :: probe_signals(:,:,:,:)

    public :: configure_probe_preset_from_runtime
    public :: initialize_probe_storage
    public :: release_probe_storage
    public :: record_probe_sample
    public :: get_probe_channel_name

contains

    pure function lower_case_local(text) result(lowered)
        character(len=*), intent(in) :: text
        character(len=len(text)) :: lowered
        integer :: idx, code

        lowered = text
        do idx = 1, len(text)
            code = iachar(lowered(idx:idx))
            if (code >= iachar('A') .and. code <= iachar('Z')) lowered(idx:idx) = achar(code + 32)
        end do
    end function lower_case_local


    subroutine clear_probe_runtime_state()
        probes_enabled = .false.
        probe_sample_count = 0
        probe_preset_name = "none"
    end subroutine clear_probe_runtime_state


    subroutine configure_probe_preset_from_runtime()
        character(len=64) :: requested

        call release_probe_storage()
        call clear_probe_runtime_state()

        requested = trim(adjustl(lower_case_local(probe_preset_argument)))
        if (len_trim(requested) == 0) then
            if (problem_type == 6 .and. trim(wind_case_name) == "cme_surrogate_v1") then
                requested = "cme_surrogate_v1"
            else
                requested = "none"
            end if
        end if

        select case (trim(requested))
            case ("none")
                return

            case ("cme_surrogate_v1")
                probes_enabled = .true.
                probe_preset_name = "cme_surrogate_v1"
                allocate(probe_sensor_x(probe_sensor_count_x, probe_sensor_count_y))
                allocate(probe_sensor_y(probe_sensor_count_x, probe_sensor_count_y))
                call populate_cme_surrogate_layout()

            case default
                print *, "ERROR: Unknown probe_preset='", trim(probe_preset_argument), "'"
                print *, "Valid probe_preset values: cme_surrogate_v1"
                stop
        end select
    end subroutine configure_probe_preset_from_runtime


    subroutine populate_cme_surrogate_layout()
        real(8) :: offsets(5)
        integer :: ix, iy

        offsets = [ &
            -wind_cloud_radius, &
            -0.5d0 * wind_cloud_radius, &
             0.0d0, &
             0.5d0 * wind_cloud_radius, &
             wind_cloud_radius &
        ]

        do iy = 1, probe_sensor_count_y
            do ix = 1, probe_sensor_count_x
                probe_sensor_x(ix, iy) = wind_probe_center_x + offsets(ix)
                probe_sensor_y(ix, iy) = wind_probe_center_y + offsets(iy)
            end do
        end do
    end subroutine populate_cme_surrogate_layout


    subroutine initialize_probe_storage()
        if (.not. probes_enabled) return
        if (.not. allocated(probe_sensor_x) .or. .not. allocated(probe_sensor_y)) then
            error stop "initialize_probe_storage: probe layout must be configured before allocation"
        end if

        probe_sample_count = 0
        call ensure_probe_capacity(512)
    end subroutine initialize_probe_storage


    subroutine release_probe_storage()
        if (allocated(probe_sensor_x)) deallocate(probe_sensor_x)
        if (allocated(probe_sensor_y)) deallocate(probe_sensor_y)
        if (allocated(probe_time)) deallocate(probe_time)
        if (allocated(probe_signals)) deallocate(probe_signals)
        call clear_probe_runtime_state()
    end subroutine release_probe_storage


    subroutine ensure_probe_capacity(required_capacity)
        integer, intent(in) :: required_capacity
        integer :: old_capacity, new_capacity
        real(8), allocatable :: time_tmp(:)
        real(8), allocatable :: signal_tmp(:,:,:,:)

        old_capacity = 0
        if (allocated(probe_time)) old_capacity = size(probe_time)
        if (old_capacity >= required_capacity) return

        new_capacity = max(required_capacity, max(512, 2 * max(1, old_capacity)))

        allocate(time_tmp(new_capacity))
        allocate(signal_tmp(new_capacity, probe_sensor_count_x, probe_sensor_count_y, probe_channel_count))
        time_tmp = 0.0d0
        signal_tmp = 0.0d0

        if (old_capacity > 0) then
            time_tmp(1:old_capacity) = probe_time
            signal_tmp(1:old_capacity, :, :, :) = probe_signals
            deallocate(probe_time)
            deallocate(probe_signals)
        end if

        call move_alloc(time_tmp, probe_time)
        call move_alloc(signal_tmp, probe_signals)
    end subroutine ensure_probe_capacity


    subroutine record_probe_sample(sample_time, rho_field, p_field, vx_field, vy_field, bx_field, by_field)
        real(8), intent(in) :: sample_time
        real(8), intent(in) :: rho_field(N, N), p_field(N, N), vx_field(N, N), vy_field(N, N)
        real(8), intent(in) :: bx_field(N, N), by_field(N, N)

        real(8) :: cme_local(N, N)
        integer :: ix, iy, sample_index

        if (.not. probes_enabled) return

        call ensure_probe_capacity(probe_sample_count + 1)

        cme_local = 0.0d0
        if (tracer_enabled) then
            call sync_cell_cme_fraction_from_conserved()
            cme_local = cme_fraction
        end if

        sample_index = probe_sample_count + 1
        probe_time(sample_index) = sample_time
        do iy = 1, probe_sensor_count_y
            do ix = 1, probe_sensor_count_x
                probe_signals(sample_index, ix, iy, 1) = bilinear_sample(rho_field, probe_sensor_x(ix, iy), probe_sensor_y(ix, iy))
                probe_signals(sample_index, ix, iy, 2) = bilinear_sample(p_field,   probe_sensor_x(ix, iy), probe_sensor_y(ix, iy))
                probe_signals(sample_index, ix, iy, 3) = bilinear_sample(vx_field,  probe_sensor_x(ix, iy), probe_sensor_y(ix, iy))
                probe_signals(sample_index, ix, iy, 4) = bilinear_sample(vy_field,  probe_sensor_x(ix, iy), probe_sensor_y(ix, iy))
                probe_signals(sample_index, ix, iy, 5) = bilinear_sample(bx_field,  probe_sensor_x(ix, iy), probe_sensor_y(ix, iy))
                probe_signals(sample_index, ix, iy, 6) = bilinear_sample(by_field,  probe_sensor_x(ix, iy), probe_sensor_y(ix, iy))
                probe_signals(sample_index, ix, iy, 7) = bilinear_sample(cme_local, probe_sensor_x(ix, iy), probe_sensor_y(ix, iy))
            end do
        end do

        probe_sample_count = sample_index
    end subroutine record_probe_sample


    real(8) function bilinear_sample(field, x_pos, y_pos)
        real(8), intent(in) :: field(N, N)
        real(8), intent(in) :: x_pos, y_pos

        integer :: ix0, ix1, iy0, iy1
        real(8) :: x_index, y_index, wx, wy
        real(8) :: q00, q10, q01, q11

        x_index = (x_pos - domain_min) / dx + 0.5d0
        y_index = (y_pos - domain_min) / dx + 0.5d0

        call interpolation_indices(x_index, N, ix0, ix1, wx)
        call interpolation_indices(y_index, N, iy0, iy1, wy)

        q00 = field(ix0, iy0)
        q10 = field(ix1, iy0)
        q01 = field(ix0, iy1)
        q11 = field(ix1, iy1)

        bilinear_sample = (1.0d0 - wx) * (1.0d0 - wy) * q00 &
                        + wx * (1.0d0 - wy) * q10 &
                        + (1.0d0 - wx) * wy * q01 &
                        + wx * wy * q11
    end function bilinear_sample


    subroutine interpolation_indices(coord_index, n_cells, idx0, idx1, weight_high)
        real(8), intent(in) :: coord_index
        integer, intent(in) :: n_cells
        integer, intent(out) :: idx0, idx1
        real(8), intent(out) :: weight_high

        if (coord_index <= 1.0d0) then
            idx0 = 1
            idx1 = 1
            weight_high = 0.0d0
        else if (coord_index >= dble(n_cells)) then
            idx0 = n_cells
            idx1 = n_cells
            weight_high = 0.0d0
        else
            idx0 = int(floor(coord_index))
            idx0 = max(1, min(n_cells - 1, idx0))
            idx1 = idx0 + 1
            weight_high = coord_index - dble(idx0)
        end if
    end subroutine interpolation_indices


    pure function get_probe_channel_name(channel_index) result(name)
        integer, intent(in) :: channel_index
        character(len=16) :: name

        select case (channel_index)
            case (1)
                name = "rho"
            case (2)
                name = "P"
            case (3)
                name = "Vx"
            case (4)
                name = "Vy"
            case (5)
                name = "Bx"
            case (6)
                name = "By"
            case (7)
                name = "cme_fraction"
            case default
                name = "unknown"
        end select
    end function get_probe_channel_name

end module mhd_probes
