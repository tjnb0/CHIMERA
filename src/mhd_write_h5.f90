module mhd_write_h5
    !--------------------------------------------------------------------
    ! Purpose: Write the simulated primitive / conserved field data to 
    !          a single HDF5 output file with physics parameters
    !--------------------------------------------------------------------
    use hdf5
    use mhd_config, only: N, problem_type, BC_PERIODIC, BC_FIXED, BC_OUTFLOW, BC_INFLOW
    use mhd_init, only: domain_min, domain_max, domain_length, dx, gamma_actual, wind_case_name, wind_case_argument, &
                        wind_case_metadata_active, wind_pressure_equilibrium, &
                        wind_cloud_center_x, wind_cloud_center_y, wind_cloud_radius, wind_interface_width, &
                        wind_density_contrast, wind_ambient_rho, wind_ambient_pth, wind_ambient_vx, wind_ambient_vy, &
                        wind_ambient_bx, wind_ambient_by, wind_cloud_vx, wind_cloud_vy, wind_sonic_mach, &
                        wind_alfven_mach, wind_fast_mach, wind_beta, wind_ram_pressure, wind_cloud_crushing_time, &
                        wind_final_time, wind_cells_per_radius, BC_xlo, BC_xhi, BC_ylo, BC_yhi
    implicit none
    private
    public write_prims_to_hdf5, write_probe_hdf5

contains

    subroutine write_prims_to_hdf5(filename, rho_dat, P_dat, Bx_dat, By_dat, Vx_dat, Vy_dat, &
                                   time_dat, gamma_val, M_s_val, beta_val, cme_fraction_dat,  &
                                   tracer_enabled_flag, cme_inflow_fraction_val,                &
                                   tracer_pre_min_val, tracer_pre_max_val,                      &
                                   tracer_post_min_val, tracer_post_max_val,                    &
                                   tracer_mass_correction_val, initial_tracer_mass_val,         &
                                   tracer_boundary_net_dat,                                      &
                                   tracer_boundary_xlo_dat, tracer_boundary_xhi_dat,            &
                                   tracer_boundary_ylo_dat, tracer_boundary_yhi_dat)
        implicit none

        character(len=*), intent(in) :: filename
        character(len=5) :: int_string
        real(kind=8), dimension(:,:,:), intent(in) :: rho_dat, P_dat, Bx_dat, By_dat, Vx_dat, Vy_dat
        real(kind=8), dimension(:), intent(in) :: time_dat
        real(kind=8), intent(in) :: gamma_val, M_s_val, beta_val
        real(kind=8), dimension(:,:,:), intent(in), optional :: cme_fraction_dat
        logical, intent(in), optional :: tracer_enabled_flag
        real(kind=8), intent(in), optional :: cme_inflow_fraction_val
        real(kind=8), intent(in), optional :: tracer_pre_min_val, tracer_pre_max_val
        real(kind=8), intent(in), optional :: tracer_post_min_val, tracer_post_max_val
        real(kind=8), intent(in), optional :: tracer_mass_correction_val
        real(kind=8), intent(in), optional :: initial_tracer_mass_val
        real(kind=8), dimension(:), intent(in), optional :: tracer_boundary_net_dat
        real(kind=8), dimension(:), intent(in), optional :: tracer_boundary_xlo_dat
        real(kind=8), dimension(:), intent(in), optional :: tracer_boundary_xhi_dat
        real(kind=8), dimension(:), intent(in), optional :: tracer_boundary_ylo_dat
        real(kind=8), dimension(:), intent(in), optional :: tracer_boundary_yhi_dat
        
        integer :: error
        integer(HSIZE_T) :: data_dims(2), time_dims(1), scalar_dims(1)
        integer(HID_T)   :: file_id, group_id1, group_id2, group_id3, group_id4, group_id5
        integer(HID_T)   :: group_id6, group_id7, group_id8, group_id_params, group_id_meta, group_id_budget
        integer(HID_T)   :: group_id_domain, group_id_wind
        integer(HID_T)   :: dspace_id, dset_id
        integer :: i
        logical :: write_tracer_group, write_tracer_metadata, write_tracer_budget, write_wind_metadata

        ! Initialize error
        error = 0  
        write_tracer_group = present(cme_fraction_dat) .and. present(tracer_enabled_flag) .and. tracer_enabled_flag
        write_tracer_metadata = present(tracer_enabled_flag)
        write_tracer_budget = write_tracer_group .and. present(tracer_boundary_net_dat) .and. present(tracer_boundary_xlo_dat) .and. &
                              present(tracer_boundary_xhi_dat) .and. present(tracer_boundary_ylo_dat) .and. &
                              present(tracer_boundary_yhi_dat)
        write_wind_metadata = problem_type == 6 .and. wind_case_metadata_active

        ! Open interface
        call h5open_f(error)

        ! Open file (create / overwrite)
        call h5fcreate_f(filename, H5F_ACC_TRUNC_F, file_id, error)
        if (error /= 0) then
            print *, "Error opening file"
            stop
        end if

        ! Create groups for each field
        call h5gcreate_f(file_id, "rho", group_id1, error)
        call h5gcreate_f(file_id, "P",  group_id2, error)
        call h5gcreate_f(file_id, "Bx", group_id3, error)
        call h5gcreate_f(file_id, "By", group_id4, error)
        call h5gcreate_f(file_id, "Vx", group_id5, error)
        call h5gcreate_f(file_id, "Vy", group_id6, error)
        call h5gcreate_f(file_id, "time", group_id7, error)
        call h5gcreate_f(file_id, "parameters", group_id_params, error)
        call h5gcreate_f(file_id, "domain_metadata", group_id_domain, error)
        if (write_tracer_group) call h5gcreate_f(file_id, "cme_fraction", group_id8, error)
        if (write_tracer_metadata) call h5gcreate_f(file_id, "cme_fraction_metadata", group_id_meta, error)
        if (write_tracer_budget) call h5gcreate_f(file_id, "cme_fraction_budget", group_id_budget, error)
        if (write_wind_metadata) call h5gcreate_f(file_id, "wind_tunnel_metadata", group_id_wind, error)
        if (error /= 0) then
            print *, "Error creating groups"
            stop
        end if


        ! Loop over snapshots (existing code unchanged)
        do i = 1, size(rho_dat, 1)

            data_dims = [size(rho_dat, 2), size(rho_dat, 3)]
            call h5screate_simple_f(2, data_dims, dspace_id, error)
            if (error /= 0) then
                print *, "Error creating dataspace"
                stop
            end if

            write(int_string, '(I0)') i  

            !--- Create dataset for rho ---
            call h5dcreate_f(group_id1, "SNAPSHOT"//trim(int_string), H5T_NATIVE_DOUBLE, dspace_id, dset_id, error)
            if (error /= 0) then
                print *, "Error creating dataset for rho"
                stop
            end if
            call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, rho_dat(i, :, :), data_dims, error)
            if (error /= 0) then
                print *, "Error writing data for rho"
                stop
            end if
            call h5dclose_f(dset_id, error)

            !--- Create dataset for P ---
            call h5dcreate_f(group_id2, "SNAPSHOT"//trim(int_string), H5T_NATIVE_DOUBLE, dspace_id, dset_id, error)
            if (error /= 0) then
                print *, "Error creating dataset for P"
                stop
            end if
            call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, P_dat(i, :, :), data_dims, error)
            if (error /= 0) then
                print *, "Error writing data for P"
                stop
            end if
            call h5dclose_f(dset_id, error)

            !--- Create dataset for Bx ---
            call h5dcreate_f(group_id3, "SNAPSHOT"//trim(int_string), H5T_NATIVE_DOUBLE, dspace_id, dset_id, error)
            if (error /= 0) then
                print *, "Error creating dataset for Bx"
                stop
            end if
            call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, Bx_dat(i, :, :), data_dims, error)
            if (error /= 0) then
                print *, "Error writing data for Bx"
                stop
            end if
            call h5dclose_f(dset_id, error)

            !--- Create dataset for By ---
            call h5dcreate_f(group_id4, "SNAPSHOT"//trim(int_string), H5T_NATIVE_DOUBLE, dspace_id, dset_id, error)
            if (error /= 0) then
                print *, "Error creating dataset for By"
                stop
            end if
            call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, By_dat(i, :, :), data_dims, error)
            if (error /= 0) then
                print *, "Error writing data for By"
                stop
            end if
            call h5dclose_f(dset_id, error)

            !--- Create dataset for Vx ---
            call h5dcreate_f(group_id5, "SNAPSHOT"//trim(int_string), H5T_NATIVE_DOUBLE, dspace_id, dset_id, error)
            if (error /= 0) then
                print *, "Error creating dataset for Vx"
                stop
            end if
            call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, Vx_dat(i, :, :), data_dims, error)
            if (error /= 0) then
                print *, "Error writing data for Vx"
                stop
            end if
            call h5dclose_f(dset_id, error)

            !--- Create dataset for Vy ---
            call h5dcreate_f(group_id6, "SNAPSHOT"//trim(int_string), H5T_NATIVE_DOUBLE, dspace_id, dset_id, error)
            if (error /= 0) then
                print *, "Error creating dataset for Vy"
                stop
            end if
            call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, Vy_dat(i, :, :), data_dims, error)
            if (error /= 0) then
                print *, "Error writing data for Vy"
                stop
            end if
            call h5dclose_f(dset_id, error)

            if (write_tracer_group) then
                call h5dcreate_f(group_id8, "SNAPSHOT"//trim(int_string), H5T_NATIVE_DOUBLE, dspace_id, dset_id, error)
                if (error /= 0) then
                    print *, "Error creating dataset for cme_fraction"
                    stop
                end if
                call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, cme_fraction_dat(i, :, :), data_dims, error)
                if (error /= 0) then
                    print *, "Error writing data for cme_fraction"
                    stop
                end if
                call h5dclose_f(dset_id, error)
            end if

            call h5sclose_f(dspace_id, error)

        end do

        !--- Write 1D time array ---
        time_dims = [size(time_dat)]
        call h5screate_simple_f(1, time_dims, dspace_id, error)
        call h5dcreate_f(group_id7, "sim_time", H5T_NATIVE_DOUBLE, dspace_id, dset_id, error)
        call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, time_dat, time_dims, error)
        call h5dclose_f(dset_id, error)
        call h5sclose_f(dspace_id, error)

        ! Write physics parameters as scalar datasets
        scalar_dims(1) = 1
        call h5screate_simple_f(1, scalar_dims, dspace_id, error)
        
        ! Write gamma
        call h5dcreate_f(group_id_params, "gamma", H5T_NATIVE_DOUBLE, dspace_id, dset_id, error)
        call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, gamma_val, scalar_dims, error)
        call h5dclose_f(dset_id, error)
        
        ! Write M_s
        call h5dcreate_f(group_id_params, "M_s", H5T_NATIVE_DOUBLE, dspace_id, dset_id, error)
        call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, M_s_val, scalar_dims, error)
        call h5dclose_f(dset_id, error)
        
        ! Write beta
        call h5dcreate_f(group_id_params, "beta", H5T_NATIVE_DOUBLE, dspace_id, dset_id, error)
        call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, beta_val, scalar_dims, error)
        call h5dclose_f(dset_id, error)
        
        call h5sclose_f(dspace_id, error)

        call write_real_scalar_dataset(group_id_domain, "domain_min", domain_min)
        call write_real_scalar_dataset(group_id_domain, "domain_max", domain_max)
        call write_real_scalar_dataset(group_id_domain, "domain_length", domain_length)
        call write_integer_scalar_dataset(group_id_domain, "N", N)
        call write_real_scalar_dataset(group_id_domain, "dx", dx)

        if (write_tracer_metadata) then
            call write_string_dataset(group_id_meta, "tracer_name", "cme_fraction")
            call write_string_dataset(group_id_meta, "description", "Mass fraction of cloud/CME-origin material")
            call write_string_dataset(group_id_meta, "intended_range", "[0, 1]")
            call write_string_dataset(group_id_meta, "evolved_conserved_quantity", "q_cme = rho * C_cme")
            call write_integer_scalar_dataset(group_id_meta, "enabled", merge(1, 0, tracer_enabled_flag))
            if (present(cme_inflow_fraction_val)) then
                call write_real_scalar_dataset(group_id_meta, "ambient_inflow_fraction", cme_inflow_fraction_val)
            else
                call write_real_scalar_dataset(group_id_meta, "ambient_inflow_fraction", 0.0d0)
            end if
            if (present(tracer_pre_min_val)) then
                call write_real_scalar_dataset(group_id_meta, "preclip_min", tracer_pre_min_val)
            else
                call write_real_scalar_dataset(group_id_meta, "preclip_min", 0.0d0)
            end if
            if (present(tracer_pre_max_val)) then
                call write_real_scalar_dataset(group_id_meta, "preclip_max", tracer_pre_max_val)
            else
                call write_real_scalar_dataset(group_id_meta, "preclip_max", 0.0d0)
            end if
            if (present(tracer_post_min_val)) then
                call write_real_scalar_dataset(group_id_meta, "postclip_min", tracer_post_min_val)
            else
                call write_real_scalar_dataset(group_id_meta, "postclip_min", 0.0d0)
            end if
            if (present(tracer_post_max_val)) then
                call write_real_scalar_dataset(group_id_meta, "postclip_max", tracer_post_max_val)
            else
                call write_real_scalar_dataset(group_id_meta, "postclip_max", 0.0d0)
            end if
            if (present(tracer_mass_correction_val)) then
                call write_real_scalar_dataset(group_id_meta, "mass_correction", tracer_mass_correction_val)
            else
                call write_real_scalar_dataset(group_id_meta, "mass_correction", 0.0d0)
            end if
            if (present(initial_tracer_mass_val)) then
                call write_real_scalar_dataset(group_id_meta, "initial_tracer_mass", initial_tracer_mass_val)
            else
                call write_real_scalar_dataset(group_id_meta, "initial_tracer_mass", 0.0d0)
            end if
        end if

        if (write_wind_metadata) then
            call write_string_dataset(group_id_wind, "wind_case", trim(wind_case_name))
            call write_string_dataset(group_id_wind, "wind_case_argument", trim(wind_case_argument))
            call write_integer_scalar_dataset(group_id_wind, "pressure_equilibrium", merge(1, 0, wind_pressure_equilibrium))
            call write_real_scalar_dataset(group_id_wind, "cloud_center_x", wind_cloud_center_x)
            call write_real_scalar_dataset(group_id_wind, "cloud_center_y", wind_cloud_center_y)
            call write_real_scalar_dataset(group_id_wind, "cloud_radius", wind_cloud_radius)
            call write_real_scalar_dataset(group_id_wind, "interface_width", wind_interface_width)
            call write_real_scalar_dataset(group_id_wind, "density_contrast", wind_density_contrast)
            call write_real_scalar_dataset(group_id_wind, "ambient_rho", wind_ambient_rho)
            call write_real_scalar_dataset(group_id_wind, "ambient_thermal_pressure", wind_ambient_pth)
            call write_real_scalar_dataset(group_id_wind, "ambient_vx", wind_ambient_vx)
            call write_real_scalar_dataset(group_id_wind, "ambient_vy", wind_ambient_vy)
            call write_real_scalar_dataset(group_id_wind, "ambient_bx", wind_ambient_bx)
            call write_real_scalar_dataset(group_id_wind, "ambient_by", wind_ambient_by)
            call write_real_scalar_dataset(group_id_wind, "cloud_initial_vx", wind_cloud_vx)
            call write_real_scalar_dataset(group_id_wind, "cloud_initial_vy", wind_cloud_vy)
            call write_real_scalar_dataset(group_id_wind, "gamma", gamma_actual)
            call write_real_scalar_dataset(group_id_wind, "beta", wind_beta)
            call write_real_scalar_dataset(group_id_wind, "sonic_mach", wind_sonic_mach)
            call write_real_scalar_dataset(group_id_wind, "alfven_mach", wind_alfven_mach)
            call write_real_scalar_dataset(group_id_wind, "fast_mach", wind_fast_mach)
            call write_real_scalar_dataset(group_id_wind, "ram_pressure", wind_ram_pressure)
            call write_real_scalar_dataset(group_id_wind, "cloud_crushing_time", wind_cloud_crushing_time)
            call write_real_scalar_dataset(group_id_wind, "final_time", wind_final_time)
            call write_real_scalar_dataset(group_id_wind, "cells_per_cloud_radius", wind_cells_per_radius)
            call write_string_dataset(group_id_wind, "boundary_xlo", boundary_name(BC_xlo))
            call write_string_dataset(group_id_wind, "boundary_xhi", boundary_name(BC_xhi))
            call write_string_dataset(group_id_wind, "boundary_ylo", boundary_name(BC_ylo))
            call write_string_dataset(group_id_wind, "boundary_yhi", boundary_name(BC_yhi))
        end if

        if (write_tracer_budget) then
            call write_real_vector_dataset(group_id_budget, "net_domain_mass_change", tracer_boundary_net_dat)
            call write_real_vector_dataset(group_id_budget, "xlo_domain_mass_change", tracer_boundary_xlo_dat)
            call write_real_vector_dataset(group_id_budget, "xhi_domain_mass_change", tracer_boundary_xhi_dat)
            call write_real_vector_dataset(group_id_budget, "ylo_domain_mass_change", tracer_boundary_ylo_dat)
            call write_real_vector_dataset(group_id_budget, "yhi_domain_mass_change", tracer_boundary_yhi_dat)
        end if

        ! Close groups and file
        call h5gclose_f(group_id1, error)
        call h5gclose_f(group_id2, error)
        call h5gclose_f(group_id3, error)
        call h5gclose_f(group_id4, error)
        call h5gclose_f(group_id5, error)
        call h5gclose_f(group_id6, error)
        call h5gclose_f(group_id7, error)
        call h5gclose_f(group_id_domain, error)
        if (write_tracer_group) call h5gclose_f(group_id8, error)
        call h5gclose_f(group_id_params, error)
        if (write_tracer_metadata) call h5gclose_f(group_id_meta, error)
        if (write_tracer_budget) call h5gclose_f(group_id_budget, error)
        if (write_wind_metadata) call h5gclose_f(group_id_wind, error)
        call h5fclose_f(file_id, error)

        call h5close_f(error)

    end subroutine write_prims_to_hdf5


    subroutine write_probe_hdf5(filename, time_dat, sensor_x, sensor_y, signal_dat, preset_name)
        character(len=*), intent(in) :: filename
        real(kind=8), dimension(:), intent(in) :: time_dat
        real(kind=8), dimension(:, :), intent(in) :: sensor_x, sensor_y
        real(kind=8), dimension(:, :, :, :), intent(in) :: signal_dat
        character(len=*), intent(in) :: preset_name

        integer :: error, channel_index
        integer(HID_T) :: file_id, group_id_time, group_id_signals, group_id_meta

        call h5open_f(error)
        call h5fcreate_f(filename, H5F_ACC_TRUNC_F, file_id, error)
        if (error /= 0) then
            print *, "Error opening probe file"
            stop
        end if

        call h5gcreate_f(file_id, "time", group_id_time, error)
        call h5gcreate_f(file_id, "signals", group_id_signals, error)
        call h5gcreate_f(file_id, "metadata", group_id_meta, error)
        if (error /= 0) then
            print *, "Error creating probe groups"
            stop
        end if

        call write_real_vector_dataset(group_id_time, "sim_time", time_dat)
        call write_real_matrix_dataset(file_id, "sensor_x", sensor_x)
        call write_real_matrix_dataset(file_id, "sensor_y", sensor_y)
        do channel_index = 1, size(signal_dat, 4)
            call write_real_cube_dataset(group_id_signals, trim(probe_channel_name(channel_index)), signal_dat(:, :, :, channel_index))
        end do
        call write_string_dataset(group_id_meta, "probe_preset", trim(preset_name))
        call write_string_dataset(group_id_meta, "sampling_mode", "native_timestep")
        call write_integer_scalar_dataset(group_id_meta, "sensor_count_x", size(sensor_x, 1))
        call write_integer_scalar_dataset(group_id_meta, "sensor_count_y", size(sensor_x, 2))
        call write_integer_scalar_dataset(group_id_meta, "channel_count", size(signal_dat, 4))

        call h5gclose_f(group_id_time, error)
        call h5gclose_f(group_id_signals, error)
        call h5gclose_f(group_id_meta, error)
        call h5fclose_f(file_id, error)
        call h5close_f(error)
    end subroutine write_probe_hdf5


    subroutine write_real_scalar_dataset(group_id, dataset_name, value)
        integer(HID_T), intent(in) :: group_id
        character(len=*), intent(in) :: dataset_name
        real(kind=8), intent(in) :: value

        integer :: error
        integer(HSIZE_T) :: scalar_dims(1)
        integer(HID_T) :: dspace_id, dset_id

        scalar_dims(1) = 1
        call h5screate_simple_f(1, scalar_dims, dspace_id, error)
        call h5dcreate_f(group_id, dataset_name, H5T_NATIVE_DOUBLE, dspace_id, dset_id, error)
        call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, value, scalar_dims, error)
        call h5dclose_f(dset_id, error)
        call h5sclose_f(dspace_id, error)
    end subroutine write_real_scalar_dataset


    subroutine write_real_vector_dataset(group_id, dataset_name, values)
        integer(HID_T), intent(in) :: group_id
        character(len=*), intent(in) :: dataset_name
        real(kind=8), dimension(:), intent(in) :: values

        integer :: error
        integer(HSIZE_T) :: vector_dims(1)
        integer(HID_T) :: dspace_id, dset_id

        vector_dims(1) = size(values)
        call h5screate_simple_f(1, vector_dims, dspace_id, error)
        call h5dcreate_f(group_id, dataset_name, H5T_NATIVE_DOUBLE, dspace_id, dset_id, error)
        call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, values, vector_dims, error)
        call h5dclose_f(dset_id, error)
        call h5sclose_f(dspace_id, error)
    end subroutine write_real_vector_dataset


    subroutine write_real_matrix_dataset(group_id, dataset_name, values)
        integer(HID_T), intent(in) :: group_id
        character(len=*), intent(in) :: dataset_name
        real(kind=8), dimension(:, :), intent(in) :: values

        integer :: error
        integer(HSIZE_T) :: matrix_dims(2)
        integer(HID_T) :: dspace_id, dset_id

        matrix_dims = [size(values, 1), size(values, 2)]
        call h5screate_simple_f(2, matrix_dims, dspace_id, error)
        call h5dcreate_f(group_id, dataset_name, H5T_NATIVE_DOUBLE, dspace_id, dset_id, error)
        call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, values, matrix_dims, error)
        call h5dclose_f(dset_id, error)
        call h5sclose_f(dspace_id, error)
    end subroutine write_real_matrix_dataset


    subroutine write_real_cube_dataset(group_id, dataset_name, values)
        integer(HID_T), intent(in) :: group_id
        character(len=*), intent(in) :: dataset_name
        real(kind=8), dimension(:, :, :), intent(in) :: values

        integer :: error
        integer(HSIZE_T) :: cube_dims(3)
        integer(HID_T) :: dspace_id, dset_id

        cube_dims = [size(values, 1), size(values, 2), size(values, 3)]
        call h5screate_simple_f(3, cube_dims, dspace_id, error)
        call h5dcreate_f(group_id, dataset_name, H5T_NATIVE_DOUBLE, dspace_id, dset_id, error)
        call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, values, cube_dims, error)
        call h5dclose_f(dset_id, error)
        call h5sclose_f(dspace_id, error)
    end subroutine write_real_cube_dataset


    subroutine write_integer_scalar_dataset(group_id, dataset_name, value)
        integer(HID_T), intent(in) :: group_id
        character(len=*), intent(in) :: dataset_name
        integer, intent(in) :: value

        integer :: error
        integer(HSIZE_T) :: scalar_dims(1)
        integer(HID_T) :: dspace_id, dset_id

        scalar_dims(1) = 1
        call h5screate_simple_f(1, scalar_dims, dspace_id, error)
        call h5dcreate_f(group_id, dataset_name, H5T_NATIVE_INTEGER, dspace_id, dset_id, error)
        call h5dwrite_f(dset_id, H5T_NATIVE_INTEGER, value, scalar_dims, error)
        call h5dclose_f(dset_id, error)
        call h5sclose_f(dspace_id, error)
    end subroutine write_integer_scalar_dataset


    pure function boundary_name(flag) result(name)
        integer, intent(in) :: flag
        character(len=16) :: name

        select case (flag)
            case (BC_PERIODIC)
                name = "periodic"
            case (BC_FIXED)
                name = "fixed"
            case (BC_OUTFLOW)
                name = "outflow"
            case (BC_INFLOW)
                name = "inflow"
            case default
                name = "unknown"
        end select
    end function boundary_name


    subroutine write_string_dataset(group_id, dataset_name, value)
        integer(HID_T), intent(in) :: group_id
        character(len=*), intent(in) :: dataset_name
        character(len=*), intent(in) :: value

        integer :: error
        integer(HSIZE_T) :: dims(1)
        integer(HID_T) :: dspace_id, dset_id, type_id
        integer(SIZE_T) :: str_size
        character(len=max(1, len_trim(value))) :: text_out

        text_out = trim(value)
        str_size = len(text_out)
        dims(1) = 1

        call h5tcopy_f(H5T_FORTRAN_S1, type_id, error)
        call h5tset_size_f(type_id, str_size, error)
        call h5screate_simple_f(1, dims, dspace_id, error)
        call h5dcreate_f(group_id, dataset_name, type_id, dspace_id, dset_id, error)
        call h5dwrite_f(dset_id, type_id, text_out, dims, error)
        call h5dclose_f(dset_id, error)
        call h5sclose_f(dspace_id, error)
        call h5tclose_f(type_id, error)
    end subroutine write_string_dataset


    pure function probe_channel_name(channel_index) result(name)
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
    end function probe_channel_name

end module mhd_write_h5
