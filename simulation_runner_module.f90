! simulation_runner_module.f90
MODULE simulation_runner_module
    USE constants_module
    USE grid_module, ONLY: grid_vars_type 
    USE wavepacket_init_module, ONLY: initialize_wavepacket
    USE propagator_module, ONLY: propagate_one_step
    USE observables_module, ONLY: results_obs_type, calculate_all_observables
    USE flux_module, ONLY: results_flux_type, analyze_total_flux_through_planes, destroy_flux_results 
    USE io_module, ONLY: write_time_series_pop_csv, write_time_series_flux_csv
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: energy_run_final_results_type, run_simulation_for_one_energy

    TYPE :: energy_run_final_results_type
        REAL(dp) :: pop_left_final
        REAL(dp) :: pop_right_final
        REAL(dp) :: spin_selectivity_final
        REAL(dp) :: flux_left_final
        REAL(dp) :: flux_right_final
        REAL(dp) :: flux_selectivity_final
    END TYPE energy_run_final_results_type

CONTAINS

    SUBROUTINE run_simulation_for_one_energy(E_coll, &
                                             X_mesh, Y_mesh, x_1d_coords, y_1d_coords, dx_grid, dy_grid, &
                                             H_diab_global, cap_pot_global, KX2_global, KY2_global, &
                                             nx_val, ny_val, n_steps, time_step_val, save_interval, &
                                             energy_run_output_dir, energy_label_str, y_flux_measure_plane, &
                                             final_results_out)
        REAL(dp), INTENT(IN) :: E_coll
        REAL(dp), INTENT(IN) :: X_mesh(ny_val, nx_val), Y_mesh(ny_val, nx_val)
        REAL(dp), INTENT(IN) :: x_1d_coords(nx_val), y_1d_coords(ny_val)
        REAL(dp), INTENT(IN) :: dx_grid, dy_grid
        COMPLEX(dp), INTENT(IN) :: H_diab_global(ny_val, nx_val, 2, 2)
        COMPLEX(dp), INTENT(IN) :: cap_pot_global(ny_val, nx_val)
        REAL(dp), INTENT(IN) :: KX2_global(ny_val, nx_val), KY2_global(ny_val, nx_val)
        INTEGER, INTENT(IN) :: nx_val, ny_val, n_steps, save_interval
        REAL(dp), INTENT(IN) :: time_step_val
        CHARACTER(LEN=*), INTENT(IN) :: energy_run_output_dir, energy_label_str
        REAL(dp), INTENT(IN) :: y_flux_measure_plane
        TYPE(energy_run_final_results_type), INTENT(OUT) :: final_results_out

        COMPLEX(dp), ALLOCATABLE :: psi_current(:,:,:)
        
        REAL(dp), ALLOCATABLE :: time_points_arr(:)
        REAL(dp), ALLOCATABLE :: pop_left_t(:), pop_right_t(:), spin_sel_t(:), norm_val_t(:)
        REAL(dp), ALLOCATABLE :: flux_left_t(:), flux_right_t(:), flux_spin_sel_t(:), flux_total_t(:)

        TYPE(results_obs_type) :: current_obs
        TYPE(results_flux_type) :: current_flux 
        
        INTEGER :: step_idx, num_time_samples
        ! REAL(dp) :: time_elapsed_sec, time_eta_sec, time_start_loop_sec, time_current_sec ! Partially unused if complex print is removed
        REAL(dp) :: time_start_loop_sec ! Still useful for overall timing if desired
        REAL(dp) :: percentage_done
        CHARACTER(LEN=300) :: filepath_buffer 
        ! CHARACTER(LEN=250) :: progress_string  ! No longer needed
        ! CHARACTER(LEN=300) :: format_string_for_progress ! No longer needed

        num_time_samples = n_steps + 1
        ALLOCATE(psi_current(ny_val, nx_val, 2))
        ALLOCATE(time_points_arr(num_time_samples))
        ALLOCATE(pop_left_t(num_time_samples), pop_right_t(num_time_samples), &
                 spin_sel_t(num_time_samples), norm_val_t(num_time_samples))
        ALLOCATE(flux_left_t(num_time_samples), flux_right_t(num_time_samples), &
                 flux_spin_sel_t(num_time_samples), flux_total_t(num_time_samples))
        
        CALL initialize_wavepacket(X_mesh, Y_mesh, nx_val, ny_val, dx_grid, dy_grid, E_coll, psi_current)

        time_points_arr(1) = 0.0_dp
        CALL calculate_all_observables(psi_current, X_mesh, Y_mesh, nx_val, ny_val, dx_grid, dy_grid, current_obs)
        pop_left_t(1)  = current_obs%pop_left
        pop_right_t(1) = current_obs%pop_right
        spin_sel_t(1)  = current_obs%spin_selectivity
        norm_val_t(1)  = current_obs%norm_val

        CALL analyze_total_flux_through_planes(psi_current, x_1d_coords, y_1d_coords, nx_val, ny_val, dx_grid, dy_grid, &
                                               y_flux_measure_plane, current_flux)
        flux_left_t(1) = current_flux%left_flux_val
        flux_right_t(1) = current_flux%right_flux_val
        flux_spin_sel_t(1) = current_flux%flux_spin_selectivity_val
        flux_total_t(1) = current_flux%total_flux_val

        PRINT *, "[E=",TRIM(ADJUSTL(energy_label_str)),"] Starting time propagation..."
        CALL CPU_TIME(time_start_loop_sec)


        DO step_idx = 1, n_steps
            CALL propagate_one_step(psi_current, time_step_val, H_diab_global, cap_pot_global, &
                                    KX2_global, KY2_global, nx_val, ny_val)
            
            time_points_arr(step_idx + 1) = REAL(step_idx, dp) * time_step_val

            CALL calculate_all_observables(psi_current, X_mesh, Y_mesh, nx_val, ny_val, dx_grid, dy_grid, current_obs)
            pop_left_t(step_idx+1)  = current_obs%pop_left
            pop_right_t(step_idx+1) = current_obs%pop_right
            spin_sel_t(step_idx+1)  = current_obs%spin_selectivity
            norm_val_t(step_idx+1)  = current_obs%norm_val
            
            CALL analyze_total_flux_through_planes(psi_current, x_1d_coords, y_1d_coords, nx_val, ny_val, dx_grid, dy_grid, &
                                                   y_flux_measure_plane, current_flux)
            flux_left_t(step_idx+1) = current_flux%left_flux_val
            flux_right_t(step_idx+1) = current_flux%right_flux_val
            flux_spin_sel_t(step_idx+1) = current_flux%flux_spin_selectivity_val
            flux_total_t(step_idx+1) = current_flux%total_flux_val

            IF (MOD(step_idx, save_interval) == 0 .OR. step_idx == n_steps) THEN
                ! CALL CPU_TIME(time_current_sec) ! Not strictly needed for simpler print
                ! time_elapsed_sec = time_current_sec - time_start_loop_sec
                ! IF (step_idx > 0 .AND. time_elapsed_sec > 1.0E-6_dp) THEN 
                !     time_eta_sec = (time_elapsed_sec / REAL(step_idx,dp)) * REAL(n_steps - step_idx,dp)
                ! ELSE
                !     time_eta_sec = 0.0_dp
                ! END IF
                
                percentage_done = REAL(step_idx,dp)*100.0_dp/REAL(n_steps,dp)

                ! --- Complex WRITE statement and its PRINT are now commented out/removed ---
                ! WRITE(progress_string, FMT=TRIM(full_format_spec)) &
                !      E_coll, current_obs%norm_val, percentage_done, &
                !      step_idx, n_steps, time_elapsed_sec, time_eta_sec, &
                !      current_obs%spin_selectivity, current_flux%flux_spin_selectivity_val
                ! PRINT *, TRIM(progress_string)

                ! --- Simpler Progress Print ---
                PRINT *, "[E=",TRIM(ADJUSTL(energy_label_str)),"] Step: ", step_idx, "/", n_steps, &
                         " (", ANINT(percentage_done*10.0_dp)/10.0_dp,"%), Norm: ", current_obs%norm_val
            END IF
        END DO

        final_results_out%pop_left_final = pop_left_t(num_time_samples)
        final_results_out%pop_right_final = pop_right_t(num_time_samples)
        final_results_out%spin_selectivity_final = spin_sel_t(num_time_samples)
        final_results_out%flux_left_final = flux_left_t(num_time_samples)
        final_results_out%flux_right_final = flux_right_t(num_time_samples)
        final_results_out%flux_selectivity_final = flux_spin_sel_t(num_time_samples)
        
        filepath_buffer = TRIM(energy_run_output_dir) // "channel_data_E_" // TRIM(ADJUSTL(energy_label_str)) // ".csv"
        CALL write_time_series_pop_csv(TRIM(filepath_buffer), time_points_arr, pop_left_t, pop_right_t, &
                                       spin_sel_t, norm_val_t, num_time_samples)
        
        filepath_buffer = TRIM(energy_run_output_dir) // "flux_channel_data_E_" // TRIM(ADJUSTL(energy_label_str)) // ".csv"
        CALL write_time_series_flux_csv(TRIM(filepath_buffer), time_points_arr, flux_left_t, flux_right_t, &
                                        flux_spin_sel_t, flux_total_t, num_time_samples)

        DEALLOCATE(psi_current)
        DEALLOCATE(time_points_arr)
        DEALLOCATE(pop_left_t, pop_right_t, spin_sel_t, norm_val_t)
        DEALLOCATE(flux_left_t, flux_right_t, flux_spin_sel_t, flux_total_t)
        
        CALL destroy_flux_results(current_flux) 

    END SUBROUTINE run_simulation_for_one_energy

END MODULE simulation_runner_module

