! main_crank_prop.f90
PROGRAM main_crank_prop
    USE constants_module
    USE grid_module, ONLY: grid_vars_type, setup_grid_variables 
    USE hamiltonian_module, ONLY: create_diabatic_hamiltonian
    USE cap_module, ONLY: create_complex_absorbing_potential
    USE berry_curvature_module, ONLY: calculate_berry_curvature_on_grid
    USE io_module, ONLY: setup_output_directory, write_2d_real_array_csv, write_line_cuts_csv, write_energy_summary_csv
    USE simulation_runner_module, ONLY: energy_run_final_results_type, run_simulation_for_one_energy
    USE omp_lib, ONLY: omp_get_thread_num 
    IMPLICIT NONE

    TYPE(grid_vars_type) :: grid
    COMPLEX(dp), ALLOCATABLE :: H_diabatic(:,:,:,:), cap_potential_grid(:,:)
    REAL(dp), ALLOCATABLE :: adiabatic_surfaces_lower(:,:), adiabatic_surfaces_upper(:,:)
    REAL(dp), ALLOCATABLE :: berry_curv_map(:,:)
    REAL(dp), ALLOCATABLE :: KX2_on_grid(:,:), KY2_on_grid(:,:)

    REAL(dp), ALLOCATABLE :: energy_values_scan(:)
    INTEGER :: i_energy, num_e_actual
    ! CHARACTER(LEN=30) :: energy_val_char_str ! Unused - _omp version used in loop
    
    REAL(dp), ALLOCATABLE :: summary_pop_left(:), summary_pop_right(:)
    REAL(dp), ALLOCATABLE :: summary_flux_left(:), summary_flux_right(:)
    REAL(dp), ALLOCATABLE :: summary_spin_sel_pop(:), summary_spin_sel_flux(:)
    REAL(dp), ALLOCATABLE :: summary_energy_div_omega(:)

    CHARACTER(LEN=300) :: global_output_dir 
    ! CHARACTER(LEN=300) :: energy_specific_output_dir ! Unused - _omp version used in loop
    CHARACTER(LEN=400) :: current_filepath
    CHARACTER(LEN=50) :: header_str

    ! REAL(dp) :: ev_temp(2) ! Unused
    INTEGER :: ix, iy, k_loop
    COMPLEX(dp), ALLOCATABLE :: H_point(:,:)
    REAL(dp) :: temp_tr, temp_det_term, temp_sqrt_term, e_val1, e_val2
    REAL(dp), ALLOCATABLE :: bc_cut_y0(:), bc_cut_x0(:)
    REAL(dp) :: min_abs_val

    ! Variables for OpenMP private clause, declared outside the parallel region
    REAL(dp) :: current_E_val_omp
    TYPE(energy_run_final_results_type) :: local_final_results_omp
    CHARACTER(LEN=30) :: energy_val_char_str_omp
    CHARACTER(LEN=300) :: energy_specific_output_dir_omp


    PRINT *, "===================================================="
    PRINT *, " Fortran Crank-Nicolson Wavepacket Propagation      "
    PRINT *, "===================================================="
    CALL setup_output_directory(global_output_dir)
    PRINT *, "Global output directory: ", TRIM(global_output_dir)

    PRINT *, "Setting up grid variables..."
    CALL setup_grid_variables(grid, nx_param, ny_param, xmin_param, xmax_param, ymin_param, ymax_param)
    ALLOCATE(KX2_on_grid(grid%ny, grid%nx), KY2_on_grid(grid%ny, grid%nx))
    KX2_on_grid = grid%KX_mesh**2
    KY2_on_grid = grid%KY_mesh**2
    PRINT *, "Grid setup complete. nx=", grid%nx, " ny=", grid%ny, " dx=", grid%dx, " dy=", grid%dy

    PRINT *, "Building diabatic Hamiltonian and Complex Absorbing Potential..."
    ALLOCATE(H_diabatic(grid%ny, grid%nx, 2, 2))
    ALLOCATE(cap_potential_grid(grid%ny, grid%nx))
    CALL create_diabatic_hamiltonian(grid%X_mesh, grid%Y_mesh, grid%nx, grid%ny, H_diabatic)
    CALL create_complex_absorbing_potential(grid%X_mesh, grid%Y_mesh, grid%nx, grid%ny, &
                                            cap_width_x_param, cap_width_y_param, &
                                            xmin_param, xmax_param, ymin_param, ymax_param, &
                                            cap_strength_param, cap_potential_grid)
    PRINT *, "Hamiltonian and CAP built."

    PRINT *, "Computing adiabatic surfaces..."
    ALLOCATE(adiabatic_surfaces_lower(grid%ny, grid%nx), adiabatic_surfaces_upper(grid%ny, grid%nx))
    ALLOCATE(H_point(2,2))
    DO ix = 1, grid%nx
        DO iy = 1, grid%ny
            H_point = H_diabatic(iy, ix, :, :)
            temp_tr = REAL(H_point(1,1),dp) + REAL(H_point(2,2),dp)
            temp_det_term = (REAL(H_point(1,1),dp) - REAL(H_point(2,2),dp))**2 + &
                            4.0_dp * (REAL(H_point(1,2),dp)**2 + AIMAG(H_point(1,2))**2) 
            IF (temp_det_term < 0.0_dp) temp_det_term = 0.0_dp 
            temp_sqrt_term = SQRT(temp_det_term)
            
            e_val1 = (temp_tr - temp_sqrt_term) / 2.0_dp
            e_val2 = (temp_tr + temp_sqrt_term) / 2.0_dp
            adiabatic_surfaces_lower(iy,ix) = MIN(e_val1, e_val2)
            adiabatic_surfaces_upper(iy,ix) = MAX(e_val1, e_val2)
        END DO
    END DO
    DEALLOCATE(H_point)

    current_filepath = TRIM(global_output_dir) // "lower_adiabatic_surface.csv"
    CALL write_2d_real_array_csv(TRIM(current_filepath), grid%x_coords, grid%y_coords, adiabatic_surfaces_lower, grid%nx, grid%ny)
    current_filepath = TRIM(global_output_dir) // "upper_adiabatic_surface.csv"
    CALL write_2d_real_array_csv(TRIM(current_filepath), grid%x_coords, grid%y_coords, adiabatic_surfaces_upper, grid%nx, grid%ny)
    PRINT *, "Adiabatic surfaces computed and saved."
    DEALLOCATE(adiabatic_surfaces_lower, adiabatic_surfaces_upper)

    PRINT *, "Computing Berry curvature (lower band)..."
    ALLOCATE(berry_curv_map(grid%ny, grid%nx))
    CALL calculate_berry_curvature_on_grid(H_diabatic, grid%nx, grid%ny, grid%dx, grid%dy, berry_curv_map)
    
    current_filepath = TRIM(global_output_dir) // "berry_curvature_2d.csv"
    CALL write_2d_real_array_csv(TRIM(current_filepath), grid%x_coords, grid%y_coords, berry_curv_map, grid%nx, grid%ny)
    
    ALLOCATE(bc_cut_y0(grid%nx), bc_cut_x0(grid%ny))

    iy = 1
    IF (grid%ny > 0) THEN
        min_abs_val = ABS(grid%y_coords(1))
        DO k_loop = 2, grid%ny
            IF (ABS(grid%y_coords(k_loop)) < min_abs_val) THEN
                min_abs_val = ABS(grid%y_coords(k_loop))
                iy = k_loop
            END IF
        END DO
    END IF
    IF (grid%ny == 0) iy = 1 

    ix = 1
    IF (grid%nx > 0) THEN
        min_abs_val = ABS(grid%x_coords(1))
        DO k_loop = 2, grid%nx
            IF (ABS(grid%x_coords(k_loop)) < min_abs_val) THEN
                min_abs_val = ABS(grid%x_coords(k_loop))
                ix = k_loop
            END IF
        END DO
    END IF
    IF (grid%nx == 0) ix = 1 

    bc_cut_y0 = berry_curv_map(iy, :)
    bc_cut_x0 = berry_curv_map(:, ix)
    current_filepath = TRIM(global_output_dir) // "berry_curvature_line_cuts.csv"
    CALL write_line_cuts_csv(TRIM(current_filepath), grid%x_coords, bc_cut_y0, grid%y_coords, bc_cut_x0, grid%nx, grid%ny)
    DEALLOCATE(bc_cut_y0, bc_cut_x0)
    PRINT *, "Berry curvature computed and saved."

    num_e_actual = num_energy_values_param
    ALLOCATE(energy_values_scan(num_e_actual))
    DO i_energy = 1, num_e_actual
        energy_values_scan(i_energy) = (start_energy_factor + REAL(i_energy-1,dp)*step_energy_factor) * omega_param
    END DO

    ALLOCATE(summary_pop_left(num_e_actual), summary_pop_right(num_e_actual))
    ALLOCATE(summary_flux_left(num_e_actual), summary_flux_right(num_e_actual))
    ALLOCATE(summary_spin_sel_pop(num_e_actual), summary_spin_sel_flux(num_e_actual))
    ALLOCATE(summary_energy_div_omega(num_e_actual))

    PRINT *, "===================================================="
    PRINT *, "Starting energy sweep for ", num_e_actual, " energy values..."
    PRINT *, "Using OpenMP for parallel execution of energy loop."
    PRINT *, "===================================================="

    !$OMP PARALLEL DO &
    !$OMP DEFAULT(SHARED) &
    !$OMP PRIVATE(i_energy, current_E_val_omp, local_final_results_omp, energy_val_char_str_omp, energy_specific_output_dir_omp) &
    !$OMP SCHEDULE(DYNAMIC)
    DO i_energy = 1, num_e_actual
        current_E_val_omp = energy_values_scan(i_energy)
        WRITE(energy_val_char_str_omp, '(F10.6)') current_E_val_omp
        CALL setup_output_directory(energy_specific_output_dir_omp, base_path_override=TRIM(global_output_dir), &
                                    energy_val_str=TRIM(ADJUSTL(energy_val_char_str_omp)))
        
        PRINT *, "Thread ", omp_get_thread_num(), ": Processing E = ", current_E_val_omp, &
                 " (", TRIM(ADJUSTL(energy_val_char_str_omp)) ,")"
        PRINT *, "Output for this energy in: ", TRIM(energy_specific_output_dir_omp)

        CALL run_simulation_for_one_energy(current_E_val_omp, &
                                           grid%X_mesh, grid%Y_mesh, grid%x_coords, grid%y_coords, grid%dx, grid%dy, &
                                           H_diabatic, cap_potential_grid, KX2_on_grid, KY2_on_grid, &
                                           grid%nx, grid%ny, num_steps_param, dt_param, save_every_param, &
                                           TRIM(energy_specific_output_dir_omp), TRIM(ADJUSTL(energy_val_char_str_omp)), &
                                           y_flux_plane_param, &
                                           local_final_results_omp)
        
        summary_pop_left(i_energy) = local_final_results_omp%pop_left_final
        summary_pop_right(i_energy) = local_final_results_omp%pop_right_final
        summary_spin_sel_pop(i_energy) = local_final_results_omp%spin_selectivity_final
        summary_flux_left(i_energy) = local_final_results_omp%flux_left_final
        summary_flux_right(i_energy) = local_final_results_omp%flux_right_final
        summary_spin_sel_flux(i_energy) = local_final_results_omp%flux_selectivity_final
        summary_energy_div_omega(i_energy) = current_E_val_omp / omega_param
        
        PRINT *, "Thread ", omp_get_thread_num(), ": Finished E = ", current_E_val_omp
    END DO
    !$OMP END PARALLEL DO

    PRINT *, "===================================================="
    PRINT *, "Energy sweep finished. Saving summary CSV files..."
    PRINT *, "===================================================="

    current_filepath = TRIM(global_output_dir) // "summary_pop_transmission.csv"
    header_str = "Energy_div_omega,Pop_Left_Final,Pop_Right_Final"
    CALL write_energy_summary_csv(TRIM(current_filepath), TRIM(header_str), &
                                  summary_energy_div_omega, summary_pop_left, summary_pop_right, num_e_actual)

    current_filepath = TRIM(global_output_dir) // "summary_flux_transmission.csv"
    header_str = "Energy_div_omega,Flux_Left_Final,Flux_Right_Final"
    CALL write_energy_summary_csv(TRIM(current_filepath), TRIM(header_str), &
                                  summary_energy_div_omega, summary_flux_left, summary_flux_right, num_e_actual)
    
    current_filepath = TRIM(global_output_dir) // "summary_pop_selectivity.csv"
    header_str = "Energy_div_omega,Spin_Selectivity_Pop_Final"
    CALL write_energy_summary_csv(TRIM(current_filepath), TRIM(header_str), &
                                  summary_energy_div_omega, data_col1=summary_spin_sel_pop, num_e_points=num_e_actual)

    current_filepath = TRIM(global_output_dir) // "summary_flux_selectivity.csv"
    header_str = "Energy_div_omega,Spin_Selectivity_Flux_Final"
    CALL write_energy_summary_csv(TRIM(current_filepath), TRIM(header_str), &
                                   summary_energy_div_omega, data_col1=summary_spin_sel_flux, num_e_points=num_e_actual)

    PRINT *, "All summary results saved."

    DEALLOCATE(H_diabatic, cap_potential_grid, berry_curv_map)
    DEALLOCATE(KX2_on_grid, KY2_on_grid)
    DEALLOCATE(energy_values_scan)
    DEALLOCATE(summary_pop_left, summary_pop_right)
    DEALLOCATE(summary_flux_left, summary_flux_right)
    DEALLOCATE(summary_spin_sel_pop, summary_spin_sel_flux)
    DEALLOCATE(summary_energy_div_omega)
    
    CALL grid%destroy() 

    PRINT *, "===================================================="
    PRINT *, " Program finished. Results are in: ", TRIM(global_output_dir)
    PRINT *, "===================================================="

END PROGRAM main_crank_prop

