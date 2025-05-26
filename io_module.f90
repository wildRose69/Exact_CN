! io_module.f90
MODULE io_module
    USE constants_module, ONLY: dp, output_dir_base_name
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: setup_output_directory, write_2d_real_array_csv, write_line_cuts_csv, &
              write_time_series_pop_csv, write_time_series_flux_csv, write_energy_summary_csv

CONTAINS

    SUBROUTINE setup_output_directory(output_dir_path, base_path_override, energy_val_str)
        CHARACTER(LEN=*), INTENT(OUT) :: output_dir_path
        CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: base_path_override
        CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: energy_val_str

        CHARACTER(LEN=300) :: current_base_dir, dir_to_create, cmd
        LOGICAL :: exists_flag
        INTEGER :: stat, len_path

        IF (PRESENT(base_path_override)) THEN
            current_base_dir = TRIM(base_path_override)
        ELSE
            current_base_dir = TRIM(output_dir_base_name)
        END IF

        INQUIRE(FILE=TRIM(current_base_dir), EXIST=exists_flag)
        IF (.NOT. exists_flag) THEN
            cmd = "mkdir -p " // TRIM(current_base_dir)
            CALL EXECUTE_COMMAND_LINE(TRIM(cmd), WAIT=.TRUE., EXITSTAT=stat)
            IF (stat /= 0) THEN
                PRINT *, "Error: Could not create base directory: ", TRIM(current_base_dir)
                PRINT *, "Command was: ", TRIM(cmd)
                PRINT *, "Exit status: ", stat
                STOP "Directory creation failed"
            END IF
        END IF

        IF (PRESENT(energy_val_str)) THEN
            dir_to_create = TRIM(current_base_dir) // "/energy_" // TRIM(energy_val_str)
            INQUIRE(FILE=TRIM(dir_to_create), EXIST=exists_flag)
            IF (.NOT. exists_flag) THEN
                cmd = "mkdir -p " // TRIM(dir_to_create)
                CALL EXECUTE_COMMAND_LINE(TRIM(cmd), WAIT=.TRUE., EXITSTAT=stat)
                IF (stat /= 0) THEN
                    PRINT *, "Error: Could not create energy directory: ", TRIM(dir_to_create)
                    STOP "Directory creation failed"
                END IF
            END IF
            output_dir_path = TRIM(dir_to_create)
        ELSE
            output_dir_path = TRIM(current_base_dir)
        END IF
        
        len_path = LEN_TRIM(output_dir_path)
        IF (output_dir_path(len_path:len_path) /= "/") THEN
             output_dir_path = TRIM(output_dir_path) // "/"
        END IF

    END SUBROUTINE setup_output_directory

    SUBROUTINE write_2d_real_array_csv(filepath, x_coords, y_coords, data_matrix, nx_val, ny_val)
        CHARACTER(LEN=*), INTENT(IN) :: filepath
        REAL(dp), INTENT(IN) :: x_coords(:) 
        REAL(dp), INTENT(IN) :: y_coords(:) 
        REAL(dp), INTENT(IN) :: data_matrix(ny_val, nx_val)
        INTEGER, INTENT(IN) :: nx_val, ny_val
        INTEGER :: i, j, file_unit, ios

        OPEN(NEWUNIT=file_unit, FILE=TRIM(filepath), ACTION="WRITE", STATUS="REPLACE", IOSTAT=ios)
        IF (ios /= 0) THEN
            PRINT *, "Error opening file for 2D CSV: ", TRIM(filepath), " IOSTAT=", ios
            RETURN
        END IF
        WRITE(file_unit, '(A)') "X,Y,Value"
        DO i = 1, ny_val
            DO j = 1, nx_val
                WRITE(file_unit, '(F12.6,A,F12.6,A,ES14.6E2)') x_coords(j), ",", y_coords(i), ",", data_matrix(i,j)
            END DO
        END DO
        CLOSE(file_unit)
        PRINT *, "Saved data to: ", TRIM(filepath)
    END SUBROUTINE write_2d_real_array_csv

    SUBROUTINE write_line_cuts_csv(filepath, x_axis, bc_y0_cut, y_axis, bc_x0_cut, nx_val, ny_val)
        CHARACTER(LEN=*), INTENT(IN) :: filepath
        REAL(dp), INTENT(IN) :: x_axis(nx_val), bc_y0_cut(nx_val) 
        REAL(dp), INTENT(IN) :: y_axis(ny_val), bc_x0_cut(ny_val) 
        INTEGER, INTENT(IN) :: nx_val, ny_val
        INTEGER :: i, file_unit, max_len, ios

        OPEN(NEWUNIT=file_unit, FILE=TRIM(filepath), ACTION="WRITE", STATUS="REPLACE", IOSTAT=ios)
        IF (ios /= 0) THEN
            PRINT *, "Error opening file for line cuts CSV: ", TRIM(filepath), " IOSTAT=", ios
            RETURN
        END IF
        WRITE(file_unit, '(A)') "x_axis_for_y0_cut,bc_y0_cut,y_axis_for_x0_cut,bc_x0_cut"
        max_len = MAX(nx_val, ny_val)
        DO i = 1, max_len
            IF (i <= nx_val .AND. i <= ny_val) THEN 
                 WRITE(file_unit, '(F12.6,A,ES14.6E2,A,F12.6,A,ES14.6E2)') &
                    x_axis(i), ",", bc_y0_cut(i), ",", y_axis(i), ",", bc_x0_cut(i)
            ELSE IF (i <= nx_val) THEN 
                WRITE(file_unit, '(F12.6,A,ES14.6E2,A,A)') &
                    x_axis(i), ",", bc_y0_cut(i), ",", "," 
            ELSE IF (i <= ny_val) THEN 
                 WRITE(file_unit, '(A,A,F12.6,A,ES14.6E2)') &
                    ",", ",", y_axis(i), ",", bc_x0_cut(i)
            ELSE 
                WRITE(file_unit, '(A,A,A)') ",,,"
            END IF
        END DO
        CLOSE(file_unit)
        PRINT *, "Saved line cuts to: ", TRIM(filepath)
    END SUBROUTINE write_line_cuts_csv

    SUBROUTINE write_time_series_pop_csv(filepath, time_points, pop_left, pop_right, spin_sel, norm_val, num_ts_points)
        CHARACTER(LEN=*), INTENT(IN) :: filepath
        REAL(dp), INTENT(IN) :: time_points(:) 
        REAL(dp), INTENT(IN) :: pop_left(:), pop_right(:), spin_sel(:), norm_val(:)
        INTEGER, INTENT(IN) :: num_ts_points
        INTEGER :: i, file_unit, ios

        OPEN(NEWUNIT=file_unit, FILE=TRIM(filepath), ACTION="WRITE", STATUS="REPLACE", IOSTAT=ios)
        IF (ios /= 0) THEN
            PRINT *, "Error opening file for time series pop CSV: ", TRIM(filepath), " IOSTAT=", ios
            RETURN
        END IF
        WRITE(file_unit, '(A)') "time,pop_left,pop_right,spin_selectivity,norm"
        DO i = 1, num_ts_points
            WRITE(file_unit, '(F12.6,A,ES14.6E2,A,ES14.6E2,A,ES14.6E2,A,ES14.6E2)') &
                time_points(i), ",", pop_left(i), ",", pop_right(i), ",", spin_sel(i), ",", norm_val(i)
        END DO
        CLOSE(file_unit)
        PRINT *, "Saved time series (population) to: ", TRIM(filepath)
    END SUBROUTINE write_time_series_pop_csv

    SUBROUTINE write_time_series_flux_csv(filepath, time_points, flux_left, flux_right, flux_spin_sel, flux_total, num_ts_points)
        CHARACTER(LEN=*), INTENT(IN) :: filepath
        REAL(dp), INTENT(IN) :: time_points(:)
        REAL(dp), INTENT(IN) :: flux_left(:), flux_right(:), flux_spin_sel(:), flux_total(:)
        INTEGER, INTENT(IN) :: num_ts_points
        INTEGER :: i, file_unit, ios

        OPEN(NEWUNIT=file_unit, FILE=TRIM(filepath), ACTION="WRITE", STATUS="REPLACE", IOSTAT=ios)
        IF (ios /= 0) THEN
            PRINT *, "Error opening file for time series flux CSV: ", & ! Line continuation
                     TRIM(filepath), " IOSTAT=", ios
            RETURN
        END IF
        WRITE(file_unit, '(A)') "time,flux_left,flux_right,flux_spin_selectivity,flux_total"
        DO i = 1, num_ts_points
            WRITE(file_unit, '(F12.6,A,ES14.6E2,A,ES14.6E2,A,ES14.6E2,A,ES14.6E2)') &
                time_points(i), ",", flux_left(i), ",", flux_right(i), ",", flux_spin_sel(i), ",", flux_total(i)
        END DO
        CLOSE(file_unit)
        PRINT *, "Saved time series (flux) to: ", TRIM(filepath)
    END SUBROUTINE write_time_series_flux_csv

    SUBROUTINE write_energy_summary_csv(filepath, header, energy_div_omega, &
                                        data_col1, data_col2, num_e_points)
        ! Arguments must be declared *before* any executable statements or CONTAINS
        CHARACTER(LEN=*), INTENT(IN) :: filepath, header
        REAL(dp), INTENT(IN) :: energy_div_omega(:) 
        REAL(dp), INTENT(IN) :: data_col1(:)      
        REAL(dp), INTENT(IN), OPTIONAL :: data_col2(:) 
        INTEGER, INTENT(IN) :: num_e_points
        ! Local variables
        INTEGER :: i, file_unit, ios

        OPEN(NEWUNIT=file_unit, FILE=TRIM(filepath), ACTION="WRITE", STATUS="REPLACE", IOSTAT=ios)
        IF (ios /= 0) THEN
            PRINT *, "Error opening file for energy summary CSV: ", TRIM(filepath), " IOSTAT=", ios
            RETURN
        END IF
        WRITE(file_unit, '(A)') TRIM(header)
        IF (PRESENT(data_col2)) THEN
            DO i = 1, num_e_points
                WRITE(file_unit, '(F12.6,A,ES14.6E2,A,ES14.6E2)') &
                    energy_div_omega(i), ",", data_col1(i), ",", data_col2(i)
            END DO
        ELSE
             DO i = 1, num_e_points
                WRITE(file_unit, '(F12.6,A,ES14.6E2)') &
                    energy_div_omega(i), ",", data_col1(i)
            END DO
        END IF
        CLOSE(file_unit)
        PRINT *, "Saved energy summary to: ", TRIM(filepath)
    END SUBROUTINE write_energy_summary_csv

END MODULE io_module

