! flux_module.f90
MODULE flux_module
    USE constants_module, ONLY: dp, M_param, r0_param, nx_param, ny_param
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: results_flux_type, analyze_total_flux_through_planes, destroy_flux_results ! Added destroy_flux_results

    TYPE :: results_flux_type
        REAL(dp) :: left_flux_val
        REAL(dp) :: right_flux_val
        REAL(dp) :: total_flux_val
        REAL(dp) :: flux_spin_selectivity_val
        REAL(dp), ALLOCATABLE :: flux_profile_y_at_plane(:) ! Profile along x at y_flux_plane
    CONTAINS
        PROCEDURE, NOPASS :: destroy => destroy_flux_results_type_bound 
        ! Renamed the target of the type-bound procedure to avoid conflict if 
        ! destroy_flux_results is also a public standalone subroutine.
        ! Or, just make the standalone public and don't have a type-bound one if direct call is preferred.
        ! For now, let's assume the direct call to destroy_flux_results is intended.
    END TYPE results_flux_type

CONTAINS

    SUBROUTINE calculate_prob_current_components(psi, current_nnx, current_nny, dx_val, dy_val, jx_total, jy_total)
        ! Arguments
        COMPLEX(dp), INTENT(IN) :: psi(current_nny, current_nnx, 2)
        INTEGER, INTENT(IN) :: current_nnx, current_nny
        REAL(dp), INTENT(IN) :: dx_val, dy_val
        REAL(dp), INTENT(OUT) :: jx_total(current_nny, current_nnx), jy_total(current_nny, current_nnx)

        ! Local variables
        COMPLEX(dp), ALLOCATABLE :: dpsi_dx_comp(:,:), dpsi_dy_comp(:,:)
        INTEGER :: ix, iy, state_idx
        REAL(dp) :: inv_M

        inv_M = 1.0_dp / M_param

        ALLOCATE(dpsi_dx_comp(current_nny, current_nnx), dpsi_dy_comp(current_nny, current_nnx))
        jx_total = 0.0_dp
        jy_total = 0.0_dp

        DO state_idx = 1, 2
            dpsi_dx_comp = CMPLX(0.0_dp, 0.0_dp, dp)
            dpsi_dy_comp = CMPLX(0.0_dp, 0.0_dp, dp)

            ! Centered differences for interior points
            DO ix = 2, current_nnx - 1
                DO iy = 1, current_nny 
                    dpsi_dx_comp(iy, ix) = (psi(iy, ix+1, state_idx) - psi(iy, ix-1, state_idx)) / (2.0_dp * dx_val)
                END DO
            END DO
            DO ix = 1, current_nnx 
                DO iy = 2, current_nny - 1
                    dpsi_dy_comp(iy, ix) = (psi(iy+1, ix, state_idx) - psi(iy-1, ix, state_idx)) / (2.0_dp * dy_val)
                END DO
            END DO
            
            jx_total = jx_total + inv_M * AIMAG(CONJG(psi(:,:,state_idx)) * dpsi_dx_comp)
            jy_total = jy_total + inv_M * AIMAG(CONJG(psi(:,:,state_idx)) * dpsi_dy_comp)
        END DO

        DEALLOCATE(dpsi_dx_comp, dpsi_dy_comp)
    END SUBROUTINE calculate_prob_current_components

    SUBROUTINE analyze_total_flux_through_planes(psi, x_coords_1d, y_coords_1d, &
                                                 current_nnx, current_nny, dx_val, dy_val, &
                                                 y_plane_measure, flux_res)
        ! Arguments
        COMPLEX(dp), INTENT(IN) :: psi(current_nny, current_nnx, 2)
        REAL(dp), INTENT(IN) :: x_coords_1d(nx_param) 
        REAL(dp), INTENT(IN) :: y_coords_1d(ny_param) 
        INTEGER, INTENT(IN) :: current_nnx, current_nny 
        REAL(dp), INTENT(IN) :: dx_val, dy_val
        REAL(dp), INTENT(IN) :: y_plane_measure
        TYPE(results_flux_type), INTENT(INOUT) :: flux_res 

        ! Local variables
        REAL(dp), ALLOCATABLE :: jx_total_grid(:,:), jy_total_grid(:,:)
        INTEGER :: y_idx_plane
        REAL(dp) :: min_dist_y
        INTEGER :: ix, iy_loop_var 
        REAL(dp) :: left_flux_sum, right_flux_sum

        ALLOCATE(jx_total_grid(current_nny, current_nnx), jy_total_grid(current_nny, current_nnx))
        CALL calculate_prob_current_components(psi, current_nnx, current_nny, dx_val, dy_val, jx_total_grid, jy_total_grid)

        min_dist_y = HUGE(0.0_dp)
        y_idx_plane = 1
        DO iy_loop_var = 1, ny_param 
            IF (ABS(y_coords_1d(iy_loop_var) - y_plane_measure) < min_dist_y) THEN
                min_dist_y = ABS(y_coords_1d(iy_loop_var) - y_plane_measure)
                y_idx_plane = iy_loop_var
            END IF
        END DO
        
        IF (y_idx_plane > current_nny) THEN
            PRINT *, "Warning: y_flux_plane index (", y_idx_plane, &
                     ") is out of bounds for jy_total_grid (max rows:", current_nny,")"
            PRINT *, "         This might happen if y_coords_1d (from global grid) and current_nny (from psi) mismatch."
            PRINT *, "         Using closest valid index: ", current_nny
            y_idx_plane = current_nny
        END IF
        IF (y_idx_plane < 1) y_idx_plane = 1


        left_flux_sum = 0.0_dp
        right_flux_sum = 0.0_dp

        DO ix = 1, nx_param 
            IF (ix <= current_nnx) THEN
                IF (ABS(x_coords_1d(ix) + r0_param) < 0.5_dp) THEN
                    left_flux_sum = left_flux_sum + jy_total_grid(y_idx_plane, ix)
                END IF
                IF (ABS(x_coords_1d(ix) - r0_param) < 0.5_dp) THEN
                    right_flux_sum = right_flux_sum + jy_total_grid(y_idx_plane, ix)
                END IF
            END IF
        END DO
        
        flux_res%left_flux_val = left_flux_sum * dx_val 
        flux_res%right_flux_val = right_flux_sum * dx_val

        flux_res%total_flux_val = flux_res%left_flux_val + flux_res%right_flux_val

        IF (ABS(flux_res%total_flux_val) > 1.0E-14_dp) THEN
            flux_res%flux_spin_selectivity_val = (flux_res%right_flux_val - flux_res%left_flux_val) / flux_res%total_flux_val
        ELSE
            flux_res%flux_spin_selectivity_val = 0.0_dp
        END IF

        IF (ALLOCATED(flux_res%flux_profile_y_at_plane)) DEALLOCATE(flux_res%flux_profile_y_at_plane)
        ALLOCATE(flux_res%flux_profile_y_at_plane(nx_param)) 
        flux_res%flux_profile_y_at_plane = 0.0_dp 
        DO ix = 1, nx_param
            IF (ix <= current_nnx) THEN 
                 flux_res%flux_profile_y_at_plane(ix) = jy_total_grid(y_idx_plane, ix)
            END IF
        END DO

        DEALLOCATE(jx_total_grid, jy_total_grid)
    END SUBROUTINE analyze_total_flux_through_planes

    ! This is the standalone subroutine that can be made public
    SUBROUTINE destroy_flux_results(flux_res)
        TYPE(results_flux_type), INTENT(INOUT) :: flux_res
        IF (ALLOCATED(flux_res%flux_profile_y_at_plane)) DEALLOCATE(flux_res%flux_profile_y_at_plane)
    END SUBROUTINE destroy_flux_results

    ! This is the target for the type-bound procedure, if used.
    SUBROUTINE destroy_flux_results_type_bound(self)
        CLASS(results_flux_type), INTENT(INOUT) :: self
        IF (ALLOCATED(self%flux_profile_y_at_plane)) DEALLOCATE(self%flux_profile_y_at_plane)
    END SUBROUTINE destroy_flux_results_type_bound

END MODULE flux_module

