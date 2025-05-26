! observables_module.f90
MODULE observables_module
    USE constants_module, ONLY: dp, r0_param
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: results_obs_type, calculate_all_observables

    TYPE :: results_obs_type
        REAL(dp) :: norm_val
        REAL(dp) :: x_exp
        REAL(dp) :: y_exp
        REAL(dp) :: pop_1
        REAL(dp) :: pop_2
        REAL(dp) :: pop_left
        REAL(dp) :: pop_right
        REAL(dp) :: spin_selectivity
        REAL(dp) :: transmitted
        REAL(dp) :: reflected
    END TYPE results_obs_type

CONTAINS

    SUBROUTINE calculate_all_observables(psi, X_mesh_grid, Y_mesh_grid, nnx, nny, dx_val, dy_val, obs_results)
        COMPLEX(dp), INTENT(IN) :: psi(nny, nnx, 2)
        REAL(dp), INTENT(IN) :: X_mesh_grid(nny, nnx), Y_mesh_grid(nny, nnx)
        INTEGER, INTENT(IN) :: nnx, nny
        REAL(dp), INTENT(IN) :: dx_val, dy_val
        TYPE(results_obs_type), INTENT(OUT) :: obs_results

        REAL(dp), ALLOCATABLE :: prob1(:,:), prob2(:,:), total_prob(:,:)
        REAL(dp) :: current_norm_sq, current_norm
        REAL(dp) :: x_exp_num, y_exp_num
        REAL(dp) :: pop1_sum, pop2_sum
        REAL(dp) :: pop_left_sum, pop_right_sum
        REAL(dp) :: below_r0_prob_sum
        INTEGER :: ix, iy

        ALLOCATE(prob1(nny,nnx), prob2(nny,nnx), total_prob(nny,nnx))

        prob1 = REAL(psi(:,:,1) * CONJG(psi(:,:,1)), dp) ! ABS(psi)^2
        prob2 = REAL(psi(:,:,2) * CONJG(psi(:,:,2)), dp)
        total_prob = prob1 + prob2

        current_norm_sq = SUM(total_prob) * dx_val * dy_val
        IF (current_norm_sq < 1.0E-20_dp) THEN
            PRINT *, "Warning: Norm is very small in calculate_observables. Results might be unreliable."
            current_norm = 1.0_dp ! Avoid division by zero, but indicates problem
            obs_results%norm_val = 0.0_dp
        ELSE
            current_norm = SQRT(current_norm_sq)
            obs_results%norm_val = current_norm
        END IF
        
        x_exp_num = SUM(X_mesh_grid * total_prob) * dx_val * dy_val
        y_exp_num = SUM(Y_mesh_grid * total_prob) * dx_val * dy_val

        obs_results%x_exp = x_exp_num / current_norm_sq
        obs_results%y_exp = y_exp_num / current_norm_sq
        
        pop1_sum = SUM(prob1) * dx_val * dy_val
        pop2_sum = SUM(prob2) * dx_val * dy_val
        obs_results%pop_1 = pop1_sum / current_norm_sq
        obs_results%pop_2 = pop2_sum / current_norm_sq

        ! "Left" and "Right" channels above y = r0
        pop_left_sum = 0.0_dp
        pop_right_sum = 0.0_dp
        below_r0_prob_sum = 0.0_dp

        DO ix = 1, nnx
            DO iy = 1, nny
                IF (Y_mesh_grid(iy,ix) > r0_param) THEN
                    IF (ABS(X_mesh_grid(iy,ix) + r0_param) < 0.5_dp) THEN
                        pop_left_sum = pop_left_sum + total_prob(iy,ix)
                    END IF
                    IF (ABS(X_mesh_grid(iy,ix) - r0_param) < 0.5_dp) THEN
                        pop_right_sum = pop_right_sum + total_prob(iy,ix)
                    END IF
                END IF
                IF (Y_mesh_grid(iy,ix) < 0.0_dp) THEN ! Python: Y_grid < 0
                    below_r0_prob_sum = below_r0_prob_sum + total_prob(iy,ix)
                END IF
            END DO
        END DO
        
        obs_results%pop_left = pop_left_sum * dx_val * dy_val / current_norm_sq
        obs_results%pop_right = pop_right_sum * dx_val * dy_val / current_norm_sq
        
        IF ((obs_results%pop_left + obs_results%pop_right) > 1.0E-8_dp) THEN
            obs_results%spin_selectivity = (obs_results%pop_right - obs_results%pop_left) / &
                                           (obs_results%pop_right + obs_results%pop_left)
        ELSE
            obs_results%spin_selectivity = 0.0_dp
        END IF

        obs_results%transmitted = obs_results%pop_left + obs_results%pop_right
        
        ! Python: reflected = 1.0 - transmitted - below_prob
        ! below_prob  = np.sum(total_prob[Y_grid < 0])*dx*dy / norm_val
        ! Reflected seems to be what's not transmitted and not in the y < 0 region (assuming initial wavepacket starts there)
        ! If norm is conserved (no CAP or CAP loss already in norm_val), then reflected is 1 - transmitted - absorbed_by_cap - other_regions.
        ! Here, using python logic, which might mean "reflected from interaction region before y_flux_plane"
        obs_results%reflected = 1.0_dp - obs_results%transmitted - (below_r0_prob_sum * dx_val * dy_val / current_norm_sq)
        ! Ensure reflected is not negative due to numerical issues or CAP
        obs_results%reflected = MAX(0.0_dp, obs_results%reflected)


        DEALLOCATE(prob1, prob2, total_prob)
    END SUBROUTINE calculate_all_observables

END MODULE observables_module
