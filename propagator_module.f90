! propagator_module.f90
MODULE propagator_module
    USE constants_module, ONLY: dp, M_param, I_UNIT
    USE fft_custom_module, ONLY: fft2d, ifft2d
    USE linalg_utils_module, ONLY: invert_2x2_matrix
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: propagate_one_step

CONTAINS

    ! Applies kinetic propagator for half a time step dt/2
    ! psi_in_out is (nny, nnx, 2)
    ! KX2_mesh, KY2_mesh are (nny, nnx)
    SUBROUTINE apply_kinetic_propagator_half_step(psi_in_out, dt_full, KX2_mesh, KY2_mesh, nnx, nny)
        COMPLEX(dp), INTENT(INOUT) :: psi_in_out(nny, nnx, 2)
        REAL(dp), INTENT(IN) :: dt_full ! Full time step dt
        REAL(dp), INTENT(IN) :: KX2_mesh(nny, nnx), KY2_mesh(nny, nnx)
        INTEGER, INTENT(IN) :: nnx, nny
        
        COMPLEX(dp), ALLOCATABLE :: psi_k_component(:,:)
        COMPLEX(dp), ALLOCATABLE :: kinetic_op_exp(:,:)
        REAL(dp) :: dt_half
        INTEGER :: state_idx

        dt_half = dt_full / 2.0_dp

        ALLOCATE(psi_k_component(nny, nnx))
        ALLOCATE(kinetic_op_exp(nny, nnx))

        ! Pre-calculate exponent factor: exp(-i * (dt_half) * (Kx^2 + Ky^2) / (2M))
        kinetic_op_exp = EXP(-I_UNIT * dt_half * (KX2_mesh + KY2_mesh) / (2.0_dp * M_param))
        
        DO state_idx = 1, 2
            ! Forward FFT
            psi_k_component = psi_in_out(:,:,state_idx)
            CALL fft2d(psi_k_component, nnx, nny)
            
            ! Apply propagator in k-space
            psi_k_component = psi_k_component * kinetic_op_exp
            
            ! Inverse FFT
            CALL ifft2d(psi_k_component, nnx, nny)
            psi_in_out(:,:,state_idx) = psi_k_component
        END DO
        
        DEALLOCATE(psi_k_component, kinetic_op_exp)
    END SUBROUTINE apply_kinetic_propagator_half_step

    ! Applies potential propagator for a full time step dt using Crank-Nicolson
    ! psi_in_out is (nny, nnx, 2)
    ! H_diab is (nny, nnx, 2, 2)
    ! cap_pot is (nny, nnx)
    SUBROUTINE apply_potential_propagator_step(psi_in_out, dt_full, H_diab, cap_pot, nnx, nny)
        COMPLEX(dp), INTENT(INOUT) :: psi_in_out(nny, nnx, 2)
        REAL(dp), INTENT(IN) :: dt_full
        COMPLEX(dp), INTENT(IN) :: H_diab(nny, nnx, 2, 2)
        COMPLEX(dp), INTENT(IN) :: cap_pot(nny, nnx)
        INTEGER, INTENT(IN) :: nnx, nny

        INTEGER :: ix, iy
        COMPLEX(dp) :: V_local(2,2), A_op(2,2), B_op(2,2), A_inv(2,2)
        COMPLEX(dp) :: identity_matrix(2,2)
        COMPLEX(dp) :: psi_current_point(2), B_psi(2), psi_new_point(2)
        COMPLEX(dp) :: factor_half_i_dt

        identity_matrix(1,1) = (1.0_dp, 0.0_dp); identity_matrix(1,2) = (0.0_dp, 0.0_dp)
        identity_matrix(2,1) = (0.0_dp, 0.0_dp); identity_matrix(2,2) = (1.0_dp, 0.0_dp)
        
        factor_half_i_dt = 0.5_dp * I_UNIT * dt_full

        DO ix = 1, nnx
            DO iy = 1, nny
                ! Construct local potential including CAP
                V_local = H_diab(iy, ix, :, :)
                V_local(1,1) = V_local(1,1) + cap_pot(iy, ix)
                V_local(2,2) = V_local(2,2) + cap_pot(iy, ix)

                ! A = (I + (i dt / 2) V_local)
                A_op = identity_matrix + factor_half_i_dt * V_local
                
                ! B = (I - (i dt / 2) V_local)
                B_op = identity_matrix - factor_half_i_dt * V_local

                ! Current psi at (iy, ix)
                psi_current_point(1) = psi_in_out(iy, ix, 1)
                psi_current_point(2) = psi_in_out(iy, ix, 2)

                ! B_psi = B_op * psi_current_point
                B_psi(1) = B_op(1,1)*psi_current_point(1) + B_op(1,2)*psi_current_point(2)
                B_psi(2) = B_op(2,1)*psi_current_point(1) + B_op(2,2)*psi_current_point(2)
                
                ! Invert A_op
                CALL invert_2x2_matrix(A_op, A_inv)
                
                ! psi_new = A_inv * B_psi
                psi_new_point(1) = A_inv(1,1)*B_psi(1) + A_inv(1,2)*B_psi(2)
                psi_new_point(2) = A_inv(2,1)*B_psi(1) + A_inv(2,2)*B_psi(2)
                
                psi_in_out(iy, ix, 1) = psi_new_point(1)
                psi_in_out(iy, ix, 2) = psi_new_point(2)
            END DO
        END DO
    END SUBROUTINE apply_potential_propagator_step

    ! Propagates wavepacket by one full time step dt using Strang splitting
    SUBROUTINE propagate_one_step(psi_current, dt_step, H_diabatic_grid, cap_potential_grid, &
                                  KX2_mesh_grid, KY2_mesh_grid, nnx_grid, nny_grid)
        COMPLEX(dp), INTENT(INOUT) :: psi_current(nny_grid, nnx_grid, 2)
        REAL(dp), INTENT(IN) :: dt_step
        COMPLEX(dp), INTENT(IN) :: H_diabatic_grid(nny_grid, nnx_grid, 2, 2)
        COMPLEX(dp), INTENT(IN) :: cap_potential_grid(nny_grid, nnx_grid)
        REAL(dp), INTENT(IN) :: KX2_mesh_grid(nny_grid, nnx_grid), KY2_mesh_grid(nny_grid, nnx_grid)
        INTEGER, INTENT(IN) :: nnx_grid, nny_grid

        ! T(dt/2)
        CALL apply_kinetic_propagator_half_step(psi_current, dt_step, KX2_mesh_grid, KY2_mesh_grid, nnx_grid, nny_grid)
        ! V(dt)
        CALL apply_potential_propagator_step(psi_current, dt_step, H_diabatic_grid, cap_potential_grid, nnx_grid, nny_grid)
        ! T(dt/2)
        CALL apply_kinetic_propagator_half_step(psi_current, dt_step, KX2_mesh_grid, KY2_mesh_grid, nnx_grid, nny_grid)
        
    END SUBROUTINE propagate_one_step

END MODULE propagator_module

