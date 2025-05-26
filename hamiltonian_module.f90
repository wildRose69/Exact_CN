! hamiltonian_module.f90
MODULE hamiltonian_module
    USE constants_module, ONLY: dp
    USE potentials_module, ONLY: diabatic_potential_1_func, diabatic_potential_2_func, &
                                 diabatic_coupling_real_func, diabatic_coupling_imag_func
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: create_diabatic_hamiltonian

CONTAINS

    SUBROUTINE create_diabatic_hamiltonian(X_mesh, Y_mesh, nnx, nny, H_diabatic)
        REAL(dp), INTENT(IN) :: X_mesh(nny, nnx), Y_mesh(nny, nnx)
        INTEGER, INTENT(IN) :: nnx, nny
        COMPLEX(dp), INTENT(OUT) :: H_diabatic(nny, nnx, 2, 2)
        
        INTEGER :: ix, iy
        REAL(dp) :: E1, E2, V_real, V_imag_val
        
        DO ix = 1, nnx
            DO iy = 1, nny
                E1 = diabatic_potential_1_func(X_mesh(iy, ix), Y_mesh(iy, ix))
                E2 = diabatic_potential_2_func(X_mesh(iy, ix), Y_mesh(iy, ix))
                V_real = diabatic_coupling_real_func(X_mesh(iy, ix), Y_mesh(iy, ix))
                V_imag_val = diabatic_coupling_imag_func(X_mesh(iy, ix), Y_mesh(iy, ix)) 
                
                H_diabatic(iy, ix, 1, 1) = CMPLX(E1, 0.0_dp, dp)
                H_diabatic(iy, ix, 2, 2) = CMPLX(E2, 0.0_dp, dp)
                H_diabatic(iy, ix, 1, 2) = CMPLX(V_real, V_imag_val, dp)
                H_diabatic(iy, ix, 2, 1) = CMPLX(V_real, -V_imag_val, dp) ! CONJG(H(1,2))
            END DO
        END DO
    END SUBROUTINE create_diabatic_hamiltonian

END MODULE hamiltonian_module
