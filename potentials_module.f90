! potentials_module.f90
MODULE potentials_module
    USE constants_module, ONLY: dp, A_param, omega_param, M_param, epsilon1_param, epsilon2_param, r0_param, mu_param, lambda_param
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: diabatic_potential_1_func, diabatic_potential_2_func, &
              diabatic_coupling_real_func, diabatic_coupling_imag_func

CONTAINS

    FUNCTION diabatic_potential_1_func(x_val, y_val) RESULT(potential)
        REAL(dp), INTENT(IN) :: x_val, y_val
        REAL(dp) :: potential
        potential = A_param * (EXP(epsilon1_param * y_val) - 1.0_dp) + 0.5_dp * M_param * omega_param**2 * x_val**2
    END FUNCTION diabatic_potential_1_func

    FUNCTION diabatic_potential_2_func(x_val, y_val) RESULT(potential)
        REAL(dp), INTENT(IN) :: x_val, y_val
        REAL(dp) :: potential
        REAL(dp) :: term1_val, term1_sq, term2, term3

        term1_val = SQRT((y_val - r0_param)**2 + x_val**2) - r0_param
        term1_sq = term1_val**2
        
        IF (y_val < r0_param) THEN
            potential = 0.5_dp * M_param * omega_param**2 * term1_sq
        ELSE
            term2 = 0.5_dp * M_param * omega_param**2 * (x_val - r0_param)**2
            term3 = 0.5_dp * M_param * omega_param**2 * (x_val + r0_param)**2
            potential = MIN(term2, term3)
        END IF
    END FUNCTION diabatic_potential_2_func

    FUNCTION diabatic_coupling_real_func(x_val, y_val) RESULT(coupling_r)
        REAL(dp), INTENT(IN) :: x_val, y_val
        REAL(dp) :: coupling_r
        coupling_r = mu_param * x_val * EXP(-epsilon2_param**2 * y_val**2)
    END FUNCTION diabatic_coupling_real_func

    FUNCTION diabatic_coupling_imag_func(x_val, y_val) RESULT(coupling_i)
        REAL(dp), INTENT(IN) :: x_val, y_val ! x_val is present in signature for consistency with python
        REAL(dp) :: coupling_i              ! but not used in the python formula lambd * np.exp(-epsilon2**2 * y**2)
        coupling_i = lambda_param * EXP(-epsilon2_param**2 * y_val**2)
    END FUNCTION diabatic_coupling_imag_func

END MODULE potentials_module
