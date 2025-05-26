! cap_module.f90
MODULE cap_module
    USE constants_module, ONLY: dp, I_UNIT
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: create_complex_absorbing_potential

CONTAINS
    SUBROUTINE create_complex_absorbing_potential(X_mesh, Y_mesh, nnx, nny, &
                                                  cap_w_x, cap_w_y, x_min_val, x_max_val, y_min_val, y_max_val, &
                                                  strength, cap_pot)
        REAL(dp), INTENT(IN) :: X_mesh(nny, nnx), Y_mesh(nny, nnx)
        INTEGER, INTENT(IN) :: nnx, nny
        REAL(dp), INTENT(IN) :: cap_w_x, cap_w_y
        REAL(dp), INTENT(IN) :: x_min_val, x_max_val, y_min_val, y_max_val
        REAL(dp), INTENT(IN) :: strength
        COMPLEX(dp), INTENT(OUT) :: cap_pot(nny, nnx)

        INTEGER :: ix, iy
        REAL(dp) :: rel_x, rel_y
        
        cap_pot = CMPLX(0.0_dp, 0.0_dp, dp)

        DO ix = 1, nnx
            DO iy = 1, nny
                ! X-direction CAP
                IF (X_mesh(iy, ix) < x_min_val + cap_w_x) THEN
                    rel_x = (x_min_val + cap_w_x - X_mesh(iy, ix)) / cap_w_x
                    cap_pot(iy, ix) = cap_pot(iy, ix) - I_UNIT * strength * rel_x**2
                ELSE IF (X_mesh(iy, ix) > x_max_val - cap_w_x) THEN
                    rel_x = (X_mesh(iy, ix) - (x_max_val - cap_w_x)) / cap_w_x
                    cap_pot(iy, ix) = cap_pot(iy, ix) - I_UNIT * strength * rel_x**2
                END IF

                ! Y-direction CAP
                IF (Y_mesh(iy, ix) < y_min_val + cap_w_y) THEN
                    rel_y = (y_min_val + cap_w_y - Y_mesh(iy, ix)) / cap_w_y
                    cap_pot(iy, ix) = cap_pot(iy, ix) - I_UNIT * strength * rel_y**2
                ELSE IF (Y_mesh(iy, ix) > y_max_val - cap_w_y) THEN
                    rel_y = (Y_mesh(iy, ix) - (y_max_val - cap_w_y)) / cap_w_y
                    cap_pot(iy, ix) = cap_pot(iy, ix) - I_UNIT * strength * rel_y**2
                END IF
            END DO
        END DO
    END SUBROUTINE create_complex_absorbing_potential

END MODULE cap_module
