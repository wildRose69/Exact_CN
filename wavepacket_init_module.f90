! wavepacket_init_module.f90
MODULE wavepacket_init_module
    USE constants_module, ONLY: dp, omega_param, A_param, M_param, ymin_param, PI, I_UNIT
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: initialize_wavepacket

CONTAINS

    SUBROUTINE initialize_wavepacket(X_mesh, Y_mesh, nnx, nny, dx_grid, dy_grid, E_collision, &
                                     psi_initial)
        REAL(dp), INTENT(IN) :: X_mesh(nny, nnx), Y_mesh(nny, nnx)
        INTEGER, INTENT(IN) :: nnx, nny
        REAL(dp), INTENT(IN) :: dx_grid, dy_grid
        REAL(dp), INTENT(IN) :: E_collision
        COMPLEX(dp), INTENT(OUT) :: psi_initial(nny, nnx, 2)

        REAL(dp) :: E_bound, p_y, delta_E_val, sigma_py, sigma_y, sigma_x
        REAL(dp) :: x0, y0
        REAL(dp) :: norm_x_factor, norm_y_factor
        COMPLEX(dp), ALLOCATABLE :: psi_x_part(:,:), psi_y_part(:,:)
        REAL(dp) :: norm_val_sq, norm_val_final
        INTEGER :: ix, iy
        REAL(dp), PARAMETER :: FPEPS = 1.0E-12_dp ! Small epsilon for float comparison


        ! Estimate bound region offset
        E_bound = 0.5_dp * omega_param - A_param
        p_y = SQRT(MAX(0.0_dp, 2.0_dp * M_param * (E_collision - E_bound)))

        ! Estimate wavepacket width
        delta_E_val = 0.03_dp * (E_collision - E_bound)
        IF (ABS(E_collision - E_bound) > FPEPS) THEN
            sigma_py = p_y * delta_E_val / (2.0_dp * (E_collision - E_bound))
            IF (ABS(sigma_py) < FPEPS) THEN
                sigma_y = 1.0_dp ! Avoid division by zero if sigma_py is effectively zero
            ELSE
                sigma_y = 1.0_dp / (2.0_dp * sigma_py)
            END IF
        ELSE
            sigma_py = 1.0_dp ! Default if E_collision is too close to E_bound
            sigma_y  = 1.0_dp
        END IF
        
        ! Further safeguard for sigma_y if it became zero due to very large sigma_py
        IF (ABS(sigma_y) < FPEPS) THEN
             sigma_y = 1.0_dp
             PRINT *, "Warning: sigma_y was near zero, reset to 1.0. Check sigma_py calculation."
        END IF


        sigma_x = SQRT(1.0_dp / (2.0_dp * M_param * omega_param))

        ! Center wavepacket
        x0 = 0.0_dp
        y0 = ymin_param + 7.0_dp

        norm_x_factor = (2.0_dp * PI * sigma_x**2)**(-0.25_dp)
        norm_y_factor = (2.0_dp * PI * sigma_y**2)**(-0.25_dp)

        ALLOCATE(psi_x_part(nny,nnx), psi_y_part(nny,nnx))

        DO ix = 1, nnx
            DO iy = 1, nny
                psi_x_part(iy,ix) = norm_x_factor * EXP(-(X_mesh(iy,ix) - x0)**2 / (4.0_dp * sigma_x**2))
                psi_y_part(iy,ix) = norm_y_factor * &
                                    EXP(-(Y_mesh(iy,ix) - y0)**2 / (4.0_dp * sigma_y**2)) * &
                                    EXP(I_UNIT * p_y * Y_mesh(iy,ix))
            END DO
        END DO
        
        psi_initial(:,:,1) = psi_x_part * psi_y_part
        psi_initial(:,:,2) = CMPLX(0.0_dp, 0.0_dp, dp) ! Initialize second component to zero

        DEALLOCATE(psi_x_part, psi_y_part)

        ! Normalize the wavepacket
        norm_val_sq = 0.0_dp
        DO ix = 1, nnx
            DO iy = 1, nny
                norm_val_sq = norm_val_sq + REAL(psi_initial(iy,ix,1) * CONJG(psi_initial(iy,ix,1)), dp) &
                                          + REAL(psi_initial(iy,ix,2) * CONJG(psi_initial(iy,ix,2)), dp)
            END DO
        END DO
        norm_val_sq = norm_val_sq * dx_grid * dy_grid
        
        IF (norm_val_sq > FPEPS**2) THEN ! Compare with squared epsilon for squared norm
            norm_val_final = SQRT(norm_val_sq)
            psi_initial = psi_initial / norm_val_final
        ELSE
            PRINT *, "Warning: Initial wavepacket norm is very small or zero (norm_sq =", norm_val_sq, ")."
            ! Depending on desired behavior, could stop or proceed with unnormalized (effectively zero) psi
        END IF
        
        PRINT *, "[E=", E_collision, "] Initial wavepacket parameters:"
        PRINT *, "  E_collision = ", E_collision, " a.u."
        PRINT *, "  p_y   = ", p_y, " a.u."
        PRINT *, "  sigma_x  = ", sigma_x, " a.u."
        PRINT *, "  sigma_y  = ", sigma_y, " a.u."
        PRINT *, "  sigma_py = ", sigma_py, " a.u."
        PRINT *, "  Energy spread (FWHM) approx = ", 2.355_dp * delta_E_val, " a.u."

    END SUBROUTINE initialize_wavepacket

END MODULE wavepacket_init_module

