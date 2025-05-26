! berry_curvature_module.f90
MODULE berry_curvature_module
    ! Note: constants_module is used by the main body of this module,
    ! and also explicitly within the ZHEEV interface block.
    USE constants_module, ONLY: dp 
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: calculate_berry_curvature_on_grid

    ! External LAPACK routine for complex Hermitian eigenvalue problem
    INTERFACE
        SUBROUTINE ZHEEV( JOBZ, UPLO, N, A, LDA, W, WORK, LWORK, RWORK, INFO )
            USE constants_module, ONLY: dp ! Make dp available inside the interface
            IMPLICIT NONE ! Good practice inside interfaces
            CHARACTER(LEN=1), INTENT(IN) :: JOBZ, UPLO
            INTEGER, INTENT(IN) :: N, LDA, LWORK
            COMPLEX(dp), INTENT(INOUT) :: A(LDA,N) 
            REAL(dp), INTENT(OUT) :: W(N)      
            COMPLEX(dp), INTENT(OUT) :: WORK(LWORK) 
            REAL(dp), INTENT(OUT) :: RWORK(MAX(1,3*N-2)) 
            INTEGER, INTENT(OUT) :: INFO
        END SUBROUTINE ZHEEV
    END INTERFACE

CONTAINS

    SUBROUTINE calculate_berry_curvature_on_grid(H_diabatic, nnx, nny, dx, dy, berry_curv_out)
        COMPLEX(dp), INTENT(IN) :: H_diabatic(nny, nnx, 2, 2)
        INTEGER, INTENT(IN) :: nnx, nny
        REAL(dp), INTENT(IN) :: dx, dy
        REAL(dp), INTENT(OUT) :: berry_curv_out(nny, nnx)

        INTEGER :: ix, iy, info, lwork_query, lwork_actual
        COMPLEX(dp) :: Hc(2,2), Hxp(2,2), Hxm(2,2), Hyp(2,2), Hym(2,2)
        REAL(dp) :: ev_c(2), ev_xp(2), ev_xm(2), ev_yp(2), ev_ym(2)
        COMPLEX(dp) :: vc(2,2), vxp(2,2), vxm(2,2), vyp(2,2), vym(2,2) 
        COMPLEX(dp) :: psi0_c(2), psi1_c(2), psi0_xp(2), psi0_xm(2), psi0_yp(2), psi0_ym(2)
        REAL(dp) :: gap
        COMPLEX(dp) :: phase_align_xp, phase_align_xm, phase_align_yp, phase_align_ym
        COMPLEX(dp) :: dx01_x, dy01_y, dx10_x, dy10_y, bc_val_complex
        REAL(dp) :: rwork_zheev(MAX(1,3*2-2)) ! For ZHEEV with N=2
        COMPLEX(dp), ALLOCATABLE :: work_zheev_alloc(:)
        COMPLEX(dp) :: temp_vdot_val
        
        ! Query optimal LWORK for ZHEEV
        lwork_query = -1
        ALLOCATE(work_zheev_alloc(1)) ! Dummy allocation for query
        ! Use a temporary matrix for query to avoid modifying Hc yet
        Hc = CMPLX(0.0_dp,0.0_dp,dp) 
        CALL ZHEEV('V', 'U', 2, Hc, 2, ev_c, work_zheev_alloc, lwork_query, rwork_zheev, info)
        lwork_actual = INT(REAL(work_zheev_alloc(1)))
        DEALLOCATE(work_zheev_alloc)
        ALLOCATE(work_zheev_alloc(MAX(1,lwork_actual)))

        berry_curv_out = 0.0_dp

        DO ix = 2, nnx - 1
            DO iy = 2, nny - 1
                Hc(:,:)  = H_diabatic(iy, ix, :, :)
                Hxp(:,:) = H_diabatic(iy, ix+1, :, :)
                Hxm(:,:) = H_diabatic(iy, ix-1, :, :)
                Hyp(:,:) = H_diabatic(iy+1, ix, :, :)
                Hym(:,:) = H_diabatic(iy-1, ix, :, :)

                ! Eigen decomposition for Hc (center)
                vc = Hc ! ZHEEV overwrites input matrix with eigenvectors if JOBZ='V'
                CALL ZHEEV('V', 'U', 2, vc, 2, ev_c, work_zheev_alloc, lwork_actual, rwork_zheev, info)
                IF (info /= 0) THEN; PRINT *, "ZHEEV Error (Hc) at ix,iy=",ix,iy," INFO=",info; CYCLE; END IF
                psi0_c = vc(:,1) ! Eigenvector for smallest eigenvalue
                psi1_c = vc(:,2) ! Eigenvector for second eigenvalue
                gap = ev_c(2) - ev_c(1)
                IF (gap < 1.0E-6_dp) THEN
                    berry_curv_out(iy, ix) = 1.0E3_dp
                    CYCLE
                END IF

                ! Eigen decomposition for Hxp
                vxp = Hxp
                CALL ZHEEV('V', 'U', 2, vxp, 2, ev_xp, work_zheev_alloc, lwork_actual, rwork_zheev, info)
                IF (info /= 0) THEN; PRINT *, "ZHEEV Error (Hxp) at ix,iy=",ix,iy," INFO=",info; CYCLE; END IF
                psi0_xp = vxp(:,1)

                ! Eigen decomposition for Hxm
                vxm = Hxm
                CALL ZHEEV('V', 'U', 2, vxm, 2, ev_xm, work_zheev_alloc, lwork_actual, rwork_zheev, info)
                IF (info /= 0) THEN; PRINT *, "ZHEEV Error (Hxm) at ix,iy=",ix,iy," INFO=",info; CYCLE; END IF
                psi0_xm = vxm(:,1)

                ! Eigen decomposition for Hyp
                vyp = Hyp
                CALL ZHEEV('V', 'U', 2, vyp, 2, ev_yp, work_zheev_alloc, lwork_actual, rwork_zheev, info)
                IF (info /= 0) THEN; PRINT *, "ZHEEV Error (Hyp) at ix,iy=",ix,iy," INFO=",info; CYCLE; END IF
                psi0_yp = vyp(:,1)

                ! Eigen decomposition for Hym
                vym = Hym
                CALL ZHEEV('V', 'U', 2, vym, 2, ev_ym, work_zheev_alloc, lwork_actual, rwork_zheev, info)
                IF (info /= 0) THEN; PRINT *, "ZHEEV Error (Hym) at ix,iy=",ix,iy," INFO=",info; CYCLE; END IF
                psi0_ym = vym(:,1)
                
                ! Phase align neighbors to psi0_c
                temp_vdot_val = DOT_PRODUCT(CONJG(psi0_c), psi0_xp)
                phase_align_xp = EXP(-CMPLX(0.0_dp, ATAN2(AIMAG(temp_vdot_val), REAL(temp_vdot_val)), dp))
                
                temp_vdot_val = DOT_PRODUCT(CONJG(psi0_c), psi0_xm)
                phase_align_xm = EXP(-CMPLX(0.0_dp, ATAN2(AIMAG(temp_vdot_val), REAL(temp_vdot_val)), dp))

                temp_vdot_val = DOT_PRODUCT(CONJG(psi0_c), psi0_yp)
                phase_align_yp = EXP(-CMPLX(0.0_dp, ATAN2(AIMAG(temp_vdot_val), REAL(temp_vdot_val)), dp))
                
                temp_vdot_val = DOT_PRODUCT(CONJG(psi0_c), psi0_ym)
                phase_align_ym = EXP(-CMPLX(0.0_dp, ATAN2(AIMAG(temp_vdot_val), REAL(temp_vdot_val)), dp))

                psi0_xp = psi0_xp * phase_align_xp
                psi0_xm = psi0_xm * phase_align_xm
                psi0_yp = psi0_yp * phase_align_yp
                psi0_ym = psi0_ym * phase_align_ym

                ! Overlaps with upper band at center
                dx01_x = (DOT_PRODUCT(CONJG(psi0_xp), psi1_c) - DOT_PRODUCT(CONJG(psi0_xm), psi1_c)) / (2.0_dp * dx)
                dy01_y = (DOT_PRODUCT(CONJG(psi0_yp), psi1_c) - DOT_PRODUCT(CONJG(psi0_ym), psi1_c)) / (2.0_dp * dy)
                
                dx10_x = CONJG(dx01_x) 
                dy10_y = CONJG(dy01_y)

                bc_val_complex = dx01_x * dy10_y - dy01_y * dx10_x
                berry_curv_out(iy, ix) = -2.0_dp * AIMAG(bc_val_complex)
            END DO
        END DO
        DEALLOCATE(work_zheev_alloc)
    END SUBROUTINE calculate_berry_curvature_on_grid

END MODULE berry_curvature_module

