! linalg_utils_module.f90
MODULE linalg_utils_module
    USE constants_module, ONLY: dp
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: invert_2x2_matrix

CONTAINS

    ! Inverts a 2x2 complex matrix A and stores result in A_inv
    SUBROUTINE invert_2x2_matrix(A, A_inv)
        COMPLEX(dp), INTENT(IN) :: A(2,2)
        COMPLEX(dp), INTENT(OUT) :: A_inv(2,2)
        COMPLEX(dp) :: det_A

        det_A = A(1,1)*A(2,2) - A(1,2)*A(2,1)

        IF (ABS(det_A) < 1.0E-100_dp) THEN ! Check for singular matrix
            PRINT *, "Error: Matrix determinant is close to zero in invert_2x2_matrix."
            PRINT *, "Determinant:", det_A
            A_inv(1,1) = (1.0_dp, 0.0_dp) ! Return identity or handle error
            A_inv(1,2) = (0.0_dp, 0.0_dp)
            A_inv(2,1) = (0.0_dp, 0.0_dp)
            A_inv(2,2) = (1.0_dp, 0.0_dp)
            RETURN ! Or STOP
        END IF

        A_inv(1,1) =  A(2,2) / det_A
        A_inv(1,2) = -A(1,2) / det_A
        A_inv(2,1) = -A(2,1) / det_A
        A_inv(2,2) =  A(1,1) / det_A
    END SUBROUTINE invert_2x2_matrix

END MODULE linalg_utils_module
