! fft_custom_module.f90
MODULE fft_custom_module
    USE constants_module, ONLY: dp, PI
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: fft2d, ifft2d, generate_fftfreq
    ! fftshift is not directly used by the propagator as per python code logic
    ! but can be added if needed for visualization or other k-space operations.

CONTAINS

    ! Iterative 1D Cooley-Tukey FFT (radix-2)
    ! data_vec: complex array to be transformed (input/output)
    ! n: size of data_vec (must be a power of 2)
    ! isign: 1 for forward FFT, -1 for inverse FFT (unnormalized)
    SUBROUTINE fft_1d_iterative(data_vec, n, isign)
        COMPLEX(dp), INTENT(INOUT) :: data_vec(:)
        INTEGER, INTENT(IN) :: n
        INTEGER, INTENT(IN) :: isign
        INTEGER :: i, j, m, istep, mmax
        COMPLEX(dp) :: temp, w, wn
        REAL(dp) :: theta
        INTEGER :: n_check

        ! Check if n is a power of 2
        IF (n < 2) THEN
             PRINT *, "FFT error: N must be >= 2. N = ", n
             STOP
        END IF
        n_check = NINT(LOG(REAL(n,dp))/LOG(2.0_dp))
        IF (2**n_check /= n ) THEN
            PRINT *, "FFT error: N must be a power of 2 for this simple version. N = ", n
            STOP
        END IF

        ! Bit-reversal permutation
        j = 1
        DO i = 1, n
            IF (j > i) THEN
                temp = data_vec(j)
                data_vec(j) = data_vec(i)
                data_vec(i) = temp
            END IF
            m = n / 2
            DO WHILE (m >= 2 .AND. j > m)
                j = j - m
                m = m / 2
            END DO
            j = j + m
        END DO

        ! Danielson-Lanczos section
        mmax = 1
        DO WHILE (n > mmax)
            istep = mmax * 2
            theta = PI / REAL(mmax * isign, dp) ! Corrected theta for isign placement
            w = CMPLX(COS(theta), SIN(theta), KIND=dp)
            wn = (1.0_dp, 0.0_dp) 
            DO m = 1, mmax
                DO i = m, n, istep
                    j = i + mmax
                    temp = wn * data_vec(j)
                    data_vec(j) = data_vec(i) - temp
                    data_vec(i) = data_vec(i) + temp
                END DO
                wn = wn * w
            END DO
            mmax = istep
        END DO
    END SUBROUTINE fft_1d_iterative

    SUBROUTINE fft2d(matrix_data, nnx, nny)
        COMPLEX(dp), INTENT(INOUT) :: matrix_data(nny, nnx) ! Note: Fortran array order (cols, rows)
        INTEGER, INTENT(IN) :: nnx, nny
        COMPLEX(dp), ALLOCATABLE :: work_array(:)
        INTEGER :: i, j

        ! FFT along rows (nnx points each)
        ALLOCATE(work_array(nnx))
        DO i = 1, nny ! For each row
            work_array = matrix_data(i, :)
            CALL fft_1d_iterative(work_array, nnx, 1)
            matrix_data(i, :) = work_array
        END DO
        DEALLOCATE(work_array)

        ! FFT along columns (nny points each)
        ALLOCATE(work_array(nny))
        DO j = 1, nnx ! For each column
            work_array = matrix_data(:, j)
            CALL fft_1d_iterative(work_array, nny, 1)
            matrix_data(:, j) = work_array
        END DO
        DEALLOCATE(work_array)
    END SUBROUTINE fft2d

    SUBROUTINE ifft2d(matrix_data, nnx, nny)
        COMPLEX(dp), INTENT(INOUT) :: matrix_data(nny, nnx)
        INTEGER, INTENT(IN) :: nnx, nny
        COMPLEX(dp), ALLOCATABLE :: work_array(:)
        INTEGER :: i, j
        REAL(dp) :: norm_factor

        norm_factor = 1.0_dp / (REAL(nnx, dp) * REAL(nny, dp))

        ! IFFT along rows (nnx points each, isign = -1)
        ALLOCATE(work_array(nnx))
        DO i = 1, nny
            work_array = matrix_data(i, :)
            CALL fft_1d_iterative(work_array, nnx, -1)
            matrix_data(i, :) = work_array
        END DO
        DEALLOCATE(work_array)

        ! IFFT along columns (nny points each, isign = -1)
        ALLOCATE(work_array(nny))
        DO j = 1, nnx
            work_array = matrix_data(:, j)
            CALL fft_1d_iterative(work_array, nny, -1)
            matrix_data(:, j) = work_array
        END DO
        DEALLOCATE(work_array)
        
        ! Normalization
        matrix_data = matrix_data * norm_factor
    END SUBROUTINE ifft2d
    
    SUBROUTINE generate_fftfreq(n, d, freqs)
        INTEGER, INTENT(IN) :: n
        REAL(dp), INTENT(IN) :: d
        REAL(dp), INTENT(OUT) :: freqs(n)
        INTEGER :: i
        REAL(dp), PARAMETER :: FPEPS = 1.0E-12_dp ! Small epsilon for float comparison
        
        IF (MOD(n,2) == 0) THEN ! n is even
            DO i = 0, n/2 - 1
                freqs(i+1) = REAL(i, dp)
            END DO
            DO i = -n/2, -1
                freqs(n/2 + (i + n/2) + 1) = REAL(i, dp) ! index for -n/2 is n/2+1, for -1 is n
            END DO
        ELSE ! n is odd
            DO i = 0, (n-1)/2
                freqs(i+1) = REAL(i, dp)
            END DO
            DO i = -(n-1)/2, -1
                ! Corrected indexing for odd n, second half
                freqs((n-1)/2 + 1 + (i + (n-1)/2) + 1) = REAL(i, dp) 
            END DO
        END IF

        IF (ABS(d * REAL(n,dp)) < FPEPS) THEN ! Use ABS and epsilon for comparison
            PRINT *, "Error in generate_fftfreq: division by zero (d*n is close to zero)"
            STOP
        END IF
        freqs = freqs / (d * REAL(n,dp))
    END SUBROUTINE generate_fftfreq

END MODULE fft_custom_module

