! grid_module.f90
MODULE grid_module
    USE constants_module, ONLY: dp, PI
    USE fft_custom_module, ONLY: generate_fftfreq
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: grid_vars_type, setup_grid_variables ! destroy is implicitly public via type

    TYPE :: grid_vars_type
        REAL(dp), ALLOCATABLE :: x_coords(:), y_coords(:) 
        REAL(dp), ALLOCATABLE :: X_mesh(:,:), Y_mesh(:,:) 
        REAL(dp), ALLOCATABLE :: kx_freqs(:), ky_freqs(:) 
        REAL(dp), ALLOCATABLE :: KX_mesh(:,:), KY_mesh(:,:) 
        REAL(dp) :: dx, dy
        INTEGER :: nx, ny
    CONTAINS
        PROCEDURE :: destroy => destroy_grid_vars_impl
    END TYPE grid_vars_type

CONTAINS

    SUBROUTINE setup_grid_variables(grid, num_x, num_y, x_min, x_max, y_min, y_max)
        TYPE(grid_vars_type), INTENT(OUT) :: grid
        INTEGER, INTENT(IN) :: num_x, num_y
        REAL(dp), INTENT(IN) :: x_min, x_max, y_min, y_max
        INTEGER :: i, j

        grid%nx = num_x
        grid%ny = num_y

        ALLOCATE(grid%x_coords(num_x))
        ALLOCATE(grid%y_coords(num_y))
        ALLOCATE(grid%X_mesh(num_y, num_x))
        ALLOCATE(grid%Y_mesh(num_y, num_x))
        ALLOCATE(grid%kx_freqs(num_x))
        ALLOCATE(grid%ky_freqs(num_y))
        ALLOCATE(grid%KX_mesh(num_y, num_x))
        ALLOCATE(grid%KY_mesh(num_y, num_x))

        grid%dx = (x_max - x_min) / REAL(num_x -1, dp) 
        grid%dy = (y_max - y_min) / REAL(num_y -1, dp)

        DO i = 1, num_x
            grid%x_coords(i) = x_min + REAL(i-1, dp) * grid%dx
        END DO
        DO i = 1, num_y
            grid%y_coords(i) = y_min + REAL(i-1, dp) * grid%dy
        END DO

        DO j = 1, num_x 
            DO i = 1, num_y 
                grid%X_mesh(i,j) = grid%x_coords(j)
                grid%Y_mesh(i,j) = grid%y_coords(i)
            END DO
        END DO

        CALL generate_fftfreq(num_x, grid%dx, grid%kx_freqs)
        CALL generate_fftfreq(num_y, grid%dy, grid%ky_freqs)
        
        grid%kx_freqs = 2.0_dp * PI * grid%kx_freqs
        grid%ky_freqs = 2.0_dp * PI * grid%ky_freqs
        
        DO j = 1, num_x
            DO i = 1, num_y
                grid%KX_mesh(i,j) = grid%kx_freqs(j)
                grid%KY_mesh(i,j) = grid%ky_freqs(i)
            END DO
        END DO

    END SUBROUTINE setup_grid_variables

    SUBROUTINE destroy_grid_vars_impl(self)
        CLASS(grid_vars_type), INTENT(INOUT) :: self
        IF (ALLOCATED(self%x_coords)) DEALLOCATE(self%x_coords)
        IF (ALLOCATED(self%y_coords)) DEALLOCATE(self%y_coords)
        IF (ALLOCATED(self%X_mesh)) DEALLOCATE(self%X_mesh)
        IF (ALLOCATED(self%Y_mesh)) DEALLOCATE(self%Y_mesh)
        IF (ALLOCATED(self%kx_freqs)) DEALLOCATE(self%kx_freqs)
        IF (ALLOCATED(self%ky_freqs)) DEALLOCATE(self%ky_freqs)
        IF (ALLOCATED(self%KX_mesh)) DEALLOCATE(self%KX_mesh)
        IF (ALLOCATED(self%KY_mesh)) DEALLOCATE(self%KY_mesh)
    END SUBROUTINE destroy_grid_vars_impl

END MODULE grid_module

