!!=====================================================================
!! File: grid_mod.f90   – build regular Cartesian grid
!!---------------------------------------------------------------------
module grid_mod
   use kinds_mod      , only : dp
   use parameters_mod , only : nx, ny, xmin, xmax, ymin, ymax
   implicit none
contains
   subroutine build_grid(x1d, y1d, X, Y, dx, dy)
      !--- outputs ----------------------------------------------------
      real(dp), allocatable, intent(out) :: x1d(:), y1d(:)   ! 1-D axes
      real(dp), allocatable, intent(out) :: X(:,:), Y(:,:)   ! 2-D mesh
      real(dp),               intent(out) :: dx, dy
      !----------------------------------------------------------------
      integer :: i, j

      allocate(x1d(nx), y1d(ny))
      allocate(X(ny,nx), Y(ny,nx))

      dx = (xmax - xmin) / real(nx-1, dp)
      dy = (ymax - ymin) / real(ny-1, dp)

      do j = 1, nx
         x1d(j) = xmin + real(j-1, dp) * dx
      end do
      do i = 1, ny
         y1d(i) = ymin + real(i-1, dp) * dy
      end do

      do i = 1, ny
         do j = 1, nx
            X(i,j) = x1d(j)
            Y(i,j) = y1d(i)
         end do
      end do
   end subroutine build_grid
end module grid_mod
