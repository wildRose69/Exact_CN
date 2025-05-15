!!=====================================================================
!! File: cap_mod.f90
!!---------------------------------------------------------------------
module cap_mod
   use kinds_mod
   use parameters_mod
   implicit none
contains
   subroutine build_cap(X, Y, cap)
      real(dp), intent(in)  :: X(:,:), Y(:,:)
      complex(cp), allocatable, intent(out) :: cap(:,:)
      integer :: i, j, ny, nx
      real(dp) :: rel
      ny = size(X,1); nx = size(X,2)
      allocate(cap(ny,nx)); cap = cmplx(0.0_dp, 0.0_dp, cp)

      !$omp parallel do private(i,j,rel)
      do i = 1, ny
         do j = 1, nx
            if ( X(i,j) < xmin + cap_width_x ) then
               rel = (xmin + cap_width_x - X(i,j)) / cap_width_x
               cap(i,j) = cap(i,j) + cmplx(0.0_dp, -cap_strength*rel**2, cp)
            else if ( X(i,j) > xmax - cap_width_x ) then
               rel = (X(i,j) - (xmax - cap_width_x)) / cap_width_x
               cap(i,j) = cap(i,j) + cmplx(0.0_dp, -cap_strength*rel**2, cp)
            end if
            if ( Y(i,j) < ymin + cap_width_y ) then
               rel = (ymin + cap_width_y - Y(i,j)) / cap_width_y
               cap(i,j) = cap(i,j) + cmplx(0.0_dp, -cap_strength*rel**2, cp)
            else if ( Y(i,j) > ymax - cap_width_y ) then
               rel = (Y(i,j) - (ymax - cap_width_y)) / cap_width_y
               cap(i,j) = cap(i,j) + cmplx(0.0_dp, -cap_strength*rel**2, cp)
            end if
         end do
      end do
      !$omp end parallel do
   end subroutine build_cap
end module cap_mod
