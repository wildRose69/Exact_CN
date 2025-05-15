!!=====================================================================
!! File: flux_mod.f90
!!---------------------------------------------------------------------
module flux_mod
   use kinds_mod
   use parameters_mod
   implicit none
contains
   subroutine analyze_flux(psi, X, Y, dx, dy, res)
      complex(cp), intent(in)  :: psi(:,:,:)
      real(dp),    intent(in)  :: X(:,:), Y(:,:)
      real(dp),    intent(in)  :: dx, dy
      real(dp),    intent(out) :: res(4)
      ! res = [left_flux, right_flux, total_flux, selectivity]
      integer :: ny,nx,i,j,y_idx
      real(dp) :: jy_left, jy_right
      complex(cp) :: dpsi_dy, tmp
      ny=size(psi,1); nx=size(psi,2)

      ! find closest row to y_flux_plane
      y_idx = 1
      do i=1,ny
         if (abs(Y(i,1)-y_flux_plane) < abs(Y(y_idx,1)-y_flux_plane)) y_idx=i
      end do
      jy_left=0.0_dp; jy_right=0.0_dp
      do j=2,nx-1
         ! central derivative in y for total wavefunction @ (y_idx,j)
         tmp = conjg(psi(y_idx,j,1)+psi(y_idx,j,2))* &
               (psi(y_idx+1,j,1)+psi(y_idx+1,j,2) - psi(y_idx-1,j,1)-psi(y_idx-1,j,2))
         dpsi_dy = 0.5_dp/dy * tmp
         ! total jy (sum over states) = (1/M)*Im(dpsi_dy)
         if (abs(X(y_idx,j)+r0) < 0.5_dp) jy_left  = jy_left  + aimag(dpsi_dy)
         if (abs(X(y_idx,j)-r0) < 0.5_dp) jy_right = jy_right + aimag(dpsi_dy)
      end do
      jy_left  = jy_left*dx/M
      jy_right = jy_right*dx/M
      res(1)=jy_left; res(2)=jy_right
      res(3)=jy_left+jy_right
      if (abs(res(3)) > 1.0e-14_dp) res(4) = (jy_right - jy_left)/res(3)
   end subroutine analyze_flux
end module flux_mod
