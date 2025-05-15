!!=====================================================================
!! File: observables_mod.f90
!!---------------------------------------------------------------------
module observables_mod
   use kinds_mod
   use parameters_mod
   implicit none
contains
   subroutine compute_observables(psi, X, Y, dx, dy, obs)
      complex(cp), intent(in)  :: psi(:,:,:)
      real(dp),    intent(in)  :: X(:,:), Y(:,:), dx, dy
      real(dp),    intent(out) :: obs(9)
      !  obs = [norm,x_exp,y_exp,pop1,pop2,pop_left,pop_right,spin,below]
      integer :: ny,nx,i,j
      real(dp) :: prob1, prob2, total, norm_val
      real(dp) :: x_acc, y_acc, left_acc, right_acc, below_acc
      ny=size(psi,1); nx=size(psi,2)
      norm_val=0.0_dp; x_acc=0.0_dp; y_acc=0.0_dp
      left_acc=0.0_dp; right_acc=0.0_dp; below_acc=0.0_dp

      do i=1,ny
         do j=1,nx
            prob1 = abs(psi(i,j,1))**2
            prob2 = abs(psi(i,j,2))**2
            total = prob1 + prob2
            norm_val = norm_val + total
            x_acc = x_acc + X(i,j)*total
            y_acc = y_acc + Y(i,j)*total
            if (Y(i,j) > r0 .and. abs(X(i,j)+r0) < 0.5_dp) then
               left_acc = left_acc + total
            end if
            if (Y(i,j) > r0 .and. abs(X(i,j)-r0) < 0.5_dp) then
               right_acc = right_acc + total
            end if
            if (Y(i,j) < 0.0_dp) below_acc = below_acc + total
         end do
      end do
      norm_val = norm_val*dx*dy
      x_acc = x_acc*dx*dy / norm_val
      y_acc = y_acc*dx*dy / norm_val
      left_acc = left_acc*dx*dy / norm_val
      right_acc = right_acc*dx*dy / norm_val
      obs = 0.0_dp
      obs(1)=norm_val; obs(2)=x_acc; obs(3)=y_acc
      obs(4)=0.0_dp; obs(5)=0.0_dp ! pop1 & pop2 (not used downstream)
      obs(6)=left_acc; obs(7)=right_acc
      if (left_acc+right_acc > 1.0e-12_dp) then
         obs(8) = (right_acc - left_acc)/(right_acc + left_acc)
      end if
      obs(9)=below_acc*dx*dy / norm_val
   end subroutine compute_observables
end module observables_mod
