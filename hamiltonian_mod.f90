!!=====================================================================
!! File: hamiltonian_mod.f90
!!---------------------------------------------------------------------
module hamiltonian_mod
   use kinds_mod
   use parameters_mod
   use potential_mod
   implicit none
contains
   subroutine build_hamiltonian(X, Y, H)
      real(dp),      intent(in)  :: X(:,:), Y(:,:)
      complex(cp), allocatable, intent(out) :: H(:,:,:,:) ! ny,nx,2,2
      integer :: i, j, ny, nx
      ny = size(X,1); nx = size(X,2)
      allocate(H(ny,nx,2,2))

      !$omp parallel do private(i,j)
      do i = 1, ny
         do j = 1, nx
            H(i,j,1,1) = cmplx( diabatic_potential_1( X(i,j), Y(i,j) ), 0.0_dp, cp )
            H(i,j,2,2) = cmplx( diabatic_potential_2( X(i,j), Y(i,j) ), 0.0_dp, cp )
            H(i,j,1,2) = cmplx( diabatic_coupling_real(X(i,j),Y(i,j)),  &
                                 diabatic_coupling_imag(X(i,j),Y(i,j)), cp )
            H(i,j,2,1) = conjg(H(i,j,1,2))
         end do
      end do
      !$omp end parallel do
   end subroutine build_hamiltonian
end module hamiltonian_mod
