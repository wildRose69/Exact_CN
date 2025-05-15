!!=====================================================================
!! File: wavepacket_mod.f90
!!---------------------------------------------------------------------
module wavepacket_mod
   use kinds_mod
   use parameters_mod
   implicit none
contains
   subroutine initial_wavepacket(X, Y, psi)
      real(dp), intent(in)  :: X(:,:), Y(:,:)
      complex(cp), allocatable, intent(out) :: psi(:,:,:)
      real(dp) :: E_bound, E, p_y, delta_E, sigma_py, sigma_y, sigma_x
      real(dp) :: norm_val
      integer :: ny, nx, i, j

      ! This subroutine will be called for many energies; therefore
      ! E is not hard‑wired but passed during the call as a module var.

   end subroutine initial_wavepacket ! (full impl later – see simulation_mod)
end module wavepacket_mod
