!!=====================================================================
!! File: potential_mod.f90
!!---------------------------------------------------------------------
module potential_mod
   use kinds_mod
   use parameters_mod
   implicit none
contains
   pure function diabatic_potential_1(x,y) result(V)
      real(dp), intent(in) :: x, y
      real(dp)             :: V
      V = A*(exp(epsilon1*y) - 1.0_dp) + 0.5_dp*M*omega**2 * x**2
   end function diabatic_potential_1

   pure function diabatic_potential_2(x,y) result(V)
      real(dp), intent(in) :: x, y
      real(dp)             :: term1, term2, term3, V
      term1 = sqrt((y - r0)**2 + x**2) - r0
      if (y < r0) then
         V = 0.5_dp*M*omega**2 * term1**2
      else
         term2 = 0.5_dp*M*omega**2 * (x - r0)**2
         term3 = 0.5_dp*M*omega**2 * (x + r0)**2
         V = min(term2, term3)
      end if
   end function diabatic_potential_2

   pure function diabatic_coupling_real(x,y) result(V)
      real(dp), intent(in) :: x, y
      real(dp)             :: V
      V = mu * x * exp(-epsilon2**2 * y**2)
   end function diabatic_coupling_real

   pure function diabatic_coupling_imag(x,y) result(V)
      real(dp), intent(in) :: x, y
      real(dp)             :: V
      V = lambd * exp(-epsilon2**2 * y**2)
   end function diabatic_coupling_imag
end module potential_mod
