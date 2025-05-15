!!=====================================================================
!! File: parameters_mod.f90
!!---------------------------------------------------------------------
module parameters_mod
   use kinds_mod
   implicit none
   integer               :: i 
   !-------------------  System parameters  ---------------------------
   real(dp), parameter :: A = 0.02_dp, omega = 0.01_dp, M = 1000.0_dp
   real(dp), parameter :: epsilon1 = 2.5_dp, epsilon2 = 2.5_dp
   real(dp), parameter :: r0 = 2.0_dp, mu = 1.0e-3_dp, lambd = 2.0e-4_dp

   !-------------------  Grid & domain  --------------------------------
   integer, parameter :: nx = 800, ny = 2600
   real(dp), parameter :: xmin = -7.0_dp, xmax = 7.0_dp
   real(dp), parameter :: ymin = -20.0_dp, ymax = 20.0_dp

   !-------------------  Time stepping  --------------------------------
   real(dp), parameter :: dt = 0.3_dp
   integer, parameter :: num_steps   = 15000
   integer, parameter :: save_every  = 10

   !-------------------  Complex absorbing potential  ------------------
   real(dp), parameter :: cap_strength = 0.1_dp
   real(dp), parameter :: cap_width_x = 0.5_dp, cap_width_y = 0.5_dp

   !------------------------------------------------------------------
   ! Energy sweep:  E = E_MIN … E_MAX  in steps of  E_STEP
   !------------------------------------------------------------------
   real(dp), parameter :: E_MIN  = 0.7_dp * omega      !  lower bound
   real(dp), parameter :: E_MAX  = 0.75_dp * omega      !  upper bound
   real(dp), parameter :: E_STEP = 0.05_dp * omega     !  increment

   integer,   parameter :: nE = int( (E_MAX - E_MIN)/E_STEP + 1.0_dp )
   real(dp),  dimension(nE), parameter :: energy_values =  &
     (/ ( E_MIN + real(i-1,dp)*E_STEP, i = 1, nE ) /)

   !-------------------  Flux plane  -----------------------------------
   real(dp), parameter :: y_flux_plane = r0 + 2.0_dp
end module parameters_mod
