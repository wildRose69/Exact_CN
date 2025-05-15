!!=====================================================================
!! File: kinds_mod.f90
!!---------------------------------------------------------------------
module kinds_mod
   implicit none
   integer, parameter :: dp = selected_real_kind(15, 307)   !  64‑bit
   integer, parameter :: cp = kind((0.0_dp, 0.0_dp))        !  complex64
end module kinds_mod