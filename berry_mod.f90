!!=====================================================================
!! File: berry_mod.f90   – Berry curvature of the lower adiabatic band
!!---------------------------------------------------------------------
module berry_mod
   use kinds_mod           ! dp, cp kinds
   implicit none
contains
   !-------------------------------------------------------------------
   !  bc(i,j) = −2 Im ⟨∂xψ0|ψ1⟩⟨ψ1|∂yψ0⟩ − (x↔y)
   !-------------------------------------------------------------------
   subroutine berry_curvature(H, dx, dy, bc)
      complex(cp), intent(in)  :: H(:,:,:,:)     ! (ny,nx,2,2)
      real(dp),    intent(in)  :: dx, dy
      real(dp),    allocatable, intent(out) :: bc(:,:)

      integer :: ny, nx, i, j
      complex(cp) :: Vc(2,2), Vxp(2,2), Vxm(2,2), Vyp(2,2), Vym(2,2)
      complex(cp) :: psi0(2), psi1(2)
      complex(cp) :: psi0_xp(2), psi0_xm(2), psi0_yp(2), psi0_ym(2)
      complex(cp) :: psi_tmp(2)
      real(dp)    :: gap
      real(dp)    :: dx01_x, dy01_y

      ny = size(H,1);  nx = size(H,2)
      allocate(bc(ny,nx));  bc = 0.0_dp

      do i = 2, ny-1
         do j = 2, nx-1
            !––––– gather 5 Hamiltonians –––––
            Vc  = H(i , j ,:,:)
            Vxp = H(i , j+1,:,:)
            Vxm = H(i , j-1,:,:)
            Vyp = H(i+1, j ,:,:)
            Vym = H(i-1, j ,:,:)

            !––––– eigenvectors –––––
            call eig2x2(Vc ,  psi0,     psi1 , gap)
            call eig2x2(Vxp,  psi0_xp,  psi_tmp, gap)
            call eig2x2(Vxm,  psi0_xm,  psi_tmp, gap)
            call eig2x2(Vyp,  psi0_yp,  psi_tmp, gap)
            call eig2x2(Vym,  psi0_ym,  psi_tmp, gap)

            !––––– phase alignment so  ⟨ψ0|ψ0_neigh⟩ ∈ ℝ⁺ –––––
            call align_phase(psi0, psi0_xp)
            call align_phase(psi0, psi0_xm)
            call align_phase(psi0, psi0_yp)
            call align_phase(psi0, psi0_ym)

            !––––– overlaps with upper band at centre –––––
            dx01_x = real( dot_product(psi0_xp, conjg(psi1)) - &
                           dot_product(psi0_xm, conjg(psi1)) ) / (2.0_dp*dx)

            dy01_y = real( dot_product(psi0_yp, conjg(psi1)) - &
                           dot_product(psi0_ym, conjg(psi1)) ) / (2.0_dp*dy)

            bc(i,j) = -2.0_dp * ( dx01_x*dy01_y - dy01_y*dx01_x )
         end do
      end do
   contains
      !----------------------------------------------------------------
      ! rotate vec by −arg⟨ref|vec⟩ so the overlap is real-positive
      !----------------------------------------------------------------
      subroutine align_phase(ref_vec, vec)
         complex(cp), intent(in)    :: ref_vec(2)
         complex(cp), intent(inout) :: vec(2)
         complex(cp) :: phase
         real(dp)    :: ang
         phase = dot_product(conjg(ref_vec), vec)
         ang   = atan2(aimag(phase), real(phase))
         vec   = vec * cmplx(cos(-ang), sin(-ang), cp)
      end subroutine align_phase

      !----------------------------------------------------------------
      ! analytic eigensystem of a Hermitian 2×2 matrix
      ! returns normalised lower (psi_lo) and upper (psi_hi) vectors
      !----------------------------------------------------------------
      subroutine eig2x2(M, psi_lo, psi_hi, gap)
         complex(cp), intent(in)  :: M(2,2)
         complex(cp), intent(out) :: psi_lo(2), psi_hi(2)
         real(dp),    intent(out) :: gap
         real(dp) :: a, b, delta, nrm

         a = real(M(1,1) - M(2,2))
         b = 2.0_dp * abs(M(1,2))
         delta = sqrt(a*a + b*b)
         gap   = delta

         psi_lo = (/ cmplx(b,0.0_dp,cp), cmplx(a+delta,0.0_dp,cp) /)
         nrm    = sqrt(real(dot_product(conjg(psi_lo), psi_lo)))
         psi_lo = psi_lo / nrm

         psi_hi = (/ cmplx(b,0.0_dp,cp), cmplx(a-delta,0.0_dp,cp) /)
         nrm    = sqrt(real(dot_product(conjg(psi_hi), psi_hi)))
         psi_hi = psi_hi / nrm
      end subroutine eig2x2
   end subroutine berry_curvature
end module berry_mod
