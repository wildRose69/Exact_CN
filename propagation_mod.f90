!!=====================================================================
!! File: propagation_mod.f90   – FFT split–operator propagator
!!---------------------------------------------------------------------
module propagation_mod
   use kinds_mod
   use parameters_mod
   use fft_mod
   implicit none
contains
   !---------------------------------------------------------------
   ! 1/2-step kinetic operator  (FFT → multiply → iFFT)
   !---------------------------------------------------------------
   subroutine kinetic_half_step(psi, dt, KX2, KY2)
      complex(cp), intent(inout) :: psi(:,:,:)
      real(dp),    intent(in)    :: dt
      real(dp),    intent(in)    :: KX2(:,:), KY2(:,:)

      complex(cp), allocatable :: buf(:,:)
      integer :: st
      allocate(buf(size(psi,1), size(psi,2)))

      do st = 1, 2
         buf = psi(:,:,st)
         call fft2d(buf, .false.)                    ! forward FFT
         buf = buf * exp( (-0.25_dp*cmplx(0.0_dp,dt,cp)) * (KX2+KY2) / M )
         call fft2d(buf, .true.)                     ! inverse FFT
         psi(:,:,st) = buf
      end do
   end subroutine kinetic_half_step

   !---------------------------------------------------------------
   ! small utility – inverse of a 2×2 complex matrix
   !---------------------------------------------------------------
   pure subroutine invert_2x2(A, Ainv)
      complex(cp), intent(in)  :: A(2,2)
      complex(cp), intent(out) :: Ainv(2,2)
      complex(cp) :: detA
      detA = A(1,1)*A(2,2) - A(1,2)*A(2,1)
      Ainv(1,1) =  A(2,2)
      Ainv(1,2) = -A(1,2)
      Ainv(2,1) = -A(2,1)
      Ainv(2,2) =  A(1,1)
      Ainv      =  Ainv / detA
   end subroutine invert_2x2

   !---------------------------------------------------------------
   ! full potential/CAP step (Crank-Nicolson, local 2×2 solve)
   !---------------------------------------------------------------
   subroutine potential_full_step(psi, dt, H, cap)
      complex(cp), intent(inout) :: psi(:,:,:)
      real(dp),    intent(in)    :: dt
      complex(cp), intent(in)    :: H(:,:,:,:)   ! (ny,nx,2,2)
      complex(cp), intent(in)    :: cap(:,:)     ! (ny,nx)

      integer :: ii, jj, ny, nx
      complex(cp) :: V(2,2), A(2,2), B(2,2), Ainv(2,2)
      complex(cp) :: ID(2,2), half_i_dt, loc(2)

      ny = size(psi,1);  nx = size(psi,2)
      ID = 0.0_cp;  ID(1,1) = 1.0_cp;  ID(2,2) = 1.0_cp
      half_i_dt = cmplx(0.0_dp, 0.5_dp*dt, cp)

!$omp parallel do collapse(2) private(ii,jj,V,A,B,Ainv,loc)
      do ii = 1, ny
         do jj = 1, nx
            V         = H(ii,jj,:,:)
            V(1,1)    = V(1,1) + cap(ii,jj)
            V(2,2)    = V(2,2) + cap(ii,jj)

            A = ID + half_i_dt * V
            B = ID - half_i_dt * V
            call invert_2x2(A, Ainv)

            loc = psi(ii,jj,:)                ! 2-component column
            loc = matmul(B, loc)
            loc = matmul(Ainv, loc)
            psi(ii,jj,:) = loc
         end do
      end do
!$omp end parallel do
   end subroutine potential_full_step

   !---------------------------------------------------------------
   ! full time-step: ½K – V – ½K
   !---------------------------------------------------------------
   subroutine propagate(psi, dt, H, cap, KX2, KY2)
      complex(cp), intent(inout) :: psi(:,:,:)
      real(dp),    intent(in)    :: dt
      complex(cp), intent(in)    :: H(:,:,:,:), cap(:,:)
      real(dp),    intent(in)    :: KX2(:,:),   KY2(:,:)

      call kinetic_half_step(psi, dt, KX2, KY2)
      call potential_full_step(psi, dt, H, cap)
      call kinetic_half_step(psi, dt, KX2, KY2)
   end subroutine propagate
end module propagation_mod
