!!=====================================================================
!! File: fft_mod.f90   – mixed-radix 1-D / 2-D FFT, no external libs
!!---------------------------------------------------------------------
module fft_mod
   use kinds_mod
   implicit none
   !–––––––––––––––––––––––––––––––––––––––––––––––––––––
   real(dp), parameter :: pi = acos(-1.0_dp)   !  << NEW <<
   !–––––––––––––––––––––––––––––––––––––––––––––––––––––
contains
   recursive subroutine fft1d(signal, inverse)
      complex(cp), intent(inout) :: signal(:)
      logical,      intent(in)   :: inverse
      integer  :: n, k, m, step, j
      complex(cp), allocatable :: even(:)
      real(dp) :: ang
      complex(cp) :: w
      n = size(signal)
      if (n == 1) return
      !---------- factor n ----------
      m = smallest_factor(n)
      if (m == n) then
         call dft_naive(signal, inverse)   ! prime length
         return
      end if
      step = n / m
      allocate(even(step))
      do k = 0, m-1
         even = signal(k+1:m:n)              ! gather every m-th element
         call fft1d(even, inverse)
         signal(k+1:m:n) = even              ! scatter back
      end do
      signal = 0.0_cp                        ! zero before recombination
      do k = 0, m-1
         do j = 0, step-1
            ang = 2.0_dp*pi*k*j/real(n,dp)
            if (inverse) ang = -ang
            w = cmplx(cos(ang), sin(ang), cp)
            signal(j+1) = signal(j+1) + w * signal(k+1 + j*m)
         end do
      end do
      if (inverse) signal = signal / real(n,dp)

   contains
      integer function smallest_factor(nn)
         integer, intent(in) :: nn
         integer :: f
         smallest_factor = nn
         do f = 2, int(sqrt(real(nn,dp)))
            if (mod(nn,f) == 0) then
               smallest_factor = f
               return
            end if
         end do
      end function smallest_factor

      subroutine dft_naive(x, inverse)
         complex(cp), intent(inout) :: x(:)
         logical,      intent(in)  :: inverse
         integer :: n, p, q
         complex(cp), allocatable :: out(:)
         real(dp) :: ang
         complex(cp) :: w
         n = size(x)
         allocate(out(n))
         do p = 0, n-1
            out(p+1) = 0.0_cp
            do q = 0, n-1
               ang = 2.0_dp*pi*p*q/real(n,dp)
               if (inverse) ang = -ang
               w = cmplx(cos(ang), sin(ang), cp)
               out(p+1) = out(p+1) + x(q+1)*w
            end do
         end do
         if (inverse) out = out/real(n,dp)
         x = out
      end subroutine dft_naive
   end subroutine fft1d

   subroutine fft2d(A, inverse)
      complex(cp), intent(inout) :: A(:,:)
      logical,      intent(in)   :: inverse
      integer :: i
      ! rows
      do i = 1, size(A,1)
         call fft1d(A(i,:), inverse)
      end do
      ! columns
      do i = 1, size(A,2)
         call fft1d(A(:,i), inverse)
      end do
   end subroutine fft2d
end module fft_mod
