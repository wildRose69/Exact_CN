!!=====================================================================
!! File: io_mod.f90         – simple CSV helpers
!!---------------------------------------------------------------------
module io_mod
   use kinds_mod
   implicit none
contains
!----------------------------------------------------------------------
! 1-D time-series  (any number of columns)
!----------------------------------------------------------------------
   subroutine write_csv_table(fname, header, tbl)
      character(len=*), intent(in) :: fname
      character(len=*), dimension(:), intent(in) :: header  ! column titles
      real(dp),           dimension(:,:), intent(in) :: tbl ! (nrow,ncol)

      integer :: unit, i, j, nrow, ncol
      nrow = size(tbl,1);  ncol = size(tbl,2)

      open(newunit=unit, file=fname, status='replace', action='write')
      ! header row
      do j = 1, ncol
         write(unit,'(A)', advance='no') trim(header(j))
         if (j < ncol) write(unit,'(A)', advance='no') ','
      end do
      write(unit,*)

      ! data
      do i = 1, nrow
         do j = 1, ncol
            write(unit,'(F18.10)', advance='no') tbl(i,j)
            if (j < ncol) write(unit,'(A)', advance='no') ','
         end do
         write(unit,*)
      end do
      close(unit)
   end subroutine write_csv_table
!----------------------------------------------------------------------
! 2-D grid with labelled axes
!  first row = ['',  x₁, x₂, …]    first column = [y₁ ; y₂ ; …]
!----------------------------------------------------------------------
   subroutine write_csv_grid(fname, xaxis, yaxis, A, aheader, xhead, yhead)
      character(len=*), intent(in) :: fname
      real(dp), intent(in) :: xaxis(:)     ! length nx
      real(dp), intent(in) :: yaxis(:)     ! length ny
      real(dp), intent(in) :: A(:,:)       ! (ny,nx)
      character(len=*), intent(in), optional :: aheader, xhead, yhead

      integer :: unit, i, j, nx, ny
      ny = size(A,1);  nx = size(A,2)

      open(newunit=unit, file=fname, status='replace', action='write')

      ! optional title line
      if (present(aheader)) write(unit,'(A)') trim(aheader)

      ! header row:  placeholder for y-label + x-axis values
      if (present(xhead)) then
         write(unit,'(A)', advance='no') trim(xhead)
      else
         write(unit,'(A)', advance='no') 'y\\x'
      end if
      do j = 1, nx
         write(unit,'(",",F13.6)', advance='no') xaxis(j)
      end do
      write(unit,*)

      ! rows
      do i = 1, ny
         if (present(yhead)) then
            write(unit,'(F13.6)', advance='no') yaxis(i)
         else
            write(unit,'(F13.6)', advance='no') yaxis(i)
         end if
         do j = 1, nx
            write(unit,'(",",F13.6)', advance='no') A(i,j)
         end do
         write(unit,*)
      end do
      close(unit)
   end subroutine write_csv_grid
end module io_mod
