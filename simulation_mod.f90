!!=====================================================================
!! File: simulation_mod.f90
!!---------------------------------------------------------------------
module simulation_mod
   use kinds_mod
   use parameters_mod
   use grid_mod
   use hamiltonian_mod
   use cap_mod
   use propagation_mod
   use observables_mod
   use flux_mod
   use berry_mod
   use io_mod
   implicit none
contains
   subroutine run_simulation()
      !---------------------------------------------------------------
      ! declarations
      !---------------------------------------------------------------
      real(dp) :: dx, dy
      real(dp), allocatable :: x1d(:), y1d(:), X(:,:), Y(:,:),       &
                               Ead_low(:,:), Ead_up(:,:), bc(:,:),   &
                               kx(:), ky(:), KX2(:,:), KY2(:,:),     &
                               summary(:,:), tvec(:), pop_save(:,:), &
                               flux_save(:,:), poptbl(:,:), fluxtbl(:,:), &
                               sweep_tbl(:,:)

      complex(cp), allocatable :: H(:,:,:,:), cap(:,:), psi(:,:,:)

      real(dp), allocatable :: obs(:), fluxres(:)

      integer :: nx_, ny_, nT, step, idxE, save_idx, i, j
      character(len=128) :: edir
      !---------------------------------------------------------------
      ! setup
      !---------------------------------------------------------------
      call execute_command_line('mkdir -p Output')

      call build_grid(x1d, y1d, X, Y, dx, dy)
      call build_hamiltonian(X, Y, H)
      call build_cap       (X, Y, cap)

      allocate(Ead_low(size(X,1),size(X,2)))
      allocate(Ead_up (size(X,1),size(X,2)))
      do i=1,size(X,1); do j=1,size(X,2)
         Ead_low(i,j) = real(H(i,j,1,1))
         Ead_up (i,j) = real(H(i,j,2,2))
      end do; end do

      call berry_curvature(H, dx, dy, bc)

      call write_csv_grid('Output/potential_surface_lower.csv', x1d, y1d, &
                          Ead_low,'Lower adiabatic surface (a.u.)')
      call write_csv_grid('Output/potential_surface_upper.csv', x1d, y1d, &
                          Ead_up ,'Upper adiabatic surface (a.u.)')
      call write_csv_grid('Output/berry_curvature.csv',         x1d, y1d, &
                          bc     ,'Berry curvature (lower band)')

      ! k-grids
      nx_ = size(X,2); ny_ = size(X,1)
      allocate(kx(nx_), ky(ny_), KX2(ny_,nx_), KY2(ny_,nx_))
      do j=1,nx_
         kx(j) = 2.0_dp*pi*real(j-1-nx_/2,dp)/(real(nx_)*dx)
      end do
      do i=1,ny_
         ky(i) = 2.0_dp*pi*real(i-1-ny_/2,dp)/(real(ny_)*dy)
      end do
      do i=1,ny_; do j=1,nx_
         KX2(i,j) = kx(j)**2
         KY2(i,j) = ky(i)**2
      end do; end do
      !---------------------------------------------------------------
      ! sweep
      !---------------------------------------------------------------
      allocate(summary(nE,6)); summary=0.0_dp
      nT = num_steps/save_every + 1
      allocate(tvec(nT))
      tvec = [( real((i-1)*save_every,dp)*dt, i=1,nT )]

      do idxE = 1, nE
         write(edir,'("Output/energy_",F8.6)') energy_values(idxE)
         call execute_command_line('mkdir -p '//trim(adjustl(edir)))

         call build_initial(E=energy_values(idxE), X=X, Y=Y, dx=dx, dy=dy, psi=psi)

         allocate(obs(9), fluxres(4))
         allocate(pop_save(nT,4), flux_save(nT,4))
         save_idx = 1

         call compute_observables(psi,X,Y,dx,dy,obs)
         call analyze_flux(psi,X,Y,dx,dy,fluxres)
         pop_save(save_idx,:)  = obs(6:9)
         flux_save(save_idx,:) = fluxres
         save_idx = save_idx + 1

         do step=1,num_steps
            call propagate(psi, dt, H, cap, KX2, KY2)
            if (mod(step,save_every)==0) then
               call compute_observables(psi,X,Y,dx,dy,obs)
               call analyze_flux(psi,X,Y,dx,dy,fluxres)
               pop_save(save_idx,:)  = obs(6:9)
               flux_save(save_idx,:) = fluxres
               save_idx = save_idx + 1
            end if
         end do
         !---------------- write per-energy CSVs -------------------
         allocate(poptbl(nT,5))
         poptbl(:,1) = tvec
         poptbl(:,2:5) = pop_save
         call write_csv_table(trim(edir)//'/population_vs_time.csv', &
              (/character(len=10) :: 'time',      'pop_left',   'pop_right', 'spin',      'norm' /), &
              poptbl)

         allocate(fluxtbl(nT,5))
         fluxtbl(:,1) = tvec
         fluxtbl(:,2:5) = flux_save
         call write_csv_table(trim(edir)//'/flux_vs_time.csv', &
              (/character(len=10) :: 'time',      'flux_left', 'flux_right', 'spin_flux', 'flux_total' /), &
              fluxtbl)

         summary(idxE,1:3) = pop_save(nT,1:3)
         summary(idxE,4:6) = flux_save(nT,1:3)

         deallocate(psi, obs, fluxres, pop_save, flux_save, poptbl, fluxtbl)
      end do
      !---------------- sweep summary ------------------------------
      allocate(sweep_tbl(nE,7))
      sweep_tbl(:,1) = energy_values
      sweep_tbl(:,2:7) = summary
      call write_csv_table('Output/energy_sweep_summary.csv',  &
           (/character(len=10) :: 'energy', 'pop_L', 'pop_R', 'spin', 'flux_L', 'flux_R', 'spin_flux' /), &
           sweep_tbl)
   contains
      ! build_initial unchanged (same as earlier fixed version)
      subroutine build_initial(E, X, Y, dx, dy, psi)
         real(dp), intent(in) :: E, dx, dy
         real(dp), intent(in) :: X(:,:), Y(:,:)
         complex(cp), allocatable, intent(out) :: psi(:,:,:)
         real(dp) :: E0, py, dE, sig_py, sig_y, sig_x
         real(dp) :: x0, y0, nxn, nyn, norm_val
         integer  :: i, j
         allocate(psi(size(X,1), size(X,2), 2))
         E0 = 0.5_dp*omega - A
         py = sqrt(max(0.0_dp, 2.0_dp*M*(E-E0)))
         dE = 0.01_dp*max(E-E0,0.0_dp)
         if (E > E0) then
            sig_py = py*dE/(2.0_dp*(E-E0))
            sig_y  = 1.0_dp/(2.0_dp*sig_py)
         else
            sig_py = 1.0_dp;  sig_y  = 1.0_dp
         end if
         sig_x = sqrt(1.0_dp/(2.0_dp*M*omega))
         x0=0.0_dp; y0=ymin+7.0_dp
         nxn = (2*pi*sig_x**2)**(-0.25_dp)
         nyn = (2*pi*sig_y**2)**(-0.25_dp)

         do i=1,size(X,1); do j=1,size(X,2)
            psi(i,j,1) = cmplx(nxn*exp(-(X(i,j)-x0)**2/(4*sig_x**2)),0.0_dp,cp) * &
                         cmplx(nyn*exp(-(Y(i,j)-y0)**2/(4*sig_y**2))*cos(py*Y(i,j)),  &
                                nyn*exp(-(Y(i,j)-y0)**2/(4*sig_y**2))*sin(py*Y(i,j)), cp)
            psi(i,j,2) = cmplx(0.0_dp,0.0_dp,cp)
         end do; end do
         norm_val = sqrt(sum(abs(psi(:,:,1))**2)*dx*dy)
         psi = psi / norm_val
      end subroutine build_initial
   end subroutine run_simulation
end module simulation_mod
