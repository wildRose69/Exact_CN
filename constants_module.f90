! constants_module.f90
MODULE constants_module
    IMPLICIT NONE

    ! Precision for floating point numbers
    INTEGER, PARAMETER :: dp = KIND(1.0D0)

    ! System parameters
    REAL(dp), PARAMETER :: A_param = 0.02_dp
    REAL(dp), PARAMETER :: omega_param = 0.01_dp
    REAL(dp), PARAMETER :: M_param = 1000.0_dp
    REAL(dp), PARAMETER :: epsilon1_param = 2.5_dp
    REAL(dp), PARAMETER :: epsilon2_param = 2.5_dp
    REAL(dp), PARAMETER :: r0_param = 2.0_dp
    REAL(dp), PARAMETER :: mu_param = 1.0E-3_dp
    REAL(dp), PARAMETER :: lambda_param = 2.0E-4_dp

    ! Grid & domain
    INTEGER, PARAMETER :: nx_param = 1024  ! Python: nx
    INTEGER, PARAMETER :: ny_param = 2048  ! Python: ny
    REAL(dp), PARAMETER :: xmin_param = -7.0_dp
    REAL(dp), PARAMETER :: xmax_param = 7.0_dp
    REAL(dp), PARAMETER :: ymin_param = -40.0_dp
    REAL(dp), PARAMETER :: ymax_param = 10.0_dp

    ! Time stepping
    REAL(dp), PARAMETER :: dt_param = 0.3_dp
    INTEGER, PARAMETER :: num_steps_param = 25000
    INTEGER, PARAMETER :: save_every_param = 100 ! Adjusted from 10 for potentially large output

    ! CAP parameters
    REAL(dp), PARAMETER :: cap_strength_param = 0.1_dp
    REAL(dp), PARAMETER :: cap_width_x_param = 0.5_dp
    REAL(dp), PARAMETER :: cap_width_y_param = 0.5_dp

    ! Output directory (relative to execution path)
    CHARACTER(LEN=200), PARAMETER :: output_dir_base_name = "output_fortran_crank_prop"

    ! For flux calculation
    REAL(dp), PARAMETER :: y_flux_plane_param = r0_param + 2.0_dp

    ! Energy values (from Python: np.arange(3.5*omega, 5.15*omega, 0.05*omega))
    ! (5.15 - 3.5) / 0.05 = 1.65 / 0.05 = 33 steps. This means 33 + 1 = 34 values.
    INTEGER, PARAMETER :: num_energy_values_param = 107
    REAL(dp), PARAMETER :: start_energy_factor = 0.7_dp
    REAL(dp), PARAMETER :: step_energy_factor = 0.05_dp
    
    REAL(dp), PARAMETER :: PI = ACOS(-1.0_dp)
    COMPLEX(dp), PARAMETER :: I_UNIT = (0.0_dp, 1.0_dp)

END MODULE constants_module
