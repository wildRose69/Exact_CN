import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import os

# --- Configuration ---
# Directory where the Fortran code saved its output CSV files
# Assumes the script is run from a directory containing 'output_fortran_crank_prop'
# Or, provide the full path to 'output_fortran_crank_prop'
BASE_OUTPUT_DIR = "/home/ssarma/Spondon_PhD_Code/exact_calc_data/FORTRAN_EXACT/exact_cn_gemini/output_fortran_crank_prop/" 

# Output file for the combined plot
PLOT_FILENAME = "fortran_surfaces_and_berry_curvature.png"

# File names (should match the Fortran output)
LOWER_PES_CSV = os.path.join(BASE_OUTPUT_DIR, "lower_adiabatic_surface.csv")
UPPER_PES_CSV = os.path.join(BASE_OUTPUT_DIR, "upper_adiabatic_surface.csv")
BERRY_CURV_CSV = os.path.join(BASE_OUTPUT_DIR, "berry_curvature_2d.csv")
BERRY_LINE_CUTS_CSV = os.path.join(BASE_OUTPUT_DIR, "berry_curvature_line_cuts.csv")

# --- Helper Function to Load and Pivot 2D Data ---
def load_and_pivot_2d_data(csv_filepath):
    """Loads 2D data from CSV and pivots it for plotting."""
    if not os.path.exists(csv_filepath):
        print(f"Error: File not found - {csv_filepath}")
        return None, None, None
    try:
        df = pd.read_csv(csv_filepath)
        # Ensure columns are named as expected (X, Y, Value)
        if not {'X', 'Y', 'Value'}.issubset(df.columns):
            print(f"Error: CSV file {csv_filepath} is missing one of X, Y, Value columns.")
            return None, None, None

        pivot_df = df.pivot(index='Y', columns='X', values='Value')
        x_coords = pivot_df.columns.values.astype(float)
        y_coords = pivot_df.index.values.astype(float)
        data_grid = pivot_df.values
        return x_coords, y_coords, data_grid
    except Exception as e:
        print(f"Error loading or pivoting {csv_filepath}: {e}")
        return None, None, None

# --- Helper Function to Load Line Cut Data ---
def load_line_cut_data(csv_filepath):
    """Loads Berry curvature line cut data from CSV."""
    if not os.path.exists(csv_filepath):
        print(f"Error: File not found - {csv_filepath}")
        return None
    try:
        df = pd.read_csv(csv_filepath)
        # Expected columns: "x_axis_for_y0_cut", "bc_y0_cut", "y_axis_for_x0_cut", "bc_x0_cut"
        if not {"x_axis_for_y0_cut", "bc_y0_cut", "y_axis_for_x0_cut", "bc_x0_cut"}.issubset(df.columns):
            print(f"Error: CSV file {csv_filepath} is missing expected line cut columns.")
            return None
        return df
    except Exception as e:
        print(f"Error loading {csv_filepath}: {e}")
        return None

# --- Main Plotting Logic ---
def main():
    print(f"Looking for CSV files in: {os.path.abspath(BASE_OUTPUT_DIR)}")

    # Load data
    x_lower, y_lower, lower_pes_data = load_and_pivot_2d_data(LOWER_PES_CSV)
    x_upper, y_upper, upper_pes_data = load_and_pivot_2d_data(UPPER_PES_CSV)
    x_berry, y_berry, berry_curv_data = load_and_pivot_2d_data(BERRY_CURV_CSV)
    line_cuts_df = load_line_cut_data(BERRY_LINE_CUTS_CSV)

    # Check if all essential data was loaded
    if lower_pes_data is None or upper_pes_data is None or berry_curv_data is None or line_cuts_df is None:
        print("One or more essential data files could not be loaded. Exiting.")
        return

    # Create 2x2 subplot
    fig, axs = plt.subplots(2, 2, figsize=(14, 10)) # Adjusted figsize for better layout

    # 1) Lower Adiabatic Surface
    if x_lower is not None and y_lower is not None:
        im0 = axs[0, 0].pcolormesh(x_lower, y_lower, lower_pes_data, shading='auto', cmap='viridis',vmin=0.02, vmax=0.1)
        axs[0, 0].set_title("Lower Adiabatic Surface (Fortran)")
        axs[0, 0].set_xlabel('X (a.u.)')
        axs[0, 0].set_ylabel('Y (a.u.)')
        fig.colorbar(im0, ax=axs[0, 0], label='Energy (a.u.)')
        axs[0,0].set_aspect('equal', adjustable='box')


    # 2) Upper Adiabatic Surface
    if x_upper is not None and y_upper is not None:
        # Determine reasonable vmax for upper PES if it's not too large
        vmax_upper = np.nanmax(upper_pes_data) if np.any(np.isfinite(upper_pes_data)) else 1.0
        if vmax_upper > 5 * np.nanmedian(upper_pes_data) and vmax_upper > 1.0 : # Heuristic to cap extreme values
             vmax_upper = np.nanpercentile(upper_pes_data[np.isfinite(upper_pes_data)], 98) if np.any(np.isfinite(upper_pes_data)) else 1.0


        im1 = axs[0, 1].pcolormesh(x_upper, y_upper, upper_pes_data, 
                                   shading='auto', cmap='magma', 
                                   vmin=0.02, 
                                   vmax=0.1)
        axs[0, 1].set_title("Upper Adiabatic Surface (Fortran)")
        axs[0, 1].set_xlabel('X (a.u.)')
        axs[0, 1].set_ylabel('Y (a.u.)')
        fig.colorbar(im1, ax=axs[0, 1], label='Energy (a.u.)')
        axs[0,1].set_aspect('equal', adjustable='box')


    # 3) 2D Berry Curvature
    if x_berry is not None and y_berry is not None:
        # Determine symmetric color limits for Berry curvature
        max_abs_bc = np.nanmax(np.abs(berry_curv_data)) if np.any(np.isfinite(berry_curv_data)) else 1.0
        if max_abs_bc == 0: max_abs_bc = 1.0 # Avoid vmin=vmax=0 if all data is zero
        
        bc_plot = axs[1, 0].pcolormesh(x_berry, y_berry, berry_curv_data,
                                      shading='auto', cmap='RdBu_r',
                                      vmin=-max_abs_bc, vmax=max_abs_bc)
        axs[1, 0].set_title("Berry Curvature (Fortran, Lower Band)")
        axs[1, 0].set_xlabel('X (a.u.)')
        axs[1, 0].set_ylabel('Y (a.u.)')
        # Zoom similar to original Python script for Berry Curvature
        axs[1, 0].set_xlim(np.min(x_berry), np.max(x_berry)) # Default to full range
        axs[1, 0].set_ylim(np.min(y_berry), np.max(y_berry)) # Default to full range
        # Example zoom if needed:
        axs[1, 0].set_xlim(-0.25, 0.25) 
        axs[1, 0].set_ylim(-0.5, 0.25) 
        fig.colorbar(bc_plot, ax=axs[1, 0], label='Berry Curvature (a.u.)')
        axs[1,0].set_aspect('auto', adjustable='box') # Often better for non-square data


    # 4) Line cuts along y=0 and x=0 for Berry Curvature
    if line_cuts_df is not None:
        # Plot BC along y=0 (uses x_axis_for_y0_cut)
        axs[1, 1].plot(line_cuts_df["x_axis_for_y0_cut"].dropna(), line_cuts_df["bc_y0_cut"].dropna(), label='BC along y=0 (approx.)')
        # Plot BC along x=0 (uses y_axis_for_x0_cut)
        axs[1, 1].plot(line_cuts_df["y_axis_for_x0_cut"].dropna(), line_cuts_df["bc_x0_cut"].dropna(), label='BC along x=0 (approx.)')
        axs[1, 1].legend()
        axs[1, 1].set_title("Berry Curvature Line Cuts (Fortran)")
        axs[1, 1].set_xlabel('Coordinate (X or Y) (a.u.)')
        axs[1, 1].set_ylabel('Berry Curvature (a.u.)')
        axs[1, 1].grid(True)
        axs[1, 1].axhline(0, color='grey', linestyle='--', linewidth=0.8)


    plt.tight_layout()
    plt.savefig(PLOT_FILENAME, dpi=150)
    print(f"Saved combined plot to: {PLOT_FILENAME}")
    plt.show()

if __name__ == "__main__":
    # Check if the base output directory exists
    if not os.path.isdir(BASE_OUTPUT_DIR):
        print(f"Error: Base output directory '{BASE_OUTPUT_DIR}' not found.")
        print("Please ensure the Fortran simulation has run and created this directory,")
        print("or update the BASE_OUTPUT_DIR variable in this script.")
    else:
        main()
