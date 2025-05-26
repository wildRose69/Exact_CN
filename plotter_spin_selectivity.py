import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import os

# --- Configuration ---
# Directory where the Fortran code saved its output CSV files
BASE_OUTPUT_DIR = "/home/ssarma/Spondon_PhD_Code/exact_calc_data/FORTRAN_EXACT/exact_cn_gemini/output_fortran_crank_prop/"

# Specify the energy value (as a string, matching the Fortran output format F10.6)
# You'll need to change this to the specific energy run you want to plot.
# Example: For E = 0.007, the Fortran label is typically "0.007000"
# For E = 0.035 (which is 3.5 * omega_param if omega_param=0.01), label is "0.035000"
ENERGY_LABEL_TO_PLOT = "0.007000" # <<< CHANGE THIS AS NEEDED

# Output file for the combined plot
PLOT_FILENAME_PREFIX = f"fortran_time_evolution_E_{ENERGY_LABEL_TO_PLOT}"

# --- Helper Function to Load Time-Dependent Data ---
def load_time_data(csv_filepath):
    """Loads time-dependent data from a CSV file."""
    if not os.path.exists(csv_filepath):
        print(f"Error: File not found - {csv_filepath}")
        return None
    try:
        df = pd.read_csv(csv_filepath)
        return df
    except Exception as e:
        print(f"Error loading {csv_filepath}: {e}")
        return None

# --- Main Plotting Logic ---
def main():
    energy_dir = os.path.join(BASE_OUTPUT_DIR, f"energy_{ENERGY_LABEL_TO_PLOT}")
    
    pop_csv_filename = f"channel_data_E_{ENERGY_LABEL_TO_PLOT}.csv"
    flux_csv_filename = f"flux_channel_data_E_{ENERGY_LABEL_TO_PLOT}.csv"
    
    pop_csv_filepath = os.path.join(energy_dir, pop_csv_filename)
    flux_csv_filepath = os.path.join(energy_dir, flux_csv_filename)

    print(f"Looking for population data CSV: {pop_csv_filepath}")
    print(f"Looking for flux data CSV: {flux_csv_filepath}")

    df_pop = load_time_data(pop_csv_filepath)
    df_flux = load_time_data(flux_csv_filepath)

    if df_pop is None and df_flux is None:
        print(f"Neither population nor flux data found for energy label {ENERGY_LABEL_TO_PLOT}. Exiting.")
        return

    # Determine number of subplots needed
    num_subplots = 0
    if df_pop is not None:
        num_subplots += 1
    if df_flux is not None:
        num_subplots += 1
    
    if num_subplots == 0: # Should be caught by previous check, but as a safeguard
        print("No data to plot.")
        return

    fig, axs = plt.subplots(num_subplots, 1, figsize=(12, 6 * num_subplots), sharex=True)
    
    # Ensure axs is always an array, even if num_subplots is 1
    if num_subplots == 1:
        axs = [axs] 
    
    current_ax_idx = 0

    # Plot Population-based data
    if df_pop is not None:
        ax = axs[current_ax_idx]
        if "time" not in df_pop.columns:
            print(f"Error: 'time' column missing in {pop_csv_filepath}")
        else:
            ax.plot(df_pop["time"], df_pop.get("pop_left", np.nan), label='Pop Left', linestyle='-')
            ax.plot(df_pop["time"], df_pop.get("pop_right", np.nan), label='Pop Right', linestyle='--')
            ax.plot(df_pop["time"], df_pop.get("spin_selectivity", np.nan), label='Spin Selectivity (Pop)', linestyle=':')
            ax.plot(df_pop["time"], df_pop.get("norm", np.nan), label='Norm', linestyle='-.')
            
            ax.set_ylabel("Value")
            ax.set_title(f"Population-based Observables vs. Time (E={ENERGY_LABEL_TO_PLOT})")
            ax.legend(loc='best')
            ax.grid(True)
            # Set y-limits, especially for selectivity which is typically -1 to 1
            # For populations, it might be small, so auto-scaling might be okay or adjust as needed
            min_val_sel = df_pop.get("spin_selectivity", pd.Series([-1.05])).min()
            max_val_sel = df_pop.get("spin_selectivity", pd.Series([1.05])).max()
            min_val_pop = min(df_pop.get("pop_left", pd.Series([0])).min(), df_pop.get("pop_right", pd.Series([0])).min())
            max_val_pop = max(df_pop.get("pop_left", pd.Series([0.1])).max(), df_pop.get("pop_right", pd.Series([0.1])).max())

            # Heuristic for y-limits for selectivity part
            if not pd.isna(min_val_sel) and not pd.isna(max_val_sel) and not (min_val_sel == 0 and max_val_sel == 0):
                 y_sel_min = min(-0.05, min_val_sel - 0.05 * abs(min_val_sel)) if min_val_sel != 0 else -0.1
                 y_sel_max = max(0.05, max_val_sel + 0.05 * abs(max_val_sel)) if max_val_sel != 0 else 0.1
                 # Check if selectivity is mostly flat at 0
                 if abs(y_sel_min) < 1e-6 and abs(y_sel_max) < 1e-6:
                     y_sel_min, y_sel_max = -0.1, 0.1 # Default for all zero selectivity
                 # Ensure it captures -1 to 1 if values are in that range
                 y_sel_min = min(y_sel_min, -1.05)
                 y_sel_max = max(y_sel_max, 1.05)

                 # For populations, let them auto-scale or set a sensible small default if all zero
                 y_pop_min = min_val_pop
                 y_pop_max = max(max_val_pop, 0.01) # Ensure a minimum range if all zero

                 # Combine ranges for the plot (this is tricky with multiple scales)
                 # For now, let matplotlib auto-scale or set a general sensible range
                 # ax.set_ylim([min(y_sel_min, y_pop_min), max(y_sel_max, y_pop_max, 1.05)])
            else: # Default if selectivity is all NaN or all zero
                 pass # Let auto-scale handle it or set a default like ax.set_ylim([-0.1, 1.1])
        current_ax_idx += 1

    # Plot Flux-based data
    if df_flux is not None:
        ax = axs[current_ax_idx]
        if "time" not in df_flux.columns:
            print(f"Error: 'time' column missing in {flux_csv_filepath}")
        else:
            ax.plot(df_flux["time"], df_flux.get("flux_left", np.nan), label='Flux Left', linestyle='-')
            ax.plot(df_flux["time"], df_flux.get("flux_right", np.nan), label='Flux Right', linestyle='--')
            ax.plot(df_flux["time"], df_flux.get("flux_spin_selectivity", np.nan), label='Spin Selectivity (Flux)', linestyle=':')
            ax.plot(df_flux["time"], df_flux.get("flux_total", np.nan), label='Total Flux', linestyle='-.')

            ax.set_ylabel("Value")
            ax.set_title(f"Flux-based Observables vs. Time (E={ENERGY_LABEL_TO_PLOT})")
            ax.legend(loc='best')
            ax.grid(True)
            # Similar y-limit considerations as above if needed
        current_ax_idx += 1

    # Set common x-label if there's at least one plot
    if num_subplots > 0:
        axs[-1].set_xlabel("Time (a.u.)")

    plt.tight_layout()
    final_plot_filename = f"{PLOT_FILENAME_PREFIX}.png"
    plt.savefig(final_plot_filename, dpi=150)
    print(f"Saved time evolution plot to: {final_plot_filename}")
    plt.show()

if __name__ == "__main__":
    # Check if the base output directory exists
    if not os.path.isdir(BASE_OUTPUT_DIR):
        print(f"Error: Base output directory '{BASE_OUTPUT_DIR}' not found.")
        print("Please ensure the Fortran simulation has run and created this directory,")
        print("or update the BASE_OUTPUT_DIR variable in this script.")
    else:
        # Check if the specific energy directory exists
        energy_dir_check = os.path.join(BASE_OUTPUT_DIR, f"energy_{ENERGY_LABEL_TO_PLOT}")
        if not os.path.isdir(energy_dir_check):
            print(f"Error: Energy-specific directory '{energy_dir_check}' not found.")
            print(f"Please check the ENERGY_LABEL_TO_PLOT variable (currently: '{ENERGY_LABEL_TO_PLOT}')")
            print(f"and ensure the Fortran simulation for this energy has run and created its output directory.")
        else:
            main()
