
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import os

def parse_xvg(file_path):
    """Parses a GROMACS .xvg file, skipping comments."""
    with open(file_path, 'r') as f:
        lines = [line for line in f if not line.startswith(('@', '#'))]
    return pd.read_csv(pd.io.common.StringIO(''.join(lines)), sep='\s+', header=None, names=['time', 'rmsd'])

def process_and_plot(zinc_id, runs):
    """Processes RMSD data for a set of runs and plots it."""
    dfs = [parse_xvg(run) for run in runs]
    
    # Assuming all runs have the same time points
    time_points = dfs[0]['time']
    rmsd_values = pd.concat([df['rmsd'] for df in dfs], axis=1)
    
    mean_rmsd = rmsd_values.mean(axis=1)
    std_rmsd = rmsd_values.std(axis=1)
    
    # Create and save the CSV
    output_csv = f'rmsd_{zinc_id.lower()}_average.csv'
    results_df = pd.DataFrame({
        'time': time_points,
        'mean_rmsd': mean_rmsd,
        'std_rmsd': std_rmsd
    })
    results_df.to_csv(output_csv, index=False)
    
    # Calculate overall average and std dev for the text on the plot
    overall_mean = np.mean(mean_rmsd)
    overall_std = np.mean(std_rmsd) # Or you could calculate std of the whole dataset
    
    # Plotting
    fig, ax = plt.subplots(figsize=(5, 3))
    ax.plot(time_points, mean_rmsd, label=f'Average RMSD {zinc_id}')
    ax.fill_between(time_points, mean_rmsd - std_rmsd, mean_rmsd + std_rmsd, alpha=0.3, label=f'SD {zinc_id}')
    
    ax.set_xlabel('Time (ns)')
    ax.set_ylabel('RMSD (nm)')

    plt.tight_layout()
    plt.savefig(f'rmsd_{zinc_id.lower()}_average.png')
    plt.savefig(f'rmsd_{zinc_id.lower()}_average.pdf')
    plt.close()

# --- Main script ---
zn2_runs = ['rmsd_zn2_Run1.xvg', 'rmsd_zn2_Run2.xvg', 'rmsd_zn2_Run3.xvg']

process_and_plot('Zn2', zn2_runs)

print(f"Processing complete. Generated rmsd_zn2_average.csv and rmsd_zn2_average.png")
