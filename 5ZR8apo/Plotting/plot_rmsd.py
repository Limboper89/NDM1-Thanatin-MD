import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import os
import sys
import glob

def parse_xvg(file_path):
    """Parses a GROMACS .xvg file, skipping comments."""
    with open(file_path, 'r') as f:
        lines = [line for line in f if not line.startswith(('@', '#'))]
    return pd.read_csv(pd.io.common.StringIO(''.join(lines)), sep='\s+', header=None, names=['time', 'rmsd'])

def process_and_plot(zinc_id, runs):
    """Processes RMSD data for a set of runs and plots it."""
    dfs = [parse_xvg(run) for run in runs]
    
    # Assuming all runs have the same time points
    min_len = min(len(df) for df in dfs)
    dfs = [df[:min_len] for df in dfs]

    time_points = dfs[0]['time'] / 1000 # Convert time to ns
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
    
    # Plotting
    fig, ax = plt.subplots(figsize=(5, 3)) # User's preferred size
    ax.plot(time_points, mean_rmsd)
    ax.fill_between(time_points, mean_rmsd - std_rmsd, mean_rmsd + std_rmsd, alpha=0.3)
    
    ax.set_xlabel('Time (ns)')
    ax.set_ylabel('RMSD (nm)')

    plt.tight_layout()
    plt.savefig(f'rmsd_{zinc_id.lower()}_average.png')
    plt.savefig(f'rmsd_{zinc_id.lower()}_average.pdf')
    plt.close()

def main():
    """
    Main function to process and plot RMSD data.
    """
    datasets = {
        "Zn1": "Zn1",
        "Zn2": "Zn2",
        "L3_Loop": "Loop" 
    }

    for name, directory in datasets.items():
        runs = sorted(glob.glob(f'{directory}/*.xvg'))
        if runs:
            print(f"Processing {name}...")
            process_and_plot(name, runs)
            print(f"Processing complete for {name}. Generated rmsd_{name.lower()}_average.csv, .png, and .pdf")
        else:
            print(f"No .xvg files found in {directory}/ for dataset {name}.")


if __name__ == '__main__':
    main()
