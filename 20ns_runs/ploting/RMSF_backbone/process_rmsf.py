
import os
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

def get_xvg_files(path):
    """Gets all .xvg files in a directory."""
    files = []
    for f in os.listdir(path):
        if f.endswith('.xvg'):
            files.append(os.path.join(path, f))
    return files

def parse_xvg(file_path):
    """Parses an .xvg file to extract RMSF data."""
    rmsf_values = []
    residue_numbers = []
    with open(file_path, 'r') as f:
        for line in f:
            if line.strip() and not line.startswith(('#', '@')):
                parts = line.split()
                residue_numbers.append(int(parts[0]))
                rmsf_values.append(float(parts[1]))
    return residue_numbers, rmsf_values

def process_condition(condition_path, output_csv):
    """
    Processes all .xvg files for a given condition, calculates average RMSF and std,
    and saves to a CSV file.
    """
    xvg_files = get_xvg_files(condition_path)
    all_rmsf_data = []
    residues = None
    for f in xvg_files:
        residue_numbers, rmsf_values = parse_xvg(f)
        if residues is None:
            residues = residue_numbers
        all_rmsf_data.append(rmsf_values)

    if not all_rmsf_data:
        print(f"No data found for condition: {condition_path}")
        return None

    rmsf_matrix = np.array(all_rmsf_data)
    avg_rmsf = np.mean(rmsf_matrix, axis=0)
    std_rmsf = np.std(rmsf_matrix, axis=0)

    df = pd.DataFrame({
        'Residue': residues,
        'Average_RMSF': avg_rmsf,
        'Std_Dev': std_rmsf
    })
    df.to_csv(output_csv, index=False)
    print(f"Saved data to {output_csv}")
    return df

def plot_rmsf(apo_data, docked_data, output_plot):
    """Plots the RMSF data for both conditions."""
    plt.figure(figsize=(12, 6))

    # Apo plot
    plt.plot(apo_data['Residue'], apo_data['Average_RMSF'], label='Apo', color='blue')
    plt.fill_between(
        apo_data['Residue'],
        apo_data['Average_RMSF'] - apo_data['Std_Dev'],
        apo_data['Average_RMSF'] + apo_data['Std_Dev'],
        color='blue', alpha=0.2
    )

    # Docked plot
    plt.plot(docked_data['Residue'], docked_data['Average_RMSF'], label='Docked', color='red')
    plt.fill_between(
        docked_data['Residue'],
        docked_data['Average_RMSF'] - docked_data['Std_Dev'],
        docked_data['Average_RMSF'] + docked_data['Std_Dev'],
        color='red', alpha=0.2
    )

    plt.title('Average RMSF of Protein Backbone')
    plt.xlabel('Residue Number')
    plt.ylabel('RMSF (nm)')
    plt.legend()
    plt.grid(True)
    plt.savefig(output_plot)
    print(f"Saved plot to {output_plot}")
    plt.close()

if __name__ == '__main__':
    APO_PATH = 'apo'
    DOCKED_PATH = 'docked'
    APO_CSV = 'apo_rmsf.csv'
    DOCKED_CSV = 'docked_rmsf.csv'
    PLOT_FILE = 'rmsf_comparison.png'

    # Process both conditions
    apo_df = process_condition(APO_PATH, APO_CSV)
    docked_df = process_condition(DOCKED_PATH, DOCKED_CSV)

    # Plot if data was processed successfully
    if apo_df is not None and docked_df is not None:
        plot_rmsf(apo_df, docked_df, PLOT_FILE)
    else:
        print("Could not generate plot because one or both datasets are missing.")
