
import os
import io
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

def process_xvg_files(directory):
    """
    Reads all .xvg files in a directory, calculates the mean and standard deviation
    of the second column (RMSD) at each time step.

    Args:
        directory (str): The path to the directory containing the .xvg files.

    Returns:
        pandas.DataFrame: A DataFrame with Time, Mean_RMSD, and Std_RMSD.
    """
    all_data = []
    files = [f for f in os.listdir(directory) if f.endswith('.xvg')]
    
    for file in files:
        filepath = os.path.join(directory, file)
        with open(filepath, 'r') as f:
            lines = [line for line in f if not line.strip().startswith(('#', '@'))]
        
        data = pd.read_csv(io.StringIO(''.join(lines)), delim_whitespace=True, header=None, names=['Time', file])
        
        if not all_data:
            all_data.append(data)
        else:
            all_data.append(data.drop('Time', axis=1))

    df = pd.concat(all_data, axis=1)
    rmsd_cols = [col for col in df.columns if col != 'Time']
    df['Mean_RMSD'] = df[rmsd_cols].mean(axis=1)
    df['Std_RMSD'] = df[rmsd_cols].std(axis=1)

    return df[['Time', 'Mean_RMSD', 'Std_RMSD']]

def main():
    """
    Main function to process the data and generate the plot.
    """
    apo_dir = 'apo'
    docked_dir = 'docked'

    apo_df = process_xvg_files(apo_dir)
    docked_df = process_xvg_files(docked_dir)

    apo_df.to_csv('apo_rmsd.csv', index=False)
    docked_df.to_csv('docked_rmsd.csv', index=False)

    plt.figure(figsize=(12, 8))

    # Plot Apo
    plt.plot(apo_df['Time'], apo_df['Mean_RMSD'], label='Apo', linewidth=2)
    plt.fill_between(apo_df['Time'], 
                     apo_df['Mean_RMSD'] - apo_df['Std_RMSD'], 
                     apo_df['Mean_RMSD'] + apo_df['Std_RMSD'], 
                     alpha=0.2)

    # Plot Docked
    plt.plot(docked_df['Time'], docked_df['Mean_RMSD'], label='Docked', linewidth=2)
    plt.fill_between(docked_df['Time'],
                     docked_df['Mean_RMSD'] - docked_df['Std_RMSD'],
                     docked_df['Mean_RMSD'] + docked_df['Std_RMSD'],
                     alpha=0.2)

    plt.xlabel('Time (ps)', fontsize=14)
    plt.ylabel('RMSD (nm)', fontsize=14)
    plt.title('RMSD of L3 loop', fontsize=16)
    plt.legend(fontsize=12)
    plt.grid(True)
    plt.xticks(fontsize=12)
    plt.yticks(fontsize=12)
    plt.savefig('rmsd_plot_enhanced.png', dpi=300)

    print("Processing complete. CSV files 'apo_rmsd.csv' and 'docked_rmsd.csv' created.")
    print("Enhanced plot saved as 'rmsd_plot_enhanced.png'.")

if __name__ == "__main__":
    main()
