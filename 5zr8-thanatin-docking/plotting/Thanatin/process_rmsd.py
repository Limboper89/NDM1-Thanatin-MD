
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import glob

def read_xvg(filename):
    """
    Reads a GROMACS .xvg file and returns the data as a pandas DataFrame.
    """
    with open(filename, 'r') as f:
        lines = [line for line in f if not line.startswith(('@', '#'))]
    
    # Use a string buffer to read the filtered lines into pandas
    from io import StringIO
    data_io = StringIO(''.join(lines))
    
    df = pd.read_csv(data_io, sep=r'\s+', header=None, names=['time', 'rmsd'])
    return df

def main():
    """
    Main function to process the RMSD data.
    """
    # Get the list of xvg files
    xvg_files = ['rmsd_thanatin_Run1.xvg', 'rmsd_Thanatin_Run2.xvg', 'rmsd_thanatin_Run3.xvg']
    
    if not xvg_files:
        print("No rmsd_*.xvg files found in the current directory.")
        return

    # Read all dataframes
    all_dfs = [read_xvg(f) for f in xvg_files]

    # Assume all files have the same time points
    time_points = all_dfs[0]['time']
    
    # Concatenate all rmsd columns
    rmsd_data = pd.concat([df['rmsd'] for df in all_dfs], axis=1)
    
    # Calculate average and standard deviation
    avg_rmsd = rmsd_data.mean(axis=1)
    std_rmsd = rmsd_data.std(axis=1)
    
    # Create a results dataframe
    results_df = pd.DataFrame({
        'Time (ns)': time_points,
        'Average RMSD (nm)': avg_rmsd,
        'Standard Deviation (nm)': std_rmsd
    })
    
    # Save to CSV
    results_df.to_csv('rmsd_average.csv', index=False)
    print("Successfully created rmsd_average.csv")
    
    # Calculate single average value
    all_rmsd_values = np.concatenate([df['rmsd'].values for df in all_dfs])
    single_avg = all_rmsd_values.mean()
    single_std = all_rmsd_values.std()
    
    print(f"\nOverall RMSD Average: {single_avg:.4f} nm")
    print(f"Overall RMSD Standard Deviation: {single_std:.4f} nm")
    
    # Generate the plot
    plt.figure(figsize=(5, 3))
    plt.plot(results_df['Time (ns)'], results_df['Average RMSD (nm)'], label='Average RMSD')
    plt.fill_between(
        results_df['Time (ns)'],
        results_df['Average RMSD (nm)'] - results_df['Standard Deviation (nm)'],
        results_df['Average RMSD (nm)'] + results_df['Standard Deviation (nm)'],
        alpha=0.2,
        label='Standard Deviation'
    )
    plt.xlabel('Time (ns)')
    plt.ylabel('RMSD (nm)')
    plt.savefig('rmsd_average.png')
    plt.savefig('rmsd_average.pdf')
    print("Successfully created rmsd_average.png")

if __name__ == '__main__':
    main()
