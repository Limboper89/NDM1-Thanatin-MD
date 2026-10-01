
import os
import numpy as np
import pandas as pd

def process_xvg_files():
    """
    Processes all .xvg files in the current directory to calculate the average
    and standard deviation of the second column (RMSD).

    Saves the results to a CSV file named 'rmsd_summary.csv'.
    """
    xvg_files = [f for f in os.listdir('.') if f.endswith('.xvg')]
    results = []

    for file_name in xvg_files:
        rmsd_values = []
        with open(file_name, 'r') as f:
            for line in f:
                if line.strip().startswith('@') or line.strip().startswith('#'):
                    continue
                try:
                    parts = line.split()
                    if len(parts) >= 2:
                        rmsd_values.append(float(parts[1]))
                except (ValueError, IndexError):
                    # Ignore lines that cannot be parsed
                    pass

        if rmsd_values:
            avg_rmsd = np.mean(rmsd_values)
            std_rmsd = np.std(rmsd_values)
            run_name = file_name.replace('rmsd_20ns_prot_', '').replace('.xvg', '')
            results.append({'Run': run_name, 'Average_RMSD': avg_rmsd, 'Stdev_RMSD': std_rmsd})

    if results:
        df = pd.DataFrame(results)
        df.to_csv('rmsd_summary.csv', index=False)
        print("Successfully created rmsd_summary.csv")
    else:
        print("No .xvg files found or processed.")

if __name__ == "__main__":
    process_xvg_files()
