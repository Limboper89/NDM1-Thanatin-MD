import pandas as pd
import numpy as np
import glob

def read_xvg(file_path):
    """
    Reads an XVG file, ignoring lines starting with '#' or '@'.
    """
    residues = []
    rmsf_values = []
    with open(file_path) as f:
        for line in f:
            if line.startswith('@') or line.startswith('#'):
                continue
            parts = line.split()
            if len(parts) == 2:
                residues.append(int(parts[0]))
                rmsf_values.append(float(parts[1]))
    return pd.DataFrame({'residue': residues, 'rmsf': rmsf_values})

# Get all the rmsf files
files = sorted(glob.glob('rmsf*.xvg'))

# Read all data into a list of dataframes
all_runs_rmsf = []
for f in files:
    data = read_xvg(f)
    all_runs_rmsf.append(data['rmsf'])

# Get the residue numbers from the first file
residues = read_xvg(files[0])['residue']

# Concatenate all the series into a dataframe
rmsf_df = pd.concat(all_runs_rmsf, axis=1)

# Calculate mean and standard deviation
mean_rmsf = rmsf_df.mean(axis=1)
std_rmsf = rmsf_df.std(axis=1)

# Create a new dataframe for the results
results_df = pd.DataFrame({
    'Residue': residues,
    'Mean_RMSF': mean_rmsf,
    'Std_Dev': std_rmsf
})

# Save to CSV
results_df.to_csv('rmsf_averaged.csv', index=False)

print("Processing complete. The averaged RMSF data is saved in 'rmsf_averaged.csv'.")
print("Here are the first 5 rows of the output:")
print(results_df.head())