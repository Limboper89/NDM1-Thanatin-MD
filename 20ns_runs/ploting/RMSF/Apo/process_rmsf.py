
import pandas as pd
import numpy as np
import glob

# Find all RMSF files
files = glob.glob('rmsf_20ns_prot_Run*.xvg')
files.sort()

# Dictionary to hold RMSF data for each residue
rmsf_data = {}

# Loop through each file and extract data
for file in files:
    with open(file, 'r') as f:
        for line in f:
            # Ignore comments and header lines
            if line.startswith('@') or line.startswith('#'):
                continue
            
            # Split the line into columns
            parts = line.split()
            if len(parts) == 2:
                try:
                    residue = int(parts[0])
                    rmsf = float(parts[1])
                    
                    if residue not in rmsf_data:
                        rmsf_data[residue] = []
                    rmsf_data[residue].append(rmsf)
                except ValueError:
                    # Handle cases where conversion to int/float fails
                    continue

# Calculate mean and standard deviation
results = []
for residue, values in rmsf_data.items():
    mean_rmsf = np.mean(values)
    std_rmsf = np.std(values)
    results.append({'residues': residue, 'RMSF': mean_rmsf, 'SD': std_rmsf})

# Create a DataFrame and save to CSV
df = pd.DataFrame(results)
df = df.sort_values(by='residues')
df.to_csv('rmsf_analysis.csv', index=False)

print("Analysis complete. Results saved to rmsf_analysis.csv")
