
import pandas as pd
import numpy as np
import glob
import matplotlib.pyplot as plt

def read_xvg(file_path):
    """
    Reads an XVG file, ignoring lines starting with '#' or '@'.
    """
    time = []
    rmsd_values = []
    with open(file_path) as f:
        for line in f:
            if line.startswith('@') or line.startswith('#'):
                continue
            parts = line.split()
            if len(parts) == 2:
                time.append(float(parts[0]))
                rmsd_values.append(float(parts[1]))
    return pd.DataFrame({'time': time, 'rmsd': rmsd_values})

# Get all the rmsd files
files = sorted(glob.glob('rmsd*.xvg'))

# Read all data into a list of dataframes
all_runs_rmsd = []
for f in files:
    data = read_xvg(f)
    all_runs_rmsd.append(data['rmsd'])

# Get the time values from the first file
time = read_xvg(files[0])['time']

# Concatenate all the series into a dataframe
rmsd_df = pd.concat(all_runs_rmsd, axis=1)

# Calculate mean and standard deviation
mean_rmsd = rmsd_df.mean(axis=1)
std_rmsd = rmsd_df.std(axis=1)

# Create a new dataframe for the results
results_df = pd.DataFrame({
    'Time': time,
    'Mean_RMSD': mean_rmsd,
    'Std_Dev': std_rmsd
})

# Save to CSV
results_df.to_csv('rmsd_averaged.csv', index=False)

print("Processing complete. The averaged RMSD data is saved in 'rmsd_averaged.csv'.")
print("Here are the first 5 rows of the output:")
print(results_df.head())

# Plot the results
plt.figure(figsize=(10, 6))
plt.plot(results_df['Time'], results_df['Mean_RMSD'], label='Mean RMSD')
plt.fill_between(results_df['Time'], results_df['Mean_RMSD'] - results_df['Std_Dev'], results_df['Mean_RMSD'] + results_df['Std_Dev'], alpha=0.2, label='Standard Deviation')
plt.xlabel('Time (ps)')
plt.ylabel('RMSD (nm)')
plt.title('Average RMSD with Standard Deviation')
plt.legend()
plt.grid(True)
plt.savefig('rmsd_averaged_plot.png')

print('Plot saved to rmsd_averaged_plot.png')
