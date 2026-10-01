
import pandas as pd
import matplotlib.pyplot as plt

def plot_rmsf_no_sd(apo_csv, docked_csv, output_plot):
    """
    Plots the RMSF data for both conditions without standard deviation, 
    and with the first 21 residues of the docked condition filtered out.
    """
    apo_data = pd.read_csv(apo_csv)
    docked_data = pd.read_csv(docked_csv)

    # Filter out the first 21 residues from the docked data
    docked_data_filtered = docked_data[docked_data['Residue'] > 21]

    plt.figure(figsize=(12, 6))

    # Apo plot
    plt.plot(apo_data['Residue'], apo_data['Average_RMSF'], label='Apo', color='blue')

    # Docked plot (filtered)
    plt.plot(docked_data_filtered['Residue'], docked_data_filtered['Average_RMSF'], label='Docked (filtered)', color='red')

    plt.title('Average RMSF of Protein Backbone (No SD)')
    plt.xlabel('Residue Number')
    plt.ylabel('RMSF (nm)')
    plt.legend()
    plt.grid(True)
    plt.savefig(output_plot)
    print(f"Saved plot without SD to {output_plot}")
    plt.close()

if __name__ == '__main__':
    APO_CSV = 'apo_rmsf.csv'
    DOCKED_CSV = 'docked_rmsf.csv'
    PLOT_FILE = 'rmsf_comparison_no_sd.png'

    plot_rmsf_no_sd(APO_CSV, DOCKED_CSV, PLOT_FILE)
