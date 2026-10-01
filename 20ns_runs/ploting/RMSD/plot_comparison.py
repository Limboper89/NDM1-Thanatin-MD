
import pandas as pd
import matplotlib.pyplot as plt

def plot_rmsd_comparison():
    """
    Reads averaged RMSD data for both 'apo' and 'docked' simulations
    and plots them on the same graph.
    """
    try:
        # Read the CSV files
        df_apo = pd.read_csv('apo/rmsd_averaged.csv')
        df_docked = pd.read_csv('Docked/rmsd_averaged.csv')

        # Create the plot
        plt.figure(figsize=(12, 8))

        # Plot Apo data
        plt.plot(df_apo['Time'], df_apo['Mean_RMSD'], label='Apo')
        plt.fill_between(df_apo['Time'],
                         df_apo['Mean_RMSD'] - df_apo['Std_Dev'],
                         df_apo['Mean_RMSD'] + df_apo['Std_Dev'],
                         alpha=0.3)

        # Plot Docked data
        plt.plot(df_docked['Time'], df_docked['Mean_RMSD'], label='Docked')
        plt.fill_between(df_docked['Time'],
                         df_docked['Mean_RMSD'] - df_docked['Std_Dev'],
                         df_docked['Mean_RMSD'] + df_docked['Std_Dev'],
                         alpha=0.3)

        # Customize the plot
        plt.title('Apo vs. Docked RMSD')
        plt.xlabel('Time (ps)')
        plt.ylabel('RMSD (nm)')
        plt.legend()
        plt.grid(True)

        # Save the plot
        plt.savefig('rmsd_comparison.png')
        print("Successfully created rmsd_comparison.png")

    except FileNotFoundError as e:
        print(f"Error: {e}. Please ensure the necessary CSV files are present.")

if __name__ == "__main__":
    plot_rmsd_comparison()
