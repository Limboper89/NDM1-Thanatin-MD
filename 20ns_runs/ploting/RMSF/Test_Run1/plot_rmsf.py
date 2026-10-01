
import matplotlib.pyplot as plt

def read_xvg(file_path):
    """Reads an XVG file, skipping headers, and returns the data."""
    residues = []
    rmsf_values = []
    with open(file_path, 'r') as f:
        for line in f:
            if line.strip().startswith(('@', '#')):
                continue
            parts = line.split()
            if len(parts) == 2:
                residues.append(int(parts[0]))
                rmsf_values.append(float(parts[1]))
    return residues, rmsf_values

def plot_rmsf():
    """Plots RMSF data from two XVG files."""
    apo_residues, apo_rmsf = read_xvg('rmsf_protein_apo.xvg')
    docked_residues, docked_rmsf = read_xvg('rmsf_protein_docked.xvg')

    plt.figure(figsize=(10, 6))
    plt.plot(apo_residues, apo_rmsf, label='Apo Protein')
    plt.plot(docked_residues, docked_rmsf, label='Docked Protein')

    plt.xlabel('Residue Number')
    plt.ylabel('RMSF (nm)')
    plt.title('RMSF of Apo vs. Docked Protein')
    plt.legend()
    plt.grid(True)
    plt.savefig('rmsf_comparison.png')
    print("Plot saved as rmsf_comparison.png")

if __name__ == '__main__':
    plot_rmsf()
