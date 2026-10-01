import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path


def load_xvg(path: Path):
    # GROMACS .xvg files start comment/meta lines with '#' or '@'
    return np.loadtxt(path, comments=("#", "@"))


def main():
    dock_path = Path("rmsf_protzn_backbone.xvg")
    apo_path = Path("rmsf.xvg")

    dock_data = load_xvg(dock_path)
    apo_data = load_xvg(apo_path)

    fig, ax = plt.subplots(figsize=(10, 6))

    ax.plot(dock_data[:, 0], dock_data[:, 1], label="Docked (protzn backbone)", color="#d1495b", linewidth=2)
    ax.plot(apo_data[:, 0], apo_data[:, 1], label="Apo protein", color="#3e78b2", linewidth=2)

    ax.set_title("RMSF comparison: docked vs apo")
    ax.set_xlabel("Atom index")
    ax.set_ylabel("RMSF (nm)")
    ax.legend()
    ax.grid(True, alpha=0.3)

    output = Path("rmsf_overlap.png")
    fig.tight_layout()
    fig.savefig(output, dpi=300)
    print(f"Saved plot to {output.resolve()}")


if __name__ == "__main__":
    main()
