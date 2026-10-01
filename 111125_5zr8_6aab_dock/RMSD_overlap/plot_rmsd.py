#!/usr/bin/env python3
"""Plot RMSD overlays from GROMACS .xvg outputs."""

from pathlib import Path
from typing import List, Tuple

import matplotlib

# Use a headless backend so the script works on machines without GUI support.
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def load_xvg(path: Path) -> Tuple[List[float], List[float]]:
    """Load time/RMSD columns while skipping metadata lines."""
    times: List[float] = []
    values: List[float] = []
    with path.open() as handle:
        for line in handle:
            if not line or line.startswith(("@", "#")):
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            try:
                t_val = float(parts[0])
                y_val = float(parts[1])
            except ValueError:
                continue
            times.append(t_val)
            values.append(y_val)
    return times, values


def main() -> None:
    base = Path(__file__).resolve().parent
    apo_file = base / "rmsd_l3.xvg"
    docked_file = base / "rmsd_L3.xvg"

    apo_time_ps, apo_rmsd = load_xvg(apo_file)
    docked_time_ps, docked_rmsd = load_xvg(docked_file)

    plt.figure(figsize=(8, 5))
    plt.plot([t / 1000.0 for t in apo_time_ps], apo_rmsd, label="Loop 62-75 (apo)", lw=1.6)
    plt.plot([t / 1000.0 for t in docked_time_ps], docked_rmsd, label="Loop 62-75 (docked)", lw=1.6)

    plt.xlabel("Time (ns)")
    plt.ylabel("RMSD (nm)")
    plt.title("RMSD Overlay: L3 Loop (apo vs docked)")
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.tight_layout()

    out_file = base / "rmsd_L3_overlay.png"
    plt.savefig(out_file, dpi=300)
    print(f"Saved plot to {out_file}")


if __name__ == "__main__":
    main()
