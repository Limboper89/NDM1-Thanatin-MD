#!/usr/bin/env python3
"""Plot RMSD comparison for two zinc ions from GROMACS .xvg outputs."""
import argparse
import os
from typing import List, Tuple

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def load_xvg(path: str) -> Tuple[List[float], List[float]]:
    """Return time (ns) and RMSD (Å) series from a two-column XVG file."""
    if not os.path.exists(path):
        raise FileNotFoundError(f"Input file not found: {path}")

    times: List[float] = []
    rmsd_angstrom: List[float] = []

    with open(path, "r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("#") or line.startswith("@"):
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            try:
                time_ns = float(parts[0])
                rmsd_nm = float(parts[1])
            except ValueError:
                continue
            times.append(time_ns)
            rmsd_angstrom.append(rmsd_nm * 10.0)  # 1 nm = 10 Å

    if not times:
        raise ValueError(f"No numeric data found in {path}")
    return times, rmsd_angstrom


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Plot RMSD (Å) vs time (ns) for Zn1 and Zn2 from GROMACS XVG files."
    )
    parser.add_argument(
        "--zn1",
        default="rmsd_Zn1.xvg",
        help="XVG file for the first zinc ion (default: rmsd_Zn1.xvg)",
    )
    parser.add_argument(
        "--zn2",
        default="rmsd_Zn2.xvg",
        help="XVG file for the second zinc ion (default: rmsd_Zn2.xvg)",
    )
    parser.add_argument(
        "--out",
        default="rmsd_comparison.png",
        help="Output PNG filename (default: rmsd_comparison.png)",
    )
    args = parser.parse_args()

    time1, rmsd1 = load_xvg(args.zn1)
    time2, rmsd2 = load_xvg(args.zn2)

    avg_rmsd1 = sum(rmsd1) / len(rmsd1)
    avg_rmsd2 = sum(rmsd2) / len(rmsd2)
    print(f"Average RMSD Zn1: {avg_rmsd1:.3f} Å")
    print(f"Average RMSD Zn2: {avg_rmsd2:.3f} Å")

    fig, axes = plt.subplots(nrows=1, ncols=2, figsize=(12, 4), sharey=True)

    axes[0].plot(time1, rmsd1, color="tab:blue", label="Zn1 RMSD")
    axes[0].set_title("Zn1 RMSD")
    axes[0].set_xlabel("Time (ns)")
    axes[0].set_ylabel("RMSD (Å)")
    axes[0].legend(loc="upper right")
    axes[0].text(
        0.02,
        0.92,
        f"Avg: {avg_rmsd1:.2f} Å",
        transform=axes[0].transAxes,
        bbox=dict(facecolor="white", alpha=0.7, edgecolor="none"),
    )
    axes[0].grid(True, linestyle="--", alpha=0.4)

    axes[1].plot(time2, rmsd2, color="tab:orange", label="Zn2 RMSD")
    axes[1].set_title("Zn2 RMSD")
    axes[1].set_xlabel("Time (ns)")
    axes[1].legend(loc="upper right")
    axes[1].text(
        0.02,
        0.92,
        f"Avg: {avg_rmsd2:.2f} Å",
        transform=axes[1].transAxes,
        bbox=dict(facecolor="white", alpha=0.7, edgecolor="none"),
    )
    axes[1].grid(True, linestyle="--", alpha=0.4)

    fig.suptitle("Zinc Ion RMSD Comparison")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(args.out, dpi=300)
    print(f"Saved figure to {args.out}")


if __name__ == "__main__":
    main()
