#!/usr/bin/env python3
"""Plot RMSD from a GROMACS .xvg file (time vs RMSD).

Usage:
  python3 plot_rmsd.py /path/to/rmsd_md.xvg
If no path is provided, the script looks for `rmsd_md.xvg` in the same folder.

Lines starting with '#' or '@' are ignored. Column 0 is treated as time and
column 1 as RMSD.
"""
import os
import sys
from io import StringIO

try:
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')  # headless environments
    import matplotlib.pyplot as plt
except Exception:
    print("Missing numpy/matplotlib. Install with: pip install numpy matplotlib")
    raise


def read_xvg(path):
    with open(path, "r") as f:
        lines = [ln for ln in f if not ln.lstrip().startswith(("#", "@"))]
    if not lines:
        raise ValueError(f"No data lines found in {path}")
    return np.loadtxt(StringIO("".join(lines)))


def main():
    if len(sys.argv) > 1:
        infile = sys.argv[1]
    else:
        infile = os.path.join(os.path.dirname(__file__), "rmsd_md.xvg")

    if not os.path.exists(infile):
        print("Input file not found:", infile)
        sys.exit(2)

    data = read_xvg(infile)
    if data.ndim == 1:
        print("Expected two columns (time, RMSD); got one.")
        sys.exit(3)

    time_ns = data[:, 0]
    rmsd_nm = data[:, 1]

    outpng = os.path.splitext(infile)[0] + "_rmsd.png"

    plt.figure(figsize=(9, 4))
    plt.plot(time_ns, rmsd_nm, lw=1.2)
    plt.xlabel("Time (ns)")
    plt.ylabel("RMSD (nm)")
    plt.title(os.path.basename(infile))
    plt.grid(alpha=0.4)
    plt.tight_layout()
    plt.savefig(outpng, dpi=300)
    print("Saved plot to", outpng)


if __name__ == "__main__":
    main()
