#!/usr/bin/env python3
"""Simple RMSF .xvg -> PNG plotter.

Usage:
  python3 plot_rmsf.py /path/to/rmsf_md.xvg
If no path is provided, it will look for `rmsf_md.xvg` in the same folder.

This script ignores lines starting with '#' or '@' and plots column 0 vs column 1.
"""
import sys
import os
from io import StringIO

try:
    import numpy as np
    import matplotlib
    # Use non-interactive backend for headless environments
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
except Exception as e:
    print("Missing required packages. Install with: pip install numpy matplotlib")
    raise


def read_xvg(path):
    with open(path, 'r') as f:
        lines = [ln for ln in f if not ln.lstrip().startswith(('#','@'))]
    if not lines:
        raise ValueError('No data lines found in ' + path)
    data = np.loadtxt(StringIO(''.join(lines)))
    return data


def main():
    if len(sys.argv) > 1:
        infile = sys.argv[1]
    else:
        infile = os.path.join(os.path.dirname(__file__), 'rmsf_md.xvg')

    if not os.path.exists(infile):
        print('Input file not found:', infile)
        sys.exit(2)

    data = read_xvg(infile)

    if data.ndim == 1:
        x = np.arange(1, data.size+1)
        y = data
    else:
        x = data[:,0]
        y = data[:,1]

    outpng = os.path.splitext(infile)[0] + '_rmsf.png'

    plt.figure(figsize=(9,4))
    plt.plot(x, y, '-o', markersize=3, linewidth=1)
    plt.xlabel('Residue')
    plt.ylabel('RMSF (nm)')
    plt.title(os.path.basename(infile))
    plt.grid(alpha=0.4)
    plt.tight_layout()
    plt.savefig(outpng, dpi=300)
    print('Saved plot to', outpng)


if __name__ == '__main__':
    main()
