#!/usr/bin/env python3
"""
Simple script to plot XY data from a GROMACS .xvg file.
Usage: python3 plot_rmsd_zn1.py input.xvg output.png
The script skips header lines starting with '#' or '@' and parses two numeric columns.
It also extracts title/x/y labels from @ lines when available.
"""
import sys
import os
import argparse

try:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
except Exception as e:
    print("Missing matplotlib or failed to import:", e, file=sys.stderr)
    raise


def parse_xvg(path):
    x = []
    y = []
    title = None
    xlabel = None
    ylabel = None
    with open(path, 'r') as fh:
        for ln in fh:
            ln = ln.strip()
            if not ln:
                continue
            if ln.startswith('#'):
                continue
            if ln.startswith('@'):
                # try to extract labels and title
                parts = ln.split(None, 3)
                # lines like: @    xaxis  label "Time (ps)"
                try:
                    if 'title' in ln and '"' in ln:
                        # take quoted string
                        q = ln.split('"')
                        if len(q) >= 2:
                            title = q[1]
                    if 'xaxis' in ln and 'label' in ln and '"' in ln:
                        q = ln.split('"')
                        if len(q) >= 2:
                            xlabel = q[1]
                    if 'yaxis' in ln and 'label' in ln and '"' in ln:
                        q = ln.split('"')
                        if len(q) >= 2:
                            ylabel = q[1]
                except Exception:
                    pass
                continue
            # data line; try to parse first two numeric columns
            parts = ln.split()
            if len(parts) < 2:
                continue
            try:
                xv = float(parts[0])
                yv = float(parts[1])
            except ValueError:
                continue
            x.append(xv)
            y.append(yv)
    return x, y, title, xlabel, ylabel


def main():
    p = argparse.ArgumentParser(description='Plot XY from GROMACS .xvg')
    p.add_argument('input', help='input .xvg file')
    p.add_argument('output', nargs='?', default='rmsd_zn1.png', help='output image (png)')
    args = p.parse_args()

    if not os.path.isfile(args.input):
        print(f"Input file not found: {args.input}", file=sys.stderr)
        sys.exit(2)

    x, y, title, xlabel, ylabel = parse_xvg(args.input)
    if len(x) == 0:
        print("No data parsed from file.", file=sys.stderr)
        sys.exit(3)

    # convert time from ps to ns if x values are large? Keep units as-is but we won't change the data.
    fig, ax = plt.subplots(figsize=(10,4))
    ax.plot(x, y, '-', lw=1)
    ax.set_xlabel(xlabel if xlabel else 'x')
    ax.set_ylabel(ylabel if ylabel else 'y')
    if title:
        ax.set_title(title)
    ax.grid(True, linestyle=':', alpha=0.6)
    plt.tight_layout()
    fig.savefig(args.output, dpi=150)
    print(f"Wrote {args.output} with {len(x)} points")

if __name__ == '__main__':
    main()
