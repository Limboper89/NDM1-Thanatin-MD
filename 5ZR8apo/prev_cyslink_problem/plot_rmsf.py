#!/usr/bin/env python3
"""
Simple script to read a GROMACS .xvg RMSF file and save a smoothed XY plot.
Behavior changes from previous version:
 - Converts Y values from nm to Angstrom (Å).
 - Applies a moving-average smoothing (configurable window).
 - Plots only a smooth line (no point markers).
"""
import os
import re
import sys
import argparse

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def smooth_moving_average(arr, window_len=9):
    """Return moving-average smoothed array. window_len should be odd and >=1."""
    if window_len <= 1:
        return arr
    # ensure window is not larger than array
    win = int(window_len)
    if win % 2 == 0:
        win += 1
    win = min(win, len(arr))
    if win <= 1:
        return arr
    kernel = np.ones(win) / win
    # use reflect padding for better edge behavior
    pad = win // 2
    arr_padded = np.pad(arr, pad, mode='reflect')
    sm = np.convolve(arr_padded, kernel, mode='valid')
    return sm

here = os.path.dirname(os.path.abspath(__file__))

parser = argparse.ArgumentParser(description='Plot RMSF .xvg and save PNG(s) (raw and/or smoothed, Å).')
parser.add_argument('input', nargs='?', default=os.path.join(here, 'rmsf_md_2.xvg'), help='input .xvg path (default: ./rmsf_md_2.xvg)')
parser.add_argument('--window', '-w', type=int, default=9, help='smoothing window length (odd integer, default 9)')
# out is used as a prefix (no extension). Default will be derived from input file if not provided.
parser.add_argument('--out', '-o', default=None, help='output file prefix (default: <input_basename> without extension)')
parser.add_argument('--no-raw', dest='save_raw', action='store_false', help='do not save raw plot (default: save)')
parser.add_argument('--no-smoothed', dest='save_smoothed', action='store_false', help='do not save smoothed plot (default: save)')
parser.set_defaults(save_raw=True, save_smoothed=True)
args = parser.parse_args()

# determine xvg input path and output prefix
xvg_path = args.input
if not os.path.isabs(xvg_path):
    xvg_path = os.path.join(here, xvg_path)
if not os.path.exists(xvg_path):
    print('RMSF XVG file not found at', xvg_path)
    sys.exit(2)
if args.out:
    out_prefix = args.out
else:
    out_prefix = os.path.splitext(xvg_path)[0]

# (re)read the XVG file specified by the user and parse headers/data
header_lines = []
data_lines = []
with open(xvg_path, 'r') as fh:
    for line in fh:
        s = line.strip()
        if not s:
            continue
        if s.startswith('#') or s.startswith('@'):
            header_lines.append(s)
        else:
            data_lines.append(s)

# try to extract axis labels / title from header (override defaults)
xlabel = 'X'
ylabel = 'Y'
title = None
for h in header_lines:
    if 'xaxis' in h and 'label' in h:
        m = re.search(r'"([^\"]+)"', h)
        if m:
            xlabel = m.group(1)
    if 'yaxis' in h and 'label' in h:
        m = re.search(r'"([^\"]+)"', h)
        if m:
            ylabel = m.group(1)
    if 'title' in h and 'label' in h:
        m = re.search(r'"([^\"]+)"', h)
        if m:
            title = m.group(1)

xs = []
ys = []
for l in data_lines:
    parts = l.split()
    if len(parts) < 2:
        continue
    try:
        x = float(parts[0])
        y = float(parts[1])
    except ValueError:
        continue
    xs.append(x)
    ys.append(y)

if not xs:
    print('No numeric data parsed from', xvg_path)
    sys.exit(3)

xs = np.array(xs)
ys = np.array(ys)

# Convert nm to Angstrom (1 nm = 10 Å)
ys_ang = ys * 10.0

# Smooth the data using moving average
ys_smooth = smooth_moving_average(ys_ang, window_len=args.window)

# Save separate plots according to flags.
saved = []
if args.save_raw:
    out_raw = f"{out_prefix}_raw.png"
    plt.figure(figsize=(10,4))
    # raw connected line (no markers)
    plt.plot(xs, ys_ang, '-', color='0.25', linewidth=1.0, alpha=0.8)
    plt.xlabel(xlabel)
    # show only Angstrom on the Y axis (user requested no 'nm' text)
    plt.ylabel('Å')
    if title:
        plt.title(title + ' (raw)')
    plt.grid(True, linestyle='--', alpha=0.4)
    plt.tight_layout()
    plt.savefig(out_raw, dpi=200)
    saved.append(out_raw)

if args.save_smoothed:
    out_smooth = f"{out_prefix}_smoothed.png"
    plt.figure(figsize=(10,4))
    plt.plot(xs, ys_smooth, '-', color='tab:blue', linewidth=1.5)
    plt.xlabel(xlabel)
    # show only Angstrom on the Y axis (user requested no 'nm' text)
    plt.ylabel('Å')
    if title:
        plt.title(title + ' (smoothed)')
    plt.grid(True, linestyle='--', alpha=0.4)
    plt.tight_layout()
    plt.savefig(out_smooth, dpi=200)
    saved.append(out_smooth)

if not saved:
    print('No output files written (both raw and smoothed disabled).')
    sys.exit(0)

for p in saved:
    print('Saved plot to', p)
