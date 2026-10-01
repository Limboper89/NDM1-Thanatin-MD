#!/usr/bin/env python3
import os
import argparse
import pandas as pd
import numpy as np
import scipy.stats as stats
import matplotlib.pyplot as plt
import seaborn as sns

def parse_args():
    parser = argparse.ArgumentParser(
        description="Calculate correlation and plot structural dynamics RMSD for Thanatin and NDM-1 L3 Loop."
    )
    parser.add_argument(
        "--thanatin_file",
        type=str,
        default="rmsd_average.csv",
        help="Path to the CSV file containing Thanatin RMSD data (default: rmsd_average.csv)"
    )
    parser.add_argument(
        "--l3_file",
        type=str,
        default="rmsd_l3_average.csv",
        help="Path to the CSV file containing NDM-1 L3 Loop RMSD data (default: rmsd_l3_average.csv)"
    )
    parser.add_argument(
        "--output",
        type=str,
        default="thanatin_l3_correlation.png",
        help="Path to save the generated high-resolution PNG plot (default: thanatin_l3_correlation.png)"
    )
    parser.add_argument(
        "--pdf_output",
        type=str,
        default="thanatin_l3_correlation.pdf",
        help="Path to save the generated publication-quality PDF plot (default: thanatin_l3_correlation.pdf)"
    )
    parser.add_argument(
        "--csv_output",
        type=str,
        default="thanatin_l3_xy_data.csv",
        help="Path to save the aligned XY data as a CSV file (default: thanatin_l3_xy_data.csv)"
    )
    parser.add_argument(
        "--dpi",
        type=int,
        default=300,
        help="DPI of the output PNG figure (default: 300)"
    )
    parser.add_argument(
        "--unit",
        type=str,
        choices=["nm", "A", "angstrom"],
        default="A",
        help="Unit for plotting RMSD: 'nm' or 'A' (Angstrom, default: A)"
    )
    parser.add_argument(
        "--alpha",
        type=float,
        default=0.05,
        help="Transparency (alpha) of the scatter plot markers (default: 0.05)"
    )
    parser.add_argument(
        "--marker_size",
        type=float,
        default=1.5,
        help="Marker size for the scatter plot points (default: 1.5)"
    )
    return parser.parse_args()

def main():
    args = parse_args()

    # 1. Check file existence
    if not os.path.exists(args.thanatin_file):
        raise FileNotFoundError(f"Thanatin RMSD file not found: {args.thanatin_file}")
    if not os.path.exists(args.l3_file):
        raise FileNotFoundError(f"L3 Loop RMSD file not found: {args.l3_file}")

    print("Loading datasets...")
    df_thanatin = pd.read_csv(args.thanatin_file)
    df_l3 = pd.read_csv(args.l3_file)

    # 2. Inspect and align timeframes
    # Identify time column and average RMSD column
    # Thanatin columns: 'Time (ns)', 'Average RMSD (nm)', 'Standard Deviation (nm)'
    # L3 columns: 'time', 'mean_rmsd', 'std_rmsd'
    
    # We round the time to 4 decimal places to ensure floating point safety during merge
    df_thanatin['time_key'] = df_thanatin['Time (ns)'].round(4)
    df_l3['time_key'] = df_l3['time'].round(4)

    print("Aligning and merging datasets by time snapshot...")
    merged_df = pd.merge(
        df_thanatin,
        df_l3,
        on="time_key",
        suffixes=("_thanatin", "_l3")
    )

    n_points = len(merged_df)
    print(f"Successfully aligned {n_points} trajectory snapshots.")

    # Save aligned XY data as CSV if requested
    if args.csv_output:
        print(f"Saving aligned XY data to {args.csv_output}...")
        xy_export_df = pd.DataFrame({
            'time_ns': merged_df['time_key'],
            'thanatin_rmsd_nm': merged_df['Average RMSD (nm)'],
            'l3_loop_rmsd_nm': merged_df['mean_rmsd'],
            'thanatin_rmsd_angstrom': merged_df['Average RMSD (nm)'] * 10.0,
            'l3_loop_rmsd_angstrom': merged_df['mean_rmsd'] * 10.0
        })
        xy_export_df.to_csv(args.csv_output, index=False)
        print("Data exported successfully.")

    # 3. Extract RMSD columns and convert units if requested
    # Thanatin is X, L3 Loop is Y
    x_data = merged_df['Average RMSD (nm)'].values
    y_data = merged_df['mean_rmsd'].values

    unit_label = "nm"
    if args.unit in ["A", "angstrom"]:
        x_data = x_data * 10.0
        y_data = y_data * 10.0
        unit_label = "Å"
        print("Scaled RMSD values from nm to Å (1 nm = 10 Å) for plotting.")

    # 4. Statistical analysis
    print("Calculating Pearson correlation coefficient...")
    r_coeff, p_value = stats.pearsonr(x_data, y_data)
    
    # Calculate regression line parameters
    slope, intercept, r_value, p_value_reg, std_err = stats.linregress(x_data, y_data)

    print("\n--- Correlation Results ---")
    print(f"Pearson Correlation Coefficient (r) : {r_coeff:.6f}")
    print(f"Statistical Significance (p-value)    : {p_value:.3e}")
    print(f"Coefficient of Determination (R²)    : {r_coeff**2:.6f}")
    print(f"Linear Fit Equation                   : Y = {slope:.4f} * X + {intercept:.4f}")
    print(f"Sample Size (N)                       : {n_points}")
    print("----------------------------\n")

    # 5. Plotting
    print("Generating correlation plot...")
    
    # Set professional plotting style
    sns.set_theme(style="ticks")
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.size': 11,
        'axes.labelsize': 12,
        'axes.titlesize': 13,
        'xtick.labelsize': 10,
        'ytick.labelsize': 10,
        'figure.titlesize': 14
    })

    fig, ax = plt.subplots(figsize=(7, 6))

    # Scatter plot of snapshots
    # Use a high-quality slate blue for data density representation
    scatter_color = "#3b5b92"
    ax.scatter(
        x_data, 
        y_data, 
        alpha=args.alpha, 
        s=args.marker_size, 
        color=scatter_color, 
        edgecolors='none', 
        label='Trajectory Snapshots'
    )

    # Plot regression line
    # Generate X coordinates for regression line
    x_fit = np.linspace(x_data.min(), x_data.max(), 100)
    y_fit = slope * x_fit + intercept
    
    line_color = "#c0392b"  # Deep red/crimson for contrast
    ax.plot(
        x_fit, 
        y_fit, 
        color=line_color, 
        linewidth=2.5, 
        label=f'Linear Fit (r = {r_coeff:.3f})'
    )

    # Calculate 95% Confidence Interval for the regression line
    # With N = 75,000 the CI will be very narrow but represents publication-quality rigor
    # SE(y_fit) = s * sqrt( 1/n + (x_fit - mean_x)^2 / sum((x_i - mean_x)^2) )
    y_pred = slope * x_data + intercept
    residuals = y_data - y_pred
    dof = n_points - 2
    residual_std_error = np.sqrt(np.sum(residuals**2) / dof)
    
    mean_x = np.mean(x_data)
    sum_sq_diff_x = np.sum((x_data - mean_x)**2)
    
    se_fit = residual_std_error * np.sqrt(
        1.0 / n_points + (x_fit - mean_x)**2 / sum_sq_diff_x
    )
    
    # t critical value for N > 1000 is approx 1.96 for 95% CI
    t_crit = stats.t.ppf(0.975, df=dof)
    ci_upper = y_fit + t_crit * se_fit
    ci_lower = y_fit - t_crit * se_fit

    # Fill confidence interval
    ax.fill_between(
        x_fit, 
        ci_lower, 
        ci_upper, 
        color=line_color, 
        alpha=0.15, 
        label='95% Confidence Interval'
    )

    # Label axes and title
    ax.set_xlabel(f"Thanatin RMSD ({unit_label})", fontweight='bold')
    ax.set_ylabel(f"NDM-1 L3 Loop RMSD ({unit_label})", fontweight='bold')
    ax.set_title("Correlation of Thanatin Peptide and NDM-1 L3 Loop Dynamics", pad=15, fontweight='bold')

    # Formatting p-value text beautifully
    if p_value == 0 or p_value < 1e-300:
        p_text = "p < 10^{-300}"
    else:
        # Format in scientific notation
        exponent = int(np.floor(np.log10(p_value)))
        mantissa = p_value / (10**exponent)
        p_text = f"p = {mantissa:.2f} \\times 10^{{{exponent}}}"

    # Text box annotation
    # Position in the upper-left quadrant
    annotation_text = (
        f"Pearson correlation:\n"
        f"$r$ = {r_coeff:.3f}\n"
        f"${p_text}$\n"
        f"$N$ = {n_points:,} frames"
    )
    
    # Define bounding box properties
    bbox_props = dict(
        boxstyle="round,pad=0.6", 
        facecolor="white", 
        edgecolor="#cccccc", 
        alpha=0.9, 
        linewidth=1
    )
    
    ax.text(
        0.05, 0.95, 
        annotation_text, 
        transform=ax.transAxes, 
        verticalalignment='top', 
        horizontalalignment='left',
        bbox=bbox_props,
        fontsize=11
    )

    # Adjust layout and styling
    sns.despine(trim=False)
    ax.grid(True, linestyle='--', alpha=0.5, which='both')
    ax.legend(loc='lower right', frameon=True, framealpha=0.9, edgecolor='#cccccc')

    # Set axis limits with some padding
    x_padding = (x_data.max() - x_data.min()) * 0.05
    y_padding = (y_data.max() - y_data.min()) * 0.05
    ax.set_xlim(x_data.min() - x_padding, x_data.max() + x_padding)
    ax.set_ylim(y_data.min() - y_padding, y_data.max() + y_padding)

    plt.tight_layout()

    # Save figure as PNG
    if args.output:
        print(f"Saving high-resolution PNG plot to {args.output} at {args.dpi} DPI...")
        plt.savefig(args.output, dpi=args.dpi, bbox_inches='tight')

    # Save figure as PDF
    if args.pdf_output:
        print(f"Saving publication-quality PDF plot to {args.pdf_output}...")
        plt.savefig(args.pdf_output, bbox_inches='tight')

    plt.close()
    print("Done! Workflow completed successfully.")

if __name__ == "__main__":
    main()
