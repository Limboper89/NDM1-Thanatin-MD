# Dataset Index & File Registry — NDM1-Thanatin-MD

This index provides a structured inventory of all coordinate structures, trajectories, topology files, parameter MDPs, analysis XVG datasets, and visualization scripts available in this repository.

---

## 1. Key Coordinate & Structure Files (.pdb / .gro)

| File Path | Description | Atoms / Residues | System State |
|---|---|---|---|
| [`NDM1_Thanatin_Imipenem_local/frame_median_rmsd_11.7ns.pdb`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/NDM1_Thanatin_Imipenem_local/frame_median_rmsd_11.7ns.pdb) | Representative median RMSD frame from 20 ns ternary MD | NDM-1 + Thanatin + Imipenem | Ternary Complex |
| [`NDM1_Thanatin_Imipenem_local/frame_min_rmsd_743ps.pdb`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/NDM1_Thanatin_Imipenem_local/frame_min_rmsd_743ps.pdb) | Minimum RMSD initial relaxed complex frame (743 ps) | NDM-1 + Thanatin + Imipenem | Ternary Complex |
| [`NDM1_Thanatin_Imipenem_local/em.gro`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/NDM1_Thanatin_Imipenem_local/em.gro) | Energy-minimized solvated structure (43,500 atoms) | NDM-1 + Thanatin + Imipenem + Water + Ions | Ternary Minimized |
| [`5ZR8apo/system_120ns.pdb`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/5ZR8apo/system_120ns.pdb) | 120 ns trajectory snapshot of apo NDM-1 | NDM-1 Apo (PDB 5ZR8) | Apo Solvated |
| [`5ZR8apo/system_60ns.pdb`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/5ZR8apo/system_60ns.pdb) | 60 ns trajectory snapshot of apo NDM-1 | NDM-1 Apo (PDB 5ZR8) | Apo Solvated |
| [`5zr8-thanatin-docking/complex_120ns.pdb`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/5zr8-thanatin-docking/complex_120ns.pdb) | 120 ns snapshot of NDM-1 + Thanatin docked complex | NDM-1 + Thanatin | Binary Complex |
| [`system_100ns.pdb`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/system_100ns.pdb) | 100 ns equilibrium trajectory snapshot | NDM-1 Solvated System | Solvated State |
| [`cluster7_1.pdb`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/cluster7_1.pdb) | HADDOCK cluster 7 top representative pose | NDM-1 + Thanatin | Initial Docked Pose |

---

## 2. Topologies & Custom Restraint Parameter Files (.top / .itp)

| File Path | Component | Key Features / Restraints |
|---|---|---|
| [`NDM1_Thanatin_Imipenem_local/topol.top`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/NDM1_Thanatin_Imipenem_local/topol.top) | Master Topology | Includes Amber99sb-ildn, SPC/E water, Imipenem acpype, and `zn_bonds.itp` |
| [`NDM1_Thanatin_Imipenem_local/zn_bonds.itp`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/NDM1_Thanatin_Imipenem_local/zn_bonds.itp) | Active Site Restraints | Harmonic distance restraints for Zn1–His120, Zn1–His122, Zn1–His189, Zn2–Asp124, Zn2–CYM208, Zn2–His250 ($k = 10000\text{ kJ/mol/nm}^2$), Zn1–Zn2 ($k = 5000\text{ kJ/mol/nm}^2$) |
| [`NDM1_Thanatin_Imipenem_local/imipenem.acpype/`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/NDM1_Thanatin_Imipenem_local/imipenem.acpype) | Small-Molecule Ligand | GAFF parameters with AM1-BCC charges for neutral Imipenem |
| [`newZn_itp/zn_bonds.itp`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/newZn_itp/zn_bonds.itp) | Optimized Zn Topology | Standalone validated binuclear zinc coordination restraint module |

---

## 3. Parameter Input Files (.mdp)

| File Path | Simulation Phase | Key Settings |
|---|---|---|
| [`NDM1_Thanatin_Imipenem_local/md_20ns.mdp`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/NDM1_Thanatin_Imipenem_local/md_20ns.mdp) | Production MD (20 ns) | NVT, $300\text{ K}$, V-rescale, $dt = 2\text{ fs}$, PME ($1.0\text{ nm}$ cutoff), LINCS constraints |
| [`hpccjupyter/md.mdp`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/hpccjupyter/md.mdp) | Standard Production MD | 150 ns production template for HPCC cluster execution |
| [`first_attempt_Zn/EM_MIN.mdp`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/first_attempt_Zn/EM_MIN.mdp) | Energy Minimization | Steepest descent, $F_{\max} < 500\text{ kJ/mol/nm}$ |
| [`first_attempt_Zn/nvt.mdp`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/first_attempt_Zn/nvt.mdp) | NVT Thermalization | $300\text{ K}$, V-rescale ($\tau_t = 0.1\text{ ps}$), Maxwell-Boltzmann velocity generation |
| [`first_attempt_Zn/npt.mdp`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/first_attempt_Zn/npt.mdp) | NPT Pressure Equil. | $300\text{ K}$, $1\text{ bar}$, Parrinello-Rahman barostat ($\tau_p = 5.0\text{ ps}$) |

---

## 4. Time Series Datasets & XVG Files (.xvg)

| File Path | Measured Metric | Units / Format |
|---|---|---|
| [`NDM1_Thanatin_Imipenem_local/rmsd_protein.xvg`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/NDM1_Thanatin_Imipenem_local/rmsd_protein.xvg) | NDM-1 Backbone RMSD | Time (ps) vs. RMSD (nm) |
| [`NDM1_Thanatin_Imipenem_local/rmsd_imipenem.xvg`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/NDM1_Thanatin_Imipenem_local/rmsd_imipenem.xvg) | Imipenem Heavy-Atom RMSD | Time (ps) vs. RMSD (nm) |
| [`5zr8-thanatin-docking/plotting/Thanatin/rmsd_average.csv`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/5zr8-thanatin-docking/plotting/Thanatin/rmsd_average.csv) | Thanatin Average RMSD & StdDev | Time (ns) vs. Mean RMSD (nm) $\pm$ SD |
| [`5zr8-thanatin-docking/plotting/Loop/rmsd_l3_average.csv`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/5zr8-thanatin-docking/plotting/Loop/rmsd_l3_average.csv) | L3 Loop Average RMSD & StdDev | Time (ns) vs. Mean RMSD (nm) $\pm$ SD |
| [`5zr8-thanatin-docking/plotting/correlation/thanatin_l3_xy_data.csv`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/5zr8-thanatin-docking/plotting/correlation/thanatin_l3_xy_data.csv) | Cross-correlation dataset | Thanatin RMSD vs. L3 Loop RMSD |

---

## 5. Analysis Scripts & Notebooks (.py / .ipynb / .sh)

| File Path | Description | Output Artifacts |
|---|---|---|
| [`5zr8-thanatin-docking/plotting/correlation/correlation_analysis.py`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/5zr8-thanatin-docking/plotting/correlation/correlation_analysis.py) | Computes Pearson correlation between Thanatin & L3 loop RMSD | `thanatin_l3_correlation.png` |
| [`5zr8-thanatin-docking/plotting/Loop/process_rmsd.py`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/5zr8-thanatin-docking/plotting/Loop/process_rmsd.py) | Processes multi-run L3 loop trajectories into mean $\pm$ SD curves | `rmsd_l3_average.png` / `.pdf` |
| [`111125_5zr8_6aab_dock/plot_rmsd_zn1.py`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/111125_5zr8_6aab_dock/plot_rmsd_zn1.py) | Plots active-site Zn1 coordination distance stability | `rmsd_zn1.png` |
| [`hpccjupyter/NDM1_Thanatin_MD_Methods.md`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/hpccjupyter/NDM1_Thanatin_MD_Methods.md) | Comprehensive journal-style MD Methods description | Publication Section |
| [`hpccjupyter/reproducibility_package.tar.gz`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/hpccjupyter/reproducibility_package.tar.gz) | Complete reproducibility archive for HPCC node i25 execution | Compressed Archive |
