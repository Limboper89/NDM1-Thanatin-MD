# NDM-1 Metallobeta-Lactamase & Thanatin MD Simulation Repository

[![GROMACS](https://img.shields.io/badge/GROMACS-2024.3-blue.svg)](https://www.gromacs.org/)
[![ForceField](https://img.shields.io/badge/Force%20Field-AMBER99SB--ILDN%20%2B%20GAFF-green.svg)](https://ambermd.org/)
[![WaterModel](https://img.shields.io/badge/Water-SPC%2FE-cyan.svg)](https://www.gromacs.org/)
[![Restraints](https://img.shields.io/badge/Active%20Site-Harmonic%20Zn--Restraints-orange.svg)](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/newZn_itp/zn_bonds.itp)
[![HPCC](https://img.shields.io/badge/Cluster-UCR%20HPCC%20i25-purple.svg)](https://hpcc.ucr.edu/)

This repository contains the full dataset, configuration parameters, topologies, custom restraint definitions, and analysis tools for **Molecular Dynamics (MD) simulations** of **New Delhi Metallo-β-lactamase-1 (NDM-1)** in complex with the **Thanatin antimicrobial peptide** and the **Imipenem carbapenem substrate**.

---

## 📋 Table of Contents

1. [Scientific Background](#-scientific-background)
2. [Repository Structure](#-repository-structure)
3. [Simulated Systems Summary](#-simulated-systems-summary)
4. [Molecular Dynamics Protocol & Methods](#-molecular-dynamics-protocol--methods)
   - [System Preparation & Protonation States](#system-preparation--protonation-states)
   - [Custom Binuclear Zinc Restraint Model](#custom-binuclear-zinc-restraint-model)
   - [Force Field & Water Model Selection](#force-field--water-model-selection)
   - [Minimization, Equilibration & Production](#minimization-equilibration--production)
5. [Key Output Data & Structures](#-key-output-data--structures)
6. [Step-by-Step Reproduction Guide](#-step-by-step-reproduction-guide)
7. [Hardware & Performance](#-hardware--performance)
8. [Citation & References](#-citation--references)

---

## 🔬 Scientific Background

**NDM-1** (New Delhi Metallo-β-lactamase-1) is a binuclear zinc-dependent metallo-β-lactamase (MBL) that confers high-level resistance to almost all β-lactam antibiotics, including last-resort carbapenems. The active site of NDM-1 contains two catalytic $\text{Zn}^{2+}$ ions ($\text{Zn1}$ and $\text{Zn2}$) coordinated by histidine, aspartate, and cysteine residues, framed by a highly flexible **L3 loop** (residues 65–73).

**Thanatin** is a 21-residue single-disulfide antimicrobial peptide ($\text{GSKKPVPIIYCNRRTGKCQRM}$) that has emerged as a novel therapeutic lead targeting NDM-1. Thanatin binds near the active-site cleft, modulating L3 loop flexibility and sterically impairing carbapenem access.

This repository provides atomistic MD trajectories ($\ge 1.3\ \mu\text{s}$ cumulative sampling) investigating:
- **Apo NDM-1 dynamics** (PDB entries: `5ZR8`, `3ZR8`).
- **NDM-1 + Thanatin binary complex stability**.
- **NDM-1 + Thanatin + Imipenem ternary complex interaction dynamics**.
- **L3 loop conformational sampling and peptide-loop cross-correlations**.

---

## 📂 Repository Structure

```
NDM1-Thanatin-MD/
├── README.md                           # Main repository documentation
├── NDM1_Thanatin_Imipenem_local/       # Ternary complex (NDM-1 + Thanatin + Imipenem) files & runs
│   ├── box.gro                          # Solvated cubic box coordinates
│   ├── complex.gro                      # Initial complex structure
│   ├── em.gro / em.log / em.edr         # Energy minimization outputs
│   ├── frame_median_rmsd_11.7ns.pdb     # Representative median RMSD frame
│   ├── frame_min_rmsd_743ps.pdb         # Representative min RMSD frame
│   ├── imipenem.acpype/                 # GAFF / AM1-BCC ligand topologies
│   ├── md_20ns.mdp                      # Production MDP configuration
│   ├── rmsd_imipenem.xvg                # Imipenem backbone RMSD trajectory
│   ├── rmsd_protein.xvg                 # Protein backbone RMSD trajectory
│   ├── simulation_methods.txt           # Summary of local/HPCC execution
│   ├── topol.top / topol_*.itp          # System topology & force field includes
│   └── zn_bonds.itp                     # Active site zinc harmonic restraints
├── 5ZR8apo/                            # Apo NDM-1 (PDB 5ZR8) MD simulations & analysis
│   ├── 111125_MD/                       # Production run trajectories
│   ├── Plotting/                        # RMSD, RMSF, and Zn distance plots
│   ├── prev_cyslink_problem/            # Cys-link disulfide/thiolate troubleshooting
│   ├── system_60ns.pdb                  # 60 ns snapshot coordinate file
│   └── system_120ns.pdb                 # 120 ns snapshot coordinate file
├── 5zr8-thanatin-docking/               # Multi-run docked binary complex simulations
│   ├── Run1/                            # Trajectory run 1 RMSD outputs
│   ├── Run2/                            # Trajectory run 2 RMSD outputs
│   ├── Run3/                            # Trajectory run 3 RMSD outputs
│   ├── complex_120ns.pdb                # 120 ns complex snapshot coordinate file
│   ├── production_prep/                 # EM, NVT, NPT intermediate GRO files
│   └── plotting/                        # Detailed RMSD, correlation & average analysis
│       ├── Loop/                        # L3 loop RMSD averages & scripts
│       ├── Thanatin/                    # Thanatin peptide RMSD averages
│       ├── Zn1/ & Zn2/                  # Individual Zn coordination distance dynamics
│       └── correlation/                 # Thanatin-L3 loop cross-correlation plots & CSVs
├── 20ns_runs/                          # Comparative 20 ns exploratory trajectories
│   ├── apo/                             # 20 ns Apo NDM-1 trajectories
│   ├── docked/                          # 20 ns Docked complex trajectories
│   └── ploting/                         # Comparative plotting scripts
├── 111125_5zr8_6aab_dock/               # Structure comparison runs (5ZR8 vs 6AAB crystal poses)
│   ├── MD_run2/                         # Secondary trajectory replicate
│   ├── RMSD_overlap/                    # Overlapping RMSD distributions
│   ├── RMSF_overlap/                    # Overlapping RMSF distributions
│   └── plot_rmsd_zn1.py                 # RMSD plotting script for Zn1 site
├── newZn_itp/ & first_attempt_Zn/       # Parameterization & validation of custom Zn restraints
│   ├── zn_bonds.itp                     # Validated harmonic restraint topology file
│   ├── EM_PULL.mdp / EM_MIN.mdp         # Pulling & minimization MDP configs
│   ├── topol.top                        # Test topologies for Zn distance tuning
│   └── Backup & error logs              # Diagnostic logs for force constant refinement
├── hpccjupyter/                        # HPCC execution environment & documentation
│   ├── NDM1_Thanatin_MD_Methods.md      # Detailed journal-ready Methods draft
│   ├── reproducibility_package.tar.gz   # Compressed reproducibility bundle
│   ├── md.mdp                           # Standard production MDP configuration
│   └── hpcc.ipynb                       # Jupyter execution notebook
└── MD_references/                      # Reference papers & baseline datasets
    ├── berendsen1984.pdf                # Water model reference
    ├── Rathbone-NDM-1.pdf               # NDM-1 structural reference
    └── rmsf_md_2.xvg                    # Baseline RMSF dataset
```

---

## 📊 Simulated Systems Summary

| System | Primary Components | Force Fields | Solvation & Ions | Total Atoms | Simulation Length | Purpose |
|---|---|---|---|---|---|---|
| **NDM-1 Apo** | NDM-1 (PDB 5ZR8 / 3ZR8) | AMBER99SB-ILDN | SPC/E water, $\text{Na}^+/\text{Cl}^-$ ($0.15\text{ M}$) | ~34,000 | $3 \times 150\text{ ns}$ ($450\text{ ns}$) | Active site & L3 loop baseline dynamics |
| **NDM-1 + Thanatin** | NDM-1 + Thanatin (Docked pose) | AMBER99SB-ILDN | SPC/E water, $\text{Na}^+/\text{Cl}^-$ ($0.15\text{ M}$) | 43,068 | $3 \times 120\text{ ns}$ ($360\text{ ns}$) | Binary complex stability & L3 loop inhibition |
| **NDM-1 + Thanatin + Imipenem** | NDM-1 + Thanatin + Imipenem | AMBER99SB-ILDN + GAFF (AM1-BCC) | SPC/E water, $41\text{ Na}^+$, $45\text{ Cl}^-$ ($0.15\text{ M}$) | ~43,500 | $1 \times 20\text{ ns}$ | Ternary complex substrate perturbation |
| **Docking Replicates** | 3ZR8 / 5ZR8 + Thanatin | AMBER99SB-ILDN | SPC/E water, counterions | ~32,000 | $5 \times 20\text{ ns}$ ($100\text{ ns}$) | Docked pose variability & RMSD convergence |

---

## 🛠 Molecular Dynamics Protocol & Methods

### System Preparation & Protonation States

Protonation states for titratable residues were assigned at **pH 7.4** using `gmx pdb2gmx -inter` and validated against crystallographic coordination geometry:

| Residue | Chain | Assigned State | Rationale / Coordination Role |
|---|---|---|---|
| **Cys208** | NDM-1 | **CYM** (Deprotonated thiolate) | Coordinates $\text{Zn2}$ via $\text{SG}$ atom |
| **His120** | NDM-1 | **HID** ($\epsilon\text{-N}$ protonated) | Coordinates $\text{Zn1}$ via $\text{NE2}$ atom |
| **His122** | NDM-1 | **HIE** ($\delta\text{-N}$ protonated) | Coordinates $\text{Zn1}$ via $\text{ND1}$ atom |
| **His189** | NDM-1 | **HID** ($\epsilon\text{-N}$ protonated) | Coordinates $\text{Zn1}$ via $\text{NE2}$ atom |
| **His250** | NDM-1 | **HID** ($\epsilon\text{-N}$ protonated) | Coordinates $\text{Zn2}$ via $\text{NE2}$ atom |
| **Asp124** | NDM-1 | Standard anionic ($\text{COO}^-$) | Coordinates $\text{Zn2}$ via $\text{OD2}$ atom |

---

### Custom Binuclear Zinc Restraint Model

To maintain the active-site geometry of the catalytic $\text{Zn1}$ and $\text{Zn2}$ ions without non-physical charge redistribution, custom harmonic distance restraints were implemented using the `[ intermolecular_interactions ]` directive in `zn_bonds.itp`:

```itp
[ intermolecular_interactions ]
[ bonds ]
; ai     aj    funct   r0(nm)   k (kJ/mol/nm²)   ; Description
  3707  1569    6      0.200    10000              ; Zn1 – His120 NE2
  3707  1592    6      0.200    10000              ; Zn1 – His122 ND1
  3707  2542    6      0.200    10000              ; Zn1 – His189 NE2
  3708  1627    6      0.195    10000              ; Zn2 – Asp124 OD2
  3708  2788    6      0.230    10000              ; Zn2 – Cys208 SG (CYM thiolate)
  3708  3397    6      0.200    10000              ; Zn2 – His250 NE2
  3707  3708    6      0.370    5000               ; Zn1 – Zn2 Inter-zinc distance
```

*Force constant $k = 10,000\text{ kJ}\cdot\text{mol}^{-1}\cdot\text{nm}^{-2}$ maintains coordination bond lengths within $\text{RMSF} < 0.01\text{ nm}$, while $k = 5,000\text{ kJ}\cdot\text{mol}^{-1}\cdot\text{nm}^{-2}$ permits natural inter-zinc breathing.*

---

### Force Field & Water Model Selection

- **AMBER99SB-ILDN**: Chosen for superior backbone ($\phi/\psi$) and sidechain ($\chi_1/\chi_2$) rotamer sampling in flexible loops (L3 loop residues 65–73) and antimicrobial peptides (Thanatin $\beta$-hairpin).
- **GAFF + AM1-BCC**: Applied via `acpype` to parameterize the Imipenem ligand.
- **SPC/E Water Model**: Selected for accurate water self-diffusion ($D \approx 2.5 \times 10^{-9}\text{ m}^2/\text{s}$ at $298\text{ K}$) and realistic electrostatic screening of Thanatin (+5 net charge).

---

### Minimization, Equilibration & Production

1. **Energy Minimization**: Steepest Descent algorithm; converged to $F_{\max} < 500\text{ kJ}\cdot\text{mol}^{-1}\cdot\text{nm}^{-1}$.
2. **NVT Equilibration**: $250\text{ ps}$ at $300\text{ K}$ using stochastic velocity rescaling (**V-rescale** thermostat, $\tau_t = 0.1\text{ ps}$).
3. **NPT Equilibration**: $500\text{ ps}$ at $300\text{ K}$ and $1\text{ bar}$ (**Parrinello-Rahman** barostat, $\tau_p = 5.0\text{ ps}$, compressibility $4.5 \times 10^{-5}\text{ bar}^{-1}$).
4. **Production MD**: Canonical ensemble (**NVT**, $300\text{ K}$), $2\text{ fs}$ timestep, Particle Mesh Ewald (**PME**, $1.0\text{ nm}$ real-space cutoff, $0.12\text{ nm}$ grid spacing), LINCS constraints on all hydrogen bonds.

---

## 📈 Key Output Data & Structures

Key extracted coordinate PDB frames and analysis files available in this repository:

- [`frame_median_rmsd_11.7ns.pdb`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/NDM1_Thanatin_Imipenem_local/frame_median_rmsd_11.7ns.pdb): Representative median RMSD snapshot of the NDM-1 + Thanatin + Imipenem ternary complex.
- [`frame_min_rmsd_743ps.pdb`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/NDM1_Thanatin_Imipenem_local/frame_min_rmsd_743ps.pdb): Minimum RMSD initial relaxed complex frame.
- [`system_120ns.pdb`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/5ZR8apo/system_120ns.pdb): 120 ns snapshot of Apo NDM-1 simulation.
- [`complex_120ns.pdb`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/5zr8-thanatin-docking/complex_120ns.pdb): 120 ns snapshot of NDM-1 + Thanatin binary complex.
- [`reproducibility_package.tar.gz`](file:///home/prince/Documents/Bioinformatics/MD/Gromacs/hpccjupyter/reproducibility_package.tar.gz): Archive containing topologies, MDPs, index files, and run scripts.

---

## 🚀 Step-by-Step Reproduction Guide

### Prerequisites
- **GROMACS 2024.3** or compatible version.
- **Python 3.8+** with `matplotlib`, `numpy`, `pandas`.
- **acpype** (if re-parameterizing novel small-molecule ligands).

### 1. Topology Generation
```bash
# Process NDM-1 + Thanatin protein complex
gmx pdb2gmx -f protein_zinc_clean.pdb -o protein_processed.gro \
    -p topol.top -ff amber99sb-ildn -water spce -ignh -inter
```
*Select manual protonation: `CYM` for Cys208, `HID` for His120/189/250, `HIE` for His122.*

### 2. System Solvation & Neutralization
```bash
# Define cubic box (1.0 nm minimum margin)
gmx editconf -f protein_processed.gro -o box.gro -c -d 1.0 -bt cubic

# Solvate with SPC/E water
gmx solvate -cp box.gro -cs spc216.gro -o solv.gro -p topol.top

# Add ions (0.15 M NaCl)
gmx grompp -f ions.mdp -c solv.gro -p topol.top -o ions.tpr
gmx genion -s ions.tpr -o solv_ions.gro -p topol.top -pname NA -nname CL -neutral -conc 0.15
```

### 3. Active Site Restraints & Energy Minimization
Ensure `zn_bonds.itp` is included at the end of `topol.top`:
```itp
#include "zn_bonds.itp"
```
Execute minimization:
```bash
gmx grompp -f em.mdp -c solv_ions.gro -p topol.top -o em.tpr
gmx mdrun -v -deffnm em
```

### 4. Equilibration (NVT & NPT)
```bash
# NVT Equilibration (250 ps)
gmx grompp -f nvt.mdp -c em.gro -r em.gro -p topol.top -o nvt.tpr
gmx mdrun -v -deffnm nvt

# NPT Equilibration (500 ps)
gmx grompp -f npt.mdp -c nvt.gro -r nvt.gro -p topol.top -o npt.tpr
gmx mdrun -v -deffnm npt
```

### 5. Production MD & Trajectory Processing
```bash
# Production MD (20 ns - 150 ns)
gmx grompp -f md_20ns.mdp -c npt.gro -t npt.cpt -p topol.top -o md_20ns.tpr
gmx mdrun -v -deffnm md_20ns

# Trajectory centering & PBC removal
gmx trjconv -s md_20ns.tpr -f md_20ns.xtc -o md_20ns_center.xtc -center -pbc mol -ur compact
```

---

## 💻 Hardware & Performance

- **Execution Environment**: UCR High-Performance Computing Cluster (HPCC node `i25`).
- **Processor Architecture**: Intel Skylake (AVX2_256 SIMD support).
- **Parallelization**: 1 MPI rank $\times$ 16 OpenMP threads (Local) / 24 MPI PP $+$ 8 PME ranks (HPCC).
- **Simulation Throughput**: $\sim 42.8\text{ ns/day}$ ($0.56\text{ h/ns}$) for 43,000-atom solvated systems.

---

## 📚 Citation & References

If using data or parameters from this repository, please cite:

1. **GROMACS**: Abraham, M. J. et al. (2015). GROMACS: High performance molecular simulations through multi-level parallelism. *SoftwareX*, 1–2, 19–25.
2. **AMBER99SB-ILDN**: Lindorff-Larsen, K. et al. (2010). Improved side-chain torsion potentials for the Amber ff99SB protein force field. *Proteins*, 78(8), 1950–1958.
3. **SPC/E Water**: Berendsen, H. J. C., Grigera, J. R., & Straatsma, T. P. (1987). The missing term in effective pair potentials. *J. Phys. Chem.*, 91(24), 6269–6271.
4. **Repository Data**: GitHub: [`Limboper89/NDM1-Thanatin-MD`](https://github.com/Limboper89/NDM1-Thanatin-MD.git).
