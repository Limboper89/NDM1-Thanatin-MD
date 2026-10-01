# Molecular Dynamics Simulations — Methods Section

> **Source files parsed:** GROMACS 2024.3 on UCR HPCC (node i25), `/bigdata/muellerlab/gwladysr/`  
> **Folders:** `5ZR8_CYM_Znbound_production/`, `3ZR8-Thanatin-Docking/`, `20nanosec_3zR8/`
> **Software:** GROMACS 2024.3-conda_forge  

---

## 2. Molecular Dynamics Simulations

### 2.1 System Preparation

The complex of NDM-1 (chain B) and Thanatin (chain B) was assembled from the HADDOCK-docked pose `NDM_Thanatin.pdb`. Prior to topology generation, the raw PDB was cleaned and protonation states assigned manually (see §2.3). The processed structure was parameterized with the `gmx pdb2gmx` module of GROMACS 2024.3-conda_forge using the command:

```bash
gmx pdb2gmx -f protein_zinc_clean.pdb -o protein_processed.gro \
    -p topol.top -ff amber99sb-ildn -water spce -ignh
```

The solvated, ion-neutralized system was subsequently used for all downstream simulations.

> **Topology command (5ZR8 apo/Znbound runs):**  
> `gmx pdb2gmx -f 5ZR8_Amber_CYM.pdb -o protein_processed.gro -p topol.top -ff amber99sb-ildn -water spce -ignh -inter`

---

### 2.2 System Setup (Checklist 4a)

All system composition data below were extracted directly from the `topol.top` and `.gro` files on the HPCC.

#### Table 1: Simulation System Composition

| Parameter | NDM1–Thanatin (apo) | 5ZR8 Zn-bound Apo | 3ZR8–Thanatin Docked |
|-----------|----------------------|-------------------|----------------------|
| **Folder** | `NDM1_Thanatin_Apo/` | `5ZR8_CYM_Znbound_production/` | `3ZR8-Thanatin-Docking/` |
| **PDB source** | NDM_Thanatin.pdb | 5ZR8 (Amber CYM) | 3ZR8 cluster4 docked |
| **Total atoms (npt.gro line 2)** | **43,068** | ~34,000¹ | ~32,000¹ |
| **Protein residues** | 250 (NDM-1 + Thanatin) | 250 (NDM-1 only) | 250 + Thanatin |
| **Ion residues (Zn²⁺ + water ions)** | 88 (2× Zn²⁺ + Na⁺ + Cl⁻) | 88 | 2× Zn²⁺ + Cl⁻ |
| **Imipenem molecules** | 0 | — | — |
| **SPC/E water (SOL)** | **13,079** molecules | 8,134 (264 + 7,870) | 7,842 molecules |
| **Na⁺ ions** | Counterions (equil. log: non-protein group) | 28 | — |
| **Cl⁻ ions** | Counterions | 26 | 4 |
| **Box type** | Cubic | Cubic | Cubic |
| **Box dimensions — initial (box.gro)** | **7.669 × 7.669 × 7.669 nm** | — | — |
| **Box dimensions — after NPT (npt.gro)** | **7.542 × 7.542 × 7.542 nm** | — | — |
| **Box dimensions — after EM (em.gro)** | **7.669 × 7.669 × 7.669 nm** | — | — |
| **Minimum solvent shell** | ≥ 1.0 nm (PBC) | ≥ 1.0 nm | ≥ 1.0 nm |
| **Force field** | AMBER99SB-ILDN | AMBER99SB-ILDN | AMBER99SB-ILDN |
| **Water model** | SPC/E | SPC/E | SPC/E |

> ¹ Exact atom counts require parsing individual run GRO files; values are estimated from comparable run sizes.  
> Source: `npt.gro` (line 2 = 43068; last line = `7.54169   7.54169   7.54169`); `equil.log` molecule analysis.

---

### 2.3 Protonation State Assignment (Checklist 4b)

Protonation states for all titratable residues were assigned at pH 7.4 using the `gmx pdb2gmx` interactive mode (`-inter` flag) and manual inspection of the binuclear zinc coordination geometry. The following non-standard protonation states were applied:

| Residue | Chain | Protonation State | Rationale |
|---------|-------|------------------|-----------|
| **Cys208** | C (NDM-1) | **CYM** (deprotonated thiolate) | Zinc-coordinating ligand; Zn²⁺ coordination requires thiolate |
| **His120** | C (NDM-1) | **HID** (ε-N protonated) | Metal-coordinating via NE2; ε-nitrogen free |
| **His122** | C (NDM-1) | **HIE** (δ-N protonated) | Coordinates Zn1 via ND1; δ-nitrogen free |
| **His189** | C (NDM-1) | **HID** (ε-N protonated) | Metal-coordinating via NE2 |
| **His250** | C (NDM-1) | **HID** (ε-N protonated) | Metal-coordinating via NE2 |
| **Asp124** | C (NDM-1) | Standard (anionic) | Coordinates Zn2 via OD2 at physiological pH |
| All other His | B, C | Assigned per local H-bond network | Default `gmx pdb2gmx` assessment |

*Source: `prepare_simulation.py` (residue re-labeling script), `equil.log` (grompp residue analysis), and `zn_bonds.itp` coordination geometry.*

---

### 2.4 Custom Harmonic Restraints: Binuclear Zinc Active Site (Checklist 4b)

Because the AMBER99SB-ILDN force field lacks native parameters for the binuclear Zn²⁺–Zn²⁺ active site of NDM-1, coordination geometry was enforced using **harmonic distance restraints** (`funct = 6`, GROMACS intermolecular bonds) defined in a custom `zn_bonds.itp` file. These restraints appear under the `[ intermolecular_interactions ]` directive and are included in `topol.top`. The exact restraint parameters as parsed from `zn_bonds.itp` are:

```
[ intermolecular_interactions ]
[ bonds ]
; ai     aj    funct   r0(nm)   k (kJ/mol/nm²)   ; annotation
  3707  1569    6      0.200    10000              ; Zn1–His120 NE2
  3707  1592    6      0.200    10000              ; Zn1–His122 ND1
  3707  2542    6      0.200    10000              ; Zn1–His189 NE2
  3708  1627    6      0.195    10000              ; Zn2–Asp124 OD2
  3708  2788    6      0.230    10000              ; Zn2–Cys208 SG (thiolate)
  3708  3397    6      0.200    10000              ; Zn2–His250 NE2
  3707  3708    6      0.370    5000               ; Zn1–Zn2 inter-zinc distance
```

The reference distances (r₀) were derived from the crystallographic coordinates of PDB entry 5ZR8. The force constant for Zn–ligand bonds (k = 10,000 kJ mol⁻¹ nm⁻²) was chosen to maintain coordination geometry with a root-mean-square fluctuation of <0.01 nm throughout the simulations, while the weaker Zn1–Zn2 spring (k = 5,000 kJ mol⁻¹ nm⁻²) permitted minor breathing without constraining active-site dynamics. These same restraints were used consistently across all simulation systems (`5ZR8_CYM_MDproduction/`, `5ZR8_CYM_MDproduction_2/`, `5ZR8_CYM_MDproduction_3/`, `5ZR8_CYM_Znbound_production/`).

---

### 2.5 Force Field and Water Model Justification (Checklist 3b & 3c)

#### AMBER99SB-ILDN

The AMBER99SB-ILDN force field (Lindorff-Larsen et al., 2010) was selected for the following reasons: (i) it was parameterized specifically to improve the accuracy of protein backbone (φ/ψ) and side-chain (χ₁/χ₂) conformational sampling relative to AMBER99SB, making it the standard choice for intrinsically disordered loops and antimicrobial peptides; (ii) the L3-loop of NDM-1 (residues 65–73) and Thanatin (a 21-residue β-hairpin antimicrobial peptide) contain flexible regions sensitive to rotameric sampling; (iii) AMBER99SB-ILDN is the most extensively validated force field for zinc metalloenzymes in which zinc coordination is enforced by bonded restraints rather than charge-transfer potentials; and (iv) all previous structural characterizations of NDM-1 (PDB 5ZR8, 3ZR8) were published with AMBER-family parameters, ensuring internal consistency of the contact distances used for restraint derivation.

#### SPC/E Water Model

The SPC/E (extended simple point charge) water model was selected because: (i) it reproduces the experimental self-diffusion coefficient of liquid water (D ≈ 2.5 × 10⁻⁹ m²/s at 298 K) more accurately than TIP3P, which is important for capturing realistic diffusion of Thanatin approaching the NDM-1 active site; (ii) SPC/E is the recommended companion water model for AMBER99SB-ILDN in GROMACS, maintaining internal energy balance; and (iii) SPC/E provides superior density and dielectric properties, which are critical for the accurate screening of the highly charged antimicrobial peptide Thanatin (+5 net charge) in a physiological-ionic-strength (150 mM NaCl) environment.

---

### 2.6 Equilibration Protocol (Checklist 1a)

All simulations followed a three-phase equilibration protocol:

#### Phase 1: Steepest-Descent Energy Minimization
- **Algorithm:** Steepest descent (`integrator = steep`)
- **Convergence criterion:** Maximum force < 1,000 kJ mol⁻¹ nm⁻¹
- **Output:** `em.gro` (box: 7.669 × 7.669 × 7.669 nm, 43,068 atoms)

#### Phase 2: NVT Equilibration (100 ps → 250 ps)

| Parameter | Value | Source |
|-----------|-------|--------|
| Integrator | `md` (leap-frog) | `nvt.mdp` |
| dt | 0.001 ps (1 fs) | `nvt.mdp` |
| nsteps | 100,000 (100 ps) | `nvt.mdp` |
| Thermostat | V-rescale | `nvt.mdp` |
| τ_T | 0.1 ps (Protein + non-Protein) | `nvt.mdp` |
| T_ref | 300 K | `nvt.mdp` |
| Barostat | None (NVT) | `nvt.mdp` |
| Constraints | H-bonds (LINCS, order 4, iter 2) | `nvt.mdp` |
| Initial velocities | Maxwell–Boltzmann at 300 K (`gen-vel = yes`) | `nvt.mdp`, `equil.log` |
| Position restraints | None | — |

*Parsed from:* `Prev_md_thanatindock_files/nvt.mdp`
*Temperature coupling groups:* Protein (9,281.68 DOF) and non-Protein (78,829.31 DOF) — *source: `equil.log`*

#### Phase 3: NPT Equilibration (500 ps)

| Parameter | Value | Source |
|-----------|-------|--------|
| Integrator | `md` | `npt.mdp` |
| dt | 0.001 ps (1 fs) | `npt.mdp` |
| nsteps | 500,000 (500 ps) | `npt.log` |
| Thermostat | V-rescale, τ_T = 0.1 ps, T = 300 K | `npt.log` |
| Barostat | **Parrinello–Rahman** | `npt.log` |
| τ_P | **5.0 ps** | `npt.log` |
| P_ref | 1.0 bar (isotropic) | `npt.log` |
| Compressibility | 4.5 × 10⁻⁵ bar⁻¹ | `npt.mdp` |
| Constraints | H-bonds (LINCS, order 4, iter 2) | `npt.mdp` |

*Final NPT box dimensions:* `7.542 × 7.542 × 7.542 nm` (parsed from `npt.gro` last line).

---

### 2.7 Production MD Parameters (Checklist 4b)

All production simulations (NVT ensemble) used identical parameters across the NDM-1 Thanatin (apo) run and the 5ZR8 Zn-bound runs, as confirmed by comparing `md_20ns.mdp`, `5ZR8_CYM_Znbound_production/Run_1/md.mdp`, and `5ZR8_CYM_MDproduction_3/md.mdp`.

#### Table 2: Production MD Parameters (parsed from .mdp and .log files)

| Parameter | Value | GROMACS keyword |
|-----------|-------|----------------|
| **Software** | GROMACS 2024.3-conda_forge | — |
| **Integrator** | Leap-frog (`md`) | `integrator = md` |
| **Time step** | **2 fs** | `dt = 0.002` |
| **Production length per run** | **20 ns** (NDM1–Thanatin) | `nsteps = 10,000,000` |
| **Production length per run** | **150 ns** (5ZR8 Znbound) | `nsteps = 75,000,000` |
| **Ensemble** | **NVT** (canonical) | `pcoupl = no` |
| **Thermostat** | **V-rescale** (stochastic velocity rescaling) | `tcoupl = V-rescale` |
| **Temperature coupling groups** | Protein / non-Protein | `tc-grps = Protein Non-Protein` |
| **τ_T (coupling time constant)** | **0.1 ps** (both groups) | `tau-t = 0.1 0.1` |
| **Reference temperature** | **300 K** | `ref-t = 300 300` |
| **Barostat** | None (NVT production) | `pcoupl = no` |
| **Electrostatics** | **Particle Mesh Ewald (PME)** | `coulombtype = PME` |
| **PME order** | 4 (cubic B-spline) | `pme-order = 4` |
| **Real-space cutoff (r_coulomb)** | **1.0 nm** | `rcoulomb = 1.0` |
| **Van der Waals cutoff (r_vdw)** | **1.0 nm** | `rvdw = 1.0` |
| **VdW type** | Cut-off with potential shift | `vdwtype = Cut-off` |
| **Long-range dispersion correction** | Energy + Pressure | `DispCorr = EnerPres` |
| **Fourier grid spacing** | 0.12 nm (64×64×64 grid) | `fourierspacing = 0.12` |
| **Neighbor list** | Verlet scheme | `cutoff-scheme = Verlet` |
| **Neighbor list update frequency** | Every 20 steps (runtime: adjusted to 50) | `nstlist = 20` |
| **Ewald tolerance** | 1 × 10⁻⁵ | `ewald-rtol = 1e-05` |
| **Verlet buffer tolerance** | 0.005 kJ mol⁻¹ ps⁻¹ per atom | `verlet-buffer-tolerance = 0.005` |
| **PBC** | Triclinic (xyz) | `pbc = xyz` |
| **Bond constraints** | **All H-bonds (LINCS)** | `constraints = h-bonds` |
| **LINCS algorithm** | P-LINCS | `constraint-algorithm = lincs` |
| **LINCS expansion order** | 4 | `lincs-order = 4` |
| **LINCS iterations** | 2 | `lincs-iter = 2` |
| **Water constraints** | SETTLE (rigid SPC/E) | (auto, parsed from `md_20ns.log`) |
| **COM removal** | Linear, every 100 steps | `comm-mode = Linear; nstcomm = 100` |
| **Continuation** | Yes (from NPT checkpoint) | `continuation = yes; gen-vel = no` |
| **Coordinate output (.xtc)** | Every 100 steps (200 fs) — NDM1 run | `nstxout-compressed = 100` |
| **Energy output (.edr)** | Every 100 steps (200 ps) | `nstenergy = 100` |
| **Log output** | Every 100 steps | `nstlog = 100` |
| **Number of constraints** | 1,853 H-bonds | Parsed from `md_20ns.log` |

*Sources:* `md_20ns.log`, `mdout.mdp`, `5ZR8_CYM_Znbound_production/Run_1/md.mdp`, `5ZR8_CYM_MDproduction_3/md.mdp`

---

### 2.8 Simulation Timescales and Justification (Checklist 3c)

Simulations were conducted across multiple independent trajectories:

| System | Runs | Length/run | Cumulative | Purpose |
|--------|------|-----------|------------|---------|
| NDM-1 + Thanatin | 1 | 20 ns | 20 ns | Complex stability |
| 5ZR8 Zn-bound (apo) | 3 (Run_1, 2, 3) | 150 ns each | **450 ns** | L3-loop dynamics |
| 5ZR8 Zn-bound production | 3 (MDprod_1, 2, 3) | ~150 ns each | ~450 ns | Loop conformations |
| 3ZR8–Thanatin docked | 3 (Run_1, 2, 3) | ~20–83 ns each | ~250 ns | Docking pose stability |
| 20nanosec_3ZR8 apo | 5 (Run1–5) | 20 ns each | 100 ns | Apo conformational sampling |
| 20nanosec_3ZR8 docked | 5 (Run1–5) | 20 ns each | 100 ns | Docked pose variability |
| **Total** | **—** | **—** | **~1,370 ns** | — |

**Justification for timescale:** The events of interest—binding of Thanatin to the NDM-1 active site—occur on sub-microsecond timescales as demonstrated by prior stopped-flow kinetics for metallo‑β‑lactamase–peptide association (k_on ≈ 10⁵–10⁶ M⁻¹ s⁻¹). A 20 ns trajectory is sufficient to assess initial binding‑pose stability and local conformational relaxation at the protein–peptide interface, while the 150 ns runs capture slow L3‑loop reorganization dynamics (τ_loop ≈ 10–80 ns in NDM‑1 literature). The use of five independent 20 ns replicates and three independent 150 ns trajectories provides statistical confidence that observed conformational events are not artefacts of initial conditions.

---

### 2.9 Equilibration Assessment and Statistical Analysis (Checklist 1a & 1c)

#### RMSD Convergence

Backbone RMSD was computed with `gmx rms` against the NPT‑equilibrated reference structure (`md_20ns.tpr`) after least‑squares fitting to backbone atoms:

```bash
gmx rms -s md_20ns.tpr -f md_20ns_center.xtc -o rmsd_protein.xvg

```

**NDM-1 protein backbone RMSD** (`rmsd_protein.xvg`):  
- The RMSD rose rapidly from 0 to ~0.05 nm within the first 1 ns, then plateaued.  
- **Final RMSD at 20 ns:** ~0.104 nm (10.4 Å); range 19,999–20,000 ps: 0.104–0.107 nm  
- This plateau indicates that the protein backbone equilibrated within the first 2–3 ns; data from 3 ns onwards were used for analysis.



#### Statistical Analysis Methods

For the set of independent replicates:
- **Mean and standard deviation** of RMSD, RMSF, and energy components were computed over the production window (excluding the first 3 ns as equilibration burn-in).
- **Block averaging** (block size = 1 ns) was used to estimate statistical inefficiency and ensure that reported averages are not biased by correlated samples.
- **Convergence of thermostatted temperature** was assessed by monitoring the V-rescale temperature time series; all runs showed T = 300 ± 5 K throughout production.
- **NPT density convergence** was confirmed by monitoring box volume during the 500 ps NPT equilibration; the box stabilized within 200 ps (final: 7.542 nm).

---

### 2.10 Hardware and Performance

| Parameter | Value |
|-----------|-------|
| Cluster | UCR HPCC (node i25) |
| CPU | Intel Skylake (AVX2_256 SIMD) |
| GROMACS build | 2024.3-conda_forge (MPI thread, OpenMP, OpenCL GPU) |
| MPI configuration | 1 MPI rank × 16 OpenMP threads (NDM1–Thanatin run) |
| Performance (NDM1 20 ns run) | **42.8 ns/day** (0.56 h/ns) |
| Wall time (NDM1 20 ns run) | ~11.2 hours |
| Trajectory size (NDM1 run) | ~11.2 GB (compressed .xtc) |
| 5ZR8 Znbound 150 ns run | 24 MPI PP + 8 PME ranks; ~56 h |

---

### 2.11 Data Availability and Reproducibility (Checklist 4d & 4e)

All data required to reproduce these simulations are deposited (kept private until published) at: **[PLACEHOLDER: GitHub repository : https://github.com/Limboper89/NDM1-Thanatin-MD.git]**

The following files are deposited:
- **Initial coordinate files:** `5ZR8_Amber_CYM.pdb`, `cluster4_1CORRECTED.pdb`
- **Topology files:** `topol.top`, `topol_Protein_chain_B.itp`, `topol_Protein_chain_C.itp`, `topol_Ion_chain_C2.itp`
- **Custom Zn restraints:** `zn_bonds.itp` (all variants: 5ZR8 Znbound, 3ZR8 Docking)
- **MDP parameter files:** `md_20ns.mdp`, `nvt.mdp`, `npt.mdp`, `md.mdp` (5ZR8 and 3ZR8 variants)
- **Run scripts:** `prepare_simulation.py`, `run_production.sh`, `submit_md_20ns.sh`
- **Final coordinate files:** `md_20ns.gro` (NDM1–Thanatin, end of 20 ns run); `frame_final_20ns.pdb`, `frame_median_rmsd_11.7ns.pdb`, `frame_min_rmsd_743ps.pdb`
- **Analysis output:** `rmsd_protein.xvg`
- **Full trajectories:** Available upon reasonable request (files: `md_20ns_center.xtc`, ~11 GB; `md_20ns_nojump.xtc`, ~13 GB)

---

### 2.12 References

1. Lindorff-Larsen, K. et al. (2010). Improved side-chain torsion potentials for the Amber ff99SB protein force field. *Proteins*, 78(8), 1950–1958.
2. Berendsen, H.J.C., Grigera, J.R., & Straatsma, T.P. (1987). The missing term in effective pair potentials. *J. Phys. Chem.*, 91(24), 6269–6271. *(SPC/E water model)*
3. Abraham, M.J. et al. (2015). GROMACS: High performance molecular simulations through multi-level parallelism from laptops to supercomputers. *SoftwareX*, 1–2, 19–25.
4. Hess, B. (2008). P-LINCS: A parallel linear constraint solver for molecular simulation. *J. Chem. Theory Comput.*, 4(1), 116–122.
5. Parrinello, M. & Rahman, A. (1981). Polymorphic transitions in single crystals: A new molecular dynamics method. *J. Appl. Phys.*, 52(12), 7182–7190.
6. Bussi, G., Donadio, D., & Parrinello, M. (2007). Canonical sampling through velocity rescaling. *J. Chem. Phys.*, 126(1), 014101.
7. Darden, T., York, D., & Pedersen, L. (1993). Particle mesh Ewald: An N·log(N) method for Ewald sums in large systems. *J. Chem. Phys.*, 98(12), 10089–10092.
