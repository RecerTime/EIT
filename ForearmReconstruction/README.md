# Forearm EIT Simulation, Benchmark & Reconstruction Suite

Welcome to `Forearm_Reconstruction` — the unified 3D Electrical Impedance Tomography (EIT) modeling, optimization, and experimental reconstruction workspace for forearm imaging.

---

## Directory Architecture

| Directory / File | Role | Description |
| :--- | :--- | :--- |
| **[`configs/`](configs/README.md)** | Global Resource | 11 standardized 64-electrode 3D geometry & board-mapping CSVs (`electrode_id, x, y, z, nx, ny, nz, board_id`). |
| **[`patterns/`](patterns/README.md)** | Global Resource | Canonical filtered & multi-scale stimulation/measurement pattern CSVs (`stim_id, src_elec, snk_elec, meas_pos_elec, meas_neg_elec`) shared by hardware acquisition and EIDORS. |
| **`functions/`** | Core Library | Reusable MATLAB/EIDORS building blocks: meshing (`build_placement_mesh`), fast dual solvers (`forearm_fast_solver`, `forearm_complex_fast_solver`), dispersion (`forearm_tissue_dispersion`), CSV I/O (`read_measurement_csv`, `write_measurement_csv`), unified CSV reconstruction (`reconstruct_from_measurement_csv`), and visualization helpers. |
| **`mesh_cache/`** | Cached Meshes | Pre-built 3-tier electrode-refined Netgen tetrahedral models (`fmdl_config_*_refined.mat`, ~148k–185k elements). |
| **[`measurements/`](measurements/20261124_115523/README.md)** | Hardware Data | Session-specific electrode mappings, acquired control patterns, experiment logs, and reconstructed visualizations (`20261124_115523/`). |
| **`sim_csv/`** | Simulation Outputs | Simulated forward voltages stored in the exact hardware CSV format (`demo_hcp_vh.csv`, `demo_hcp_vi.csv`). |
| **`tools/`** | Utilities | Python 3D electrode layout visualizer (`config_visualizer.py`) and Autodesk Fusion 360 CAD importer (`Fusion360_ImportElectrodes/`). |
| **[`studies/`](studies/)** | Study Archive | Six self-contained research & benchmark studies, each with its own human-readable `REPORT.md`, PNG figures, and CSV summary tables. |
| **[`run_csv_reconstruction.m`](run_csv_reconstruction.m)** | Entry Point | Top-level MATLAB script for end-to-end reconstruction from hardware or simulated CSVs. |
| **[`visualize_all.m`](visualize_all.m)** | Master Suite | Runs the canonical 3D forward simulation, inverse solve, and renders baseline diagnostic figures. |

---

## Quick Start

### 1. Reconstruct from Measurement or Simulation CSVs
Open MATLAB at the repository root (with `eidors_startup.m` available) and run:

```matlab
run('Forearm_Reconstruction/run_csv_reconstruction.m')
```

Or call the unified reconstruction API directly:

```matlab
addpath('Forearm_Reconstruction/functions');
run('eidors-v3.12-ng/eidors-v3.12-ng/eidors/eidors_startup.m');

% Two-measurement difference EIT (homogeneous reference CSV + target CSV):
[imgr, fmdl, vh_data, vi_data, stats] = reconstruct_from_measurement_csv( ...
    'path/to/vh.csv', 'path/to/vi.csv', ...
    'ConfigCSV', 'Forearm_Reconstruction/configs/config_hcp_rhombic_lattice.csv');

% Optimized single-measurement absolute complex EIT (pass '' for vh_csv_path):
[imgr, fmdl, vh_data, vi_data, stats] = reconstruct_from_measurement_csv( ...
    '', 'Measurement Data/20261124_115523/data.csv', ...
    'ConfigCSV', 'Forearm_Reconstruction/measurements/20261124_115523/config_4x16_acquired_mapping.csv', ...
    'ControlCSV', 'Forearm_Reconstruction/patterns/pattern_c2_comb_inring_diag_renumbered.csv', ...
    'BackgroundSigma', 0.140, 'MultiFreqHFAvg', true, ...
    'AutoPruneElectrodes', true, 'GainCalibration', 'loggain64', ...
    'ReconMethod', 'robust_tv_gn', 'AbsoluteIterations', 3, ...
    'ReconstructPermittivity', true);
```

#### Robust Hardware & Complex Options in `reconstruct_from_measurement_csv.m`
| Parameter | Default | Description |
| :--- | :---: | :--- |
| `ReconMethod` | `'fast_dual'` | `'fast_dual'` (linear/iterative Woodbury) or `'robust_tv_gn'` (shell-decoupled anisotropic IRLS-TV + positivity + damped Gauss-Newton). |
| `MultiFreqHFAvg` | `false` | Averages `(amp ./ ref) .* cosd(phase_diff)` across high-frequency bands (`>= 2000 Hz`) to bypass low-frequency DFT leakage & polarization. |
| `AutoPruneElectrodes` / `BadElectrodes` | `false` / `[]` | Detects drive-`ref` outliers and low-correlation/miswired electrodes (`corr < 0.80`), plus `3.5 × MAD` channel residual clipping. |
| `GainCalibration` | `'global'` | `'global'` scalar fit or `'loggain64'` SNR-weighted 64-electrode symmetric per-electrode log-gain calibration. |
| `ShellThicknessCm` / `ShellRegWeight` | `0.35` / `0.35` | Outer boundary nuisance absorption shell thickness (cm) and regularization weight in `'robust_tv_gn'`. |
| `TVWeight` / `PositivityWeight` | `0.12` / `12.0` | Anisotropic face-neighbor IRLS-TV weight and asymmetric interior positive-oscillation penalty weight. |
| `UseHuber` / `UseFdSoftPrior` | `false` / `false` | Optional channel-level Huber IRLS weighting and narrow-band high-frequency fdEIT interior bone support prior. |
| `ReconstructPermittivity` | `false` | Reconstructs quadrature permittivity (`delta_eps_r`, `delta_gamma`) using antisymmetric (`src - meas`) reciprocal phase de-skewing. |
| `AbsoluteIterations` | `1` | Number of absolute Gauss-Newton iterations (`3` recommended for `'robust_tv_gn'`). |

### 2. Run a Forward Simulation Stored in Hardware CSV Format

```matlab
fmdl = build_placement_mesh('Forearm_Reconstruction/configs/config_hcp_rhombic_lattice.csv');
pat_csv = 'Forearm_Reconstruction/patterns/pattern_c9_comb_diag_diam.csv';
fmdl.stimulation = load_eidors_pattern_from_csv(pat_csv, 64);

[imgH, imgI, ~] = forearm_simulate_bones(fmdl);
vh = fwd_solve(imgH);
vi = fwd_solve(imgI);

write_measurement_csv('Forearm_Reconstruction/sim_csv/sim_vh.csv', pat_csv, vh.meas, 1000);
write_measurement_csv('Forearm_Reconstruction/sim_csv/sim_vi.csv', pat_csv, vi.meas, 1000);
```

---

## Study Reports Index

1. **[Study 01: Baseline 3D Forearm EIT, Pattern Optimization & Progressive Mesh Refinement](studies/01_baseline_and_pattern_optimization/REPORT.md)** — Multi-core vs GPU acceleration, initial pattern sweeps, cross-layer hardware constraint ($r^+ \neq r^-$), 3-tier electrode mesh refinement (`~148k` elems), and pure coronal absolute conductivity slices.
2. **[Study 02: Multi-Frequency Complex Admittivity & Frequency-Difference EIT (fdEIT)](studies/02_multi_frequency_eit/REPORT.md)** — Bioimpedance Cole-Cole tissue dispersion (`10 Hz–10 kHz`), simultaneous $\Delta\sigma$ and $\Delta\varepsilon_r$ complex reconstruction, and reference-free weighted fdEIT.
3. **[Study 03: Realistic Hardware Faults, Electronic Breakdown & Biomechanical Dynamics](studies/03_realistic_hardware_and_biomechanics/REPORT.md)** — Contact impedance imbalance, measurement noise, MUX saturation, detached electrodes, pronation torsion, muscle anisotropy, and IRLS/channel-pruning countermeasures.
4. **[Study 04: Physically Flawed Forearm Phantom Model & Dual Inversion Benchmark](studies/04_physical_phantom_flaws/REPORT.md)** — Simulated casting voids, porosity, surface gouges, holder radial squeeze, and mitigation recovery benchmarks.
5. **[Study 05: 64-Electrode Placement Topologies & Stimulation Pattern Benchmarks](studies/05_electrode_placement_benchmarks/REPORT.md)** — Comprehensive 10-topology benchmark under strict 4-board hardware limits ($\text{Board}(e^+) \neq \text{Board}(e^-)$), culminating in the `0.8000` Dice Hexagonal Closed-Pack (HCP) 8-ring rhombic lattice.
6. **[Study 06: Mesh Convergence, Computational Scaling & Champion HCP 3D Reconstruction](studies/06_mesh_convergence_and_hcp_champion/REPORT.md)** — Global and contact-shell discretization convergence curves plus final 3D bone and coronal absolute conductivity renders for Double Helix and HCP Rhombic architectures.
- **[Hardware Session `20261124_115523`](measurements/20261124_115523/README.md)** — Physical gelatin + fractured-plaster-bone phantom (`2,176` channels at `73, 207, 5013, 10355 Hz`). The combined Track 1–4 pipeline (`C2_T1_lg64_db35_GN3`, `M=1043`) improved forward correlation from `0.0680` to `0.99844`, reduced relative residual from `14.7722` to `0.06291`, boosted interior CNR from `0.67` to `12.19` (`E-/E+ = 34.91`), recovered `4` fractured bone pieces (`min_dx_int = -0.1320 S/m`), and lifted `10355 Hz` permittivity reciprocity from `-0.005` to `+0.670`.
