# Study 01: Baseline 3D Forearm EIT, Pattern Optimization & Progressive Mesh Refinement

## Executive Summary

This study establishes the baseline 3D Finite Element Method (FEM) forward model, fast dual-formulation inverse solver, stimulation/measurement pattern optimization, and progressive electrode mesh refinement pipeline for the **3D Forearm Electrical Impedance Tomography (EIT)** project.

Key outcomes achieved across the iterative experiments:
1. **Anatomical Ground Truth (`Cast Bone.stl`)**: Embedded the physical Radius and Ulna geometry from `Phantom/Cast Bone.stl` into the tapered elliptical forearm volume using vectorized 3D ray-casting point-in-polyhedron classification ($\sigma_{\text{flesh}} = 0.120\text{ S/m}$, $\sigma_{\text{bone}} = 0.010\text{ S/m}$).
2. **Real-Time Dual Woodbury CPU Solver**: Evaluated AMD Radeon RX 6950 XT GPU vs. AMD Ryzen 7 5700X 8-core CPU execution and established that a dual Woodbury NOSER inverse formulation (`forearm_fast_solver.m`) runs on multi-threaded CPU via AVX2 BLAS in **29.6 ms/frame** ($33.8\text{ fps}$) on a 136k-element mesh with zero GPU PCI-e transfer overhead.
3. **Hardware-Constrained Cross-Layer Drive Optimization ($r_{\text{inject}}^+ \neq r_{\text{inject}}^-$)**: Benchmarked 9 individual stimulation patterns, 12 expanded cross-layer combinations, and 6 strictly cross-layer hardware topologies. Pure **`diagonal`** inter-ring drive ($(r, e) \leftrightarrow (r+1, e+1)$, 1,344 channels) emerged as the global winner, breaking planar rotational ambiguity via helical 3D current flux.
4. **Progressive 3-Tier Concentric Mesh Refinement (`T0_Baseline` / `G2_ThreeTierUser`)**: Replaced single-shell electrode refinement with 3 concentric Netgen `MSZSPHERE` sizing tiers (`[0.80, 0.15]; [1.20, 0.25]; [2.00, 0.50]` cm, global $h_{\max} = 1.00\text{ cm}$), generating **27,970 nodes and 148,274 tetrahedra**, completely eliminating boundary contact singularities (**0.000% boundary error**), and boosting 3D volumetric bone Dice to **0.8151** (clean) / **0.8116** (46 dB SNR).
5. **Unadorned Absolute Coronal Conductivity Verification**: Verified pure reconstructed absolute conductivity $\sigma_{\text{recon}} = \sigma_{\text{flesh}} + \Delta\sigma$ across coronal ($XZ$) planes without ground-truth overlays, cleanly resolving the medial Ulna and lateral Radius separated by the muscular core.

---

## 1. Forearm Geometry, Complete Electrode Model & Ground Truth

### 1.1 CAD-Matched Geometry (`forearm_build_mesh.m`)
- **Domain**: Truncated elliptical cone of height $Z \in [0, 20]\text{ cm}$ with linear $1:10$ taper ($da/dz = db/dz = -0.10$).
  - Distal base ($Z = 0\text{ cm}$): semi-axes $a = 5.00\text{ cm}$, $b = 4.25\text{ cm}$.
  - Proximal top ($Z = 20\text{ cm}$): semi-axes $a = 3.00\text{ cm}$, $b = 2.25\text{ cm}$.
- **64-Electrode Array**: 4 rings $\times$ 16 electrodes equispaced by elliptical arc length (`even_arc_theta`) with half-step offset:
  - Ring 1 (Distal, $z = 5.0497\text{ cm}$): $a = 4.49\text{ cm}$, $b = 3.74\text{ cm}$
  - Ring 2 (Mid-Distal, $z = 8.3665\text{ cm}$): $a = 4.16\text{ cm}$, $b = 3.41\text{ cm}$
  - Ring 3 (Mid-Proximal, $z = 11.6832\text{ cm}$): $a = 3.83\text{ cm}$, $b = 3.08\text{ cm}$
  - Ring 4 (Proximal, $z = 15.0000\text{ cm}$): $a = 3.50\text{ cm}$, $b = 2.75\text{ cm}$
- **Complete Electrode Model (CEM)**: Electrode capture radius $r_{\text{elec}} = 0.40\text{ cm}$, nominal contact impedance $z_c = 0.01\ \Omega$.

### 1.2 Anatomical Bone Mapping (`forearm_simulate_bones.m`)
- **Ground Truth Source**: Physical `Cast Bone.stl` mesh transformed to forearm coordinates ($X_{\text{cm}} = X_{\text{mm}}/10$, $Y_{\text{cm}} = Z_{\text{mm}}/10$, $Z_{\text{cm}} = (Y_{\text{mm}} + 200)/10$) and partitioned into lateral **Radius** ($X > 0$) and medial **Ulna** ($X < 0$) across $Z \in [2.0, 18.0]\text{ cm}$.
- **Tissue Conductivities**: Background muscle/flesh $\sigma_{\text{flesh}} = 0.120\text{ S/m}$; cortical bone/plaster $\sigma_{\text{bone}} = 0.010\text{ S/m}$ (5,842 bone elements, $4.28\%$ volume fraction on the initial 136,382-element mesh).

---

## 2. Solver Formulation & Hardware Acceleration Benchmark

### 2.1 Dual Woodbury NOSER Formulation ([`forearm_fast_solver.m`](../../functions/forearm_fast_solver.m))
For an $M \times N$ Jacobian $\mathbf{J}$ where $M \ll N$ (e.g., $M = 832\text{–}2{,}176$ channels vs. $N \approx 136\text{k–}148\text{k}$ tetrahedral elements), forming and inverting the $N \times N$ normal matrix $(\mathbf{J}^T\mathbf{J} + \lambda^2 \mathbf{R}^T\mathbf{R})$ is computationally prohibitive. Using the Woodbury matrix identity, the solver constructs the dual reconstruction matrix $\mathbf{RM} \in \mathbb{R}^{N \times M}$:

$$\mathbf{RM} = \mathbf{B} \mathbf{A}^{-1}, \qquad \mathbf{B} = (\mathbf{R}^T\mathbf{R})^{-1} \mathbf{J}^T, \qquad \mathbf{A} = \mathbf{J}\mathbf{B} + \lambda^2 \mathbf{I}_M$$

with default hyperparameter $\lambda = 0.08$ and diagonal NOSER prior ($p = 0.50$):

$$\operatorname{diag}(\mathbf{R}^T\mathbf{R}) = \left( \max\left(\sum_{i=1}^{M} J_{ij}^2,\, 10^{-12}\right) \right)^p$$

Because $\mathbf{R}^T\mathbf{R}$ is strictly diagonal, $\mathbf{B}$ is computed via element-wise scaling without forming $\mathbf{J}^T\mathbf{J}$, and matrix inversion is reduced to an $M \times M$ symmetric system $\mathbf{A}$. Live difference reconstruction reduces to a single dense BLAS matrix-vector product $\Delta\boldsymbol{\sigma} = \mathbf{RM}\,\Delta\mathbf{V}$.

### 2.2 AMD GPU vs. Multi-Core CPU Benchmarking
- **Test Platform**: AMD Radeon RX 6950 XT (RDNA 2, 16 GB GDDR6, OpenCL 2.1 driver `3652.0`) vs. AMD Ryzen 7 5700X (8 cores / 16 threads, 32 GB DDR4), Windows 11, MATLAB R2024b (Update 4).
- **Platform Constraint**: MATLAB Parallel Computing Toolbox `gpuDevice` exclusively supports NVIDIA CUDA and does not support AMD ROCm/HIP on Windows.
- **CPU Profile (136,382-element mesh, 25,894 nodes, 362,174 non-zeros in $\mathbf{K}$)**:
  - Sparse Cholesky factorization of stiffness matrix $\mathbf{K}$: **0.12 s**
  - Forward voltage solve across 64 stimulations: **0.79–1.37 s**
  - Dual inverse solve ($\mathbf{RM} \cdot \Delta\mathbf{V}$, $136{,}382 \times 832$ via AVX2 BLAS): **29.6 ms/frame (33.8 fps)**
- **Conclusion**: Multi-threaded CPU execution eliminates PCI-e transfer overhead and achieves real-time reconstruction speed with full numerical accuracy and platform portability.

---

## 3. Initial Pattern Sweep & Cross-Layer Combinations

To identify stimulation/measurement topologies that improve deep bone resolution vs. those that inject measurement noise, 9 individual modalities and 5 multi-pattern combinations were benchmarked on the initial 136k-element mesh under both **clean** conditions and **$0.5\%$ additive Gaussian white noise ($\approx 46\text{ dB SNR}$)**.

### 3.1 Individual Pattern Performance Matrix

| Pattern Type | Category | Stim / Meas Count | Max Signal Perturbation ($|\Delta V| / |V_h|$) | Clean Dice | Noisy Dice (46 dB SNR) | Noise Sensitivity ($\Delta\text{Dice}$) | Mean Abs Error (MAE) |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **`diagonal`** | Inter-ring 3D | $48\text{ stim} / 1{,}344\text{ meas}$ | $67.57\%$ | **0.7338** | **0.7332** | **-0.0006** | 0.0598 |
| **`skip3`** | In-plane wide | $64\text{ stim} / 768\text{ meas}$ | **70.77%** | **0.7126** | **0.7054** | -0.0073 | 0.0685 |
| **`skip1`** | In-plane wide | $64\text{ stim} / 768\text{ meas}$ | $64.90\%$ | **0.7027** | **0.7117** | +0.0089 | 0.0640 |
| **`cross_ring`** | Inter-ring vertical | $112\text{ stim} / 2{,}176\text{ meas}$ | $62.56\%$ | **0.7002** | **0.6959** | -0.0043 | **0.0566** |
| **`skip2`** | In-plane wide | $64\text{ stim} / 768\text{ meas}$ | $59.97\%$ | 0.6907 | 0.6865 | -0.0042 | 0.0659 |
| **`opposite`** | Polar / Diametric | $64\text{ stim} / 768\text{ meas}$ | $66.30\%$ | 0.6825 | 0.6744 | -0.0081 | 0.0708 |
| **`adjacent`** | Within-ring baseline | $64\text{ stim} / 832\text{ meas}$ | $60.08\%$ | 0.6631 | 0.6546 | -0.0085 | 0.0578 |
| **`all_rings_meas`** | Full-stack adjacent | $64\text{ stim} / 3{,}904\text{ meas}$ | $60.08\%$ | 0.4685 | 0.4714 | +0.0029 | 0.0568 |
| **`combination_2layer`** | Multi-layer pairwise | $128\text{ stim} / 3{,}712\text{ meas}$ | $60.08\%$ | 0.4554 | 0.4549 | -0.0006 | 0.0567 |

### 3.2 Initial Multi-Pattern Combination Matrix

| Pattern Combination | Constituents | Total Measurements | RM Build Time | Clean Dice | Noisy Dice (46 dB SNR) | Overall Assessment |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **`all_in_plane`** | `adjacent` + `skip1` + `skip2` + `opposite` | 3,136 | 45.65 s | **0.6975** | **0.7017** | Best in-plane hybrid (high SNR, robust) |
| **`adj_plus_opposite`** | `adjacent` + `opposite` | 1,600 | 9.37 s | **0.6877** | **0.6949** | Optimal speed/accuracy trade-off |
| **`adj_plus_skip2`** | `adjacent` + `skip2` | 1,600 | 9.24 s | 0.6676 | 0.6789 | Good deep-field sensitivity |
| **`adj_plus_cross_ring`** | `adjacent` + `cross_ring` | 3,008 | 30.86 s | 0.6632 | 0.6699 | High 3D longitudinal separation |
| **`optimal_3d_compound`** | `adjacent` + `opposite` + `cross_ring` | 3,776 | 44.08 s | 0.6279 | 0.6273 | Slight over-regularization smoothing |

![Figure 6: Injection Pattern Sweep and Noise Robustness Analysis](figures/6_pattern_sweep_analysis.png)

### 3.3 Expanded Cross-Layer Combinations (`sim_cache/` Benchmark)
Using disk-cached Jacobians ($\mathbf{J}_{\text{comb}} = [\mathbf{J}_1; \dots; \mathbf{J}_K]$, $\Delta\mathbf{V}_{\text{comb}} = [\Delta\mathbf{V}_1; \dots; \Delta\mathbf{V}_K]$), 12 cross-layer combinations were evaluated under $0.5\%$ noise ($46\text{ dB SNR}$):

| Combination Topology | Meas ($M$) | Constituent Patterns | Clean Dice | Noisy Dice | Noise Drop | RM Solve Time | Relative Gain |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: |
| **`adj_plus_vert` (Best 3D)** | **2,176** | **Adjacent + Vertical-Only** | **0.7002** | **0.7073** | **+0.0071** | **11.6 s** | **+5.6%** |
| **`wide_planar_mix` (Best Planar)** | **3,136** | **Adjacent + Skip 1 + Skip 3** | **0.6997** | **0.7064** | **+0.0068** | **24.8 s** | **+5.5%** |
| `adj_plus_opp` | 1,600 | Adjacent + In-Plane Opposite | 0.6877 | 0.6949 | +0.0072 | 6.9 s | +3.7% |
| `adj_plus_diag` | 2,176 | Adjacent + Diagonal Cross-Ring | 0.6853 | 0.6826 | -0.0026 | 12.2 s | +3.4% |
| `adj_plus_skip_layer` | 1,728 | Adjacent + Cross-Layer Skip 1 | 0.6746 | 0.6799 | +0.0053 | 6.8 s | +1.7% |
| `baseline_adj` (Reference) | 832 | Adjacent In-Plane Only | 0.6631 | 0.6688 | +0.0057 | 3.2 s | 0.0% |
| `golden_3d_hybrid` | 2,944 | Adjacent + Opposite + Diagonal | 0.6511 | 0.6418 | -0.0093 | 19.5 s | -1.8% |
| `inplane_plus_diagonal` | 2,112 | Skip 1 + Diagonal | 0.6476 | 0.6445 | -0.0031 | 10.1 s | -2.3% |
| `full_omnidirectional` | 5,184 | 5 In-Plane & Cross Modalities | 0.6229 | 0.6200 | -0.0029 | 69.6 s | -6.1% |
| `cross_layer_trio` | 4,032 | Vertical + Diagonal + Helical | 0.6180 | 0.6101 | -0.0079 | 37.0 s | -6.8% |
| `adj_plus_cross_opp` | 2,176 | Adjacent + Inter-Ring Opposite | 0.5491 | 0.5476 | -0.0015 | 10.5 s | -17.2% |
| `adj_plus_top_bottom` | 1,344 | Adjacent + Ring 1-to-4 Long | 0.4826 | 0.4772 | -0.0054 | 4.4 s | -27.2% |

![Figure 7: Advanced Cross-Layer Combinations and Pareto Analysis](figures/7_cross_layer_combinations.png)

### 3.4 Mega-Combination Dilution Effect (4,480 Channels)
Combining `Adjacent` + `Vertical-only` + `Skip 1` + `Skip 3` + `Opposite` into a 4,480-measurement composite degraded quality relative to `adj_plus_vert`:

| Acquisition Strategy | Meas ($M$) | Clean Dice | Noisy Dice (46 dB) | Noise Drop | RM Compute Time | Memory Footprint |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`adj_plus_vert` (Optimal Hybrid)** | **2,176** | **0.7002** | **0.7073** | **+0.0071** | **11.6 s** | **1.2 GB** |
| `wide_planar_mix` | 3,136 | 0.6997 | 0.7064 | +0.0068 | 24.8 s | 1.8 GB |
| `adj_plus_opp` | 1,600 | 0.6877 | 0.6949 | +0.0072 | 6.9 s | 0.9 GB |
| **User Mega-Composite** | **4,480** | **0.6728** | **0.6808** | **+0.0080** | **65.5 s** | **2.6 GB** |
| `baseline_adj` (Baseline) | 832 | 0.6631 | 0.6688 | +0.0057 | 3.2 s | 0.5 GB |

**Key physical lessons from pattern sweeps**:
- **Distant ring injection/sensing degrades SNR**: In `all_rings_meas`, `adj_plus_top_bottom`, and `adj_plus_cross_opp`, distant electrodes ($\Delta z = 6.0\text{–}9.0\text{ cm}$) yield $\sim 1\ \mu\text{V}$ voltages below realistic hardware noise floors, acting as noise integrators in $\mathbf{A}^{-1}$.
- **Mega-stacking causes collinearity and longitudinal dilution**: In `adj_plus_vert`, vertical channels account for $61.8\%$ ($1{,}344 / 2{,}176$) of measurements; in the mega-composite, planar channels dilute vertical sensitivity to $30.0\%$ while increasing $\mathbf{A}^{-1}$ cost ($O(M^3)$) by $5.6\times$.

---

## 4. Hardware Cross-Layer Constraint ($r_{\text{inject}}^+ \neq r_{\text{inject}}^-$)

Practical multi-ring EIT multiplexer architectures often prohibit driving source ($I^+$) and sink ($I^-$) within the same electrode ring. Six strictly cross-layer drive strategies satisfying $r(e^+) \neq r(e^-)$ were benchmarked:

| Pattern Name | Topology & Drive Vectors | Meas ($M$) | Clean Dice | Noisy Dice (46 dB) | Noise Sensitivity ($\Delta\text{Dice}$) | Solve Time | Assessment |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`diagonal`** | $(r, e) \leftrightarrow (r+1, e+1)$ | **1,344** | **0.7338** | **0.7297** | **-0.0041** | **8.85 s** | **#1 Global Winner**: simultaneous $z$-flux & azimuthal shear |
| **`straight_plus_diagonal`** | Straight $(r,e)\leftrightarrow(r+1,e)$ + Diagonal $(r,e)\leftrightarrow(r+1,e+1)$ | **2,688** | **0.7088** | **0.7108** | **+0.0020** | **34.57 s** | **#2 Candidate**: top noise resilience, $4\times$ slower solve |
| `cross_layer_skip1` | $(r, e) \leftrightarrow (r+1, e+2)$ | 896 | 0.6818 | 0.6682 | -0.0137 | 2.46 s | Fast wide-angle inter-ring drive |
| `triad_cross` | Straight + Diagonal + Anti-diagonal | 4,032 | 0.6508 | 0.6440 | -0.0068 | 60.64 s | Collinear redundancy degrades conditioning |
| `vertical_only` | Straight $(r, e) \leftrightarrow (r+1, e)$ | 1,344 | 0.6004 | 0.6047 | +0.0043 | 8.62 s | Zero azimuthal shear; weak angular resolution |
| `strictly_cross_layer_meas` | Cross-ring drive AND cross-ring sensing | 1,392 | 0.5409 | 0.5584 | +0.0176 | 5.26 s | Cross-ring sensing cancels in-plane gradients |

**Physical insight**: Pure **`diagonal`** combines an axial step ($\Delta z \approx 3.3\text{ cm}$) with an azimuthal offset ($\Delta\theta = 22.5^\circ$), injecting helical 3D current paths that break circular symmetry in a single modality while keeping adjacent in-plane voltage sensing intact.

![Figure 9: Hardware-Restricted Cross-Layer Pattern Benchmark](figures/9_cross_layer_hardware_patterns.png)

---

## 5. Mesh Refinement Studies & Progressive 3-Tier Optimization

### 5.1 Two-Factorial Single-Shell Mesh Sweep
A two-factorial study varied global bulk density (`maxh` $\in [0.52, 1.60]\text{ cm}$) and local electrode refinement (`elec_maxh` $\in [0.15, 0.85]\text{ cm}$):

**Part A — Global Mesh Density (Fixed `elec_maxh = 0.25 cm`)**:

| Global `maxh` | Nodes | Elems | Forward PDE | Jacobian $\mathbf{J}$ | Clean Dice | Noisy Dice | MAE | Rim Boundary Error |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1.60 cm | 7,862 | 39,231 | 1.05 s | 3.76 s | 0.6857 | 0.6938 | 0.0641 | 1.8% |
| **1.15 cm (Pareto Knee)** | **7,923** | **39,485** | **0.58 s** | **3.44 s** | **0.6973** | **0.6947** | **0.0643** | **3.3%** |
| 0.85 cm | 8,385 | 41,676 | 0.67 s | 4.01 s | 0.6532 | 0.6531 | 0.0702 | 6.1% |
| 0.65 cm | 9,102 | 45,562 | 0.63 s | 4.10 s | 0.6694 | 0.6731 | 0.0836 | 10.2% |
| 0.52 cm | 12,927 | 66,478 | 0.78 s | 5.46 s | 0.6039 | 0.6116 | 0.1112 | 12.7% |

**Part B — Electrode Local Refinement (Fixed `maxh = 0.85 cm`)**:

| Electrode `elec_maxh` | Nodes | Elems | Forward PDE | Jacobian $\mathbf{J}$ | Clean Dice | Noisy Dice | Boundary False Positives |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.85 cm (Unrefined) | 1,300 | 5,569 | 0.35 s | 0.62 s | 0.4974 | 0.4541 | **17.8%** |
| 0.40 cm (Coarse Local) | 3,529 | 16,391 | 0.43 s | 1.51 s | 0.5990 | 0.6008 | 9.3% |
| 0.25 cm (Standard) | 8,385 | 41,676 | 0.58 s | 3.58 s | 0.6532 | 0.6531 | 6.1% |
| **0.15 cm (Ultra-Refined)** | **25,759** | **135,511** | **1.19 s** | **10.77 s** | **0.6731** | **0.6749** | **2.5%** |

![Figure 8: Systematic Mesh Refinement and Diminishing Returns Analysis](figures/8_mesh_refinement_study.png)

### 5.2 Concentric Multi-Tier Sizing Shells (`G0`–`G3`)
Abrupt element-size transitions between fine CEM electrode contacts ($h \sim 0.15\text{ cm}$) and bulk soft tissue ($h \sim 1.0\text{ cm}$) introduce stiffness ill-conditioning and boundary rim error. Nesting concentric Netgen `MSZSPHERE` shells $\{ (r_1, h_1), \dots, (r_N, h_N) \}$ around all 64 contacts yielded smooth Delaunay gradation:

| Configuration | Concentric Shell Tiers $[r_i\ (\text{cm}), h_i\ (\text{cm})]$ | Nodes | Tetrahedra | Mesh Gen Time | Boundary Error | Clean Dice | Noisy Dice (46 dB) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `G0_SingleShell` | $[0.8, 0.25]$ | 7,923 | 39,485 | 8.33 s | 3.0% | 0.6806 | 0.6884 |
| `G1_TwoTier` | $[0.8, 0.18]; [1.5, 0.45]$ | 15,513 | 79,587 | 14.96 s | **1.3%** | 0.6833 | 0.6777 |
| **`G2_ThreeTierUser`** | **$[0.8, 0.15]; [1.2, 0.25]; [2.0, 0.50]$** | **26,474** | **137,308** | **29.23 s** | **1.7%** | **0.7385** | **0.7367** |
| `G3_FourTierSmooth` | $[0.8, 0.15]; [1.2, 0.25]; [2.0, 0.50]; [5.0, 1.00]$ | 35,233 | 185,003 | 40.16 s | 2.1% | 0.7375 | 0.7395 |

![Figure 10: Progressive Multi-Tier Concentric Mesh Refinement](figures/10_progressive_mesh_refinement.png)

### 5.3 Fine-Tuning 3-Tier Parameters with `diagonal` Pattern (`T0`–`T5`)
Six 3-tier concentric configurations were meshed and benchmarked with the winning **`diagonal`** pattern:

| Configuration | Tier 1 $[r_1, h_1]$ | Tier 2 $[r_2, h_2]$ | Tier 3 $[r_3, h_3]$ | Global $h_{\max}$ | Nodes | Tetrahedra | Gen Time | Boundary Error | Clean Dice | Noisy Dice (46 dB) | Solve Time |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`T0_Baseline` (Optimum)** | **$[0.80, 0.15]$** | **$[1.20, 0.25]$** | **$[2.00, 0.50]$** | **1.00 cm** | **27,970** | **148,274** | **28.92 s** | **0.000%** | **0.8151** | **0.8116** | **5.33 s** |
| `T3_ExtendedNearField` | $[0.85, 0.15]$ | $[1.50, 0.28]$ | $[2.50, 0.55]$ | 1.00 cm | 33,915 | 182,607 | 35.24 s | 0.000% | 0.8055 | 0.8053 | 6.28 s |
| `T1_UltraFineContact` | $[0.70, 0.12]$ | $[1.15, 0.22]$ | $[1.90, 0.45]$ | 1.00 cm | 45,839 | 244,678 | 45.88 s | 0.000% | 0.7881 | 0.7886 | 7.80 s |
| `T4_BalancedDeep` | $[0.80, 0.13]$ | $[1.35, 0.25]$ | $[2.30, 0.48]$ | 0.95 cm | 56,846 | 310,327 | 67.06 s | 0.000% | 0.7798 | 0.7818 | 11.10 s |
| `T2_SmoothGrading` | $[0.80, 0.14]$ | $[1.30, 0.24]$ | $[2.20, 0.42]$ | 0.90 cm | 50,308 | 274,680 | 48.33 s | 0.000% | 0.7775 | 0.7769 | 9.20 s |
| `T5_CompactFast` | $[0.75, 0.16]$ | $[1.10, 0.30]$ | $[1.80, 0.60]$ | 1.15 cm | 21,430 | 111,806 | 24.86 s | 0.000% | 0.7418 | 0.7433 | 4.16 s |

`T0_Baseline` (`G2_ThreeTierUser` geometry with 27,970 nodes / 148,274 elements) was adopted as the production forward model (`forearm_fmdl.mat`), delivering **0.8151 clean Dice**, **0.8116 noisy Dice**, **0.000% contact singularity error**, and **5.33 s** total reconstruction matrix synthesis + solve time.

![Figure 11: Three-Tier Progressive Refinement Optimization Sweep](figures/11_three_tier_optimization.png)

---

## 6. Final Baseline Verification Gallery (`T0_Baseline` + `diagonal`)

Figures 1–5 below were rendered using the production 148,274-element 3-tier mesh and 1,344-channel `diagonal` stimulation pattern (`visualize_all.m`):

### 6.1 3D Mesh, Electrode Rings & Ground Truth Bones
27,970 nodes, 148,274 tetrahedra, 64 electrodes across 4 rings ($z \approx 5.05\text{–}15.00\text{ cm}$), embedded Radius and Ulna meshes, and local electrode refinement around Electrode #5:

![Figure 1: 3D Forearm FEM Mesh and 64-Electrode Array](figures/1_forearm_mesh.png)

### 6.2 Multi-Planar Axial Cross-Sections
Five axial planes comparing `Cast Bone.stl` ground truth, reconstructed $\Delta\sigma$, binary segmentation overlap ($25\%$ peak anomaly threshold), and 1D profile cuts at $Y = 0$:
- Ring 4 ($z = 15.00\text{ cm}$): **Dice = 0.85**
- Ring 3 ($z = 11.68\text{ cm}$): **Dice = 0.88**
- Mid-Forearm ($z = 10.00\text{ cm}$): **Dice = 0.77**
- Ring 2 ($z = 8.37\text{ cm}$): **Dice = 0.88**
- Ring 1 ($z = 5.05\text{ cm}$): **Dice = 0.63**

*(Note: An earlier benchmark iteration using the 2,176-channel `cross_ring` pattern prior to the 3-tier `T0_Baseline` + `diagonal` refresh achieved 0.761 3D Dice, 0.8 mm Ulna error, 1.9 mm Radius error, and 78.1 dB dynamic range; the production `T0_Baseline` + `diagonal` build achieves substantially higher volumetric and localization accuracy shown below.)*

![Figure 2: Multi-Planar Axial Cross-Sections](figures/2_cross_sections.png)

### 6.3 3D Volumetric Bone Isosurface & Centroid Localization
3D volumetric overlay of reconstructed bone isosurfaces ($25\%$ threshold) against `Cast Bone.stl`:
- **3D Volumetric Dice**: **0.815** (0.8151)
- **Ulna Localization Error**: **0.2 mm** (True $[-2.20, +0.79]\text{ cm}$ vs. Recon $[-2.22, +0.80]\text{ cm}$)
- **Radius Localization Error**: **1.1 mm** (True $[+1.48, +0.02]\text{ cm}$ vs. Recon $[+1.37, +0.01]\text{ cm}$)

![Figure 3: 3D Volumetric Bone Reconstruction Overlaid on STL Ground Truth](figures/3_3d_bones.png)

### 6.4 1,344-Channel Voltage Waveforms & Sensitivity
Homogeneous $V_h$ vs. inhomogeneous $V_i$ channel voltages across 1,344 `diagonal` channels ($|V_h| \in [1.55\times 10^{-6}, 6.78\times 10^{-1}]\text{ V}$, **112.8 dB dynamic range**, peak $|\Delta V|_{\max} = 0.4654\text{ V}$, $\Delta V_{\text{RMS}} = 0.04274\text{ V}$):

![Figure 4: 1,344-Channel Voltage Waveforms and Sensitivity Analysis](figures/4_voltages.png)

### 6.5 3D Electric Potential & Current Density Streamlines
Surface dipole potential field and internal current streamlines $\mathbf{J} = -\sigma\nabla\Phi$ illustrating current deflection around the low-conductivity Radius and Ulna shafts:

![Figure 5: Electric Potential and Current Density Streamlines](figures/5_electric_fields.png)

---

## 7. Pure Reconstructed Absolute Coronal ($XZ$) Conductivity Slices

To evaluate raw image presentation without ground-truth bone contours or segmentation overlays, [`visualize_raw_conductivity.m`](../../visualize_raw_conductivity.m) renders pure reconstructed absolute conductivity:

$$\sigma_{\text{recon}}(\mathbf{r}) = \sigma_{\text{flesh}} + \Delta\sigma(\mathbf{r}), \qquad \sigma_{\text{flesh}} = 0.120\text{ S/m}$$

across coronal ($XZ$) slices ($Z \in [0.5, 19.5]\text{ cm}$) on a unified physical color scale $\sigma \in [0.035, 0.125]\text{ S/m}$.

### 7.1 Six-Plane Posterior-to-Anterior Coronal Montage
Stepping through $Y = \{-1.20, -0.72, -0.24, +0.24, +0.72, +1.20\}\text{ cm}$ reveals both low-conductivity bone shafts emerging organically from boundary voltages, cleanly separated by the higher-conductivity central muscle corridor:

![Figure 12: Pure Reconstructed Absolute Conductivity Across Coronal Planes](figures/12_raw_conductivity_xz_slices.png)

### 7.2 Central Coronal Midplane ($Y = 0.0\text{ cm}$) & 1D Quantitative Profiles
Detailed view at $Y = 0.0\text{ cm}$ alongside 1D lateral profiles $\sigma(X)$ across five heights ($Z = 5.05, 7.50, 10.00, 12.50, 15.00\text{ cm}$) showing the characteristic dual-well deficit, and longitudinal profiles $\sigma(Z)$ along the medial shaft ($X = -1.5\text{ cm}$), lateral shaft ($X = +1.5\text{ cm}$), and center muscular corridor ($X = 0.0\text{ cm}$):

![Figure 13: Central Coronal Absolute Conductivity and 1D Profiles](figures/13_coronal_midplane_quantitative.png)

---

## Core Surviving Module References

- [`../../functions/forearm_build_mesh.m`](../../functions/forearm_build_mesh.m) — 3D truncated elliptical cone Netgen FEM builder with 64 CEM electrodes and concentric `MSZSPHERE` support.
- [`../../functions/forearm_simulate_bones.m`](../../functions/forearm_simulate_bones.m) — Vectorized ray-casting mapper for `Cast Bone.stl`.
- [`../../functions/forearm_generate_patterns.m`](../../functions/forearm_generate_patterns.m) — Multi-ring stimulation/measurement pattern generator (`diagonal`, `adjacent`, `skip1`–`skip3`, `opposite`, `cross_ring`, etc.).
- [`../../functions/forearm_fast_solver.m`](../../functions/forearm_fast_solver.m) — Dual Woodbury NOSER / Tikhonov / Laplace inverse solver.
- [`../../visualize_all.m`](../../visualize_all.m) & [`../../visualize_raw_conductivity.m`](../../visualize_raw_conductivity.m) — Publication figure and pure coronal slice generators.
