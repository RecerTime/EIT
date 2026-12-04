# Study 05: 64-Electrode Placement Topologies & Stimulation Pattern Benchmarks

## Executive Summary

Under realistic multichannel Electrical Impedance Tomography (EIT) hardware constraints, an array of **64 electrodes** is partitioned across **4 measurement boards (16 channels per board)** with the strict multiplexing rule that **no current injection pair may share the same measurement board** ($\text{Board}(e^+) \neq \text{Board}(e^-)$). Under a conventional planar $4 \times 16$ ring layout where each ring maps to a single board, standard in-plane adjacent injection is forbidden.

This study systematically designed, analytically modeled, and benchmarked **10 distinct 64-electrode placement topologies** and **35+ stimulation/measurement protocols** across three progressive experimental phases using the anatomical [`Cast Bone.stl`](../../../Phantom/Cast%20Bone.stl) ground truth ($\sigma_{\text{flesh}} = 0.120\text{ S/m}$, $\sigma_{\text{bone}} = 0.010\text{ S/m}$) inside the tapered elliptical-cone forearm model:

1. **Phase 1 — Initial 7-Topology Unfiltered Benchmark (21 runs)**: Demonstrated that non-planar 3D arrays outperform standard planar rings (`Quad Helix` reached `0.7646` volume Dice vs `0.6225` for `4x16 Standard Planar`), while exposing signal-to-noise dilution from unfiltered distant measurement channels.
2. **Phase 2 — Refined 3-Tier Mesh & Active-Zone Filtered Benchmark (26 runs)**: Evaluated all 7 initial topologies on high-resolution 3-tier progressively refined meshes (~148k–185k tetrahedra) with localized active-zone channel filtering, complementary multi-pattern combinations, and **Dual-Dice scoring** ($\text{Dice}_{\text{vol}}$ vs $\text{Dice}_{\text{count}}$). This resolved the apparent `> 0.80` vs `~0.68` Dice discrepancy for planar rings and lifted `Double Helix (Polar + Diagonal Pitch)` to **`0.7820` $\text{Dice}_{\text{vol}}$** (`0.8334` $\text{Dice}_{\text{count}}$).
3. **Phase 3 — Next-Generation Topologies & The `0.8000` Dice Breakthrough (9 runs)**: Guided by Phase 2 meta-analysis criteria, three next-generation architectures were engineered. **Config 9: Hexagonal Closed-Pack (HCP) 8-Ring Rhombic Lattice** with the **Rhombic Diagonal + Diametric Pitch** combination (2,016 channels) achieved a project-record **$\text{Dice}_{\text{vol}} = 0.8000$** (`Radius = 0.7744`, `Ulna = 0.8109`, $\text{Dice}_{\text{count}} = 0.8230$), while its fast **Diametric Pitch** subset (672 channels) solved in **`2.62 s`** with the lowest normalized reconstruction error (**$\text{MAE} = 0.2151$**).

---

## 1. Hardware Constraints, Forearm Geometry & Evaluation Methodology

### 1.1 Multichannel Board Architecture
Every topology and stimulation pattern in this benchmark enforces three physical hardware invariants:
1. **Total Electrode Count**: Exactly $N_e = 64$ Complete Electrode Model (CEM) patches ($r_{\text{elec}} = 0.40\text{ cm}$, contact impedance $z_c = 0.01\ \Omega\cdot\text{cm}^2$).
2. **Balanced Board Allocation**: Exactly 16 electrodes wired to each of Boards 1, 2, 3, and 4.
3. **Inter-Board Excitation Rule**: Every current drive pair $(e^+, e^-)$ strictly satisfies $\text{Board}(e^+) \neq \text{Board}(e^-)$ (100% verified by assertion during CSV generation and loading).

### 1.2 Forearm Cone Parameterization & Exact Surface Normals
The physical forearm phantom is modeled as a $20\text{ cm}$ truncated elliptical cone with linear axial taper ($da/dz = db/dz = -0.10\text{ cm/cm}$):

$$a(z) = 5.00 - 0.10 z \text{ cm}, \qquad b(z) = 4.25 - 0.10 z \text{ cm}, \qquad z \in [0, 20]\text{ cm}$$

Defining the implicit boundary surface $F(x, y, z) = \frac{x^2}{a(z)^2} + \frac{y^2}{b(z)^2} - 1 = 0$, the exact outward unit surface normal $\mathbf{n} = [n_x, n_y, n_z]$ at every electrode center is computed analytically from $\nabla F$:

$$\frac{\partial F}{\partial x} = \frac{2x}{a(z)^2}, \quad \frac{\partial F}{\partial y} = \frac{2y}{b(z)^2}, \quad \frac{\partial F}{\partial z} = 0.20 \left(\frac{x^2}{a(z)^3} + \frac{y^2}{b(z)^3}\right), \qquad \mathbf{n} = \frac{\nabla F}{\|\nabla F\|}$$

All canonical electrode coordinates, normals, and board IDs are preserved in `../../electrode_placements/config_*.csv`, and operational stimulation/measurement protocols reside in `../../electrode_placements/patterns/`.

### 1.3 FEM Discretization, Dual Woodbury Solver & Segmentation Metrics
- **FEM Meshing (`build_placement_mesh.m`)**: Netgen tetrahedral meshes (`maxh = 0.85 cm`, `148k–185k` elements in Phase 2/3) with 3-tier concentric `MSZSPHERE` electrode contact refinement ($[r_1, h_1] = [0.80, 0.15]\text{ cm}$, $[r_2, h_2] = [1.20, 0.25]\text{ cm}$, $[r_3, h_3] = [2.00, 0.50]\text{ cm}$).
- **Inverse Solver (`forearm_fast_solver.m`)**: Dual Woodbury NOSER difference solver ($\mathbf{RM} = \mathbf{W}^{-1}\mathbf{J}^T(\mathbf{J}\mathbf{W}^{-1}\mathbf{J}^T + \lambda^2 \mathbf{I})^{-1}$, `noser_exponent = 0.50`; $\lambda = 0.05$ in Phase 1, $\lambda = 0.08$ in Phases 2 and 3).
- **Threshold Sweep & Dual-Dice Metrics**: Optimal segmentation threshold is swept across `linspace(0.08 * min(dx), 0.70 * min(dx), N_t)` (`N_t = 35` in Phase 1; `40` in Phases 2–3) to evaluate both:
  1. **Physical Volume-Weighted Dice ($\text{Dice}_{\text{vol}}$)**: $\text{Dice}_{\text{vol}} = \frac{2 \sum_{e \in A \cap B} V_e}{\sum_{e \in A} V_e + \sum_{e \in B} V_e}$, weighting each tetrahedron by physical volume $V_e$.
  2. **Unweighted Element Count Dice ($\text{Dice}_{\text{count}}$)**: $\text{Dice}_{\text{count}} = \frac{2\,|A \cap B|}{|A| + |B|}$, counting discrete tetrahedra equally.
- **MAE & CNR**: Phase 1 reports raw conductivity MAE ($\text{mean}(|\Delta\sigma_{\text{rec}} - \Delta\sigma_{\text{gt}}|)$ in $\text{S/m}$); Phases 2 and 3 compute MAE on $[0, 1]$ range-normalized fields ($\text{mean}(|\tilde{\sigma}_{\text{rec}} - \tilde{\sigma}_{\text{gt}}|)$). Contrast-to-Noise Ratio is $\text{CNR} = \frac{|\mu_{\text{bone}} - \mu_{\text{flesh}}|}{\text{std}(\Delta\sigma_{\text{flesh}})}$.

---

## 2. All 10 Electrode Topologies Under the 4-Board Constraint

| # | Topology Name | Canonical Geometry CSV | Axial Span $z$ (cm) | Geometric Arrangement & Board Wiring Strategy |
| :-: | :--- | :--- | :---: | :--- |
| **1** | **4x16 Standard Planar** | `config_4x16_standard.csv` | `[5.05, 8.37, 11.68, 15.00]` | 4 planar rings × 16 electrodes; Ring $k$ = Board $k$. Intra-ring injection forbidden; cross-ring drive only. |
| **2** | **4x16 Interleaved Boards** | `config_4x16_interleaved.csv` | `[5.05, 8.37, 11.68, 15.00]` | Identical coordinates to Config 1, but boards cycle within each ring: $\bmod(e - 1 + r - 1, 4) + 1$, enabling in-ring adjacent drive. |
| **3** | **8x8 Staggered Rings** | `config_8x8_staggered.csv` | `linspace(4.0, 16.0, 8)` | 8 rings × 8 electrodes with alternating $\pi/8$ ($22.5^\circ$) angular stagger and interleaved boards (2 per board/ring). |
| **4** | **16x4 Dense Vertical** | `config_16x4_dense.csv` | `linspace(3.5, 16.5, 16)` | 16 axial levels × 4 electrodes with $\pi/4$ alternating stagger; 1 electrode per board per ring, making both in-ring and vertical neighbors cross-board. |
| **5** | **Double Helix** | `config_double_helix.csv` | `[3.0, 17.0]` | 2 continuous interleaved spirals (32 electrodes each, 2.5 turns); Helix 1 alternates Boards 1–2, Helix 2 alternates Boards 3–4. |
| **6** | **Quad Helix** | `config_quad_helix.csv` | `[3.0, 17.0]` | 4 interwoven spirals (16 electrodes each, phases $0, \pi/2, \pi, 3\pi/2$, 2.0 turns); Helix $k$ = Board $k$, guaranteeing all inter-helix drives are cross-board. |
| **7** | **Poisson Quasi-Random** | `config_quasi_random.csv` | `[3.0, 17.0]` | 64 dart-thrown electrodes with minimum Euclidean spacing $d_{\min} > 1.35\text{ cm}$ sorted in $z$ with cyclic boards $\bmod(\text{idx}-1, 4) + 1$. |
| **8** | **Variable-Pitch Double Helix** | `config_variable_pitch_helix.csv` | `[3.0, 17.0]` | 2.5-turn double helix with nonlinear axial mapping $z = 10 + 7\,\text{sign}(u)|u|^{1.45}$, clustering 50% of electrodes into the mid-shaft ($z \in [7, 13]\text{ cm}$). |
| **9** | **HCP 8-Ring Rhombic Lattice** | `config_hcp_rhombic_lattice.csv` | `linspace(3.5, 16.5, 8)` | 8 staggered rings × 8 electrodes ($\pi/8$ offset) with periodic Latin-square board allocation $\bmod((c-1) + 2(r-1), 4) + 1$; all 6 nearest neighbors are cross-board. |
| **10** | **Counter-Rotating Bi-Helix** | `config_counter_rotating_bihelix.csv` | `[3.0, 17.0]` | Right-handed spiral pair (Boards 1–2, 2.0 turns) vs left-handed spiral pair (Boards 3–4, $-2.0$ turns), creating 32 diamond cross-node intersections. |

---

## 3. Phase 1: Initial 7-Topology Unfiltered Benchmark (21 Runs)

The baseline benchmark ([`results/electrode_study_summary.csv`](results/electrode_study_summary.csv)) evaluated 3 stimulation protocols per topology (21 runs total) using unfiltered all-electrode voltage sensing where applicable (`320–3,904` channels, $\lambda = 0.05$).

![3D Geometric Layout of Initial 7 Electrode Configurations](figures/1_all_electrode_configurations_3d.png)

### 3.1 Phase 1 Quantitative Results

| Configuration | Pattern | Meas ($M$) | $\text{Dice}_{\text{vol}}$ (Total) | $\text{Dice}_{\text{vol}}$ (Radius) | $\text{Dice}_{\text{vol}}$ (Ulna) | MAE [S/m] | CNR | Solve Time [s] |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **4x16 Standard Planar** | **Adjacent Ring Vertical** | 2,880 | **0.6225** | 0.5728 | 0.6500 | 0.0247 | 4.94 | 11.78 |
| | Adjacent Ring Diagonal | 2,883 | 0.6158 | 0.5740 | 0.6402 | 0.0260 | 4.84 | 12.14 |
| | Multi-Layer Cross-Skip | 3,840 | 0.6174 | 0.5714 | 0.6438 | 0.0253 | 4.84 | 20.40 |
| **4x16 Interleaved Boards** | In-Ring Adjacent | 832 | 0.6158 | 0.6075 | 0.6195 | **0.0165** | 4.25 | 1.27 |
| | In-Ring Drive, All Rings Meas | 3,904 | 0.6548 | 0.6260 | 0.6729 | 0.0186 | 5.47 | 21.45 |
| | **Hybrid In-Ring & Vertical** | 3,872 | **0.6617** | 0.6294 | 0.6808 | 0.0187 | **5.86** | 21.95 |
| **8x8 Staggered Rings** | **In-Ring Adjacent** | 320 | **0.6783** | 0.6574 | 0.6867 | 0.0257 | 3.70 | **0.42** |
| | In-Ring Drive, All Rings Meas | 3,904 | 0.6717 | 0.6322 | 0.6926 | 0.0302 | 4.35 | 23.45 |
| | Hexagonal Staggered Drive | 3,840 | 0.6717 | 0.6020 | 0.7115 | 0.0340 | 3.92 | 22.43 |
| **16x4 Dense Vertical** | In-Layer Quad Drive | 3,904 | 0.6700 | 0.5333 | 0.7506 | 0.0333 | 3.68 | 24.05 |
| | Vertical Dense Longitudinal | 3,600 | 0.6933 | 0.5834 | 0.7591 | 0.0279 | 4.39 | 19.91 |
| | **Spiral Track Longitudinal** | 3,600 | **0.7080** | 0.6102 | 0.7627 | 0.0302 | 4.15 | 19.63 |
| **Double Helix** | Along-Helix Adjacent | 3,904 | 0.6727 | 0.6201 | 0.7019 | 0.0274 | 4.93 | 22.91 |
| | **Cross-Helix Polar** | 1,920 | **0.7235** | 0.6883 | 0.7418 | 0.0243 | 5.34 | 6.04 |
| | Hybrid Spiral & Cross Drive | 3,872 | 0.7059 | 0.6646 | 0.7276 | 0.0272 | 5.13 | 22.45 |
| **Quad Helix** | **Inter-Helix Adjacent** | 3,840 | **0.7646** | **0.6994** | **0.7988** | 0.0272 | 4.92 | 22.39 |
| | Inter-Helix Polar | 1,920 | 0.7004 | 0.6144 | 0.7467 | 0.0251 | 4.78 | 5.67 |
| | Inter-Helix Diagonal | 3,844 | 0.7139 | 0.6179 | 0.7645 | 0.0339 | 3.82 | 21.45 |
| **Poisson Quasi-Random** | **Nearest Cross-Board Pairs** | 3,847 | **0.7200** | 0.6519 | 0.7585 | 0.0303 | 4.40 | 21.60 |
| | Delaunay Surface Adjacent | 3,847 | 0.7081 | 0.6503 | 0.7410 | 0.0334 | 4.04 | 22.06 |
| | Multi-Scale Cross-Board | 3,844 | 0.6994 | 0.6145 | 0.7456 | 0.0332 | 4.05 | 21.27 |

![Phase 1 Quantitative Dice, MAE, and Solve Time Comparison](figures/2_electrode_benchmark_dice_comparison.png)

![Phase 1 Winning Configurations Orthogonal Cross-Sections](figures/3_winning_reconstructions_cross_sections.png)

### 3.2 Phase 1 Key Observations
- **Interleaving unlocks in-plane resolution**: Cycling boards within each ring (`4x16 Interleaved`) lifted $\text{Dice}_{\text{vol}}$ from `0.6225` to `0.6617` and raised CNR from `4.94` to `5.86`.
- **Helical & multi-layer coverage dominates**: `Quad Helix (Inter-Helix Adjacent)` achieved `0.7646` (`+14.2` percentage points over `4x16 Standard`), followed by `Double Helix (Cross-Helix Polar)` (`0.7235`) and `Poisson Quasi-Random` (`0.7200`).
- **Channel dilution identified**: Measuring all 64 electrodes on every injection (`3,600–3,904` channels) introduced thousands of distant low-sensitivity channels, inflating $O(M^3)$ Woodbury solve times (`~22 s`) and degrading `4x16 Standard` below earlier 1,344-channel `diagonal` benchmarks.

---

## 4. Phase 2: Meta-Analysis, Dual-Dice Discrepancy & Filtered Combinations (26 Runs)

### 4.1 Why Planar 4x16 Rings Suffer Longitudinal Dead Zones
In `4x16 Standard` and `4x16 Interleaved`, all 64 electrodes are packed into just **4 discrete transverse planes** ($z = 5.05, 8.37, 11.68, 15.00\text{ cm}$):
- **Wide inter-ring axial gaps** ($\Delta z = 3.32\text{ cm}$ between rings) and **unsampled proximal/distal margins** ($z \in [0, 5.05]\text{ cm}$ and $[15.00, 20.00]\text{ cm}$) leave large portions of the $2\text{–}18\text{ cm}$ bone shafts far from any current injection point.
- Because EIT sensitivity $\mathcal{S} = -\nabla u \cdot \nabla v$ decays roughly as $1/r^4$ away from active contacts, reconstructed bone contrast peaks sharply at the four ring heights and washes out across the inter-ring and end gaps—clearly visible as horizontal banding and tapered end fading in the coronal ($X\text{–}Z$) slices of `4x16 Standard` and `4x16 Interleaved` (Figures 3 and 30).

### 4.2 Unweighted Element Count ($\text{Dice}_{\text{count}}$) vs Volume-Weighted ($\text{Dice}_{\text{vol}}$) Analysis
Earlier benchmarks on 3-tier refined meshes reported `Dice > 0.80` for `4x16 Standard Diagonal` because segmentation overlap was evaluated by **counting mesh tetrahedra** ($\text{Dice}_{\text{count}}$). Computing both metrics simultaneously on the exact same reconstructions ([`results/electrode_study_filtered_summary.csv`](results/electrode_study_filtered_summary.csv)) resolves this discrepancy completely:
- Under **$\text{Dice}_{\text{count}}$**, `4x16 Standard (Diag + Vert Comb)` scores **`0.8524`** (`Diagonal` alone: `0.8473`) and `4x16 Interleaved (In-Ring + Diag)` reaches **`0.8537`**.
- Under **$\text{Dice}_{\text{vol}}$**, those identical reconstructions evaluate to **`0.6789`** and **`0.6769`**—a `~17.5` percentage point gap!
- **Physical explanation**: Progressive Netgen refinement clusters thousands of sub-millimeter tetrahedra inside the $0.80\text{ cm}$ contact spheres around the 4 rings and near cortical boundaries, whereas large interior/inter-ring tetrahedra occupy far more physical volume per element. Element-count Dice rewards high-density clustering near the ring planes, whereas volume-weighted Dice ($\int dV$) exposes the longitudinal dead zones between rings and at the forearm ends.

### 4.3 Meta-Analysis Criteria Applied in Phase 2
To ensure a rigorous, hardware-realistic comparison across all 7 topologies (26 total runs), Phase 2 applied three standardized meta-analysis criteria:
1. **Active-Zone Localized Measurement Filtering**: Eliminate distant zero-sensitivity channels by retaining only adjacent differential pairs on the active excitation rings (`4x16`, `8x8`), within a localized axial window $|z - z_{\text{mid}}| \le 2.8\text{–}3.8\text{ cm}$ (`16x4`, `Double Helix`, `Quad Helix`), or among the 24 nearest neighbors (`Poisson Quasi-Random`).
2. **Complementary Multi-Pattern Combinations**: Concatenate orthogonal drive modes ($[\mathbf{J}_1; \mathbf{J}_2]$ and $[\Delta\mathbf{v}_1; \Delta\mathbf{v}_2]$) to combine high-CNR local boundary trajectories with deep trans-core polar/diagonal paths.
3. **Dual-Metric & Efficiency Evaluation**: Rank primarily on physical $\text{Dice}_{\text{vol}}$ while tracking $\text{Dice}_{\text{count}}$, normalized MAE, CNR, and dual Woodbury solve time.

### 4.4 Phase 2 Dual-Metric Leaderboard (26 Runs)

| Configuration | Evaluated Pattern / Combination | Channels ($M$) | $\text{Dice}_{\text{vol}}$ (Total) | $\text{Dice}_{\text{vol}}$ (Radius) | $\text{Dice}_{\text{vol}}$ (Ulna) | $\text{Dice}_{\text{count}}$ (Total) | $\text{Dice}_{\text{count}}$ (Radius) | $\text{Dice}_{\text{count}}$ (Ulna) | MAE (Norm) | CNR | Solve Time [s] |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **4x16 Standard Planar** | Diagonal (Active 2-Ring Filtered) | 1,344 | 0.6774 | 0.6556 | 0.6889 | **0.8473** | 0.7968 | 0.8578 | 0.3318 | 8.50 | 8.77 |
| | Vertical (Active 2-Ring Filtered) | 1,344 | 0.5702 | 0.5960 | 0.5581 | 0.7946 | 0.7368 | 0.8065 | 0.3583 | 6.78 | 9.22 |
| | **Combination: Diagonal + Vertical** | 2,688 | **0.6789** | 0.6570 | 0.6904 | **0.8524** | 0.7957 | **0.8642** | 0.3324 | 8.70 | 32.64 |
| **4x16 Interleaved Boards** | In-Ring Adjacent (Active Filtered) | 832 | 0.6184 | 0.6254 | 0.6177 | 0.7757 | 0.7917 | 0.7721 | 0.4281 | 7.00 | 3.94 |
| | Diagonal Cross-Ring | 1,344 | 0.6774 | 0.6556 | 0.6889 | 0.8473 | 0.7968 | 0.8578 | 0.3318 | 8.50 | 8.80 |
| | **Combination: In-Ring + Diagonal** | 2,176 | 0.6769 | 0.6642 | 0.6898 | **0.8537** | **0.8248** | 0.8604 | 0.3340 | **8.87** | 22.09 |
| **8x8 Staggered Rings** | In-Ring Adjacent | 320 | 0.6926 | 0.6821 | 0.6944 | 0.7389 | 0.6899 | 0.7464 | 0.3565 | 4.46 | **1.04** |
| | **Staggered Diagonal** | 672 | **0.7815** | **0.7563** | 0.7923 | **0.8225** | 0.7976 | 0.8267 | 0.2552 | 6.69 | **3.19** |
| | Combination: In-Ring + Staggered | 992 | 0.7633 | 0.7399 | 0.7729 | 0.8103 | 0.7629 | 0.8187 | 0.2749 | 6.25 | 6.24 |
| **16x4 Dense Vertical** | Spiral Track Longitudinal | 1,224 | 0.7248 | 0.6353 | 0.7747 | 0.7803 | 0.6776 | 0.7987 | 0.2697 | 5.18 | 8.80 |
| | Vertical Dense Longitudinal | 1,224 | 0.7313 | 0.6539 | 0.7740 | 0.7746 | 0.6443 | 0.7993 | 0.2547 | 5.63 | 8.88 |
| | **Combination: Spiral + Vertical** | 2,448 | **0.7321** | 0.6352 | 0.7866 | 0.7755 | 0.6379 | 0.8027 | 0.2691 | 5.37 | 24.52 |
| **Double Helix** | Cross-Helix Polar | 880 | 0.7596 | 0.6985 | 0.7921 | 0.8270 | 0.6971 | 0.8472 | 0.2851 | 6.80 | 4.18 |
| | Along-Helix Adjacent | 1,820 | 0.6992 | 0.6751 | 0.7085 | 0.8191 | 0.7452 | 0.8305 | 0.3024 | 6.18 | 15.38 |
| | Cross-Helix Diagonal Pitch | 892 | 0.7776 | 0.7438 | 0.7918 | 0.8280 | 0.7328 | 0.8425 | 0.3080 | 6.84 | 4.39 |
| | Combination: Polar + Along-Helix | 2,700 | 0.7593 | 0.7299 | 0.7721 | 0.8319 | 0.7589 | 0.8430 | 0.2944 | 6.24 | 30.39 |
| | **Combination: Polar + Diagonal Pitch** | 1,772 | **0.7820** | 0.7384 | 0.8028 | **0.8334** | 0.7614 | 0.8442 | 0.2928 | 6.72 | 17.56 |
| **Quad Helix** | **Inter-Helix Adjacent** | 1,856 | **0.7788** | 0.7134 | **0.8130** | **0.8012** | 0.7373 | 0.8120 | 0.2426 | 6.04 | 18.37 |
| | Inter-Helix Polar | 928 | 0.7217 | 0.6554 | 0.7551 | 0.7835 | 0.6718 | 0.8011 | **0.2300** | 5.79 | 5.10 |
| | Diagonal Spiral Pitch | 1,608 | 0.7116 | 0.5968 | 0.7682 | 0.7928 | 0.6239 | 0.8185 | 0.3242 | 4.76 | 13.94 |
| | Combination: Adjacent + Polar | 2,784 | 0.7779 | 0.7183 | 0.8086 | 0.7985 | 0.7313 | 0.8099 | 0.2422 | 5.96 | 38.68 |
| | Combination: Adjacent + Diagonal Pitch | 3,464 | 0.7366 | 0.6510 | 0.7802 | 0.7950 | 0.6884 | 0.8123 | 0.3245 | 4.87 | 51.28 |
| | Combination: Triple Quad (Adj + Polar + Pitch) | 4,392 | 0.7443 | 0.6729 | 0.7821 | 0.7961 | 0.6958 | 0.8123 | 0.3169 | 4.90 | 98.53 |
| **Poisson Quasi-Random** | Nearest Cross-Board Pairs | 1,536 | 0.7068 | 0.6765 | 0.7222 | 0.7769 | 0.6699 | 0.7931 | 0.3079 | 5.09 | 12.89 |
| | **Delaunay Surface Adjacent** | 1,536 | **0.7277** | 0.6582 | 0.7639 | 0.7102 | 0.4913 | 0.7382 | 0.4260 | 4.10 | 10.86 |
| | Combination: Nearest + Delaunay | 3,072 | 0.7264 | 0.6481 | 0.7702 | **0.7878** | 0.6377 | 0.8114 | 0.2635 | 4.84 | 35.53 |

![Phase 2 Dual-Dice Metric Comparison Leaderboard](figures/29_dual_dice_metric_leaderboard.png)

![Phase 2 Winning Configurations & Combinations Orthogonal Slices](figures/30_winning_combinations_cross_sections.png)

### 4.5 Phase 2 Key Takeaways
1. **Volumetric Leaders**: `Double Helix (Polar + Diagonal Pitch)` led overall at **`0.7820` $\text{Dice}_{\text{vol}}$** (`0.8334` $\text{Dice}_{\text{count}}$), closely followed by **`8x8 Staggered Rings (Staggered Diagonal)`** at **`0.7815` $\text{Dice}_{\text{vol}}$** (`0.8225` $\text{Dice}_{\text{count}}$) in just **`3.19 s`** (`672` channels) and `Quad Helix (Inter-Helix Adjacent)` at **`0.7788` $\text{Dice}_{\text{vol}}$**.
2. **Active Filtering Eliminates Noise & Speeds Solves**: Pruning `8x8 Staggered` from `3,840` global channels to `672` active-ring channels jumped $\text{Dice}_{\text{vol}}$ from `0.6717` to `0.7815` and reduced solve time from `22.43 s` to `3.19 s` (`7×` faster).
3. **Why 8x8 Staggered & Double Helix Excelled**: Both distribute electrodes over `8` or continuous axial layers (`z ∈ [3, 17]` cm) and enforce diagonal/cross-spiral current injection paths that combine axial shear with cross-sectional core penetration.

---

## 5. Phase 3: Next-Generation Topologies & The `0.8000` Dice Breakthrough (9 Runs)

Combining the Phase 2 insights (8+ axial strata, staggered hexagonal/diagonal connectivity, active-zone filtering, and dual-trajectory combinations), three next-generation topologies were synthesized and benchmarked ([`results/nextgen_study_summary.csv`](results/nextgen_study_summary.csv)):

![3D Geometry and Outward Normals of Next-Generation Topologies](figures/33_nextgen_configurations_3d_geometry.png)

### 5.1 Next-Generation Performance Leaderboard

| Configuration | Pattern / Combination | Channels ($M$) | $\text{Dice}_{\text{vol}}$ (Total) | $\text{Dice}_{\text{vol}}$ (Radius) | $\text{Dice}_{\text{vol}}$ (Ulna) | $\text{Dice}_{\text{count}}$ (Total) | $\text{Dice}_{\text{count}}$ (Radius) | $\text{Dice}_{\text{count}}$ (Ulna) | MAE (Norm) | CNR | Solve Time [s] |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Config 8: Variable-Pitch Helix** | **Mid-Shaft Cross-Polar** | 956 | **0.6988** | 0.6479 | 0.7221 | 0.8053 | 0.6494 | 0.8275 | 0.2930 | 6.15 | 4.86 |
| | Variable Diagonal Pitch | 1,968 | 0.6603 | 0.6204 | 0.6755 | 0.8150 | 0.6955 | 0.8322 | 0.2782 | 5.42 | 21.84 |
| | Combination: Polar + Pitch | 2,924 | 0.6674 | 0.5874 | 0.7007 | 0.8174 | 0.7035 | 0.8339 | 0.2869 | 5.49 | 47.71 |
| **Config 9: HCP 8-Ring Rhombic Lattice** | Rhombic Diagonal Drive | 1,344 | 0.7961 | 0.7722 | 0.8061 | 0.8217 | **0.7611** | 0.8319 | 0.2593 | **6.49** | 8.62 |
| | Diametric Pitch Drive | 672 | 0.7784 | 0.7461 | 0.7919 | **0.8246** | 0.7514 | **0.8363** | **0.2151** | 6.45 | **2.62** |
| | **Combination: Rhombic + Diametric** | 2,016 | **0.8000** | **0.7744** | **0.8109** | 0.8230 | 0.7603 | 0.8338 | 0.2702 | 6.26 | 24.04 |
| **Config 10: Counter Bi-Helix** | Diamond Cross-Node Drive | 1,632 | 0.5969 | 0.4570 | 0.6536 | 0.7245 | 0.6200 | 0.7427 | 0.2734 | 4.38 | 13.54 |
| | Bi-Helical Polar Pitch | 960 | 0.6252 | 0.4941 | 0.6832 | 0.7393 | 0.5741 | 0.7675 | 0.2508 | 4.74 | 4.08 |
| | **Combination: Diamond + Polar** | 2,592 | **0.6647** | 0.5752 | 0.7020 | 0.7540 | 0.6616 | 0.7692 | 0.2446 | 4.63 | 24.67 |

![Dual-Dice Performance Comparison: Next-Gen vs Previous Champions](figures/34_nextgen_dual_dice_leaderboard.png)

![Orthogonal Slices of Next-Generation Winning Reconstructions](figures/35_nextgen_winning_cross_sections.png)

### 5.2 Why the HCP 8-Ring Rhombic Lattice Achieved `0.8000` $\text{Dice}_{\text{vol}}$
1. **Isotropic Triangular Tessellation ($0^\circ, +60^\circ, -60^\circ$)**: By pairing 8 axially uniform rings ($z \in [3.5, 16.5]\text{ cm}$, $\Delta z = 1.86\text{ cm}$) with alternating $\pi/8$ azimuthal stagger and the periodic Latin-square board rule $\text{Board}(r, c) = \bmod((c-1) + 2(r-1), 4) + 1$, every electrode's 6 nearest rhombic neighbors lie on distinct measurement boards.
2. **Synergistic Rhombic + Diametric Excitation (`0.8000` $\text{Dice}_{\text{vol}}$)**:
   - *Rhombic Diagonal Drive* (`1,344` channels) probes along both $+60^\circ$ and $-60^\circ$ oblique lattice vectors across adjacent ring pairs, reaching `0.7961` $\text{Dice}_{\text{vol}}$ on its own (`Radius = 0.7722`, `Ulna = 0.8061`, `CNR = 6.49`).
   - *Diametric Pitch Drive* (`672` channels) injects across opposite azimuthal columns offset by 1 ring ($r \to r+1, c \to c+4$), forcing current directly through the deep interosseous core and Radius/Ulna centers in just `2.62 s` with the lowest normalized error (`MAE = 0.2151`).
   - Combining both (`2,016` channels) delivers balanced coverage of both cortical shells and deep core shafts, breaking the `0.80` physical volume Dice threshold (**`0.8000`**; `Radius = 0.7744`, `Ulna = 0.8109`, $\text{Dice}_{\text{count}} = 0.8230$).
3. **Why Configs 8 and 10 Underperformed**:
   - *Variable-Pitch Helix (Config 8, `0.6988`)*: Compressing 50% of electrodes into $z \in [7, 13]\text{ cm}$ starved the distal and proximal shaft regions ($z < 6$ and $z > 14\text{ cm}$), lowering global volumetric Dice despite crisp mid-shaft resolution.
   - *Counter-Rotating Bi-Helix (Config 10, `0.6647`)*: Opposing helical chiralities created dense local crossing pairs near the surface but lacked consistent axial/diametric sensitivity trajectories through the central forearm core, weakening Radius separation (`0.5752`).

---

## 6. Linked Artifacts & Data Files

### Summary Result CSVs
- [`results/electrode_study_summary.csv`](results/electrode_study_summary.csv) — Phase 1 baseline 7-topology unfiltered benchmark (21 runs).
- [`results/electrode_study_filtered_summary.csv`](results/electrode_study_filtered_summary.csv) — Phase 2 refined 3-tier mesh & active-zone filtered Dual-Dice benchmark (26 runs).
- [`results/nextgen_study_summary.csv`](results/nextgen_study_summary.csv) — Phase 3 next-generation topologies benchmark (9 runs).

### Figures
- [`figures/1_all_electrode_configurations_3d.png`](figures/1_all_electrode_configurations_3d.png) — 3D geometry & board mapping of Configs 1–7.
- [`figures/2_electrode_benchmark_dice_comparison.png`](figures/2_electrode_benchmark_dice_comparison.png) — Phase 1 Dice, MAE, and solve time comparison.
- [`figures/3_winning_reconstructions_cross_sections.png`](figures/3_winning_reconstructions_cross_sections.png) — Phase 1 orthogonal cross-sections vs `Cast Bone.stl`.
- [`figures/29_dual_dice_metric_leaderboard.png`](figures/29_dual_dice_metric_leaderboard.png) — Phase 2 Volume-Weighted vs Count-Based Dice leaderboard.
- [`figures/30_winning_combinations_cross_sections.png`](figures/30_winning_combinations_cross_sections.png) — Phase 2 winning combinations orthogonal slices.
- [`figures/33_nextgen_configurations_3d_geometry.png`](figures/33_nextgen_configurations_3d_geometry.png) — 3D geometry & unit surface normals of Configs 8–10.
- [`figures/34_nextgen_dual_dice_leaderboard.png`](figures/34_nextgen_dual_dice_leaderboard.png) — Phase 3 Next-Gen vs Phase 2 champions Dual-Dice leaderboard.
- [`figures/35_nextgen_winning_cross_sections.png`](figures/35_nextgen_winning_cross_sections.png) — Phase 3 Next-Gen winning cross-sections vs Ground Truth CAD.
