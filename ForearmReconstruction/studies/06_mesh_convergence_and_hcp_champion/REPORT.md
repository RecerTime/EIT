# Study 06: Mesh Convergence, Computational Scaling & Champion HCP 3D Reconstruction

## Executive Summary

Following the electrode placement benchmarks in [Study 05](../05_electrode_placement_benchmarks/REPORT.md), two systematic **9-tier finite element mesh convergence studies** were conducted to establish numerical discretization independence, quantify the necessity of progressive near-electrode shelling, benchmark computational scaling, and validate full 3D anatomical fidelity on the winning architectures:

1. **Convergence Sweep A — Uniform Double Helix** (`Combination: Polar + Diagonal Pitch`, 1,772 channels): Confirmed asymptotic convergence of volume-weighted Dice ($\text{Dice}_{\text{vol}} = 0.7820$ at `G3` vs $0.7854$ at `G5`, $+0.4\%$ delta), while proving that omitting electrode refinement (`E0`) degrades $\text{Dice}_{\text{vol}}$ by $6.75$ percentage points ($0.7820 \to 0.7146$) and halves CNR ($6.72 \to 3.24$).
2. **Convergence Sweep B — Champion HCP 8-Ring Rhombic Lattice** (`Combination: Rhombic Diagonal + Diametric Pitch`, 2,016 channels): Confirmed stable volumetric convergence above $0.794\text{–}0.802$ across all global mesh tiers (`G1–G5`), validating the **179,228-element `G3_Standard_h085` mesh** as the optimal engineering operating point (**$\text{Dice}_{\text{vol}} = 0.8000$**, $\text{Dice}_{\text{count}} = 0.8230$, $21.85\text{ s}$ dual Woodbury solve, $25.98\text{ s}$ Jacobian).
3. **3D Volumetric Localization & Pure Physical Coronal Imaging**: On the champion `HCP G3` model, 3D volumetric bone isosurfaces achieve **sub-millimeter transverse centroid localization accuracy (`0.6 mm` Ulna error, `0.6 mm` Radius error)**—well under the $2\text{ mm}$ benchmark target—while unmasked coronal ($\Delta\sigma + \sigma_{\text{flesh}}$) planes cleanly recover both cortical shafts ($\sigma \le 0.045\text{ S/m}$) separated by an intact conductive interosseous corridor.

---

## 1. Two-Dimensional Discretization Sweep Architecture

Both studies evaluated **9 FEM discretizations** on the $20\text{ cm}$ tapered elliptical-cone forearm ($a(z) = 5.00 - 0.10z$, $b(z) = 4.25 - 0.10z\text{ cm}$) with ray-cast [`Cast Bone.stl`](../../../Phantom/Cast%20Bone.stl) Radius and Ulna targets ($\sigma_{\text{flesh}} = 0.120\text{ S/m}$, $\sigma_{\text{bone}} = 0.010\text{ S/m}$), CEM contacts ($r_{\text{elec}} = 0.40\text{ cm}$, $z_c = 0.01\ \Omega\cdot\text{cm}^2$), and Dual Woodbury NOSER inversion (`hp = 0.08`, `noser_exponent = 0.50`):

- **Sweep 1 — Global Background Mesh Size ($h_{\max}$)**: Varies $h_{\max} \in \{1.20, 0.95, 0.85, 0.65, 0.50\}\text{ cm}$ with fixed 3-tier progressive concentric Netgen `MSZSPHERE` shells around all 64 electrodes:
  - Tier 1 (Contact zone): $r_1 = 0.80\text{ cm},\ h_1 = 0.15\text{ cm}$
  - Tier 2 (Near-field): $r_2 = 1.20\text{ cm},\ h_2 = 0.25\text{ cm}$
  - Tier 3 (Halo transition): $r_3 = 2.00\text{ cm},\ h_3 = 0.50\text{ cm}$
- **Sweep 2 — Localized Electrode Refinement Tiers ($h_{\text{elec}}$)**: Fixes global $h_{\max} = 0.85\text{ cm}$ and varies near-contact refinement from completely uniform (`E0`, no `MSZSPHERE` shells) through `E1` ($[0.60, 0.35]$), `E2` ($[0.80, 0.22; 1.50, 0.40]$), baseline `G3` ($h_{\text{elec}} = 0.15\text{ cm}$), up to ultra-dense `E4` ($[0.50, 0.08; 1.00, 0.15; 1.80, 0.35]$ for Double Helix; $[0.60, 0.11; 1.10, 0.20; 1.80, 0.40]$ for HCP).

> [!NOTE]
> In both convergence tables, **MAE** is evaluated on $[0, 1]$ range-normalized conductivity fields ($\text{mean}(|\tilde{\sigma}_{\text{rec}} - \tilde{\sigma}_{\text{gt}}|)$), matching Study 05 Phases 2–3. Where a mesh already existed in `mesh_cache/`, `Mesh_Gen_s` reflects cache load time ($\approx 0.04\text{–}0.13\text{ s}$) rather than fresh Netgen synthesis ($31.7\text{–}90.3\text{ s}$).

---

## 2. Sweep A: Double Helix Mesh Convergence Study (1,772 Channels)

Using `config_double_helix.csv` and `pattern_c5_comb_polar_pitch.csv` (`Polar + Diagonal Pitch`, 1,772 channels), all 9 mesh tiers were generated and solved ([`results/mesh_study_summary.csv`](results/mesh_study_summary.csv)):

| Tag | Category | $h_{\max}$ [cm] | $h_{\text{elec}}$ [cm] | Nodes | Tetrahedra | $\text{Dice}_{\text{vol}}$ (Total) | $\text{Dice}_{\text{vol}}$ (Radius) | $\text{Dice}_{\text{vol}}$ (Ulna) | $\text{Dice}_{\text{count}}$ (Total) | MAE (Norm) | CNR | Mesh Gen [s] | Jacobian [s] | Solve Time [s] |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`E0_NoRefinement`** | Electrode Sweep | 0.85 | 0.85 | 1,334 | 5,743 | 0.7146 | 0.6539 | 0.7424 | 0.7024 | 0.3848 | 3.24 | 1.58 | **0.49** | **0.89** |
| **`E1_SingleTier`** | Electrode Sweep | 0.85 | 0.35 | 3,018 | 13,663 | 0.7492 | 0.7286 | 0.7570 | 0.7883 | 0.3048 | 4.85 | 3.08 | 0.71 | 1.65 |
| **`E2_TwoTier`** | Electrode Sweep | 0.85 | 0.22 | 13,937 | 70,908 | 0.7698 | 0.7316 | 0.7884 | 0.8275 | 0.3021 | 6.13 | 12.82 | 3.35 | 7.00 |
| **`G1_Coarse_h120`** | Global Sweep | 1.20 | 0.15 | 31,369 | 166,592 | 0.7763 | 0.7421 | 0.7929 | 0.8381 | 0.2942 | 6.90 | 0.05* | 8.25 | 16.50 |
| **`G2_MedCoarse_h095`** | Global Sweep | 0.95 | 0.15 | 31,583 | 167,648 | 0.7762 | 0.7153 | **0.8072** | **0.8420** | 0.2942 | 6.92 | 32.79 | 8.50 | 17.89 |
| **`G3_Standard_h085`** | Baseline Ref | 0.85 | 0.15 | 31,770 | 168,619 | **0.7820** | 0.7384 | 0.8028 | 0.8334 | 0.2928 | 6.72 | 0.05* | 8.23 | 17.86 |
| **`G4_Fine_h065`** | Global Sweep | 0.65 | 0.15 | 32,407 | 172,009 | 0.7783 | 0.7433 | 0.7949 | 0.8275 | **0.2885** | 6.53 | 31.75 | 8.12 | 16.87 |
| **`G5_UltraFine_h050`** | Global Sweep | 0.50 | 0.15 | 35,134 | 186,974 | **0.7854** | **0.7488** | 0.8033 | 0.8100 | 0.3062 | 5.91 | 34.62 | 8.74 | 18.18 |
| **`E4_UltraRefined`** | Electrode Sweep | 0.85 | 0.08 | 93,695 | 514,901 | 0.7741 | 0.7250 | 0.7979 | 0.7881 | 0.2906 | **6.93** | 90.27 | 73.31 | 46.66 |

*\* `G1_Coarse_h120` and `G3_Standard_h085` loaded cached `.mat` meshes (`~0.05 s`); fresh Netgen synthesis for 3-tier ~168k–187k meshes takes `31.8–34.6 s`.*

![Double Helix Mesh Convergence & Electrode Refinement Analysis](figures/31_mesh_convergence_study.png)

![Double Helix Reconstructed Slices Across Mesh Refinements](figures/32_mesh_refinement_reconstruction_slices.png)

### 2.1 Double Helix Convergence Insights
1. **Electrode Contact Refinement Is Non-Negotiable**: Removing electrode shelling (`E0`, $5,743$ elements) leaves near-contact current singularities unresolved, cutting CNR in half ($6.72 \to 3.24$), increasing normalized MAE by $+31\%$ ($0.2928 \to 0.3848$), and dropping $\text{Dice}_{\text{vol}}$ to `0.7146` (visible as severe boundary distortion in Figure 32, Row 2).
2. **Global Discretization Plateau**: From `G1` ($166.6\text{k}$ elements) to `G5` ($187.0\text{k}$ elements), $\text{Dice}_{\text{vol}}$ remains tightly converged between `0.7762` and `0.7854`, proving that global bulk resolution beyond $h_{\max} = 0.85\text{ cm}$ yields $< 0.5\%$ gain.
3. **Ultra-Dense `E4` Diminishing Returns**: Pushing $h_{\text{elec}} = 0.08\text{ cm}$ swells the mesh to `514,901` elements (`90.27 s` mesh gen, `73.31 s` Jacobian, `46.66 s` solve = `210.2 s` total) with lower volumetric Dice (`0.7741`) than `G3` (`0.7820`).

---

## 3. Sweep B: Champion HCP 8-Ring Rhombic Lattice Mesh Convergence (2,016 Channels)

Applying the same 9-tier sweep to the Study 05 champion **`config_hcp_rhombic_lattice.csv`** with **`pattern_c9_comb_diag_diam.csv`** (`Rhombic Diagonal + Diametric Pitch`, 2,016 channels) produced the complete convergence matrix in [`results/hcp_mesh_study_summary.csv`](results/hcp_mesh_study_summary.csv):

| Tag | Category | $h_{\max}$ [cm] | $h_{\text{elec}}$ [cm] | Nodes | Tetrahedra | $\text{Dice}_{\text{vol}}$ (Total) | $\text{Dice}_{\text{vol}}$ (Radius) | $\text{Dice}_{\text{vol}}$ (Ulna) | $\text{Dice}_{\text{count}}$ (Total) | MAE (Norm) | CNR | Mesh Gen [s] | Fwd Solve [s] | Jacobian [s] | Solve Time [s] |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`E0_NoRefinement`** | Electrode Sweep | 0.85 | 0.85 | 1,334 | 5,743 | 0.7811 | 0.7273 | 0.8067 | 0.7788 | 0.3545 | 3.84 | 0.13* | **0.76** | **1.32** | **1.12** |
| **`E1_SingleTier`** | Electrode Sweep | 0.85 | 0.35 | 3,135 | 14,229 | 0.7725 | 0.7398 | 0.7888 | 0.8007 | **0.2589** | 4.97 | 0.04* | **0.72** | 2.15 | 2.03 |
| **`E2_TwoTier`** | Electrode Sweep | 0.85 | 0.22 | 14,211 | 72,243 | 0.7870 | 0.7504 | 0.8048 | 0.8203 | 0.2662 | 5.81 | 0.05* | 1.15 | 9.65 | 9.18 |
| **`G1_Coarse_h120`** | Global Sweep | 1.20 | 0.15 | 33,730 | 179,339 | **0.8024** | 0.7715 | **0.8171** | **0.8270** | **0.2570** | 6.36 | 0.07* | 2.95 | 25.58 | 21.78 |
| **`G2_MedCoarse_h095`** | Global Sweep | 0.95 | 0.15 | 33,487 | 177,853 | 0.7987 | 0.7673 | 0.8127 | 0.8255 | 0.2873 | **6.38** | 0.08* | 2.30 | 54.25 | 23.49 |
| **`G3_Standard_h085`** | Baseline Ref | 0.85 | 0.15 | 33,684 | **179,228** | **0.8000** | **0.7744** | 0.8109 | 0.8230 | 0.2702 | 6.26 | 0.07* | 2.42 | 25.98 | 21.85 |
| **`G4_Fine_h065`** | Global Sweep | 0.65 | 0.15 | 34,476 | 183,357 | 0.7945 | 0.7493 | 0.8168 | 0.8220 | 0.2640 | 6.18 | 0.07* | 2.33 | 27.54 | 22.38 |
| **`G5_UltraFine_h050`** | Global Sweep | 0.50 | 0.15 | 36,913 | 196,540 | 0.7989 | 0.7698 | 0.8122 | 0.8198 | 0.2665 | 5.76 | 0.08* | 2.52 | 58.12 | 25.89 |
| **`E4_UltraRefined`** | Electrode Sweep | 0.85 | 0.11 | 55,603 | 298,389 | 0.7913 | **0.7749** | 0.7974 | 0.7979 | 0.2681 | 6.14 | 65.00 | 2.96 | 632.32 | 36.75 |

*\* `G1–G5` and `E0–E2` loaded pre-cached meshes (`0.04–0.13 s`); `E4_UltraRefined` (`h_elec = 0.11 cm`, labeled `E4 (0.08cm)` on Figure 36B x-axis) was generated fresh in `65.00 s`.*

![HCP Rhombic Lattice Mesh Convergence Study](figures/36_hcp_mesh_convergence_study.png)

### 3.1 Computational Scaling & Why `179k`-Element `G3` Is the Optimal Operating Point
1. **Superior Geometric Resilience**: Even on a coarse uniform mesh (`E0`, $5,743$ elements), the HCP rhombic geometry scores `0.7811` $\text{Dice}_{\text{vol}}$ (`+6.65` points over Double Helix `E0`), though `CNR` falls to `3.84` and normalized `MAE` jumps $+31\%$ to `0.3545`. Adding 3-tier shells restores `CNR` to **`6.26`** and lifts $\text{Dice}_{\text{count}}$ from `0.7788` to **`0.8230`**.
2. **Asymptotic Plateau Across `G1–G5`**: Because 64 electrode contact spheres dominate the tetrahedral budget (`177.9k–196.5k` elements), $\text{Dice}_{\text{vol}}$ stabilizes across a narrow band (`0.7945` to `0.8024`). **`G3_Standard_h085` (`179,228` elements, `33,684` nodes)** captures **$99.7\%$** of peak global accuracy (`0.8000` vs `0.8024` on `G1`) with balanced Radius (`0.7744`) and Ulna (`0.8109`) fidelity.
3. **Jacobian Bottleneck on Ultra-Dense `E4`**: Increasing contact refinement to $h_{\text{elec}} = 0.11\text{ cm}$ (`298,389` elements) increases Jacobian assembly **$24.3\times$** (`25.98 s` $\to$ **`632.32 s`** / ~10.5 min) and dual solve by $+68\%$ (`21.85 s` $\to$ `36.75 s`) while slightly lowering total $\text{Dice}_{\text{vol}}$ (`0.7913`). Thus, **`G3_Standard_h085` (`~179k` elements)** is definitively confirmed as the optimal production standard.
4. **HCP Dominates Double Helix Across Every Discretization**: Across all 9 mesh tiers, HCP outperforms Double Helix in $\text{Dice}_{\text{vol}}$ (`0.7725–0.8024` vs `0.7146–0.7854`), proving that the `0.80` performance gain comes from superior spatial sampling rather than mesh artifacts.

---

## 4. Champion HCP `G3` 3D Volumetric Localization & Pure Coronal Imaging

### 4.1 3D Volumetric Bone Reconstruction & Sub-2 mm Localization (`Figure 37`)
Rendering the 3D anomaly isosurface ($0.25 \times \max(V_{\text{anom}})$) of the champion `HCP G3` reconstruction (`179,228` elements, `2,016` channels) directly against [`Cast Bone.stl`](../../../Phantom/Cast%20Bone.stl) confirms high anatomical fidelity across all viewing planes:

![3D Volumetric Bone Reconstruction (HCP 8-Ring Rhombic Lattice)](figures/37_hcp_3d_volumetric_bone_reconstruction.png)

- **Oblique 3D Perspective**: Both the Radius and Ulna shafts are continuously reconstructed from $z = 2\text{ cm}$ to $18\text{ cm}$ with zero central bridging artifacts.
- **Coronal ($X\text{–}Z$) Taper Fidelity**: The reconstructed shafts follow the anatomical taper and curvature of the CAD bones smoothly across all 8 electrode ring levels ($z \in [3.5, 16.5]\text{ cm}$).
- **Transverse Centroid Alignment (Sub-2 mm Error)**: As computed and annotated in Figure 37 (`run_hcp_mesh_study.m`), transverse ($X\text{–}Y$) centroid localization error is **`0.6 mm` for the Ulna** and **`0.6 mm` for the Radius**—achieving **sub-millimeter spatial accuracy** (well inside the $< 2\text{ mm}$ target) with `Dice_vol = 0.8000` (`Radius = 0.7744`, `Ulna = 0.8109`), `Dice_count = 0.8230`, `MAE = 0.2702`, `CNR = 6.26`, and `Dual Solve = 21.855 s`.

### 4.2 Pure Reconstructed Absolute Conductivity Coronal Slices (`Figure 38`)
To verify unassisted visual interpretability without ground-truth bone masks or CAD boundary overlays, absolute conductivity $\sigma_{\text{recon}}(X, Z) = \sigma_{\text{flesh}} + \Delta\sigma(X, Z)$ ($\sigma_{\text{flesh}} = 0.120\text{ S/m}$) was interpolated across 6 coronal planes from posterior ($Y = -1.20\text{ cm}$) to anterior ($Y = +1.20\text{ cm}$) on a unified $[0.035, 0.125]\text{ S/m}$ color scale:

![Pure Reconstructed Absolute Conductivity Slices (HCP Rhombic Lattice)](figures/38_hcp_pure_absolute_conductivity_slices.png)

- **Zero Synthetic Masking**: Both longitudinal bone channels emerge directly from the inverted voltage measurements without contours or thresholding.
- **Physical Conductivity Contrast**: Bone cores cleanly drop to $\sigma_{\text{recon}} \le 0.035\text{–}0.045\text{ S/m}$ against the flat $\approx 0.11\text{–}0.12\text{ S/m}$ surrounding soft-tissue background.
- **Intact Interosseous Corridor**: Across the central coronal slices ($Y = -0.24\text{ to }+0.72\text{ cm}$), the narrow interosseous corridor ($X \approx 0\text{ cm}$) remains conductive ($\approx 0.08\text{–}0.12\text{ S/m}$), confirming clean decoupling between the Radius and Ulna along the entire forearm length.

---

## 5. Linked Artifacts & Data Files

### Summary Result CSVs
- [`results/mesh_study_summary.csv`](results/mesh_study_summary.csv) — Double Helix 9-tier mesh convergence and scaling metrics.
- [`results/hcp_mesh_study_summary.csv`](results/hcp_mesh_study_summary.csv) — Champion HCP 8-Ring Rhombic Lattice 9-tier mesh convergence, forward/Jacobian/solve scaling metrics.

### Figures
- [`figures/31_mesh_convergence_study.png`](figures/31_mesh_convergence_study.png) — Double Helix 6-panel convergence & computational scaling plot.
- [`figures/32_mesh_refinement_reconstruction_slices.png`](figures/32_mesh_refinement_reconstruction_slices.png) — Double Helix cross-sections across `E0`, `E1`, `G3`, `G5`, and `E4`.
- [`figures/36_hcp_mesh_convergence_study.png`](figures/36_hcp_mesh_convergence_study.png) — HCP Rhombic Lattice 6-panel convergence & scaling plot.
- [`figures/37_hcp_3d_volumetric_bone_reconstruction.png`](figures/37_hcp_3d_volumetric_bone_reconstruction.png) — HCP `G3` 3D volumetric isosurfaces, coronal projection, and `0.6 mm` transverse centroid alignment.
- [`figures/38_hcp_pure_absolute_conductivity_slices.png`](figures/38_hcp_pure_absolute_conductivity_slices.png) — HCP `G3` unmasked pure absolute conductivity slices across $Y \in [-1.20, +1.20]\text{ cm}$.
