# Track 4 Summary: Boundary Nuisance Decoupling, Elliptical Fitting & Structural Priors

**Session:** `20261124_115523` | **Primary Script:** [`run_track4.m`](run_track4.m) | **Winner:** `11_GN3_db35_TV_Pos` (`10355 Hz`, 3-iteration damped nonlinear Gauss-Newton with boundary-absorbed sensitivity-floored prior, anisotropic IRLS-TV, and asymmetric interior positivity suppression)

---

## 1. Clean Data Conditioning (`5013 Hz` & `10355 Hz` `norm_signed_amp`)

Starting from raw `norm_signed_amp` data (`2,176` channels across `112` stimulations), dropping bad electrodes `e = [26, 30, 41, 42]`, running 3 passes of iterative `3.5 * MAD` residual pruning against gain-calibrated `vh_hom_acq`, and pruning gross non-reciprocal channel outliers (`> max(0.05, 4 * MAD_rec)`):

| Frequency | Raw `corr(vh, vi)` | After BadElec + MAD | After +Reciprocity | Clean `corr(vh, vi)` | Clean `rel_fwd_residual` | Calibrated Gain |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`5013 Hz`** | `0.1594` | `1400` ch | **`1396` ch** | `0.99534` | `0.10719` | `0.04224` |
| **`10355 Hz`** | `0.1634` | `1406` ch | **`1406` ch** | `0.99558` | `0.10596` | `0.04374` |

Across the `1,385` shared clean channels, `corr(dy_5013Hz, dy_10355Hz) = 0.94581`, confirming that the calibrated differential signal reflects genuine physical phantom structure rather than random noise.

---

## 2. Task 2: Elliptical Boundary Compression / Radial Tolerance Check (Study 04)

Volume-conserving radial aspect perturbations `scale_x = 1 + delta`, `scale_y = 1 / (1 + delta)` were evaluated via `fwd_solve` on `fmdl_acq`:

| `delta` | `scale_x` | `scale_y` | `10355 Hz` `corr` | `10355 Hz` `rel_res` | `5013 Hz` `corr` | `5013 Hz` `rel_res` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `-0.04` | `0.9600` | `1.0417` | `0.99497` | `0.11185` | `0.99475` | `0.11276` |
| `-0.02` | `0.9800` | `1.0204` | `0.99543` | `0.10751` | `0.99521` | `0.10851` |
| **`+0.00`** | **`1.0000`** | **`1.0000`** | **`0.99558`** | **`0.10596`** | **`0.99534`** | **`0.10719`** |
| `+0.02` | `1.0200` | `0.9804` | `0.99544` | `0.10721` | `0.99515` | `0.10880` |
| `+0.04` | `1.0400` | `0.9615` | `0.99501` | `0.11109` | `0.99467` | `0.11313` |

Both `10355 Hz` and `5013 Hz` achieve peak correlation and minimum homogeneous residual strictly at `delta = 0.00`, demonstrating that mechanical holder radial compression in this session is `< 0.5%`. Nominal `fmdl_acq` geometry was retained.

---

## 3. Task 1: Boundary Nuisance Shell Absorption (`J_bdry` Decoupling)

Sweeping shell partitions (`db50_de80`: 55.5% elems, `db50`: 46.9%, `db35`: 32.5%, `de45`: 7.7%) and `w_bdry` in `[0.10, 0.20, 0.35, 0.50, 1.00, 2.00]` (full 48-row sweep saved in [`track4_shell_sweep.csv`](track4_shell_sweep.csv)) revealed two key structural insights:

1. **Boundary Absorption vs. Interior Purity:** Setting `w_bdry = 0.20 .. 0.35` lets `bdry_shell` absorb contact-impedance and surface-scratch mismatch (`pos_neg_ratio` improves from `2.28` at `w_bdry=1.0` to `4.85..7.25` for `NOSER db50`, and interior positive overshoot `max_dx` drops from `+0.404` to `+0.058..+0.110 S/m`), while raw `BAR` increases because nuisance energy is parked in the boundary shell. Using a thinner `3.5 mm` (`db35`) or electrode-patch (`de45`) shell controls `BAR` (`1.28..2.61`) while still shielding the interior.
2. **Volume-Consistent Sensitivity Flooring (`Floor0.35`):** Standard `diag(J'J)^0.50` heavily under-regularizes coarse elements outside the electrode rings (`z < 5 cm`, `z > 15 cm`), producing end-cap overshoot (`min = -0.385, max = +0.404 S/m`). Replacing it with `R_floor = vols .* max(s_dens, 0.35 * s_med)^0.50` (where `s_dens = ||J_k|| / vol_k`) balances Z-sensitivity and constrains amplitudes to physical plaster-in-gelatin contrast (`-0.12` to `-0.13 S/m`).

---

## 4. Tasks 3 & 4: Edge-Preserving Anisotropic IRLS-TV, Positivity Penalty & Nonlinear GN

Built a sparse tetrahedral face-neighbor incidence matrix `L_grad` (`289,648` interior edges x `147,548` elements in `0.24 s`) and solved the weighted primal system via `ichol`-preconditioned `pcg` with single-precision Jacobian matvecs, edge-preserving Huber weights (`eps_tv = 0.005`), anisotropic gradient weights (`zcut`: `beta_xy = 1.0, beta_z = 0.30`; `zcyl`: `beta_xy = 0.7, beta_z = 1.10`), an interior asymmetric positive-oscillation penalty (`d_bdry > 0.55 cm`, `dx > 0.001`), and physical conductivity bounds (`sigma in [0.008, 0.300] S/m`). Full table in [`track4_summary.csv`](track4_summary.csv):

| Method | Freq (Hz) | `BAR` | `CNR_int` | `min_dx_int` (S/m) | `max_dx_int` (S/m) | `pos/neg` Ratio | `n_pieces` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `00_baseline_default` (73 Hz, reference) | 73 | `0.586` | `0.67` | `-0.1199` | `+93.1297` | `0.00` | `2` |
| `1_NOSER_10k_default_hp08` | 10355 | `1.142` | `3.28` | `-0.6809` | `+0.8579` | `1.38` | `7` |
| `2_NOSER_10k_tuned` | 10355 | `1.123` | `4.14` | `-0.3848` | `+0.4037` | `2.28` | `6` |
| `3_BdryAbs_NOSER_db50` (`w_bdry=0.25`) | 10355 | `3.290` | `4.17` | `-0.1700` | `+0.1340` | `4.27` | `3` |
| `4_BdryAbs_Floor_db35` (`w_bdry=0.35`) | 10355 | `2.623` | `2.54` | `-0.1344` | `+0.1559` | `2.17` | `4` |
| `5_BdryAbs_TV_zcut_noPos` | 10355 | `2.105` | `2.39` | `-0.1320` | `+0.1772` | `2.05` | `3` |
| `6_BdryAbs_TV_zcyl_Pos` | 10355 | `3.272` | `4.16` | `-0.1320` | `+0.0535` | `7.70` | `5` |
| `7_BdryAbs_db35_TV_Pos` | 10355 | `3.245` | `4.08` | `-0.1320` | `+0.0543` | `7.45` | `5` |
| `8_BdryAbs_db50_TV_Pos` | 10355 | `4.728` | `4.12` | `-0.1267` | `+0.0485` | `7.53` | `4` |
| `9_BdryAbs_de45_TV_Pos` | 10355 | `2.449` | `4.67` | `-0.1320` | `+0.0495` | `8.33` | `5` |
| `10_BdryAbs_db35_TV_Pos_5k` | 5013 | `3.719` | `4.20` | `-0.1195` | `+0.0367` | `9.90` | `5` |
| `11_GN2_db35_TV_Pos` (GN iter 2) | 10355 | `3.867` | `8.49` | `-0.1320` | `+0.0265` | `20.29` | `3` |
| **`11_GN3_db35_TV_Pos` (GN iter 3, Best)** | **10355** | **`4.390`** | **`13.18`** | **`-0.1320`** | **`+0.0165`** | **`30.14`** | **`4`** |

### Nonlinear Gauss-Newton Progression (`11_GN1 -> GN2 -> GN3`)
Damped nonlinear Gauss-Newton updates (`step_size = 0.65`, re-computing `fwd_solve` and `calc_jacobian` at updated conductivities) sharply improved the nonlinear forward voltage match and interior contrast:
- **Iter 1 (linear):** `fwd_rel_res = 0.11372`, `fwd_corr = 0.99504`, `CNR_int = 4.08`, `pos/neg = 7.45`
- **Iter 2 (`GN2`):** `fwd_rel_res = 0.09013`, `fwd_corr = 0.99691`, `CNR_int = 8.49`, `pos/neg = 20.29`
- **Iter 3 (`GN3`):** `fwd_rel_res = 0.08978`, `fwd_corr = 0.99696`, `CNR_int = 13.18`, `pos/neg = 30.14` (`max_dx_int` suppressed to `+0.0165 S/m`)

---

## 5. Task 5: Connected Bone Piece Analysis (`analyze_phantom_recon`)

For the selected best Track 4 reconstruction (`11_GN3_db35_TV_Pos`), `analyze_phantom_recon` (`ThresholdFrac = 0.35`, `MinPieceElems = 25`) detects `n_pieces = 4` low-conductivity interior regions (`min_delta_sigma_int = -0.1320 S/m`, corresponding to `sigma_min = 0.008 S/m` in `0.140 S/m` gelatin):

| Piece | Elements | Volume (`cm^3`) | Centroid `(x, y, z)` (cm) | Z-span `[z_min, z_max]` (cm) | Mean `delta_sigma` (S/m) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| **P1** | `1416` | `16.16` | `(-0.05, +0.07, 13.52)` | `[7.77, 16.71]` | `-0.0695` |
| **P2** | `857` | `14.39` | `(+0.13, -1.31, 5.05)` | `[3.17, 7.94]` | `-0.0665` |
| **P3** | `128` | `0.76` | `(+0.91, +2.82, 4.00)` | `[3.56, 4.52]` | `-0.0539` |
| **P4** | `28` | `0.02` | `(-3.15, +1.73, 5.00)` | `[4.66, 5.30]` | `-0.0633` |

*(Note: in linear `8_BdryAbs_db50_TV_Pos`, the upper-mid complex further separates cleanly into three major fragments: `16.66 cm^3` at `z=[11.67, 16.78]`, `13.68 cm^3` at `z=[3.64, 8.42]`, and `2.62 cm^3` at `(-1.38, -1.83, 9.89)`, `z=[7.77, 12.16]`.)*

---

## 6. Generated Deliverables

- [`run_track4.m`](run_track4.m) — Complete reproducible Track 4 MATLAB pipeline
- [`best_track4.mat`](best_track4.mat) — Saved best image (`imgr_best`), metrics, geometry sweep, shell sweep, and GN history
- [`track4_summary.csv`](track4_summary.csv) & [`track4_shell_sweep.csv`](track4_shell_sweep.csv) — Quantitative benchmark tables
- [`track4_priors_comparison.png`](track4_priors_comparison.png) — Side-by-side coronal XZ slices (`Y = -0.5, 0, +0.5 cm`) comparing NOSER vs. Boundary-Absorbed vs. Best Track 4 (`GN3`) + 3D Connected Piece Map
- [`best_figures/`](best_figures/) — Six standard measurement reconstruction figures rendered via `render_measurement_recon_figures`:
  - [`track4_best_3d_bones.png`](best_figures/track4_best_3d_bones.png)
  - [`track4_best_cross_sections.png`](best_figures/track4_best_cross_sections.png)
  - [`track4_best_abs_sigma_eps_coronal_xz.png`](best_figures/track4_best_abs_sigma_eps_coronal_xz.png)
  - [`track4_best_abs_sigma_eps_axial_xy.png`](best_figures/track4_best_abs_sigma_eps_axial_xy.png)
  - [`track4_best_abs_sigma_eps_5levels_xy.png`](best_figures/track4_best_abs_sigma_eps_5levels_xy.png)
  - [`track4_best_voltages.png`](best_figures/track4_best_voltages.png)
