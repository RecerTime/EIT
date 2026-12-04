# Hardware Measurement Session `20261124_115523`

This directory stores the hardware-session metadata, electrode mapping, acquisition pattern, optimization experiments, and reconstructed visualizations for physical forearm-phantom measurement run `20261124_115523` (raw multi-frequency measurement CSV located in [`../../Measurement Data/20261124_115523/data.csv`](../../../Measurement%20Data/20261124_115523/data.csv)).

---

## 1. Phantom & Acquisition Context

- **Physical Phantom:** Homogeneous saline-gelatin cylinder ($\sigma_{\text{gel}} \approx 0.140\text{ S/m}$) containing **2 cylindrical plaster bone analogs** (radius and ulna analogs) that fractured during curing into **2–4 pieces each**, accompanied by lower surface/contact quality and inter-electrode contact impedance variance.
- **Electrode Configuration ([`config_4x16_acquired_mapping.csv`](config_4x16_acquired_mapping.csv)):** 64 electrodes arranged in a `4 × 16` planar ring geometry across four Z-levels (`z = 5.0497, 8.3665, 11.6832, 15 cm`) and four acquisition boards (`B1 = 16, B2 = 16, B3 = 16, B4 = 16`). Electrode IDs are grouped in 8-electrode blocks descending across rings (`1–8` at `15 cm`, `9–16` at `11.6832 cm`, `17–24` at `8.3665 cm`, `25–32` at `5.0497 cm`, followed by `33–64` on the opposite half-rings).
- **Forward FEM Discretization:** `27,869` nodes / `147,548` tetrahedral elements (`shared_acq_forward.mat` / `build_placement_mesh`).
- **Stimulation & Measurement Schedule ([`pattern_acquired.csv`](pattern_acquired.csv)):** **2,176 measurement rows** across **112 stimulation events** (`stim_id` `1`–`112`, `13`–`28` differential pairs per stimulation), recorded at four frequencies: **`73, 207, 5013, 10355 Hz`**.

---

## 2. Root-Cause Diagnosis: Why the Default Baseline (`00_baseline_default`) Failed

Running the original default pipeline (`00_baseline_default`, corresponding to `run_csv_reconstruction.m` defaults) produced a severely corrupted volume with `corr_vh_vi = 0.0680`, `rel_fwd_residual = 14.7722` (`1477.2%`), `BAR = 0.586`, `CNR_int = 0.67`, `min_dx_int = -0.1199 S/m`, and extreme positive overshoot `max_dx_int = +93.1297 S/m` (`E-/E+ = 3.66e-5`). Five coupled issues caused this failure:

1. **Mismatched Electrode Pinout Mapping:** Default settings loaded `configs/config_4x16_interleaved_renumbered.csv` instead of the true physical hardware mapping [`config_4x16_acquired_mapping.csv`](config_4x16_acquired_mapping.csv). (Even on the aligned mapping at `73 Hz` without pruning, unnormalized `T1_f73_vs_none` yields `corr = +0.0134`, `rel_res = 72.8371`, $\Delta\sigma \in [-488.93, +520.05]\text{ S/m}$.)
2. **73 Hz Non-Integer DFT Leakage & Polarization:** Default `FreqIndex = 1` selected `73 Hz`. Over the `16.384 ms` capture window, `73 Hz` (`~1.20` cycles) and `207 Hz` (`~3.39` cycles) suffer severe spectral leakage, creating a `~30.5 mV` noise floor at `73 Hz` and `~0.67 mV` at `207 Hz` (vs. `~11 µV` at `5013`/`10355 Hz`), compounded by double-layer electrode polarization (`corr(vh, Re) = -0.0040` at `73 Hz`, `+0.1446` at `207 Hz`).
3. **Unnormalized `amp` vs. `amp / ref`:** Using raw `amp` (`signed_amp`) ignored drive-current reference variations (`ref`), whereas normalized in-phase signal `vns = (amp ./ ref) .* cosd(phase_diff)` at `5013 + 10355 Hz` aligns with the FEM forward model (`corr(vns_5k, vns_10k) = 0.999631` without `e=26`).
4. **Faulty Electrodes (`[16 22 26 30 31 41 42 43 50 51]`):** Automated diagnostics at `10355 Hz` isolated two distinct hardware fault classes:
   - **Drive-reference outliers (`drv_med_ref > 2.0 × median(ref)`):** `[16, 26, 30]` (`e=26` at `21.15×` median `ref` with `|vns| ~ 0.50–0.58`, `e=16` at `12.36×`, `e=30` at `2.43×`).
   - **Miswired / polarity-inverted or low-correlation electrodes (`within-elec corr < 0.80`):** `[22, 31, 41, 42, 43, 50, 51]` (e.g., pairs `(42,43) <-> (28,41)` and `(50,51) <-> (36,49)` obey reciprocity with each other yet have the opposite sign of `vh_hom`).
   - Combined with per-channel `3.5 × MAD` residual clipping, pruning leaves **`M = 1043 / 2176`** clean channels on the unified `10355 Hz` mask (`1033` in Track 1).
5. **Uncoupled Surface Contact Variance:** Uncalibrated per-electrode contact impedance mismatch and outer-shell skin artifacts dominate linear unshielded NOSER inversions unless absorbed via per-electrode log-gain calibration (`lg64`) and boundary-shell decoupling (`d_bdry <= 0.35 cm`).

---

## 3. Optimization Progression Across Tracks 1–4 & Combined Synthesis

Four systematic research tracks were executed under [`experiments/`](experiments/) and synthesized into the final combined solver (`C2_T1_lg64_db35_GN3` + Track 2 de-skewed permittivity):

| Stage / Configuration | $M$ | $\text{corr}$ | $\text{rel\_res}$ | `BAR` | $\text{CNR}_{\text{int}}$ | $E_- / E_+$ | $\min\Delta\sigma_{\text{int}}$ (S/m) | $\max\Delta\sigma_{\text{int}}$ (S/m) | Pieces (`0.35*min`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| [`00_baseline_default`](experiments/00_baseline_default/baseline_metrics.mat) (`73 Hz`, old map) | `2176` | `0.0680` | `14.7722` | `0.586` | `0.67` | `3.66e-5` | `-0.1199` | `+93.1297` | `2` |
| [**Track 1 Best**](experiments/track1_robust_real/SUMMARY.md) (`T4_hf_avg_auto_corr_mad35_lg64_p0.35_bw3_hp0.18_irls1`) | `1033` | `0.99715` | `0.0812` | `0.4558` | `4.924` | `7.713` | `-0.1933` | `+0.1080` | `2` (`3` at `0.25`) |
| [**Track 2 Best**](experiments/track2_complex_admittivity/SUMMARY.md) (`hybrid_4ptRe_10kDeskwIm_tikh_hp10`) | `1586` | `0.9886` | `0.155` | `0.41` | `10.27` | `6.87` | `-0.1446` | `+0.0918` | `2` |
| [**Track 3 Best Pure fdEIT**](experiments/track3_fdeit/SUMMARY.md) (`fd34_weighted_bd_hp015`, `5013->10355`) | `1670` | — | — | `0.317` | `3.08` | `1.375` | — | — | `8` |
| [**Track 3 Best Hybrid**](experiments/track3_fdeit/SUMMARY.md) (`hybrid_fd34_softprior_signed_g2`) | `1670` | — | — | `0.311` | `6.39` | `2.948` | — | — | `7` |
| [**Track 4 Best**](experiments/track4_priors_and_geometry/SUMMARY.md) (`11_GN3_db35_TV_Pos`, `10355 Hz`, `GN3`) | `1406` | `0.99696` | `0.08978` | `4.390` | `13.18` | `30.14` | `-0.1320` | `+0.0165` | `4` |
| [**Final Combined Winner**](experiments/05_combined_synthesis/SUMMARY.md) (`C2_T1_lg64_db35_GN3`) | **`1043`** | **`0.99844`** | **`0.06291`** | **`3.923`** | **`12.19`** | **`34.91`** | **`-0.1320`** | **`+0.0150`** | **`4`** |

### Combined Synthesis Candidates ([`combined_summary.csv`](experiments/05_combined_synthesis/combined_summary.csv))

| Candidate | $M$ | $\text{corr}_{\text{NL}}$ | $\text{rel\_res}_{\text{NL}}$ | `BAR` | $\text{CNR}_{\text{int}}$ | $E_- / E_+$ | $\min\Delta\sigma_{\text{int}}$ (S/m) | $\max\Delta\sigma_{\text{int}}$ (S/m) | Pieces |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`C2_T1_lg64_db35_GN3` (Winner)** | **`1043`** | **`0.99844`** | **`0.06291`** | **`3.9227`** | **`12.191`** | **`34.91`** | **`-0.13200`** | **`+0.01502`** | **`4`** |
| `C1_T1_glob_db35_GN3` | `1043` | `0.99808` | `0.06767` | `3.9722` | `12.516` | `26.16` | `-0.13200` | `+0.01932` | `3` |
| `C6_T1_glob_Huber_GN3` | `1043` | `0.99798` | `0.06896` | `3.9830` | `12.159` | `34.96` | `-0.12842` | `+0.01273` | `3` |
| `C5_T1_glob_db35_fd34_GN3` | `1043` | `0.99808` | `0.06761` | `3.9511` | `12.413` | `25.90` | `-0.13200` | `+0.01957` | `3` |
| `C3_T4_glob_db35_GN3` | `1586` | `0.99372` | `0.11768` | `3.7229` | `8.392` | `21.37` | `-0.13200` | `+0.02919` | `7` |
| `C4_T1_glob_db50_Lin` | `1043` | `0.99249` | `0.13304` | `4.0697` | `3.659` | `5.03` | `-0.10701` | `+0.06420` | `3` |

### Key Track Highlights Integrated into the Final Pipeline
- **Track 1 (Robust Real & Calibration):** High-frequency averaging (`5013 + 10355 Hz` `(amp/ref)*cos(phase_diff)`), automated bad-electrode + `3.5 × MAD` pruning (`M = 1043`), and SNR-weighted 64-parameter symmetric per-electrode log-gain calibration (`fit_loggain`, `lam_r = 2.0`), lifting homogeneous model correlation on `m_t1` from `0.99628` (`global`) to `0.99731` (`lg64`) before nonlinear GN.
- **Track 2 (Complex Permittivity De-Skewing):** Subtracting strictly the antisymmetric (`src - meas`) per-electrode phase skew estimated from reciprocal pairs raises `Im(10355 Hz)` reciprocity correlation from **`-0.005` to `+0.670`** on the `m_t1` mask (and `0.124 -> 0.642` at `10355 Hz`, `0.053 -> 0.766` at `5013 Hz` on `m_trim`), enabling paired quadrature permittivity (`delta_eps_r`) visualization alongside conductivity.
- **Track 3 (fdEIT Diagnostics):** Narrow-band `5013 -> 10355 Hz` fdEIT exhibits genuine reciprocal signal (`r = +0.3004` on high-SNR pairs) without any reference scan and boosts linear `Cal10k` `CNR_int` by `+82.6%` (`3.50 -> 6.39`) as a soft prior, though it is neutral when paired with Track 4's nonlinear `TV + Positivity + GN3` (`CNR_int = 12.41` vs `12.52`).
- **Track 4 (Boundary Decoupling, TV & GN3):** Volume-consistent sensitivity-floored NOSER + boundary shell absorption (`d_bdry <= 0.35 cm`, `wb = 0.35`) + anisotropic face-neighbor IRLS-TV (`bxy = 1.0`, `bz = 0.30`) + asymmetric interior positivity penalty (`lpos = 12`) + 3-step damped Gauss-Newton (`GN3`) suppresses positive interior artifacts (`E-/E+ = 34.91`, `max_dx_int = +0.0150 S/m`) and recovers physical plaster-in-gelatin contrast (`min_dx_int = -0.1320 S/m`, i.e. $\sigma_{\min} = 0.008\text{ S/m}$).

---

## 4. Reconstructed 3D Connected Bone Segment Inventory (`C2_T1_lg64_db35_GN3`)

Evaluated by `analyze_phantom_recon` inside the interior ROI (`d_bdry >= 0.6 cm`, `3.0 <= z <= 17.0 cm`) at `ThresholdFrac = 0.35` (`MinPieceElems = 25`):

| Piece | Elements | Volume ($\text{cm}^3$) | Centroid `(x, y, z)` (cm) | Z-Span (cm) | Mean $\Delta\sigma$ (S/m) | Anatomical / Spatial Role |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **Piece #1** | `525` | `9.42` | `(+0.36, +0.38, 15.33)` | `[13.53, 16.73]` | `-0.0695` | Proximal bone segment |
| **Piece #2** | `573` | `7.93` | `(+0.20, -0.06, 5.35)` | `[3.65, 7.49]` | `-0.0514` | Distal bone segment (`lg64` removes distal wall smear) |
| **Piece #3** | `77` | `0.12` | `(-2.33, -2.41, 5.09)` | `[4.52, 5.66]` | `-0.0533` | Small distal peripheral fragment |
| **Piece #4** | `33` | `0.11` | `(-3.70, -0.19, 4.10)` | `[3.65, 4.42]` | `-0.0487` | Small distal peripheral fragment |

### Distal/Proximal Recovery vs. Mid-Shaft SNR
- **Strong distal & proximal recovery:** Both primary fractured bone clusters (`Piece #1` at `z = [13.53, 16.73] cm` and `Piece #2` at `z = [3.65, 7.49] cm`) are sharply resolved in the core interior, and `lg64` calibration eliminates the distal lower-left wall smear present in global-gain candidates (`C1`/`C5`).
- **Attenuated mid-shaft (`z = 8–12 cm`) sensitivity:** Deep mid-shaft fragments sit farther from the boundary ring planes and experience lower sensitivity density (`s_dens`) alongside an axial ring-amplitude asymmetry (Ring 1 at `z = 5.05 cm` has `median(vc0/vh) = 1.256` vs. `0.857–0.961` on Rings 2–4). Consequently, mid-shaft segments fall below the strict `0.35 × min_dx` threshold in `C2_T1_lg64_db35_GN3`, whereas relaxing the threshold in Track 1 (`0.25 × min_dx`: `0.91 cm^3` at `z = [8.15, 11.80] cm`), inspecting linear `8_BdryAbs_db50_TV_Pos` in Track 4 (`2.62 cm^3` at `z = [7.77, 12.16] cm`), or viewing Track 2's de-skewed permittivity (`z = 8.36–11.33 cm` dielectric lobes) reveals mid-shaft structure.

---

## 5. Contents & Output Figures Inventory

### Session Configuration & Data Files
- [`config_4x16_acquired_mapping.csv`](config_4x16_acquired_mapping.csv) — Verified 64-electrode physical geometry & board mapping.
- [`pattern_acquired.csv`](pattern_acquired.csv) — Exact 2,176-channel / 112-stimulation acquisition schedule.

### Standard Output Figures (`figures/`)
1. [`figures/recon_20261124_115523_3d_bones.png`](figures/recon_20261124_115523_3d_bones.png) — 3D volumetric rendering of reconstructed bone inclusions.
2. [`figures/recon_20261124_115523_abs_sigma_eps_5levels_xy.png`](figures/recon_20261124_115523_abs_sigma_eps_5levels_xy.png) — 5-level axial (XY) slices of absolute conductivity ($\sigma$) and permittivity ($\Delta\varepsilon_r$).
3. [`figures/recon_20261124_115523_abs_sigma_eps_axial_xy.png`](figures/recon_20261124_115523_abs_sigma_eps_axial_xy.png) — Axial (XY) absolute conductivity and permittivity distributions.
4. [`figures/recon_20261124_115523_abs_sigma_eps_coronal_xz.png`](figures/recon_20261124_115523_abs_sigma_eps_coronal_xz.png) — Coronal (XZ) slice views of absolute conductivity and permittivity.
5. [`figures/recon_20261124_115523_cross_sections.png`](figures/recon_20261124_115523_cross_sections.png) — Multi-planar axial cross-section comparison.
6. [`figures/recon_20261124_115523_voltages.png`](figures/recon_20261124_115523_voltages.png) — Measured vs. forward-modeled boundary voltage profiles.
7. [`figures/baseline_vs_optimized_comparison.png`](figures/baseline_vs_optimized_comparison.png) — Side-by-side comparison of `00_baseline_default`, Tracks 1–4, and the optimized combined reconstruction.

### Experiment Archives (`experiments/`)
- [`experiments/00_baseline_default/`](experiments/00_baseline_default/) — Archived baseline renders (6 baseline `recon_20261124_115523_*.png` figures).
- [`experiments/track1_robust_real/SUMMARY.md`](experiments/track1_robust_real/SUMMARY.md) — Track 1 report, `track1_comparison.png`, `track1_summary.csv`, and `best_figures/`.
- [`experiments/track2_complex_admittivity/SUMMARY.md`](experiments/track2_complex_admittivity/SUMMARY.md) — Track 2 report, `track2_comparison.png`, `track2_summary.csv`, and `best_figures/`.
- [`experiments/track3_fdeit/SUMMARY.md`](experiments/track3_fdeit/SUMMARY.md) — Track 3 report, `track3_fdeit_comparison.png`, `track3_summary.csv`, `best_figures/`, and `best_pure_figures/`.
- [`experiments/track4_priors_and_geometry/SUMMARY.md`](experiments/track4_priors_and_geometry/SUMMARY.md) — Track 4 report, `track4_priors_comparison.png`, `track4_summary.csv`, `track4_shell_sweep.csv`, and `best_figures/`.
- [`experiments/05_combined_synthesis/SUMMARY.md`](experiments/05_combined_synthesis/SUMMARY.md) — Combined synthesis report, [`combined_comparison.png`](experiments/05_combined_synthesis/combined_comparison.png), and [`combined_summary.csv`](experiments/05_combined_synthesis/combined_summary.csv).
