# Track 1 Summary: Hardware Fault Mitigation, Electrode Gain Calibration & Robust Real Inversion

**Experiment Directory:** `Forearm_Reconstruction/measurements/20261124_115523/experiments/track1_robust_real/`  
**Script:** `run_track1.m` (302 evaluated configurations across Tasks 1–4; `maxNumCompThreads(2)`, base MATLAB + EIDORS v3.12)  
**Primary Reference Model:** `shared_acq_forward.mat` (`147,548` tetrahedral elements, `2,176` channels, $\sigma_{\text{gel}} = 0.140\ \text{S/m}$)

---

## 1. Executive Summary & Best Track 1 Candidate

Starting from the corrupted default baseline (`73 Hz`, unnormalized `vs`, no pruning: `corr_vh_vi = +0.0134`, `rel_fwd_residual = 72.84`, $\Delta\sigma \in [-488.9, +520.1]\ \text{S/m}$), systematic fault mitigation, high-frequency `ref`-normalization, per-electrode log-gain calibration, Huber IRLS reweighting, and boundary-shell regularization damping improved data-model fidelity and interior bone contrast across every metric:

| Metric | Default Baseline (`T1_f73_vs_none`) | `00_baseline_default` (`.mat`) | Track 1 Best (`T4_hf_avg_auto_corr_mad35_lg64_p0.35_bw3_hp0.18_irls1`) |
|---|---:|---:|---:|
| **Kept Channels (`M_kept` / 2176)** | `2176` | `2176` | **`1033`** (bad elecs: `[16 22 26 30 31 41 42 43 50 51]` + `3.5×MAD`) |
| **`corr_vh_vi`** | `+0.0134` | `+0.0680` | **`+0.99715`** |
| **`rel_fwd_residual`** | `72.8371` | `14.7722` | **`0.0812`** (8.12%) |
| **Boundary-to-Interior Ratio (`BAR`)** | `0.737` | `0.586` | **`0.4558`** |
| **Interior CNR (`cnr_interior`)** | `3.268` | `0.673` | **`4.924`** |
| **`min_delta_sigma_int` (S/m)** | `-488.93` | `-0.1199` | **`-0.1933`** |
| **`max_delta_sigma_int` (S/m)** | `+520.05` | `+93.1297` | **`+0.1080`** |
| **`pos_neg_energy_ratio` (Neg / Pos)** | `1.263` | `3.66e-5` | **`7.713`** |
| **`n_pieces` (`ThresholdFrac=0.35 / 0.25`)** | `13` | `2` | **`2` / `3`** |

**Best Track 1 Configuration (`best_track1.mat`):**
- **Signal:** High-frequency average `(vns_5013Hz + vns_10355Hz) / 2`, where `vns = (amp ./ ref) .* cosd(phase_diff)`.
- **Automated Multi-Criteria Pruning:** `bad_ref` (`median(ref_k | driving) > 2.0 * median(ref)` $\to$ `[16, 26, 30]`) $\cup$ `bad_corr` (within-electrode `corr(vh, v_cal) < 0.80` $\to$ `[22, 31, 41, 42, 43, 50, 51]`), plus per-channel `3.5 × MAD` residual filtering (`1033 / 2176` channels kept).
- **Calibration:** SNR-weighted (`w = (vh / med(|vh|))^2`) 64-parameter symmetric per-electrode log-gain model with zero-mean constraint and ridge $\lambda_r = 2.0$ (`max |g| = 0.191`, scale factors `0.856x – 1.195x`).
- **Dual Woodbury Inversion:** `hp = 0.18`, `noser_exponent = 0.35`, boundary-shell damping `reg_weight = 3.0` for `d_bdry < 0.45 cm`, and 3-iteration Huber IRLS ($\delta = 1.5 \cdot \text{MAD}(r)$, downweighting `271 / 1033 = 26.2%` channels with $\min w = 0.2787$).

---

## 2. Key Findings by Experimental Stage

### Stage 1: Frequency & Signal Normalization Sweep (`Task1_FreqNorm`)
Evaluated at `hp = 0.08`, `noser_exponent = 0.50`, `bw = 1.0`, `irls = false`:
- **Low frequencies (`73 Hz`, `207 Hz`) fail fundamentally** due to electrode-gel double-layer polarization impedance: even after pruning `[26, 30, 41, 42]` (`M=1671`), `73 Hz` yields `corr_vh_vi = +0.0126` (`vs`) / `+0.0058` (`vns`) and `rel_fwd_residual = 129.7` / `397.8`, while `207 Hz` yields `corr_vh_vi = +0.1980` (`vs`) / `+0.1812` (`vns`) and `rel_fwd_residual = 4.79` / `5.24`.
- **High frequencies (`5013 Hz`, `10355 Hz`, `hf_avg`) match the FEM forward model cleanly** once faulty electrodes are removed (`[26, 30, 41, 42]`):
  - `5013 Hz`: `corr_vh_vi = 0.9520` (`vs`), `0.9478` (`vns`); `rel_fwd_residual = 0.3236` / `0.3383`.
  - `10355 Hz`: `corr_vh_vi = 0.9518` (`vs`), `0.9483` (`vns`); `rel_fwd_residual = 0.3251` / `0.3373`.
  - `hf_avg`: `corr(vns_5k, vns_10k) = 0.999631` (without `e=26`); averaging `(vns_5k + vns_10k)/2` yields `corr_vh_vi = 0.9481` (with `e=[26,30,41,42]` removed) and reaches the highest clean-channel fidelity (`0.99731` after full pruning + log-gain).
- **Unpruned high-frequency data (`M=2176`) is completely dominated by `e=26`:** `corr_vh_vi = 0.1634`, `rel_fwd_residual = 6.045`, with a fake spike `cnr_interior = 20.86` driven by a `-54.57 / +69.55 S/m` artifact around electrode 26 (`P/N = 0.78`).

### Stage 2: Faulty Electrode Diagnosis & Automated Pruning (`Task2_Prune`)
Diagnostics at `10355 Hz` identified three distinct hardware/wiring fault signatures:
1. **Drive-reference (`ref_k`) extreme outliers (`drv_med_ref > 2.0 × 0.01848 = 0.03696`):**
   - `e=26` (`21.15×` median `ref`, giant common-mode pickup `|vns| ~ 0.50–0.58` across `(25,26)` and `(26,27)`),
   - `e=16` (`12.36×` median `ref`, partially compensated by `amp/ref` when driving but inconsistent when receiving),
   - `e=30` (`2.43×` median `ref`, `within-elec corr = +0.089`).
2. **Reciprocity-preserving miswired/polarity-fault electrodes (`within-elec corr < 0.80`):**
   - After excluding `bad_ref = [16, 26, 30]`, electrodes `[22, 31, 41, 42, 43, 50, 51]` exhibit severe forward-model discrepancies (`corr_e < 0.80`; e.g. `e=42: 0.367`, `e=50: 0.494`, `e=51: 0.106`, `e=31: 0.527`).
   - Crucially, pairs such as `(42,43) <-> (28,41)` and `(50,51) <-> (36,49)` obey reciprocity with each other (`+0.0306` vs `+0.0327`) yet carry the **opposite sign** from `vh_hom` (`-0.4789`), explaining why reciprocity alone misses swapped/miswired electrodes while `corr_e` + MAD residual filtering cleanly catches them.
3. **Reciprocity-discrepant electrodes (`rec_nf > 0.42`):** `[15, 54]` (`rec_nf = 0.448, 0.543`), which are more sensitive to low-SNR noise floor.

Pruning progression at `10355 Hz` (`vns`, `hp=0.08`, `p=0.50`, `bw=1`):
- `none` (`M=2176`): `corr = 0.1634`, `res = 6.0450`, `P/N = 0.78`
- `e=26` (`M=2012`): `corr = 0.9092`, `res = 0.4609`, `P/N = 0.94`
- `[26, 30]` (`M=1908`): `corr = 0.9163`, `res = 0.4397`, `P/N = 0.99`
- `[26, 30, 41, 42]` (`M=1671`): `corr = 0.9483`, `res = 0.3373`, `P/N = 0.94`
- `[26, 30, 41, 42] + 3.5×MAD` (`M=1450`): `corr = 0.9946`, `res = 0.1122`, `P/N = 1.33`
- `auto_ref + 3.5×MAD` (`[16, 26, 30]`, `M=1550`): `corr = 0.9926`, `res = 0.1295`, `P/N = 1.08`
- `auto_rec + 3.5×MAD` (`[15, 16, 26, 30, 54]`, `M=1360`): `corr = 0.9927`, `res = 0.1276`, `P/N = 1.15`
- **`auto_corr + 3.5×MAD` (`[16, 22, 26, 30, 31, 41, 42, 43, 50, 51]`, `M=1043` at 10kHz / `M=1033` at `hf_avg`):** **`corr = 0.9964`**, **`res = 0.0906`**, **`BAR = 0.896`**, **`P/N = 1.32`** (eliminates the residual `z=8.4 cm` left-wall dipole artifact visible when `e=50` is retained).

### Stage 3: Per-Electrode Log-Gain Calibration (`Task3_Calib`)
Comparing calibration strategies on `hf_avg` + `auto_corr_mad35` (`M=1043` on unified 10kHz mask, `hp=0.08`, `p=0.50`, `bw=1`):
- `vs_global`: `corr = 0.9956`, `res = 0.0982`, `BAR = 0.878`, `CNR = 3.52`, `P/N = 1.90`
- `vns_global`: `corr = 0.9963`, `res = 0.0907`, `BAR = 0.892`, `CNR = 3.10`, `P/N = 1.26`
- `vns_lg64` (64-param symmetric): **`corr = 0.9973`**, **`res = 0.0790`**, **`BAR = 0.862`**, `CNR = 3.16`, `P/N = 1.55`
- `vns_lg128` (128-param asymmetric): **`corr = 0.9978`**, **`res = 0.0733`**, **`BAR = 0.869`**, `CNR = 2.95`, `P/N = 1.54`

On `[26, 30, 41, 42] + 3.5×MAD` (`M=1450`), `vns_lg64` also increased `corr` (`0.9945 -> 0.9956`), reduced `res` (`0.1116 -> 0.1022`), lowered `BAR` (`1.117 -> 1.067`), and increased both `CNR` (`3.10 -> 3.65`) and `P/N` (`1.33 -> 1.81`) without washing out interior bone anomalies. Note that SNR-weighting (`(vh/med(|vh|))^2`) is essential for log-gain regression; unweighted log-gain degrades `corr` due to noisy near-zero channels.

### Stage 4: Dual Woodbury Hyperparameter, Boundary Damping & IRLS Effects (`Task4_Inversion`)
1. **Boundary-shell damping (`bw = 3.0` on `d_bdry < 0.45 cm`):** Consistently cuts `BAR` in half from `0.85–1.05` down to **`0.42–0.46`** (matching synthetic ground-truth `BAR = 0.537`), suppressing electrode-ring skin artifacts.
2. **Huber IRLS (3 iterations):** Suppresses remaining channel-level outliers (`26.2%` of channels downweighted in the best model, `min w = 0.2787`), boosting `P/N` asymmetry from `6.03` (`irls=0`) to **`7.71`** (`irls=1`) and `cnr_interior` from `4.59` to **`4.92`**, while tightening `max_delta_sigma_int` from `+0.148` down to **`+0.108 S/m`**.
3. **NOSER exponent (`0.35` vs `0.50`) & `hp` (`0.04 – 0.18`):**
   - `p = 0.35` with `hp = 0.18` achieves the highest interior contrast and cleanest negative-inclusion dominance (`CNR = 4.92`, `P/N = 7.71`, `BAR = 0.456`, `min = -0.193`, `max = +0.108`), whereas `p = 0.50` at the same `hp = 0.18` produces larger amplitude excursions (`min = -0.315`, `max = +0.456`, `P/N = 3.26`, `CNR = 3.37`) because $\text{col\_norms}^{0.35}$ compresses the effective inverse prior scale relative to $\text{col\_norms}^{0.50}$.
   - `lg128` at `p=0.35, bw=3, hp=0.18, irls=1` achieves slightly higher `corr` (`0.99759`, `res=0.0768`) with slightly lower `CNR = 4.69` and `P/N = 7.10` (`min=-0.167, max=+0.081`), confirming `lg64` preserves slightly stronger interior bone contrast (`CNR = 4.92` vs `4.69`) with half as many calibration parameters.

---

## 3. Reconstructed Low-Conductivity Bone Segments (Centroids & Z-Spans)

For the best Track 1 reconstruction (`T4_hf_avg_auto_corr_mad35_lg64_p0.35_bw3_hp0.18_irls1`), `analyze_phantom_recon` identifies the following 3D connected low-conductivity interior regions inside `d_bdry >= 0.6 cm`, `3.0 <= z <= 17.0 cm`:

### Global Threshold (`ThresholdFrac = 0.35`, default)
| Piece | Elements | Volume ($\text{cm}^3$) | Centroid `[X, Y, Z]` (cm) | Z-Span (cm) | Mean $\Delta\sigma$ (S/m) |
|---:|---:|---:|---:|---:|---:|
| `#1` | `506` | `25.11` | `[-0.89, -0.15, 4.16]` | `[3.00, 6.27]` | `-0.0943` |
| `#2` | `598` | `9.99` | `[+0.65, +0.48, 15.87]` | `[14.03, 16.99]` | `-0.0975` |

### Global Threshold (`ThresholdFrac = 0.25`, capturing mid-forearm segment)
| Piece | Elements | Volume ($\text{cm}^3$) | Centroid `[X, Y, Z]` (cm) | Z-Span (cm) | Mean $\Delta\sigma$ (S/m) |
|---:|---:|---:|---:|---:|---:|
| `#1` | `1402` | `42.78` | `[-0.90, -0.11, 4.37]` | `[3.00, 8.15]` | `-0.0791` |
| `#2` | `1069` | `14.99` | `[+0.56, +0.42, 15.73]` | `[13.63, 16.99]` | `-0.0842` |
| `#3` | `177` | `0.91` | `[+1.55, -1.71, 9.72]` | `[8.15, 11.80]` | `-0.0555` |

### Lateral Half-Arm Breakdown (`0.30 × local min_dx` within `x < 0` and `x >= 0`)
- **Left Half (`x < 0`, Ulna side, local `min_dx = -0.1572 S/m`):**
  - Distal piece: `1289` elems, `31.37 cm³`, centroid `[-1.55, -0.07, 4.36]`, `z = [3.00, 8.15]`, mean $\Delta\sigma = -0.0793\ \text{S/m}$.
  - Proximal piece: `135` elems, `4.61 cm³`, centroid `[-0.51, +0.18, 15.71]`, `z = [13.78, 16.99]`, mean $\Delta\sigma = -0.0716\ \text{S/m}$.
- **Right Half (`x >= 0`, Radius side, local `min_dx = -0.1933 S/m`):**
  - Proximal piece: `730` elems, `9.04 cm³`, centroid `[+1.01, +0.56, 15.82]`, `z = [14.03, 16.99]`, mean $\Delta\sigma = -0.0952\ \text{S/m}$.
  - Distal piece: `138` elems, `9.32 cm³`, centroid `[+0.66, -0.23, 4.38]`, `z = [3.01, 6.65]`, mean $\Delta\sigma = -0.0837\ \text{S/m}$.
  - Mid-shaft piece: `75` elems, `0.28 cm³`, centroid `[+1.41, -2.23, 9.30]`, `z = [8.28, 9.86]`, mean $\Delta\sigma = -0.0637\ \text{S/m}$.

*(Note: Transverse projection in `track1_best_3d_bones.png` yields Radius centroid `[+1.38, +0.10] cm` and Ulna centroid `[-2.01, -0.14] cm`. An axial asymmetry remains between Ring 1 at `z=5.05 cm` (`median(vc0/vh) = 1.256`) and Rings 2–4 (`0.857–0.961`), which explains why the distal and proximal ends show stronger negative contrast than the mid-forearm `z = 8–12 cm` shaft.)*

---

## 4. Saved Outputs

- `run_track1.m` — Full reproducible Track 1 benchmark script.
- `track1_summary.csv` — Complete 302-row metrics table across Tasks 1–4.
- `track1_comparison.png` — 5-stage Coronal XZ & Axial XY progression grid + BAR & CNR bar charts.
- `best_track1.mat` — Saved `best_imgr`, `best_metrics`, and `best_cfg` (`good_mask`, `bad_elecs`, `v_cal`, `vh_ref`, `J_clean`, `weights`, `dx`, `abs_sigma`, hyperparameters).
- `best_figures/` — 6 standard PNG visualizations (`track1_best_3d_bones.png`, `track1_best_cross_sections.png`, `track1_best_abs_sigma_eps_coronal_xz.png`, `track1_best_abs_sigma_eps_axial_xy.png`, `track1_best_abs_sigma_eps_5levels_xy.png`, `track1_best_voltages.png`).
