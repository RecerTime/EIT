# Track 2 Summary: Complex Admittivity ($\sigma$ & $\varepsilon_r$) from Phase-Shift and Multi-Frequency Spectral Regression

**Experiment Directory**: `Forearm_Reconstruction/measurements/20261124_115523/experiments/track2_complex_admittivity/`  
**Primary Script**: [run_track2.m](file:///C:/Users/hugo/OneDrive%20-%20Uppsala%20universitet/EIT/Forearm_Reconstruction/measurements/20261124_115523/experiments/track2_complex_admittivity/run_track2.m)  
**Benchmark Table**: [track2_summary.csv](file:///C:/Users/hugo/OneDrive%20-%20Uppsala%20universitet/EIT/Forearm_Reconstruction/measurements/20261124_115523/experiments/track2_complex_admittivity/track2_summary.csv) (83 runs)  
**Best Saved Reconstruction**: [best_track2.mat](file:///C:/Users/hugo/OneDrive%20-%20Uppsala%20universitet/EIT/Forearm_Reconstruction/measurements/20261124_115523/experiments/track2_complex_admittivity/best_track2.mat)

---

## 1. Executive Conclusions

1. **Channel Pruning & Complex Calibration**:
   - Unpruned channels (`2,176`) are severely corrupted by open-circuit electrode `e=26` and high/anomalous contact electrodes `e=30, 41, 42`.
   - Pruning `{26, 30}` (`1,908` channels) lifts `corr(vh, Re(v_cal))` to `0.916`; pruning `{26, 30, 41, 42}` (`1,671` channels) lifts it to `0.948`; adding residual outlier trimming (`m_trim`, `1,586` channels, excluding `|Re(v_cal) - vh| >= 0.25` or `|Im(v_cal)| >= 0.15` at `5013`/`10355 Hz`—which removes settling spike `ch=1` and isolated `e=31`/`e=50` jumps) reaches **`corr = 0.9886`**, **`rel_fwd_res = 0.155`**, and **`rec_Re = 0.982 - 0.983`**.
   - Complex scalar calibration $g_c = (\mathbf{v}_h^H \mathbf{v}_c) / (\mathbf{v}_h^H \mathbf{v}_h)$ recovers $|g_c| = 0.04346$, $\angle g_c = +4.662^\circ$ at `5013 Hz`, and $|g_c| = 0.04436$, $\angle g_c = +2.913^\circ$ at `10355 Hz`.
2. **Low-Frequency vs High-Frequency Dispersion & Quadrature SNR**:
   - `73 Hz` (`corr(vh, Re) = -0.004`, `rec_Re = 0.100`, Q4 phase `MAD = 134.16°`) and `207 Hz` (`corr(vh, Re) = +0.145`, `rec_Re = 0.081`, Q4 phase `MAD = 38.98°`) are heavily noise-corrupted; data-driven inverse-variance reciprocity SNR weights automatically assign `w_Re = [0.00, 2.15e-5, 1.00, 0.96]` and `w_Im = [0.00, 5.54e-5, 0.30, 1.00]` (with adaptive per-channel outlier gating on `73`/`207 Hz`).
   - Across `|V_h|` quartiles (`Q1`–`Q4` on `m_trim`), `Q1`–`Q2` (`|V_h| < 0.024`) carry pure uncorrelated electronic quadrature noise (`corr(Im_5k, Im_10k) = -0.196` and `+0.014`, `RMS(Im) ~ 0.005–0.007`), whereas `Q4` (`|V_h| > 0.158`) carries strong reproducible quadrature signal (`corr(Im_5k, Im_10k) = +0.908`, `Q4 phase MAD = 2.70°` at `5013 Hz` and `1.72°` at `10355 Hz`).
3. **Critical Finding — Hardware Antisymmetric Phase Skew vs Reciprocal Permittivity**:
   - Raw `Im(v_cal)` exhibits very low channel reciprocity (`rec_Im = 0.053` at `5013 Hz`, `0.124` at `10355 Hz`) and weak 3D split-half reproducibility (`r = 0.09–0.12`) due to per-electrode/board `src - meas` phase skew (`~1–7°`).
   - Subtracting strictly the **antisymmetric** (`src - meas`) per-electrode skew estimated from the `316` disjoint reciprocal pairs (which by Maxwell reciprocity preserves 100% of any true internal 3D permittivity signal) boosts channel reciprocity **`0.053 -> 0.766` (`5013 Hz`)** and **`0.124 -> 0.642` (`10355 Hz`)**, and boosts 3D split-half permittivity correlation from **`0.10 -> 0.77` (`5013 Hz`)** and **`0.10 -> 0.58` (`10355 Hz`)** (at `hp = 0.10`, up to `0.80`/`0.70` at `hp = 0.25`).
4. **Best Conductivity ($\Delta\sigma$) & Permittivity ($\Delta\varepsilon_r$) Reconstruction**:
   - Replacing raw `noser` (`p = 0.50`) with a **Tikhonov + boundary/electrode-shell penalty (`d_bdry` + `d_elec`) + IRLS Huber weighting** (`hp = 0.10`) suppresses boundary artifacts (`BAR = 0.41` vs `1.04–1.12`), elevates interior CNR from `3.38–6.58` to **`10.27–10.42`**, elevates negative-vs-positive energy ratio from `0.95` to **`6.87`**, yields physical bone core contrast (`min_delta_sigma_int = -0.1446 S/m`, i.e. absolute plaster conductivity approaching `~0.001–0.015 S/m` from `0.140 S/m` gelatin), and cleanly isolates **2 broken plaster bone segments**:
     - **Distal segment (`p1`)**: `21.12 cm^3`, centroid `[-1.04, -0.80, 4.69] cm`, `z = [3.02, 7.45] cm`, `mean_ds = -0.0699 S/m`
     - **Proximal segment (`p2`)**: `2.72 cm^3`, centroid `[+0.98, +0.75, 15.68] cm`, `z = [13.28, 16.99] cm`, `mean_ds = -0.0652 S/m`
   - **Does phase / frequency-slope add genuine structural signal to the cracked bone pieces?**
     - **Multi-frequency real conductivity (`Re`)**: Yes—combining `5013` + `10355 Hz` (with SNR weights) achieves highest split-half 3D reproducibility (`r = 0.75` at `hp = 0.10`, `0.79` at `hp = 0.25`) and `pos/neg` suppression (`6.87`; `7.93–8.76` with real spectral intercept).
     - **Quadrature permittivity ($\Delta\varepsilon_r$)**: Because pure water/gelatin bulk permittivity ($\varepsilon_r \approx 80$) produces $<0.02^\circ$ shift at $10\text{ kHz}$ (well below the $1.7^\circ$ hardware phase noise), the reconstructed $|\Delta\varepsilon_r| \sim 1\times 10^4 - 6\times 10^4$ reflects interfacial / Maxwell-Wagner polarization and reactive boundary dispersion. Inside the conductivity-defined bone core, single-frequency de-skewed reconstructions (`5013`/`10355 Hz`) recover a modest **positive** interfacial permittivity shift (`mean_eps_bone_core = +9.2e3` at `10355 Hz`, `+2.8e4` at `5013 Hz`), and fusing `-0.25 * scale * delta_eps_r` into `delta_sigma` raises `CNR` from `10.27` to **`10.66`** and `pos/neg` from `6.87` to **`9.04`**, even though global interior correlation `r(delta_sigma, delta_eps_r)` remains near zero (`-0.069`) due to additional mid-shaft dielectric lobes (`z ~ 8–14 cm`).
     - **2-Point Frequency Slope $s_1 = d(\operatorname{Im} V)/d\omega$**: Because measured $|\operatorname{Im}(V_{\text{cal}})|$ decreases between `5013 Hz` (`Q4 RMS = 0.0308`) and `10355 Hz` (`Q4 RMS = 0.0205`), the finite-difference slope $\operatorname{Im}_{10k} - \operatorname{Im}_{5k}$ is inverted in sign relative to single-frequency $\operatorname{Im}$ (`mean_eps_bone_core = -6.5e3`) and exhibits lower split-half reciprocity (`0.23` at `hp=0.10`, `0.34` at `hp=0.25`) than single-frequency de-skewed $\Delta\varepsilon_r$ (`0.58–0.77`) or the through-origin spectral slope (`0.79`). Physically, reactive impedance between `5` and `10 kHz` decays roughly as $1/\omega$ (above an interfacial relaxation peak or double-layer CPE regime) rather than growing linearly as $+j\omega\varepsilon_{\text{const}}$.

---

## 2. Calibration, Reciprocity & Quartile Dispersion Summary

| Frequency | $\|g_c\|$ | $\angle g_c$ (deg) | Q4 Phase MAD (deg) | $\operatorname{corr}(V_h, \operatorname{Re})$ | Recip $r(\operatorname{Re})$ | Recip $r(\operatorname{Im})$ Raw | Recip $r(\operatorname{Im})$ De-skewed |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **73 Hz** | 0.01504 | +172.013 | 134.16 | -0.0040 | 0.100 | 0.034 | 0.034 |
| **207 Hz** | 0.03106 | +27.769 | 38.98 | +0.1446 | 0.081 | 0.000 | 0.000 |
| **5013 Hz** | 0.04346 | +4.662 | 2.70 | +0.9886 | 0.983 | 0.053 | **0.766** |
| **10355 Hz** | 0.04436 | +2.913 | 1.72 | +0.9885 | 0.982 | 0.124 | **0.642** |

Quadrature signal across `|V_h|` quartiles (`m_trim`, `N = 1586`):
- **Q1** (`|V_h| <= 0.0056`): `RMS(Im_5k) = 0.0068`, `RMS(Im_10k) = 0.0054`, `corr(Im_5k, Im_10k) = -0.196`
- **Q2** (`0.0056 < |V_h| <= 0.0243`): `RMS(Im_5k) = 0.0075`, `RMS(Im_10k) = 0.0059`, `corr(Im_5k, Im_10k) = +0.014`
- **Q3** (`0.0243 < |V_h| <= 0.1579`): `RMS(Im_5k) = 0.0093`, `RMS(Im_10k) = 0.0068`, `corr(Im_5k, Im_10k) = +0.281`
- **Q4** (`|V_h| > 0.1579`): `RMS(Im_5k) = 0.0308`, `RMS(Im_10k) = 0.0205`, `corr(Im_5k, Im_10k) = +0.908`

---

## 3. Selected Quantitative Benchmark Results (`track2_summary.csv`)

### 3.1 Pruning & Regularization Progression (`hp = 0.10`)
| Run Name | $N_{\text{ch}}$ | Prior / Weights | $\operatorname{corr}(V_h, V_i)$ | $\text{BAR}_\sigma$ | $\text{CNR}_\sigma$ | $\text{pos/neg}_\sigma$ | Pieces ($\sigma$) | $\text{CNR}_\varepsilon(-/+)$ | Split-Half $r(\sigma / \varepsilon)$ |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `pruned_26_30_f10355_noser_unw` | 1908 | `noser_0.50` / unw | 0.9163 | 1.12 | 6.19 | 0.92 | 3 | 2.70 / 2.76 | — |
| `pruned_4bad_f10355_noser_unw` | 1671 | `noser_0.50` / unw | 0.9483 | 1.00 | 6.58 | 0.85 | 2 | 3.19 / 2.85 | — |
| `pruned_4bad_resTrim_f10355_noser_unw` | 1586 | `noser_0.50` / unw | 0.9885 | 1.04 | 3.38 | 0.95 | 6 | 3.12 / 3.00 | — |
| `f10k_noser_hub_shl_hp10` | 1586 | `noser_0.50` / hub+shl | 0.9885 | 0.46 | 3.92 | 1.15 | 4 | 3.38 / 3.16 | 0.46 / 0.06 |
| `f10k_n25_hub_shl_hp25` (hp=0.25) | 1586 | `noser_0.25` / hub+shl | 0.9885 | **0.35** | 4.88 | 5.85 | 2 | 3.71 / 2.78 | — |
| `f10k_tikh_unw_hp10` | 1586 | `tikhonov` / unw | 0.9885 | 1.24 | 10.23 | 4.68 | 1 | 7.09 / 8.55 | — |
| `f10k_tikh_hub_shl_hp10` | 1586 | `tikhonov` / hub+shl | 0.9885 | 0.40 | **10.42** | 6.42 | 2 | 9.51 / 11.05 | 0.75 / 0.10 |
| `f5k_tikh_dsk_imsnr_hp10` | 1586 | `tikhonov` / dsk+imsnr+shl | 0.9886 | 0.41 | 9.55 | 6.46 | 2 | **11.97** / 7.77 | 0.68 / **0.77** |
| `f10k_tikh_dsk_imsnr_hp10` | 1586 | `tikhonov` / dsk+imsnr+shl | 0.9885 | 0.40 | 9.79 | 5.83 | 2 | 7.28 / 7.77 | 0.68 / 0.58 |

### 3.2 Multi-Frequency Spectral Regression & Hybrid Best (`hp = 0.10`, `m_trim = 1586`)
| Run Name | Spectral Mode | $\operatorname{corr}(V_h, V_i)$ | $\text{BAR}_\sigma$ | $\text{CNR}_\sigma$ | $\text{pos/neg}_\sigma$ | $\Delta\sigma_{\min,\text{int}}$ (S/m) | $\Delta\varepsilon_r$ Range ($\times 10^4$) | $\text{CNR}_\varepsilon(-/+)$ | Split-Half $r(\sigma / \varepsilon)$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `mf_2pt_diff_dsk_tikh_hp10` | `[5k, 10k]` 2-pt `dIm/dw` | 0.9886 | 0.40 | 9.67 | 6.16 | -0.197 | [-9.82, +15.33] | 8.40 / **13.51** | 0.69 / 0.23 |
| `mf_2pt_orig_dsk_tikh_hp10` | `[5k, 10k]` origin slope | 0.9886 | 0.40 | 9.67 | 6.16 | -0.197 | [-7.84, +7.49] | 8.68 / 7.87 | 0.69 / **0.79** |
| `mf_3pt_intRe_dsk_tikh_hp10` | `[207, 5k, 10k]` intercept + slope | 0.9882 | 0.41 | 9.17 | 6.91 | -0.194 | [-9.82, +15.32] | 8.40 / 13.52 | 0.67 / 0.23 |
| `mf_4pt_intRe_hub_tikh_hp10` | `[73, 207, 5k, 10k]` intercept + slope | 0.9882 | 0.42 | 9.78 | **7.93** | -0.142 | [-6.45, +10.74] | 7.95 / 13.69 | 0.72 / 0.31 |
| `mf_4pt_wmean_raw_tikh_hp10` | `[73, 207, 5k, 10k]` wmean + raw slope | 0.9886 | 0.41 | 10.27 | 6.87 | -0.145 | [-6.88, +5.46] | 10.06 / 8.01 | 0.75 / 0.11 |
| **`hybrid_4ptRe_10kDeskwIm_tikh_hp10`** | **Best Track 2 (4pt Re + 10k dsk Im)** | **0.9886** | **0.41** | **10.27** | **6.87** | **-0.145** | **[-5.02, +5.57]** | **7.28 / 7.77** | **0.75 / 0.58** |

### 3.3 Best Model 3D Piece Inventory & Complex Fusion (`hybrid_4ptRe_10kDeskwIm_tikh_hp10`)
- **Conductivity ($\Delta\sigma$) pieces (`2`)**:
  1. `p1` (Distal broken bone): `533` elems, `21.12 cm^3`, centroid `[-1.04, -0.80, 4.69] cm`, `z = [3.02, 7.45] cm`, `mean_ds = -0.0699 S/m`
  2. `p2` (Proximal broken bone): `92` elems, `2.72 cm^3`, centroid `[+0.98, +0.75, 15.68] cm`, `z = [13.28, 16.99] cm`, `mean_ds = -0.0652 S/m`
- **Permittivity ($+\Delta\varepsilon_r$) pieces (`3`)**:
  1. `p1`: `8.34 cm^3`, centroid `[+0.24, -0.07, 6.41] cm`, `z = [3.88, 8.33] cm`, `mean = +2.52e4`
  2. `p2`: `4.89 cm^3`, centroid `[-1.44, +0.19, 9.94] cm`, `z = [8.89, 11.06] cm`, `mean = +2.69e4`
  3. `p3`: `1.60 cm^3`, centroid `[-1.59, +0.23, 13.24] cm`, `z = [12.50, 14.07] cm`, `mean = +2.54e4`
- **Permittivity ($-\Delta\varepsilon_r$) pieces (`3`)**:
  1. `p1`: `6.16 cm^3`, centroid `[+1.24, +0.78, 9.72] cm`, `z = [8.36, 11.33] cm`, `mean = -2.31e4`
  2. `p2`: `3.05 cm^3`, centroid `[+1.57, -0.66, 15.56] cm`, `z = [13.51, 16.99] cm`, `mean = -2.19e4`
  3. `p3`: `1.44 cm^3`, centroid `[-0.14, +1.46, 13.47] cm`, `z = [12.92, 14.15] cm`, `mean = -2.43e4`
- **Complex-Fused Score ($\Delta\sigma + \beta \cdot \text{scale} \cdot \Delta\varepsilon_r$)**:
  - `beta = -0.25`: `BAR = 0.43`, `CNR = 10.66`, `pos/neg = 9.04`, `min = -0.1622`, `max = +0.0863`, `n_pieces = 2`
  - `beta = -0.10`: `BAR = 0.41`, `CNR = 10.51`, `pos/neg = 8.06`, `min = -0.1517`, `max = +0.0896`, `n_pieces = 2`
  - `beta =  0.00`: `BAR = 0.41`, `CNR = 10.27`, `pos/neg = 6.87`, `min = -0.1446`, `max = +0.0918`, `n_pieces = 2`
  - `beta = +0.25`: `BAR = 0.42`, `CNR = 9.48`, `pos/neg = 3.95`, `min = -0.1342`, `max = +0.0973`, `n_pieces = 3`

---

## 4. Generated Deliverables
- Comparison & dispersion plot: [track2_comparison.png](file:///C:/Users/hugo/OneDrive%20-%20Uppsala%20universitet/EIT/Forearm_Reconstruction/measurements/20261124_115523/experiments/track2_complex_admittivity/track2_comparison.png)
- 6 standard measurement figures in `best_figures/`:
  - [track2_best_3d_bones.png](file:///C:/Users/hugo/OneDrive%20-%20Uppsala%20universitet/EIT/Forearm_Reconstruction/measurements/20261124_115523/experiments/track2_complex_admittivity/best_figures/track2_best_3d_bones.png)
  - [track2_best_cross_sections.png](file:///C:/Users/hugo/OneDrive%20-%20Uppsala%20universitet/EIT/Forearm_Reconstruction/measurements/20261124_115523/experiments/track2_complex_admittivity/best_figures/track2_best_cross_sections.png)
  - [track2_best_abs_sigma_eps_coronal_xz.png](file:///C:/Users/hugo/OneDrive%20-%20Uppsala%20universitet/EIT/Forearm_Reconstruction/measurements/20261124_115523/experiments/track2_complex_admittivity/best_figures/track2_best_abs_sigma_eps_coronal_xz.png)
  - [track2_best_abs_sigma_eps_axial_xy.png](file:///C:/Users/hugo/OneDrive%20-%20Uppsala%20universitet/EIT/Forearm_Reconstruction/measurements/20261124_115523/experiments/track2_complex_admittivity/best_figures/track2_best_abs_sigma_eps_axial_xy.png)
  - [track2_best_abs_sigma_eps_5levels_xy.png](file:///C:/Users/hugo/OneDrive%20-%20Uppsala%20universitet/EIT/Forearm_Reconstruction/measurements/20261124_115523/experiments/track2_complex_admittivity/best_figures/track2_best_abs_sigma_eps_5levels_xy.png)
  - [track2_best_voltages.png](file:///C:/Users/hugo/OneDrive%20-%20Uppsala%20universitet/EIT/Forearm_Reconstruction/measurements/20261124_115523/experiments/track2_complex_admittivity/best_figures/track2_best_voltages.png)
- Private EIDORS cache `eidors_tmp/` removed after run completion.
