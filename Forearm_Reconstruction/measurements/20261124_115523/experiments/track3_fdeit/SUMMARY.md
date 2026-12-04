# Track 3: Frequency-Difference EIT (fdEIT) Without Homogeneous Reference

**Session:** `20261124_115523` (`73, 207, 5013, 10355 Hz`, 64 electrodes, 2,176 channels)  
**Script:** [`run_track3.m`](run_track3.m) | **Data Table:** [`track3_summary.csv`](track3_summary.csv) | **Archive:** [`best_track3.mat`](best_track3.mat)

---

## 1. Executive Summary

Because session `20261124_115523` has no physical homogeneous gelatin-only phantom tank scan, Track 3 systematically benchmarked **31 configurations** of pure Frequency-Difference EIT ($\Delta\mathbf{v}_{\text{fd}} = \mathbf{v}(f_2) - \alpha_{\mathbb{C}} \mathbf{v}(f_1)$), log-ratio fdEIT, multi-band fdEIT, calibrated $10355\text{ Hz}$ model-difference baseline, and **Hybrid fdEIT + Calibrated $10355\text{ Hz}$ Fusion**:

1. **Faulty Electrode & Startup Outlier Pruning Is Mandatory:** Pruning `{26, 30, 41, 42}` plus the first-row ADC/MUX startup transient (`ch = 1`, $82.4\%$ jump between $5013$ and $10355\text{ Hz}$) retains **$1,670 / 2,176$ channels** ($664$ reciprocal pairs) and raises high-frequency reciprocity correlation from **$0.078 \to 0.9953$** ($10355\text{ Hz}$) and **$0.089 \to 0.9950$** ($5013\text{ Hz}$), while agreement with the nominal FEM homogeneous forward vector rises from **$0.16 \to 0.952$**.
2. **Wide-Band fdEIT ($73/207\text{ Hz}$) Is Limited by DFT Window Leakage & Attenuation Bias:** With a $16.384\text{ ms}$ capture window ($1.20$ cycles at $73\text{ Hz}$, $3.39$ cycles at $207\text{ Hz}$), additive spectral leakage creates a **$\sim 30.5\text{ mV}$** floor at $73\text{ Hz}$ and a **$\sim 0.67\text{ mV}$** floor at $207\text{ Hz}$ (vs. $\sim 11\ \mu\text{V}$ at $5/10\text{ kHz}$). Only the top $10\%$ highest-$|v_{\text{hom}}|$ channels at $207\text{ Hz}$ rise above the leakage floor ($r = 0.841$ with $10355\text{ Hz}$). Crucially, naive OLS scaling $\alpha_{\text{OLS}} = (\mathbf{v}_1^H \mathbf{v}_2)/\|\mathbf{v}_1\|^2$ suffers **errors-in-variables dilution** ($\alpha_{\text{OLS}} \approx 0.000$ at $73\text{ Hz}$, $0.0265$ at $207\text{ Hz}$), spuriously leaking raw $10355\text{ Hz}$ signal into $\Delta\mathbf{v}_{\text{fd}}$. Removing attenuation bias via forward regression ($\alpha_{\text{unb}} = 1/\beta$) shows that $73\text{ Hz}$ carries zero recoverable bone signal ($r_{\text{cal,int}} = -0.042$) and $207\text{ Hz}$ contributes only weak coherence even under strict Wiener gating ($r_{\text{cal,int}} = +0.084$ at `hp = 0.08`).
3. **Narrow-Band fdEIT ($5013 \to 10355\text{ Hz}$) Recovers Real but Dispersion-Limited Contrast:** After reference-free conductive-axis phase alignment ($\hat{\theta}_0 = \frac{1}{2}\arg\sum w_k v_k^2$, recovering $+4.86^\circ$ vs. true $+4.80^\circ$ at $5013\text{ Hz}$ and $+3.06^\circ$ vs. $+3.01^\circ$ at $10355\text{ Hz}$), the two high-frequency bands correlate at **$r = 0.9998$** with a **$3.6\%$** complex residual ($\alpha_{\text{rob}} = 0.9822 - 0.0300j$ pre-rotation; $0.9828$ post-rotation). On high-SNR pairs ($|v_4| > 10^{-4}\text{ V}$, $n=180$), $\Delta\mathbf{v}_{34}$ exhibits genuine physical **reciprocity $r = +0.3004$**. Weighted + boundary-damped `fd34_weighted_bd_hp015` achieves **`BAR = 0.317`**, **`CNR_int = 3.08`**, **`pos_neg = 1.375`**, and **`corr_cal_int = +0.109`** ($+0.161$ at `hp = 0.25`), isolating a $9.98\text{ cm}^3$ distal interior inclusion (`z = 3.02..8.38 cm`) consistent with the dominant plaster segment in Calibrated $10\text{ kHz}$. However, small saline-gelatin/plaster dispersion between $5\text{ kHz}$ and $10\text{ kHz}$ caps standalone fdEIT SNR.
4. **Hybrid fd34 Soft-Prior + Calibrated $10\text{ kHz}$ Fusion Delivers the Best Overall Reconstruction:** Using normalized signed interior support from `fd34_weighted_bd_hp015` as a matched-mean soft prior on the clean calibrated $10355\text{ Hz}$ inversion (`hybrid_fd34_softprior_signed_g2`, $\gamma = 2.0$, `hp = 0.20`) preserves overall interior regularization strength while lowering **`BAR` from `0.339` $\to$ `0.311`**, boosting **`CNR_int` from `3.50` $\to$ `6.39` ($+82.6\%$)**, suppressing positive interior overshoot (`+0.839` $\to$ `+0.694 S/m`), and raising negative/positive energy asymmetry (`2.728` $\to$ `2.948`).

---

## 2. Channel Pruning, DFT Leakage & Reciprocity Analysis

### 2.1 Progressive Faulty-Electrode Pruning
| Pruning Stage | Kept Channels | Reciprocal Pairs | Recip Corr (`73 / 207 / 5013 / 10355 Hz`) | Corr vs `vh_hom` (`73 / 207 / 5013 / 10355 Hz`) |
| :--- | :---: | :---: | :---: | :---: |
| `all` | 2,176 | 832 | `0.325 / 0.045 / 0.0888 / 0.0782` | `0.013 / 0.079 / 0.1583 / 0.1622` |
| `prune_26` | 2,012 | 780 | `0.331 / 0.017 / 0.9954 / 0.9956` | `0.010 / 0.183 / 0.9080 / 0.9082` |
| `prune_26_30` | 1,908 | 728 | `0.321 / 0.014 / 0.9954 / 0.9957` | `0.010 / 0.190 / 0.9170 / 0.9170` |
| `prune_26_30_41_42` | 1,671 | 664 | `0.377 / 0.020 / 0.9950 / 0.9953` | `0.013 / 0.198 / 0.9520 / 0.9518` |

### 2.2 Binned Signal Amplitude & Leakage Floor (`n = 1,670`, `ch = 1` removed)
| $|v_{\text{hom}}|$ Bin | Median $|v_{\text{hom}}|$ | Median $|v|$ (`73 / 207 / 5013 / 10355 Hz`) | `corr(vh, Re(v))` (`73 / 207 / 5013 / 10355`) | `corr(v207, v10k)` | `corr(v5k, v10k)` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **0–25%** | $1.95\times 10^{-3}$ | `3.05e-2 / 6.70e-4 / 1.17e-5 / 1.08e-5` | `+0.011 / -0.062 / -0.079 / -0.084` | `0.028` | `0.99335` |
| **25–50%** | $1.38\times 10^{-2}$ | `3.38e-2 / 7.85e-4 / 2.05e-5 / 2.01e-5` | `+0.067 / -0.003 / +0.321 / +0.324` | `0.070` | `0.99646` |
| **50–75%** | $5.08\times 10^{-2}$ | `2.26e-2 / 5.56e-4 / 6.47e-5 / 6.55e-5` | `-0.002 / -0.024 / +0.579 / +0.583` | `0.079` | `0.99872` |
| **75–90%** | $3.91\times 10^{-1}$ | `2.49e-2 / 6.17e-4 / 3.18e-4 / 3.10e-4` | `+0.113 / +0.139 / +0.870 / +0.868` | `0.180` | `0.99977` |
| **90–100%** | $8.72\times 10^{-1}$ | `1.68e-2 / 9.07e-4 / 7.83e-4 / 7.60e-4` | `-0.070 / +0.834 / +0.990 / +0.990` | `0.841` | `0.99996` |

- **Physical Interpretation:** The `207 Hz` waveform actually preserves true transfer impedance with a $\approx +26.2^\circ$ phase lead (`|1/beta| = 0.94..0.99`), but is swamped by a $\approx 0.67\text{ mV}$ non-periodic DFT leakage floor wherever $|v_{\text{true}}| \lesssim 0.5\text{ mV}$ (lower $85\%$ of channels). At `73 Hz`, the $\approx 30\text{ mV}$ floor exceeds the largest EIT channels by $>15\times$. Meanwhile, `5013 Hz` and `10355 Hz` sit near the hardware noise floor ($\approx 11\ \mu\text{V}$) and remain strongly correlated ($r = 0.993$ even in the lowest $25\%$ bin, due to deterministic geometric/contact transfer differences from the nominal FEM).

---

## 3. Reconstruction Benchmark Results (Selected Highlights; Full 31 Rows in [`track3_summary.csv`](track3_summary.csv))

| Method | Pair | `hp` | Bdry Damp | `BAR` ($\downarrow$) | `CNR_int` ($\uparrow$) | `Pos/Neg` ($\uparrow$) | `n_pieces` | Top Piece `Vol` (`cm^3`) | `corr_cal_int` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `fd34_glob_unw_hp008` | `5013->10355` | 0.08 | No | 0.815 | 2.13 | 1.047 | 17 | 23.20 | +0.016 |
| `fd34_weighted_nobd_hp015` | `5013->10355` | 0.15 | No | 0.880 | 3.41 | 1.386 | 4 | 14.64 | +0.048 |
| `fd34_per_stim_hp008` | `5013->10355` | 0.08 | No | 0.814 | 2.37 | 1.023 | 10 | 18.20 | -0.003 |
| `fd34_per_board_bd_hp008` | `5013->10355` | 0.08 | Yes | 0.280 | 2.88 | 1.182 | 12 | 12.79 | +0.047 |
| `fd34_weighted_bd_hp003` | `5013->10355` | 0.03 | Yes | **0.258** | 2.05 | 0.887 | 18 | 16.10 | +0.012 |
| `fd34_weighted_bd_hp008` | `5013->10355` | 0.08 | Yes | 0.278 | 2.99 | 1.158 | 9 | 12.18 | +0.054 |
| **`fd34_weighted_bd_hp015`** *(Best Pure)* | `5013->10355` | 0.15 | Yes | 0.317 | 3.08 | 1.375 | 8 | 9.98 | **+0.109** |
| `fd34_weighted_bd_hp025` | `5013->10355` | 0.25 | Yes | 0.354 | 2.58 | 1.450 | 13 | 9.60 | **+0.161** |
| `fd34_logratio_raw_bd_hp015` | `5013->10355` | 0.15 | Yes | 0.312 | 3.26 | 1.206 | 4 | 5.05 | +0.055 |
| `fd24_ols_w_bd_hp015` *(OLS biased)* | `207->10355` | 0.15 | Yes | 0.326 | 3.64 | 2.062 | 7 | 0.89 | +0.203 *(v4 leak)* |
| `fd24_unb_w_bd_hp008` *(Unbiased)* | `207->10355` | 0.08 | Yes | 0.299 | 2.47 | 0.914 | 6 | 12.02 | +0.084 |
| `fd24_unb_w_bd_hp015` *(Unbiased)* | `207->10355` | 0.15 | Yes | 0.314 | 3.32 | 0.925 | 11 | 1.49 | +0.049 |
| `fd14_ols_unw_bd_hp015` *(OLS biased)* | `73->10355` | 0.15 | Yes | 0.292 | 6.26 | 1.794 | 3 | 11.45 | +0.471 *(v4 leak)* |
| `fd14_unb_w_bd_hp015` *(Unbiased)* | `73->10355` | 0.15 | Yes | 0.297 | 3.43 | 0.866 | 3 | 0.17 | -0.042 |
| `fd_multiband_34_24_hp015` | `5013+207->10k` | 0.15 | Yes | 0.311 | 3.46 | 0.963 | 7 | 5.75 | +0.050 |
| `cal10k_model_diff_hp020` *(Model Ref)* | `10355 vs FEM` | 0.20 | Yes | 0.339 | 3.50 | 2.728 | 5 | 21.21 | 1.000 |
| `hybrid_fd34_softprior_abs_g1` | `fd34+Cal10k` | 0.20 | Yes | 0.323 | 4.11 | 2.405 | 6 | 14.08 | 0.983 |
| `hybrid_fd34_softprior_signed_g1` | `fd34+Cal10k` | 0.20 | Yes | 0.327 | 4.83 | 2.888 | 5 | 5.64 | 0.979 |
| **`hybrid_fd34_softprior_signed_g2`** *(Best)* | `fd34+Cal10k` | 0.20 | Yes | **0.311** | **6.39** | **2.948** | 7 | 2.59 | 0.943 |
| `hybrid_fd34_joint_meas_eta010` | `fd34+Cal10k` | 0.20 | Yes | 0.315 | 3.08 | 2.794 | 6 | 23.35 | 0.911 |

---

## 4. Honest Assessment: Where fdEIT Succeeds vs. Its Physical Limits

1. **Where Pure fdEIT Succeeds:**
   - **Common-mode cancellation of wiring/geometry mismatch:** Even on channels where the physical phantom diverges dramatically from the nominal FEM (e.g., reciprocal swaps/mismatch on `{50,51}` and `{36,49}` that yield $>100\%$ residual against `vh_hom_acq` and require $5\times\text{MAD}$ model-residual pruning in `Cal10k`), `5013 Hz` and `10355 Hz` track identically ($r = 0.9998$), completely eliminating baseline model-mismatch error without any homogeneous scan.
   - **Distal bone segment localization & Hybrid support:** Under Huber + SNR + Reciprocity channel weighting and outer-shell boundary damping, `fd34` recovers a coherent distal inclusion ($9.98\text{ cm}^3$ at $[-0.96, +1.53, 4.84]\text{ cm}$, $z \in [3.02, 8.38]\text{ cm}$) matching the dominant plaster block in Calibrated $10\text{ kHz}$ ($z \in [3.00, 10.13]\text{ cm}$), with positive sign consistency (`pos_neg = 1.38..1.45` vs. negated `0.73..0.69`), and provides a constructive spatial soft-prior that boosts Hybrid `CNR_int` by **$+82.6\%$** (`3.50 -> 6.39`) at fixed interior regularization mean.
2. **Where Hardware Acquisition & Phantom Dispersion Limit Pure fdEIT:**
   - **`73 Hz` & `207 Hz` DFT Window Leakage:** Non-integer cycle counts ($1.2$ and $3.4$ cycles in $16.384\text{ ms}$) induce massive low-frequency spectral leakage, preventing wide-band $\alpha$-dispersion imaging across $73 \to 10355\text{ Hz}$ and restricting $207\text{ Hz}$ to the top $\sim 10\%$ highest-amplitude channels. Future acquisitions should increase record length (or use integer-cycle synchronous frequencies / Hann windowing + DC removal) for low frequencies.
   - **Small $5 \to 10\text{ kHz}$ Dispersion in Gelatin + Plaster:** Unlike biological skeletal muscle vs. cortical bone (Gabriel Cole-Cole $\beta$-dispersion), hydrated saline gelatin and plaster exhibit only $\sim 1.6\%$ amplitude and $\sim 1.8^\circ$ phase dispersion between $5013$ and $10355\text{ Hz}$. Consequently, pure `fd34` operates at low differential SNR compared to calibrated model-difference ($10\text{ kHz}$ vs. FEM), and reactive permittivity maps ($\Delta\varepsilon_r$) are dominated by residual inter-board phase skew ($\sim 0.7^\circ$ between Board 4 and Boards 1–3) rather than bone dielectric contrast ($r_{\text{cal},\varepsilon,\text{int}} \approx +0.01$).

---

## 5. Generated Deliverables (`track3_fdeit/`)
- [`run_track3.m`](run_track3.m) — Reproducible end-to-end benchmark and figure generation script.
- [`track3_summary.csv`](track3_summary.csv) — Quantitative metrics across all 31 tested configurations.
- [`best_track3.mat`](best_track3.mat) — Saved workspace containing `R_tbl`, pruning/binning/pair statistics, `dx_hyb_best`, `dx_fd34_best`, `dx_fd24_best`, `dx_cal_ref`, and EIDORS image structs.
- [`track3_fdeit_comparison.png`](track3_fdeit_comparison.png) — Multi-panel overview: DFT leakage by `|vh|` bin, inter-frequency scatter, coronal XZ slices (`fd24`, `fd34`, `Cal10k`, `Hybrid`), axial `Z = 6.0 cm` slice, and metric bar comparison.
- [`best_figures/`](best_figures/) — 6 standard PNGs (`track3_best_*`) for the best Track 3 candidate (`hybrid_fd34_softprior_signed_g2`).
- [`best_pure_figures/`](best_pure_figures/) — 6 standard PNGs (`track3_pure_fdeit_*`) for the best 100% reference-free pure fdEIT candidate (`fd34_weighted_bd_hp015`).
