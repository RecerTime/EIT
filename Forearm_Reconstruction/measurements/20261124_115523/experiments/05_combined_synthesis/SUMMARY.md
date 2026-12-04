# Combined Track 1 + 2 + 3 + 4 Synthesis Summary (`20261124_115523`)

This synthesis benchmark (`experiments/run_combined_synthesis.m`) evaluated six candidate combinations integrating the winning mechanisms from all four optimization tracks using the aligned physical electrode mapping (`measurements/20261124_115523/config_4x16_acquired_mapping.csv`, `27,869` nodes / `147,548` tetrahedra, background gelatin $\sigma_{\text{gel}} = 0.140\text{ S/m}$).

## Component Integration

| Track | Mechanism Tested | Key Result on `20261124_115523` |
| :--- | :--- | :--- |
| **Track 1 (Robust Real & Calibration)** | High-frequency average (`5013 + 10355 Hz` `(amp/ref)*cos(phase)`), automated fault pruning (`[16 22 26 30 31 41 42 43 50 51]` + `3.5*MAD` $\rightarrow M=1043$), 64-electrode log-gain calibration (`fit_loggain`, `lam_r=2.0`) | Global gain on `m_t1`: `corr=0.99628`, `res=0.0907`; `lg64`: `corr=0.99731`, `res=0.0790` |
| **Track 2 (Complex Permittivity)** | Complex scalar calibration + antisymmetric (`src - meas`) reciprocal phase de-skewing at `10355 Hz` + SNR-weighted `w_im_snr` & boundary shell weighting `shell_w` | `Im(10355 Hz)` reciprocity correlation improved from **`-0.005` to `+0.670`** on `m_t1` |
| **Track 3 (fdEIT Soft Support)** | Narrow-band difference (`5013 -> 10355 Hz`) interior support weighting (`fd_w=0.35`) | Neutral when paired with Track 4 nonlinear TV+Positivity+GN3 (`CNR_int=12.41` vs `12.52`) |
| **Track 4 (Boundary Decoupling + Priors)** | Volume-consistent sensitivity-floored NOSER + boundary shell decoupling (`d_bdry <= 0.35 cm`, `wb=0.35`) + anisotropic IRLS-TV (`bxy=1.0`, `bz=0.30`) + positivity penalty (`lpos=12`) + damped 3-step Gauss-Newton (`GN3`) | Suppresses positive artifacts (`p/n` up to `34.9`) and reaches realistic bone contrast (`min_dx = -0.1320 S/m`) |

## Quantitative Benchmark (`combined_summary.csv`)

| Candidate | $M$ | $\text{corr}_{\text{NL}}$ | $\text{rel\_res}_{\text{NL}}$ | BAR | $\text{CNR}_{\text{int}}$ | $E_- / E_+$ | $\min\Delta\sigma_{\text{int}}$ (S/m) | $\max\Delta\sigma_{\text{int}}$ (S/m) | Pieces (`0.35*min`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`C2_T1_lg64_db35_GN3` (Winner)** | **`1043`** | **`0.99844`** | **`0.06291`** | **`3.9227`** | **`12.191`** | **`34.91`** | **`-0.13200`** | **`+0.01502`** | **`4`** |
| `C1_T1_glob_db35_GN3` | `1043` | `0.99808` | `0.06767` | `3.9722` | `12.516` | `26.16` | `-0.13200` | `+0.01932` | `3` |
| `C6_T1_glob_Huber_GN3` | `1043` | `0.99798` | `0.06896` | `3.9830` | `12.159` | `34.96` | `-0.12842` | `+0.01273` | `3` |
| `C5_T1_glob_db35_fd34_GN3` | `1043` | `0.99808` | `0.06761` | `3.9511` | `12.413` | `25.90` | `-0.13200` | `+0.01957` | `3` |
| `C3_T4_glob_db35_GN3` | `1586` | `0.99372` | `0.11768` | `3.7229` | `8.392` | `21.37` | `-0.13200` | `+0.02919` | `7` |
| `C4_T1_glob_db50_Lin` | `1043` | `0.99249` | `0.13304` | `4.0697` | `3.659` | `5.03` | `-0.10701` | `+0.06420` | `3` |

## Winner Selection: `C2_T1_lg64_db35_GN3` + Track 2 De-Skewed Permittivity

`C2_T1_lg64_db35_GN3` is selected for integration into `reconstruct_from_measurement_csv.m` and `run_csv_reconstruction.m`:
1. **Best data fidelity**: Highest nonlinear forward correlation (`0.99844`) and lowest relative residual (`6.29%` vs `1477.2%` baseline).
2. **Contact-impedance bias removal (`lg64`)**: Visually eliminates the distal lower-left wall smear seen in `C1`/`C5` (`combined_comparison.png`), shifting the distal inclusion cleanly into the core (`cent = (+0.20, -0.06, 5.35) cm`, `7.93 cm^3`, `mean = -0.0514 S/m`) alongside the sharp proximal inclusion (`cent = (+0.36, +0.38, 15.33) cm`, `9.42 cm^3`, `mean = -0.0695 S/m`), with two small peripheral fragments (`0.12` and `0.11 cm^3`).
3. **Clean interior background**: Achieves `pos/neg = 34.91` and `CNR_int = 12.19`, confirming a flat gelatin interior (`max_dx_int = +0.015 S/m`).
4. **Complex admittivity pairing**: Pairs the calibrated conductivity volume with Track 2's de-skewed `10.355 kHz` permittivity reconstruction (`delta_eps_r`) for unified complex inspection.
