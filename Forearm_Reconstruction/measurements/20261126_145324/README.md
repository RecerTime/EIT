# Hardware Measurement Session `20261126_145324` (`AD_coherent`, No Amplifier) — Evaluation & Comparison

**Raw Data:** [`Measurement Data/20261126_145324/data.csv`](../../../Measurement%20Data/20261126_145324/data.csv) (`1,344` rows, `48` diagonal stimulations × `28` pairs)  
**Pattern:** `pattern_c2_diagonal_filtered_renumbered.csv`  
**Frequencies (`AD_coherent.py`):** `473.02, 1022.34, 4974.37, 9979.25 Hz`  
**Pipeline Used:** Exact `C2_T1_lg64_db35_GN3` + Track 2 de-skewed permittivity (`reconstruct_from_measurement_csv.m`).

---

## 1. Executive Summary

Removing the external amplifier and running **`AD_coherent.py` alone** immediately restored full bipolar differential signal integrity and delivered **major raw-data and low-frequency SNR gains** over `20261124_115523`:

- **Massive Low-Frequency Rescue:** Unpruned forward correlation at the lowest frequency jumped from **`-0.004`** (`73 Hz`) and **`+0.145`** (`207 Hz`) in `20261124_115523` to **`+0.9095`** (`473 Hz`) and **`+0.9204`** (`1022 Hz`) in `20261126_145324` — making all 4 frequencies usable for multi-frequency / fdEIT analysis.
- **Unpruned High-Frequency Correlation:** Jumped from **`+0.1634`** (`20261124_115523`, dominated by `e=26`) to **`+0.9242`** (`9979 Hz`, all `1,344` channels unpruned).
- **Signal Amplitude & Reference Stability:** Median differential RMS rose **`~3.5×`–`5×`** (`0.050–0.072 mV` → `0.249 mV`) with `max/med(ref)` dropping from **`30.24×`** down to **`1.54×`** (`0` open-contact `bad_ref` outliers — `e=16` and `e=26` are now clean!).
- **Cleaner Interior Background & Lower Boundary Artifacts:** `E-/E+` improved from **`34.91` → `49.72`** (`+42%`) and `BAR` dropped from **`3.92` → `3.21`**, while recovering **5 connected bone segments** spanning distal (`z = 3.2–9.1 cm`), mid-shaft (`z = 7.7–12.3 cm`), and proximal (`z = 13.6–16.2 cm`) regions.
- **Why `CNR_int` (`7.77` vs `12.19`) and `nl_corr` (`0.9971` vs `0.9984`) are slightly lower than `20261124_115523`:** `20261126_145324` used the **diagonal-only** pattern (`1,344` total / `756` kept channels) instead of the **combined in-ring + diagonal** pattern (`2,176` total / `1,043` kept channels) used in `20261124_115523`.

---

## 2. Three-Way Comparison (`20261124_115523` vs. `20261126_143444` vs. `20261126_145324`)

| Metric | `20261124_115523` (Old `AD.py`, Comb Pattern) | `20261126_143444` (`AD_coherent` + 5× Amp, Diag) | `20261126_145324` (`AD_coherent`, No Amp, Diag) |
| :--- | :---: | :---: | :---: |
| **Pattern / Total Rows** | `comb_inring_diag` (`2,176`) | `diagonal_filtered` (`1,344`) | `diagonal_filtered` (`1,344`) |
| **Kept Channels ($M$)** | `1,043 / 2,176` (`47.9%`) | `0 / 1,344` *(pruned all)* | **`756 / 1,344` (`56.3%`)** |
| **Bad Electrodes Detected** | `10`: `[16 22 26 30 31 41 42 43 50 51]` | `64` *(common-mode offset)* | **`8`**: `[22 30 31 41 42 43 50 51]` *(0 `bad_ref`!)* |
| **Median RMS (~10 kHz)** | `0.050 mV` (`0.072 mV` diag) | `79.95 mV` *(common-mode)* | **`0.249 mV` (`~3.5–5×` gain)** |
| **Drive `ref` `max/med` (~10 kHz)** | `30.24×` (`e=16, 26, 30` bad) | `1.71×` | **`1.54×` (`0` bad_ref)** |
| **Unpruned `corr(vh, vns)` — f1** | `-0.004` (`73 Hz`) | `+0.092` (`473 Hz`) | **`+0.9095` (`473 Hz`)** |
| **Unpruned `corr(vh, vns)` — f2** | `+0.145` (`207 Hz`) | `+0.130` (`1022 Hz`) | **`+0.9204` (`1022 Hz`)** |
| **Unpruned `corr(vh, vns)` — f3** | `+0.163` (`5013 Hz`) | `+0.165` (`4974 Hz`) | **`+0.9241` (`4974 Hz`)** |
| **Unpruned `corr(vh, vns)` — f4** | `+0.163` (`10355 Hz`) | `+0.172` (`9979 Hz`) | **`+0.9242` (`9979 Hz`)** |
| **Nonlinear Forward `nl_corr`** | `0.99844` | `0.14681` *(unpruned)* | **`0.99710`** |
| **Nonlinear Residual `nl_rel_res`** | `0.06291` (`6.3%`) | `129.86` | **`0.09123` (`9.1%`)** |
| **Boundary-to-Interior (`BAR`)** | `3.923` | `1.041` | **`3.214`** *(better)* |
| **Interior CNR (`CNR_int`)** | `12.19` | `42.15` *(saturated artifact)* | **`7.77`** |
| **$E_- / E_+$ (Bone / Artifact)** | `34.91` | `0.052` | **`49.72`** *(+42% cleaner!)* |
| **$\min / \max \Delta\sigma_{\text{int}}$ (S/m)** | `-0.1320 / +0.0150` | `-0.1320 / +0.1600` | **`-0.1320 / +0.0243`** |
| **Detected Bone Pieces (`0.35*min`)** | `4` | `8` *(noise)* | **`5`** *(includes mid-shaft!)* |

---

## 3. Persistent Wiring Faults Confirmed Across Sessions

Notice that the exact same **8 miswired / polarity-fault electrodes** `[22, 30, 31, 41, 42, 43, 50, 51]` appeared in **both** `20261124_115523` and `20261126_145324`, while the two high-impedance contact faults (`e=16`, `e=26`) disappeared in the new run. Fixing those 8 physical wiring/pinout connections and running `AD_coherent.py` on the full `comb_inring_diag` (`2,176`-channel) pattern will recover nearly all `2,176` channels.

---

## 4. Reconstructed 3D Connected Bone Segments (`20261126_145324`)

| Piece | Elements | Volume ($\text{cm}^3$) | Centroid `(x, y, z)` (cm) | Z-Span (cm) | Mean $\Delta\sigma$ (S/m) | Spatial Region |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **#1** | `1846` | `23.30` | `(+1.42, +0.23, 5.30)` | `[3.16, 9.12]` | `-0.0586` | Distal-to-lower-mid bone |
| **#2** | `609` | `1.57` | `(-2.06, -0.97, 14.72)` | `[13.62, 16.19]` | `-0.0639` | Proximal Ulna side |
| **#3** | `273` | `0.44` | `(+1.83, +1.82, 11.48)` | `[10.69, 12.28]` | `-0.0640` | Mid-shaft Radius side |
| **#4** | `35` | `0.40` | `(+0.73, +0.84, 14.95)` | `[14.39, 15.67]` | `-0.0497` | Proximal Radius side |
| **#5** | `78` | `0.10` | `(-2.87, +1.48, 8.19)` | `[7.71, 8.63]` | `-0.0534` | Mid-distal fragment |

---

## 5. Generated Figures (`figures/`)
- [`figures/recon_20261126_145324_voltages.png`](figures/recon_20261126_145324_voltages.png)
- [`figures/recon_20261126_145324_cross_sections.png`](figures/recon_20261126_145324_cross_sections.png)
- [`figures/recon_20261126_145324_3d_bones.png`](figures/recon_20261126_145324_3d_bones.png)
