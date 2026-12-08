# Hardware Measurement Session `20261126_143444` — Evaluation & Comparison vs. `20261124_115523`

**Raw Data:** [`Measurement Data/20261126_143444/data.csv`](../../../Measurement%20Data/20261126_143444/data.csv) (`1,344` rows, `48` diagonal stimulations × `28` pairs)  
**Pattern:** `pattern_c2_diagonal_filtered_renumbered.csv`  
**Frequencies (`AD_coherent.py`):** `473.02, 1022.34, 4974.37, 9979.25 Hz`  
**Hardware Change Tested:** `~5×` analog amplifier connected to the measurement signal path only (not `ref`), paired with `AD_coherent.py`.  
**Pipeline Used:** Identical to `20261124_115523` winner (`C2_T1_lg64_db35_GN3` + Track 2 de-skewed permittivity via `reconstruct_from_measurement_csv.m`).

---

## 1. Executive Summary: Performance Verdict

**Result: Performance degraded severely (no usable bone reconstruction) — caused by a massive ~+80 mV in-phase common-mode / single-ended feedthrough introduced by the analog amplifier wiring, NOT by `AD_coherent.py`.**

While `AD_coherent.py` cleanly improved the **drive-reference channel** (`ref` stability improved dramatically: `max/median(ref)` dropped from **`30.24×`** down to **`1.71×`**, with `0` electrodes exceeding the `2.0×` open-contact threshold), the **measured signal channel** (`rms`) jumped by **`~1,100×`** (median `0.072 mV` → `79.95 mV`), stayed **100% positive** (`phase ∈ [-8.2°, +3.0°]`, `0/1344` polarity reversals), and became dominated by a `vns ≈ +1.42` common-mode offset rather than the differential electrode voltage $V(m_+) - V(m_-)$.

---

## 2. Side-by-Side Quantitative Comparison (`20261124_115523` vs. `20261126_143444`)

| Metric | `20261124_115523` (Winner `C2_T1_lg64_db35_GN3`) | `20261126_143444` (Same Pipeline, `AutoPrune=true`) | `20261126_143444` (Same Pipeline, `AutoPrune=false`) |
| :--- | :---: | :---: | :---: |
| **Total / Used Channels ($M$)** | `1043 / 2176` | `0 / 1344` *(all 64 elecs `< 0.80`)* | `1344 / 1344` |
| **Matched Clean-Elec Diagonal `corr(vh, vns_hf)`** (`M=722`) | **`+0.98700`** | — | **`+0.22404`** |
| **Nonlinear Forward Correlation ($\text{corr}_{\text{NL}}$)** | **`0.99844`** | — | `0.14681` |
| **Nonlinear Relative Residual ($\text{rel\_res}_{\text{NL}}$)** | **`0.06291` (6.3%)** | — | `129.865` (12,986%) |
| **Boundary-to-Interior Ratio (`BAR`)** | `3.923` | — | `1.041` |
| **$E_- / E_+$ (Negative Bone / Positive Artifact)** | **`34.91`** | — | **`0.052`** *(dominated by positive wall/interior artifacts)* |
| **$\min \Delta\sigma_{\text{int}}$ / $\max \Delta\sigma_{\text{int}}$ (S/m)** | `-0.1320 / +0.0150` | — | `-0.1320 / +0.1600` *(clipped at bounds)* |
| **Drive Reference Health (`max/med(ref)` at ~10 kHz)** | `30.24×` (`3` bad_ref elecs `[16, 26, 30]`) | **`1.71×` (`0` bad_ref elecs > 2×)** | **`1.71×` (`0` bad_ref elecs > 2×)** |
| **Measured RMS Median (~10 kHz)** | `0.072 mV` (diag) / `0.050 mV` (all) | `79.95 mV` (**~1,100× higher**, not 5×) | `79.95 mV` |
| **Measured Phase Range (~10 kHz)** | `[-180°, +180°]` (bipolar differential) | `[-8.2°, +3.0°]` (**0 polarity flips**) | `[-8.2°, +3.0°]` |

---

## 3. Root-Cause Diagnosis of the `~5×` Amplifier Issue

Diagnostic correlation testing against the 3D FEM electrode potentials (`diag_20261126.m`) reveals why the signal failed:

1. **Expected vs. Actual Amplitude Gain (`5×` vs. `1,100×`):**
   - In `20261124_115523`, the diagonal differential measurements at `10355 Hz` had `median(rms) = 0.072 mV` and `median(|vns|) ≈ 0.0038`, switching sign (`+` / `−`, phase near `0°` or `±180°`) depending on whether $V(m_+) > V(m_-)$ or $V(m_+) < V(m_-)$.
   - With `AD_coherent.py` (`4×` per-tone current) + `5×` amplifier gain, the expected differential voltage is `~1.4 mV` (`20×` higher), still **bipolar** (`phase ≈ 0°` or `±180°`).
   - Instead, `20261126_143444` recorded `median(rms) = 79.95 mV` (`vns = rms/ref` clustered tightly around **`+1.42 ± 0.23`**, range `[+0.03, +2.38]`) with **zero** phase inversions (`|phase| < 8.2°` on all 1,344 rows).
2. **Common-Mode / Single-Ended Amplifier Behavior:**
   - Correlating `vns` against the FEM forward potentials shows:
     - Differential $V(m_+) - V(m_-)$: **`r = +0.172`**
     - Single-ended $V(m_+) - V(\text{snk})$: **`r = +0.326`** (nearly 2× higher than differential!)
     - Common-mode $V_{\text{cm}} - V(\text{snk})$: **`r = +0.275`**
   - A multi-linear regression gives:
     $$\text{vns} \approx 0.908 + 0.105 \, V_{\text{diff}} + 0.137 \, (V_{\text{cm}} - V_{\text{snk}})$$
   - This is the classic signature of **connecting a single-ended (non-differential) amplifier—or a differential amplifier with poor CMRR / grounded inverting input—across the floating `Meas+` / `Meas−` crosspoint bus**. Grounding `Meas−` (or lacking a true high-CMRR instrumentation amplifier like INA128/AD8421) converts the ~15–20 mV common-mode voltage of the phantom into a ~80 mV in-phase output that completely swamps the ~1 mV differential EIT signal.

---

## 4. What *Did* Improve (from `AD_coherent.py`)

- **Clean `ref` Channel & No Low-Frequency Leakage:** All 4 coherent frequencies (`473, 1022, 4974, 9979 Hz`) show smooth, monotonic dispersion in `ref` (`73.8 → 65.8 → 58.3 → 56.9 mV`) with `max/med(ref) = 1.71` (`0` severe open-contact spikes above `2.0×`).
- **Low Phase Jitter:** The phase across all 1,344 rows has very tight variance (`std ~ 1.5°`), confirming that coherent bin-locked single-tone acquisition (`AD_coherent.py`) eliminated the DFT spectral leakage seen at `73 Hz` and `207 Hz` in `20261124_115523`.

---

## 5. Recommended Next Steps

1. **Verify the Amplifier Topology:** Confirm whether the analog amplifier is **single-ended** (ground-referenced BNC/input) or a true **differential instrumentation amplifier**. If it is single-ended, its ground shorts `Meas−` to system ground and injects the full common-mode voltage into the measurement.
2. **Run a Baseline Without the Amplifier (`AD_coherent.py` Only):** Take one scan with `AD_coherent.py` and **no external amplifier** (relying on AD3's true differential input `1+/1−` + `AD_coherent.py`'s `4×` single-tone current boost and coherent averaging). That isolates the `AD_coherent.py` SNR gain cleanly.
3. **If Using an External Amplifier:** Use a **true differential instrumentation amplifier** (e.g., INA128 / AD8421 / INA826, CMRR > 90 dB at 10 kHz, gain = 5–10×) with a proper reference/bias return path so `Meas+` and `Meas−` stay balanced and differential.

---

## 6. Generated Figures (`figures/`)

- [`figures/recon_20261126_143444_voltages.png`](figures/recon_20261126_143444_voltages.png) — Clearly shows the constant `+1.4` offset mismatch vs. the bipolar FEM forward model.
- [`figures/recon_20261126_143444_cross_sections.png`](figures/recon_20261126_143444_cross_sections.png) — Resulting corrupted cross-sections (`E-/E+ = 0.052`).
- [`figures/recon_20261126_143444_3d_bones.png`](figures/recon_20261126_143444_3d_bones.png) — 3D rendering.
