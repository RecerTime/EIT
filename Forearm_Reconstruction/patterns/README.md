# Ground Truth EIT Patterns (Acquisition & Reconstruction)

This directory contains the **canonical, high-SNR ground-truth stimulation and measurement pattern files** for 64-electrode 3D forearm EIT.

> **Crucial Rule**: The exact same pattern CSV file must be used for **both** physical hardware acquisition (Host PC) and finite element image reconstruction (EIDORS).

---

## Directory Overview

* **File Count**: 35 pattern definitions across Configurations 1 through 10.
* **Format**: Standard CSV
  ```csv
  stim_id, src_elec, snk_elec, meas_pos_elec, meas_neg_elec
  ```
  *(Compatible with both `src_elec`/`snk_elec` and `stim_pos`/`stim_neg` parsers in `control.py` and `load_eidors_pattern_from_csv.m`)*.
* **Hardware Constraint**: Strictly satisfies `Board(src_elec) != Board(snk_elec)` across 100% of stimulation pairs.
* **SNR Optimization**: Distant, zero-sensitivity measurement pairs ($|\Delta z| > 3.5\text{ cm}$) are pruned, maximizing dynamic range and sensitivity to bone conductivity changes.

---

## Configuration Mapping

| Config Tag | Configuration Name | Recommended / Winning Pattern CSV | Description |
| :--- | :--- | :--- | :--- |
| **`c1`** | `config_4x16_standard` | `pattern_c1_comb_diag_vert.csv` | Combined Diagonal + Vertical cross-ring drive |
| **`c2`** | `config_4x16_interleaved` | `pattern_c2_comb_inring_diag.csv` | Combined In-Ring Adjacent + Diagonal drive |
| **`c3`** | `config_8x8_staggered` | `pattern_c3_comb_inring_stagg.csv` | Combined In-Ring + Staggered Pitch drive |
| **`c4`** | `config_16x4_dense` | `pattern_c4_comb_spiral_vert.csv` | Combined Helical Spiral + Vertical drive |
| **`c5`** | `config_double_helix` | `pattern_c5_comb_polar_pitch.csv` | Combined Polar Cross-Strand + Pitch drive |
| **`c6`** | `config_quad_helix` | `pattern_c6_comb_triple_quad.csv` | Triple Quad-Helix combined mode |
| **`c7`** | `config_quasi_random` | `pattern_c7_comb_near_del.csv` | Combined Nearest-Neighbor + Delaunay drive |
| **`c8`** | `config_variable_pitch_helix` | `pattern_c8_comb_polar_pitch.csv` | Focal Polar + Pitch drive on dense bone region |
| **`c9`** | `config_hcp_rhombic_lattice` | **`pattern_c9_comb_diag_diam.csv`** | **WINNING OVERALL SETUP** (Rhombic Diagonal + Diametric Pitch, 2016 channels, Dice > 0.84) |
| **`c10`** | `config_counter_rotating_bihelix`| `pattern_c10_comb_diam_polar.csv` | Opposed Diametric + Polar intersection drive |

---

## How to Use

### 1. In Host PC Hardware Software (`hostpc/control.py`)
```python
control = Control(logger)
control.csv_measurement("Forearm_Reconstruction/patterns/pattern_c9_comb_diag_diam.csv")
```

### 2. In MATLAB / EIDORS Simulation & Reconstruction
```matlab
pat_csv = fullfile('Forearm_Reconstruction', 'patterns', 'pattern_c9_comb_diag_diam.csv');
stim = load_eidors_pattern_from_csv(pat_csv, 64);
fmdl.stimulation = stim;
```
