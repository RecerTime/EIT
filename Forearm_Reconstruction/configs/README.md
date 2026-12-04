# Forearm EIT 64-Electrode Placement Configurations

This directory holds the canonical 64-electrode spatial geometry CSV files for the 3D tapered forearm model ($z \in [0, 20]\text{ cm}$; truncated elliptical cone tapering linearly from $a_0 = 5.00\text{ cm}, b_0 = 4.25\text{ cm}$ at $z = 0\text{ cm}$ to $a_{20} = 3.00\text{ cm}, b_{20} = 2.25\text{ cm}$ at $z = 20\text{ cm}$).

Every configuration contains **64 electrodes** balanced evenly across **4 acquisition boards** (`16` electrodes per board: Boards `1`–`4`), allowing cross-board current injection (`Board(src) ~= Board(snk)`).

---

## CSV Schema

Each `config_*.csv` file contains a header row followed by 64 rows:

```csv
electrode_id,x,y,z,nx,ny,nz,board_id
```

| Column | Type | Description |
| :--- | :--- | :--- |
| `electrode_id` | integer (`1`–`64`) | 1-based electrode index referenced by stimulation/measurement pattern CSVs. |
| `x`, `y`, `z` | float (cm) | 3D surface contact coordinates on the forearm elliptical cone. |
| `nx`, `ny`, `nz` | float (unit vector) | Outward surface unit normal at `(x, y, z)` for CAD / Fusion 360 electrode placement. |
| `board_id` | integer (`1`–`4`) | Hardware multiplexer board assignment (`16` electrodes per board). |

---

## Configuration Summary

| File | Pattern Tag | Geometry & Board Layout | Notes |
| :--- | :--- | :--- | :--- |
| `config_4x16_standard.csv` | `c1` | **Standard 4x16 planar**: 4 rings $\times$ 16 electrodes at $z \in \{5.0497, 8.3665, 11.6832, 15.0000\}\text{ cm}$; `Board k = Ring k`. | Cross-ring drive only (in-ring electrodes share a board). |
| `config_4x16_interleaved.csv` | `c2` | **Interleaved 4x16 planar**: Same ring coordinates as standard 4x16, with cyclic board assignment `mod((e-1)+(r-1), 4) + 1` around each ring. | Enables in-ring adjacent injection without board conflicts. |
| `config_4x16_interleaved_renumbered.csv` | `c2` | **Renumbered interleaved 4x16**: Hardware-ordered numbering across the 4x16 interleaved ring geometry ($z \in \{5.0497, 8.3665, 11.6832, 15.0000\}\text{ cm}$). | Pairs with `patterns/pattern_c2_*_renumbered.csv` for hardware acquisition. |
| `config_8x8_staggered.csv` | `c3` | **8x8 staggered**: 8 rings $\times$ 8 electrodes over $z \in [4.0, 16.0]\text{ cm}$ with alternating $\pi/8$ angular stagger and 2 electrodes per board per ring. | Improved longitudinal sampling over 4x16 rings. |
| `config_16x4_dense.csv` | `c4` | **16x4 dense**: 16 rings $\times$ 4 electrodes over $z \in [3.5, 16.5]\text{ cm}$ with alternating $\pi/4$ angular stagger and cyclic board assignment. | Both in-ring and vertical neighbors reside on different boards. |
| `config_double_helix.csv` | `c5` | **Double helix**: 2 interleaved helical strands (32 electrodes/strand, 2.5 turns over $z \in [3.21875, 16.78125]\text{ cm}$). | Helix 1 alternates Boards 1–2; Helix 2 alternates Boards 3–4. |
| `config_quad_helix.csv` | `c6` | **Quad helix**: 4 interleaved helical strands (16 electrodes/strand, 2.0 turns over $z \in [3.4375, 16.5625]\text{ cm}$, phased by $\pi/2$). | One dedicated board per strand (`Helix h = Board h`). |
| `config_quasi_random.csv` | `c7` | **Quasi-random**: 64 Poisson-disk sampled electrodes ($\ge 1.35\text{ cm}$ spacing, $z \in [3.07086, 16.62215]\text{ cm}$, sorted by $z$) with cyclic boards `1..4`. | Breaks rotational symmetry to suppress structured artifacts. |
| `config_variable_pitch_helix.csv` | `c8` | **Variable-pitch helix**: 2 helical strands (32 electrodes/strand, 2.5 turns over $z \in [3.31494, 16.68506]\text{ cm}$) compressed toward mid-shaft ($z = 10\text{ cm}$). | Concentrates sensitivity around the central forearm cross-section. |
| `config_counter_rotating_bihelix.csv` | `c10` | **Counter-rotating bihelix**: 2 right-handed strands (Boards 1–2) + 2 left-handed strands (Boards 3–4), 2.0 turns over $z \in [3.4375, 16.5625]\text{ cm}$. | Creates crossing intersection nodes across opposite helical chiralities. |
| `config_hcp_rhombic_lattice.csv` | `c9` | **Champion HCP 8-ring rhombic lattice**: 8 rings $\times$ 8 electrodes over $z \in [3.5, 16.5]\text{ cm}$ with $\pi/8$ alternating stagger and Latin-square boards `mod((c-1)+2*(r-1), 4) + 1`. | **Overall benchmark champion**: all 6 nearest neighbors are cross-board; pairs with `patterns/pattern_c9_comb_diag_diam.csv` (2016 channels). |

---

## Usage

- **MATLAB mesh generation / loading**: `fmdl = build_placement_mesh(fullfile('configs', 'config_hcp_rhombic_lattice.csv'));` (uses cached refined meshes in `mesh_cache/`).
- **2D visualization**: `python tools/config_visualizer.py configs/config_hcp_rhombic_lattice.csv`
- **Fusion 360 CAD import**: Load any `configs/config_*.csv` via `tools/Fusion360_ImportElectrodes/`.
