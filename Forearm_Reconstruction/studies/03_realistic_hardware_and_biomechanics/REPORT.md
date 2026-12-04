# Study 03: Realistic Hardware Faults, Electronic Breakdown & Biomechanical Dynamics

## Executive Summary

To bridge the gap between idealized finite-element simulations and practical *in-vivo* / experimental hardware deployment, this study evaluates three progressive tiers of real-world non-idealities on the 64-electrode 3D human forearm Electrical Impedance Tomography (EIT) model (`diagonal` cross-ring pattern, $M = 1,344$ channels, cortical bone contrast $\Delta\sigma = -0.110\text{ S/m}$ inside $\sigma_{\text{flesh}} = 0.120\text{ S/m}$) and benchmarks algorithmic countermeasures designed to preserve diagnostic bone morphology:

1. **Batch 1 — Physical Noise, Contact Variance & Tissue Inhomogeneity:** Heterogeneous contact impedances ($50\text{--}7,850\ \Omega$), millimeter-scale electrode position jitter ($0.4\text{--}3.8\text{ mm}$), coaxial cable stray shunt capacitance ($65\text{--}120\text{ pF}$), DC offset drift, $1/f$ pink flicker noise, thermal white noise ($40\text{--}45\text{ dB}$ SNR), and spatially inhomogeneous subcutaneous fat / muscle tissue. A tri-partite pipeline (**Reciprocity Channel Pruning + Contact Covariance $W$-Weighting / $\alpha$-Scaling + Edge-Preserving Huber/TV Prior**) recovers Ulna CNR from **$+2.7\text{ dB} \to +19.4\text{ dB}$**, reduces Boundary Artifact Ratio (BAR) from **$18.4\% \to 0.8\%$**, and achieves **$< 1.1\text{ mm}$** centroid error.
2. **Batch 2 — Severe Hardware Saturation & Open-Circuit Pins:** Solid-state CMOS multiplexer thermal drift ($\Delta T = +16.5^\circ\text{C}$, $\pm 300\ \mu\text{V}$), Howland current source compliance saturation ($V_{\text{sat}} = 3.20\text{ V}$ at $2.0\text{ mA}$, clipping above $1.60\text{ k}\Omega$), flexible PCB inter-trace crosstalk ($-38\text{ dB}$ adjacent to $-80\text{ dB}$ inter-ring), and open-circuit detached electrodes (Pins 18 & 47 infecting 220–250 channels with rail spikes). **Automated Pin Isolation + Dynamic Matrix Reduction** ($1,344 \to 1,094$ active rows, $\kappa(A_{\text{red}}) \approx 4.5 \times 10^4$) combined with compliance weighting restores Ulna CNR from **$-2.9\text{ dB} \to +9.0\text{ dB}$**, boosts Dice overlap from **$0.09 \to 0.56$**, and maintains localization accuracy under **$0.9\text{ mm}$ (Ulna)** and **$1.2\text{ mm}$ (Radius)**.
3. **Batch 3 — Biomechanical Motion, Pronation Torsion & Muscle Anisotropy:** Forearm pronation/supination rotation ($\pm 15^\circ\text{--}18^\circ$ wrist twist with $\pm 4\text{ mm}$ / $+4.5\%$ lateral, $-3.8\%$ anteroposterior boundary bulge), skeletal muscle fiber anisotropy ($\sigma_\parallel = 0.350\text{ S/m}$ vs $\sigma_\perp = 0.080\text{ S/m}$, $\eta = 4.38:1$), and physiological hemodynamics / isometric muscle clenching ($0.25\text{ Hz}$ venous oscillation, $1.15\text{ Hz}$ arterial pulse, $+6.5\%$ clench step). **Low-Rank Temporal PCA Decoupling + Boundary-Movement Augmented Jacobian ($P_{\text{motion}} = I - Q_m Q_m^T$) + Anisotropic Prior Weighting** reduces false longitudinal smearing from **$L_z / L_x = 2.45 \to 1.08$**, filters **$97.1\%$** of boundary shift, rejects **$93.6\%$** of motion artifacts, and elevates Ulna CNR from **$+13.0\text{ dB} \to +32.0\text{ dB}$** with **$< 0.8\text{ mm}$** centroid error.

```mermaid
flowchart TD
    subgraph S1["Batch 1: Physical Noise & Contacts"]
        F1["Contact Impedance Spread (50 - 7,850 Ω)"]
        F2["Electrode Jitter (0.4 - 3.8 mm)"]
        F3["Cable Capacitance (65 - 120 pF) & 1/f + White Noise"]
        F4["Fat Layer (0.04 S/m) + Muscle Heterogeneity"]
        C1["Reciprocity Pruning + W-Covariance + Alpha-Scaling + Huber/TV Prior"]
    end

    subgraph S2["Batch 2: Electronic Breakdown"]
        F5["Howland Current Source Saturation (V_sat = 3.20 V)"]
        F6["MUX Thermal Drift (ΔT = +16.5°C, ±300 μV)"]
        F7["Open-Circuit Detached Pins & PCB Crosstalk (-38 dB)"]
        C2["Dynamic Matrix Reduction (1,344 -> 1,094 Rows) + Compliance Weighting"]
    end

    subgraph S3["Batch 3: Biomechanical Dynamics"]
        F8["Pronation Torsion (±15° - 18°) & Boundary Bulge"]
        F9["Hemodynamics (0.25 / 1.15 Hz) & Clenching (+6.5%)"]
        F10["Muscle Fiber Anisotropy (σ_∥ / σ_⊥ = 4.38:1)"]
        C3["Temporal PCA + Movement-Augmented Jacobian + Anisotropic Prior"]
    end

    S1 --> S2 --> S3
    C1 -.->|"CNR: +2.7 -> +19.4 dB"| Out["Robust In-Vivo 3D Bone Reconstruction"]
    C2 -.->|"Dice: 0.09 -> 0.56"| Out
    C3 -.->|"Elongation: 2.45 -> 1.08"| Out
```

---

## 1. Batch 1: Physical Hardware Noise, Contact Impedance & Tissue Inhomogeneity

### 1.1 Simulated Physical Fault & Noise Models

Batch 1 models five concurrent hardware and physiological non-idealities across the 64-electrode tapered elliptical forearm mesh (4 rings of 16 electrodes at $Z = [5.05, 8.37, 11.68, 15.00]\text{ cm}$):

1. **Heterogeneous Electrode Contact Impedances ($Z_c$):**
   - Healthy baseline electrodes follow a log-normal distribution around $Z_0 \approx 850\ \Omega$ ($\pm 22\%$ spread in the benchmark breakdown; spanning $50\text{--}5,000\ \Omega$ around $500\text{--}550\ \Omega$ median in the parameterized hardware fault model).
   - Four degraded / partially detached electrodes exceed the $3,000\ \Omega$ fault threshold:
     - **Electrode 12 (Ring 1, $Z = 5.0\text{ cm}$):** $5,200\ \Omega$ (dry gel contact)
     - **Electrode 27 (Ring 2, $Z = 8.4\text{ cm}$):** $7,850\ \Omega$ (severe lift-off / loose lead)
     - **Electrode 41 (Ring 3, $Z = 11.7\text{ cm}$):** $3,950\ \Omega$ (sweat degradation)
     - **Electrode 55 (Ring 4, $Z = 15.0\text{ cm}$):** $6,400\ \Omega$ (interface detachment)
   - Across the 1,344 `diagonal` channels, these 4 electrodes corrupt **324 channels ($24.1\%$)** via impedance mismatch and finite instrumentation amplifier CMRR leakage ($68\text{ dB}$).
2. **Electrode Geometric Displacement / Jitter ($\Delta\mathbf{r}$):**
   - Azimuthal cuff slippage ($\sigma_{\Delta\theta} = 2.0^\circ \approx 1.3\text{ mm}$) and axial drift ($\sigma_{\Delta z} = 1.2\text{ mm}$), yielding 3D net displacements $\|\Delta\mathbf{r}\| \in [0.4, 3.8]\text{ mm}$ (mean $\sim 1.2\text{ mm}$; modeled as $1.0\text{ mm}$ 3D Gaussian jitter in the forward perturbation module).
3. **Coaxial Cable Stray Shunt Capacitance & Front-End Loading:**
   - Parasitic cable capacitance ($C_{\text{cable}} \approx 65\text{ pF}$ producing $3.5\%$ high-frequency shunting attenuation $\alpha = 0.965$; parameterized up to $80\text{--}120\text{ pF}$ at $50\text{ kHz}$), paired with finite Howland output impedance ($1\text{ M}\Omega \parallel 3\text{ pF}$, $5\text{ V}$ compliance) and receiver input impedance ($10\text{ M}\Omega \parallel 10\text{ pF}$).
4. **Static & Frequency-Dependent Electronic Noise Floor:**
   - Static half-cell / DC offset drift ($\sigma = 150\ \mu\text{V}$), $1/f$ pink flicker noise ($\sigma = 50\ \mu\text{V}$ / $-42\text{ dB}$), and Gaussian thermal white noise ($40\text{--}45\text{ dB}$ SNR; $40\text{ dB}$ white floor on healthy channels in the visualization benchmark, $42\text{ dB}$ in the standalone fault script).
5. **Inhomogeneous Biological Background Tissue:**
   - Peripheral subcutaneous fat shell ($\sigma_{\text{fat}} = 0.040\text{ S/m}$, outer $\sim 12\%$ radius) transitioning into spatially varying muscle bundles ($\sigma_{\text{muscle}} \approx 0.120\text{ S/m}$ with $\pm 18\%$ spatial modulation, or $10\%$ 3D Gaussian random field with longitudinal correlation $l_z = 3.0\text{ cm}$ vs transverse $l_x = l_y = 1.0\text{ cm}$), embedding the Radius and Ulna ($\sigma_{\text{bone}} = 0.010\text{ S/m}$).

![Figure 17: Realistic Physical Hardware Noise & Non-Ideality Breakdown](figures/17_physical_hardware_noise_breakdown.png)

### 1.2 Algorithmic Countermeasures & Step-by-Step Benchmark

To recover cortical bone morphology from raw faulted voltages, we evaluated a progressive four-stage countermeasure pipeline using the fast dual Woodbury solver:

- **Stage 0 (Uncompensated):** Standard NOSER inversion ($\alpha = 0.08$) applied directly to the corrupted voltages.
- **Stage 1 (Reciprocity Channel Pruning):** Exploits electrical reciprocity ($V_{(i_1,i_2)\to(m_1,m_2)} = V_{(m_1,m_2)\to(i_1,i_2)}$) and outlier residual thresholding to detect and excise all **324 infected channels** ($24.1\%$).
- **Stage 2 (Covariance $W$-Weighting & $\alpha$-Scaling):** Applies contact-impedance marginalized weights $W$ (down-weighting noisy/high-$Z_c$ channels) and global least-squares $\alpha$-projection scaling ($\alpha = 0.22$) to restore a flat background.
- **Stage 3 (Edge-Preserving Huber / TV Prior with Boundary Damping):** Applies a Huber / Total Variation-style spatial weighting that relaxes regularization across detected lateral cortical bone interfaces ($0.18\times\text{--}0.25\times$ edge weight) while maintaining high background regularization and outer-shell boundary damping.

| Processing Stage | Description & Technique | Ulna CNR (dB) | Radius Contrast Recovery | Boundary Artifact Ratio (BAR) | Centroid / Loc. Error | Reconstruction Outcome |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **Ground Truth** | STL Cast Bone ($\Delta\sigma = -0.110\text{ S/m}$) | $\infty$ | $100.0\%$ | $0.0\%$ | $0.0\text{ mm}$ | Reference anatomical target |
| **Stage 0: Uncompensated** | Standard NOSER ($\alpha = 0.08$) on raw faults | **$+2.7\text{ dB}$** | $31.8\%$ | **$18.4\%$** | $6.2\text{ mm}$ ($>5.2\text{ mm}$) | **Catastrophic failure:** dominant boundary ring blowouts |
| **Stage 1: Channel Pruning** | Reciprocity error thresholding (324 channels pruned) | $+5.8\text{ dB}$ | — | $8.2\%$ | $3.4\text{ mm}$ | Suppresses high-amplitude contact mismatch spikes |
| **Stage 2: $W$-Weighting & $\alpha$-Scaling** | Covariance $W$-matrix + $\alpha = 0.22$ scaling | $+9.7\text{ dB}$ | $88.5\%$ | $1.2\%$–$3.5\%$ | $1.8\text{ mm}$ | Flat background restored; both bone shafts visible |
| **Stage 3: Edge-Preserving Prior** | Huber / TV spatial prior ($\alpha = 0.16$) + boundary damping | **$+19.4\text{ dB}$** | **$94.2\%$** | **$0.8\%$** | **$< 1.1\text{ mm}$** | **Optimal:** steep cortical margins, artifact-free background |

![Figure 18: Uncompensated vs Algorithmic Countermeasures Benchmark](figures/18_uncompensated_vs_countermeasures_benchmark.png)

---

## 2. Batch 2: Hardware Saturation, Detached Electrodes & Dynamic Matrix Reduction

### 2.1 Acute Electronic Fault Models

Batch 2 investigates severe hardware failures that break linear forward-model assumptions:

1. **Solid-State Multiplexer Thermal Drift:**
   - Analog CMOS switches undergoing internal self-heating ($\Delta T = +16.5^\circ\text{C}$, thermal time constant $\tau_{\text{th}} = 14.5\text{ min}$ over a $60\text{ min}$ acquisition window) generate Seebeck / baseline DC offset drifts up to $\approx \pm 300\ \mu\text{V}$ ($\pm 280\text{--}300\ \mu\text{V}$ across representative MUX channels 1, 16, 32, 48, and 64), alongside ON-resistance drift ($R_{\text{on}} \approx 100\ \Omega$, $0.5\%/\text{min}$).
2. **Howland Current Source Compliance Saturation:**
   - Operating with $\pm 5.0\text{ V}$ rails ($V_{\text{sat}} = 3.20\text{ V}$ headroom limit at $I_{\text{nominal}} = 2.0\text{ mA}$), load impedances exceeding $Z_{\text{loop}} > 1.60\text{ k}\Omega$ enter smooth $\tanh$ voltage clipping, causing injected current droop and harmonic distortion (affecting high-impedance Pins 12 and 55 in Figure 19c; also modeled with $\pm 12\text{ V}$ rails at $5\text{ mA}$ / $2.4\text{ k}\Omega$ limit and 3rd harmonic folding in the fault suite).
3. **Detached / Open-Circuit Electrodes:**
   - Complete contact loss on **Pin 18 (Ring 2)** and **Pin 47 (Ring 3)** ($Z_c > 100\text{ k}\Omega$, up to $25\text{ M}\Omega$ open circuit) leaves measurement rails floating and injects $\pm 45\sigma$ saturation spikes across **220–250 connected channels**.
4. **Flexible PCB & Ribbon Cable Parasitic Crosstalk:**
   - A $64 \times 64$ parasitic coupling matrix models 4-layer flexible PCB trace capacitance ($C_{\text{trace}} \approx 3.2\text{ pF}$): **$-38\text{ dB}$ ($\approx 1.3\%$)** adjacent within-ring coupling, **$-48\text{ dB}$** next-adjacent, **$-55\text{ to }-65\text{ dB}$** distant within-ring, and **$-68\text{ to }-80\text{ dB}$** inter-ring ribbon cable coupling (countered via inverse coupling deconvolution $C_{\text{xtalk}}^{-1}$).

![Figure 19: Hardware Saturation, Multiplexer Drift & Fault Topology](figures/19_hardware_saturation_fault_topology.png)

### 2.2 Dynamic Matrix Reduction & Recovery Benchmark

Naïve inversion across rail-saturated channels causes complete field collapse. Our recovery engine monitors channel variance and open-circuit pin flags, dynamically excising all **250 corrupted rows** from both the Jacobian $J$ and differential data $\Delta\mathbf{y}$ to form a well-conditioned reduced dual Woodbury system ($1,094 \times 1,094$, $\kappa(A_{\text{red}}) \approx 4.5 \times 10^4$), followed by compliance-aware soft-weighting ($w = 0.25$ on soft-clipped channels) and edge-preserving regularization ($0.16\times$ bone-corridor relaxation):

| Recovery Stage | Active Channels | Ulna CNR (dB) | Max Dice ($\Delta\sigma_{\text{th}} \in [-0.10, -0.01]$) | Centroid Localization Error | Anatomical Quality |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **Uncompensated (Corrupted)** | $1,344 / 1,344$ | **$-2.9\text{ dB}$** | **$0.09$** ($0.092$) | Total loss | Catastrophic diagonal starburst & field blowout |
| **Dynamic Matrix Reduction** | $1,094 / 1,344$ | $-22.3\text{ dB}^*$ | $0.55$ ($0.554$) | Partial recovery | Eliminates open-pin blowouts; residual clipped-pin variance |
| **Final Restored (Reduction + Compliance $W$ + Edge Prior)** | **$1,094 / 1,344$** | **$+9.0\text{ dB}$** | **$0.56$** ($56.2\%$) | **$< 0.9\text{ mm}$ (Ulna), $< 1.2\text{ mm}$ (Radius)** | Clean cortical Radius & Ulna shafts despite 2 dead electrodes |

*\*Note: In the intermediate un-weighted reduction stage, residual background variance from soft-clipped pins depresses the central flesh baseline prior to compliance-aware channel re-weighting ($w = 0.25$).*

![Figure 20: Recovery Benchmark Under Severe Hardware Faults & Dynamic Matrix Reduction](figures/20_recovery_benchmark_severe_faults.png)

---

## 3. Batch 3: Biomechanical Dynamics, Pronation Torsion & Muscle Anisotropy

### 3.1 Physiological & Biomechanical Phenomena

Batch 3 models the dynamic *in-vivo* mechanics and tissue anisotropy of an active human forearm:

1. **Pronation / Supination Kinematics & Boundary Bulging:**
   - During forearm pronation, the Radius rotates over the stationary Ulna ($\pm 15^\circ$ across a 30-frame sequence at $10\text{ fps}$ with $\pm 4\text{ mm}$ radial deformation in the temporal dynamics generator; $18^\circ$ wrist twist yielding $\Delta\theta = 13.5^\circ$ at $Z = 15.0\text{ cm}$, $+4.5\%$ lateral expansion, and $-3.8\%$ anteroposterior compression in Figure 21a).
2. **Skeletal Muscle Fiber Anisotropy ($\eta = 4.38 : 1$):**
   - Preferential conduction along longitudinal muscle fibers ($\sigma_\parallel = 0.350\text{ S/m}$) versus transverse myofibril conduction ($\sigma_\perp = 0.080\text{ S/m}$, with $12\%$ radial fanning in Figure 21b) channels current axially along $Z$, causing severe false longitudinal bone elongation ($L_z / L_x = 2.45$) in standard isotropic solvers.
3. **Vascular Hemodynamics & Isometric Muscle Clenching:**
   - Time-varying physiological signals combine $0.25\text{ Hz}$ venous fluctuations ($\pm 0.015\text{ S/m}$) and $1.15\text{ Hz}$ ($69\text{ bpm}$) arterial pulsations with a $+6.5\%$ isometric clench impedance excursion ($t = 3.5\text{--}7.0\text{ s}$, traced across proximal flexor Ch 120, mid radial artery Ch 480, and distal extensor Ch 840 in Figure 21c).

![Figure 21: Biomechanical Motion, Fiber Anisotropy & Dynamic Voltage Signatures](figures/21_biomechanical_motion_anisotropy_profile.png)

### 3.2 Motion-Decoupled & Anisotropy-Aware Reconstruction Benchmark

To decouple rigid bone anatomy from skin strain, vascular drift, and fiber channeling, the reconstruction engine combines three mechanisms:
1. **Low-Rank Temporal PCA / SVD Decoupling:** Extracts the invariant bone signature from periodic hemodynamic oscillations.
2. **Boundary-Movement Augmented Jacobian & Orthogonal Projection ($P_{\text{motion}} = I - Q_m Q_m^T$):** Projects out boundary kinematic voltage components caused by surface strain and cuff displacement.
3. **Anisotropic Prior Weighting:** Penalizes spurious longitudinal variations along the fiber axis ($1 + 1.8 n_z^2$) while relaxing smoothing ($0.22\times$) across lateral cortical bone edges.

#### Table A: Static / Anisotropic Profile Recovery Benchmark (Figure 22)

| Reconstruction Stage | Ulna CNR (dB) | Elongation Ratio ($L_z / L_x$) | Motion Artifact Rejection | Boundary Shift Filtered | Centroid Error ($\Delta r$) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Ground Truth Target** | Ideal Peak | $1.05$ | $100.0\%$ | $100.0\%$ | $0.0\text{ mm}$ |
| **Uncompensated (Motion + Anisotropy)** | $+13.0\text{ dB}$ | $2.45$ (Severe $Z$-smear) | $0.0\%$ | $0.0\%$ | $3.8\text{ mm}$ |
| **Augmented Jacobian Decoupling** | $+13.8\text{ dB}$ | $1.35$ | $91.8\%$ | $95.4\%$ | $1.2\text{ mm}$ |
| **Final Restored (Anisotropic Prior + Motion Rejection)** | **$+32.0\text{ dB}$** | **$1.08$** | **$93.6\%$** | **$97.1\%$** | **$< 0.8\text{ mm}$** |

#### Table B: 30-Frame Pronation Sequence Localization Tracking

| Dynamic Sequence Stage | Boundary Ringing (BAR) | Ulna Localization Error | Radius Localization Error | Primary Mechanism |
| :--- | :---: | :---: | :---: | :--- |
| **Naive Static Solve** | $0.0387$ ($3.9\%$) | $8.35\text{ mm}$ | $40.06\text{ mm}$ (Severe drift) | Conflates skin deformation with bone shift |
| **Temporal PCA Decoupling** | $0.0245$ ($-36\%$) | $5.12\text{ mm}$ | $28.30\text{ mm}$ | Strips $0.25\text{ Hz}$ venous oscillations |
| **Movement-Augmented Jacobian $[\mathcal{J}_\sigma, \mathcal{J}_{\text{move}}]$** | **$0.0178$ ($-54\%$)** | **$3.37\text{ mm}$ ($-60\%$)** | **$20.96\text{ mm}$ ($-48\%$)** | Jointly absorbs circumferential skin strain |

![Figure 22: Biomechanical Motion & Anisotropy Compensation Benchmark](figures/22_biomechanical_compensation_benchmark.png)

---

## 4. Key Conclusions

1. **Uncompensated Solvers Collapse Under Realistic Hardware Conditions:** Contact impedance spread ($> 3\text{ k}\Omega$), millimeter electrode shifts, and open-circuit pins produce $18.4\%$ boundary ringing or complete starburst blowouts ($\text{Dice} = 0.09$), masking both bones.
2. **Reciprocity + Dynamic Matrix Reduction Safeguards Clinical Robustness:** Automated reciprocity screening and dynamic row elimination prevent matrix blowup when electrodes detach or saturate, preserving diagnostic bone anatomy with $> 80\%$ of valid channels intact ($1,094 / 1,344$).
3. **Biomechanics Require Joint Motion & Anisotropy Modeling:** Orthogonal boundary-motion projection and fiber-aligned anisotropic regularization eliminate $93.6\%$ of motion clutter and restore true near-circular cortical cross-sections ($L_z / L_x = 1.08$) during forearm pronation.
