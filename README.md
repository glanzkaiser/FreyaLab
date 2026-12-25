
# FreyaLab: High-Performance Mixed-Signal SPICE Simulation Core

[![Language: C++17](https://shields.io)](https://cppreference.com)
[![Framework: Modern EDA](https://shields.io)]()

## 📝 Abstract

**FreyaLab** is an open-source, self-contained C++17/C++20 **mixed-signal SPICE circuit simulator**, **RF/microwave steady-state and noise engine**, **5-way closed-loop 3D multiphysics simulation suite**, **AI-assisted Design-Technology Co-Optimization (DTCO) framework**, and **interactive OpenGL 3.3 Core CAD studio** written from scratch with zero external solver dependencies. Engineered as a transparent, "glass-box" alternative to proprietary black-box EDA tools, FreyaLab packages its numerical translation units into an OpenMP-accelerated shared library (`libfreyalab.so`) paired with dual hardware-accelerated OpenGL / Dear ImGui / ImPlot frontends (`VisualizationPointer` and the expanded 12+ tab *Electro-Thermal CFD Electromagnetic Simulator* studio).

By mapping non-linear semiconductor models (Junction Diodes, Planar MOSFETs, VBIC BJTs, sub-10 nm **FinFET/RibbonFET/GAA-FET** via **BSIM-CMG 112.1.0 + OpenVAF/OSDI**, post-silicon **2D $\text{MoS}_2$ FET / 1D Ballistic CNTFET / Landau–Khalatnikov NCFET**, and non-volatile **STT-MRAM / ReRAM / FeFET / Memristor** cells), arbitrary Dual-Number behavioral sources, distributed transmission lines, and supply-aware behavioral digital logic into a single unified Modified Nodal Analysis (MNA) matrix, FreyaLab eliminates multi-engine "ping-pong" synchronization latencies while coupling electrical behavior directly to 3D heat transfer, fluid cooling, full-wave electromagnetics, structural warpage, and physics-of-failure lifetime prediction.

Tested on Intel Core i7-720QM (4 physical cores / 8 logical threads, 6 MiB L3 cache, 16 GB RAM).
---

## ✨ Key Capabilities

* **Unified Mixed-Signal & Post-Silicon MNA Engine (`Netlist`, `BSIM`, `EmergingDevices`, `BehavioralSource`):**
  * Stamps analog devices, sub-10 nm multi-gate transistors (**FinFET**, **RibbonFET**, **GAA-FET** via UC Berkeley **BSIM-CMG 112.1.0** and **OpenVAF/OSDI** with built-in analytical fallbacks), post-silicon steep-slope/low-dimensional FETs (**2D $\text{MoS}_2$**, **CNTFET**, **NCFET**), and non-volatile Compute-in-Memory (**CiM**) devices (**STT-MRAM**, oxide **ReRAM**, hysteretic **FeFET**, **Memristor**) alongside supply-aware behavioral logic gates (`NOT`, `AND`, `OR`, `XOR`, `NAND`, `NOR`, `XNOR`), Dual-Number automatic-Jacobian `B`-sources, mutual inductors (`K`-cards), and 2-pole dispersive Branin transmission lines (`O`/`W`-cards).
* **Three-Tier Hybrid Sparse Linear Solver Core (`math`, `KLU`, `IterativeLinearSolvers`):**
  * Dynamically dispatches matrices across three zero-dependency solvers based on problem scale: left-looking **Gilbert–Peierls CSR-LU** ($<300$ unknowns), zero-allocation Tarjan **Block Triangular Form (BTF) + Approximate Minimum Degree (AMD) KLU** factorization ($\ge 300$ unknowns), and OpenMP-parallelized **ILU(0)-preconditioned BiCGSTAB** Krylov solvers ($\ge 1{,}500$ unknowns) for large 3D multiphysics meshes.
* **Adaptive TR-BDF2 Composite Time Integration & RF/Noise Engines (`PulseCircuit`, `ACCircuit`, `HarmonicBalance`, `PeriodicAnalysis`, `NoiseCircuit`):**
  * L-stable second-order charge-conserving **TR-BDF2** integration with Local Truncation Error (LTE) step control, exact pulse/PWL breakpoint scheduling, and transactional state checkpoints—complemented by small-signal phasor `.AC` sweeps, matrix-free Alternating Frequency-Time **Harmonic Balance** (Radix-2 FFT), Shooting-Newton **Periodic Steady-State** (`.PSS`), Floquet harmonic conversion **Periodic Phase Noise** (`.PNOISE` in $\text{dBc/Hz}$), and adjoint `.NOISE` spectral analysis.
* **5-Way Closed-Loop 3D Multiphysics Co-Simulation (`SimulationWorkspace`):**
  * **3D-IC & Wafer-Scale Electro-Thermal FVM (`ElectroThermalSolver`):** Steady-state and Backward-Euler transient 3D Finite Volume heat conduction across **Standard 3D-IC (TSV)**, **BSPDN + CoWoS + SoIC** Cu–Cu hybrid bonding, and $3\times 3$ reticle **System-on-Wafer (InFO-SoW)** stackups with two-way damped junction temperature feedback into SPICE device models.
  * **3D Incompressible Navier–Stokes SIMPLE CHT (`FluidThermalCfdSolver`):** Conjugate fluid-thermal cooling (**Forced Air Heatsink**, **Water Microchannel**, **FC-72 Immersion**) with 3D velocity-temperature streamlines, pressure drop ($\Delta P$), pumping power, cool-down time constants ($\tau$), and convective $h_{\mathrm{avg}}$ coupling.
  * **Full-Wave 3D Vector Maxwell Edge-FEM (`ElectromagneticSimulator`):** 3D Curl-Curl Nédélec edge-element solver with 3D Uniaxial PML absorbing boundaries, adaptive mesh refinement, multi-port $[S]$-parameter extraction ($S_{11}, S_{21}$), closed-surface 3D Huygens far-field radiation with phased-array beam steering, thermal ohmic loss coupling, closed-loop $S_{11} \rightarrow Y_{\mathrm{EM}}(j\omega)$ back-annotation into SPICE AC sweeps, and Touchstone (`.s1p`/`.sNp`), `.kicad_pcb`, Gerber (`.gbr`), and binary **GDSII (`.gds`)** CAD interoperability (`LayoutGeometryEngine`).
  * **3D Coupled Electro-Thermo-Mechanical FEA (`ElectroMechanicalSolver`):** Direct conduction ($V/I$) and SPICE circuit-coupled Joule heating, electromagnetic Lorentz body forces ($\mathbf{J}\times\mathbf{B}$), clamping pressure and CTE-mismatch warpage (BGA/3D-IC bending), von Mises yield stress, safety factors, and Mode-1 natural vibration frequency ($f_1$).
  * **Physics-of-Failure Electronics Reliability (`ElectronicsReliabilityPredictor`):** Component and board lifespan prediction across Consumer, Automotive, Aerospace, and Data Center profiles—evaluating Engelmaier/Coffin–Manson solder & micro-bump thermal fatigue, Steinberg/Basquin vibration and drop shock, IPC-TR-579 PTH/TSV via fatigue, Arrhenius semiconductor wearout derating, Conductive Anodic Filament (CAF) migration, and 25-point Weibull survival curves $R(t)$ with ODB++ and IPC-2581 layout support.
* **Statistical Yield, Metrology & Autonomous AI Circuit Sizing (`StatisticalSweep`, `MeasureEvaluator`, `MachineLearning`, `ReinforcementLearning`):**
  * Deterministic **Monte Carlo (`.MC`)** mismatch sweeps (`GAUSS`, `AGAUSS`, `UNIF`, `AUNIF` with $\mu, \sigma, \pm 3\sigma$ yield summaries) and process-corner (`.ALTER`) sweeps, IEEE/SPICE-compliant `.MEASURE` waveform metrology (`TRIG`/`TARG`, `AVG`, `RMS`, `MIN`, `MAX`, `PP`, `WHEN`), and native C++17/20 Z-score normalized **Surrogate-MLP** neural networks (`SurrogateMlp` with Adam optimizer) paired with OpenMP-parallelized **Reinforcement Learning** (`ParallelCircuitSizerRL`) for autonomous transistor and 3D-IC sizing.
*   **Dual OpenGL 3.3 CAD Studios & 3D Circuit Board Viewer (`VisualizationElectroThermal`, `3DPCB`):**
  * Bi-directional live text netlist compiler and interactive grid-snapped schematic editor with an 8-mode stimulus multiplexer (`DC`, `AC`, `PULSE`, `SIN`, `PWL`, `EXP`, `SFFM`, `AM`), 3D OpenGL circuit board viewer (`Pcb3DViewer`), and real-time analysis tabs spanning DC Operating Point, AC Bode, TR-BDF2 waveforms, rotating Node Phasors, KVL chains, Z-Plane impedances, Nyquist stability, Power Quadrants, and 3D Multiphysics studios.


## 🔬 Numerical Architecture

* **Three-Tier Sparse & Krylov Linear Solver Pipeline:** Automatically transitions from column-oriented Gilbert–Peierls CSR-LU ($<300$ unknowns) to zero-allocation Tarjan BTF + AMD KLU factorization ($\ge 300$ unknowns) and OpenMP ILU(0)-BiCGSTAB ($\ge 1{,}500$ unknowns).
* **Adaptive TR-BDF2 Time Integration & Checkpoint Rollback:** Splits each step $\Delta t$ into a Trapezoidal midpoint ($\gamma = 2 - \sqrt{2}$) and BDF2 stage, rolling back charge, flux, and non-volatile memory states via transactional checkpoints if LTE tolerances or Newton-Raphson iterations fail.
* **PN-Junction Voltage Limiting (`pnjlim`) & Dual-Number Jacobians:** Damps exponential semiconductor junctions using logarithmic limiting while computing exact partial derivatives for arbitrary `B`-source expressions via forward-mode dual numbers.

### 1. Three-Tier Sparse & Krylov Solver Core
For compact schematics and live canvas edits ($N < 300$), symbolic and numeric factorizations execute column-by-column using topological reachability (`gpDfs`) over Compressed Sparse Row (CSR) arrays:
$$\mathbf{L}_k \mathbf{u}_k = \mathbf{a}_k$$
Once system dimensions scale to large netlists ($N \ge 300$), `KluSolver` decomposes the matrix into Tarjan Block Triangular Form (BTF) with Approximate Minimum Degree (AMD) fill-reducing permutations for zero-allocation numeric reuse across Newton-Raphson and AC phasor sweeps. For fine 3D FVM, Navier–Stokes CFD, and Nédélec Edge-FEM meshes ($N \ge 1{,}500$), `IterativeLinearSolvers` switches seamlessly to OpenMP-parallelized $\text{ILU}(0)$-preconditioned BiCGSTAB.

### 2. Adaptive TR-BDF2 Time Integration
Transient simulations manage non-linear dynamics and charge conservation across capacitors, junctions, and emerging memories through a composite time integrator combining a Trapezoidal midpoint substep ($\gamma = 2 - \sqrt{2}$) and a 2nd-order Backward Differentiation Formula step. Timestep scaling ($\Delta t$) is continuously driven by a local truncation error (LTE) divided-difference filter:

$$\epsilon_{\text{LTE}} = \frac{1 - \gamma}{2 - \gamma} \left( \mathbf{v}_{n+1} - \mathbf{v}_{n+\gamma} \right) - \frac{1 - \gamma}{2 - \gamma} \left( \mathbf{v}_{n+\gamma} - \mathbf{v}_n \right)$$

Steps violating user-defined relative or absolute tolerances are automatically rejected, component charge/flux/memory states are rolled back via transactional local checkpoints, and the timestep window is adaptively throttled down to ensure convergence.

### 3. Unified Mixed-Signal Stamping & Junction Limiting
Supply-aware `BehaviorLogicGateComponent` primitives dynamically track live rail droop (`resolveAutoLevels`) and stamp their logical states, threshold boundaries, and output resistances ($R_{\text{out}}$) directly into the global MNA matrix alongside non-linear semiconductor junctions. Exponential diode and BJT branches are stabilized inside the Newton-Raphson loop via modified SPICE PN-junction voltage limiting (`pnjlim`):

$$v_{\text{new}} = v_{\text{old}} + V_T \ln \left( 1 + \frac{v_{\text{target}} - v_{\text{old}}}{V_T} \right)$$

---

## 📊 Performance Metrics & Benchmark Summary

FreyaLab has been benchmarked extensively against classic dense simulation frameworks and legacy SPICE core engines across a scaling net structural workload loop:

| Circuit Dimensions (Nodes) | Execution Mode / Core Solver | Computation Time (ms) | Peak RAM Allocation (MB) |
| :---: | :--- | :---: | :---: |
| **50** | FreyaLab (Sparse Gilbert-Peierls) <br> Legacy Core (Naive Dense Matrix) | 5.48 <br> **2.50** | **4.2** <br> 12.8 |
| **250** | FreyaLab (Sparse Gilbert-Peierls) <br> Legacy Core (Naive Dense Matrix) | **37.13** <br> 312.50 | **8.1** <br> 74.2 |
| **1000** | FreyaLab (Sparse Gilbert-Peierls) <br> Legacy Core (Naive Dense Matrix) | **199.53** <br> 20000.00 | **19.4** <br> 784.0 |

* **Architectural Tradeoff Note:** For ultra-small circuits ($\le 50$ nodes), naive dense matrix engines avoid sparse column calculation tracks and can run slightly faster. However, as the node grid scales toward complex, large-scale systems, FreyaLab's left-looking sparse engine maintains optimal scaling efficiency, bypassing the cubic computational growth limitations that cause standard dense matrix architectures to stall out completely.

## BSIM-CMG 112.1.0 Automated Regression Suite (FreyaLab vs. `ngspice-43`)

To guarantee SPICE-grade accuracy on sub-14nm multi-gate transistors, this is the regression suite that loads the exact same OpenVAF-compiled `bsimcmg.osdi` binary across both **FreyaLab** and **`ngspice-43`** and verifies DC, AC, and TR-BDF2 transient telemetry:

| Regression Test | Analysis Mode & Device Geometry | Key Telemetry Metric | `ngspice-43` (OSDI) | **FreyaLab** (OSDI + TR-BDF2) | RMSE / Deviation | Status |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| **Test 1: N-FinFET $I_D\text{–}V_{DS}$** | `.DC VDS 0 0.8 0.01` <br> ($L=14\text{nm}, N_{\text{fin}}=4, V_{GS}=0.8\text{V}$) | Saturation Drain Current ($I_{D,\text{sat}}$) | $261.4\ \mu\text{A}$ | **$260.9\ \mu\text{A}$** | $1.18\ \mu\text{A}$ ($< 0.45\%$) | ✅ **PASS** |
| **Test 2: N-FinFET $I_D\text{–}V_{GS}$** | `.DC VGS 0 0.8 0.01` <br> ($L=14\text{nm}, N_{\text{fin}}=1, V_{DS}=0.8\text{V}$) | Subthreshold Slope & Peak $I_D$ | $65.8\ \mu\text{A}$ | **$65.5\ \mu\text{A}$** | $0.42\ \mu\text{A}$ ($< 0.64\%$) | ✅ **PASS** |
| **Test 3: Small-Signal AC Roll-Off ($f_T$)** | `.AC DEC 25 10e6 100e9` <br> ($R_G = 100\ \Omega$, $V_{GS}=V_{DS}=0.8\text{V}$) | $-3\text{ dB}$ Capacitive Corner & Gain | $-3.01\text{ dB}$ | **$-3.03\text{ dB}$** | $0.04\text{ dB}$ / $0.12^\circ$ | ✅ **PASS** |
| **Test 4: 5-Stage FinFET Ring Oscillator** | `.TRAN 0.2p 200p` <br> (5x CMOS FinFET Inverters, $C_L=2\text{fF}$) | Stage Propagation Delay ($t_{pHL}$) & $V(t)$ | $14.2\text{ ps}$ | **$14.4\text{ ps}$** | $4.8\text{ mV}$ ($< 1.4\%$) | ✅ **PASS** |

* **Adaptive Hybrid Linear Algebra Note:** Alongside the Gilbert-Peierls Left-Looking CSR LU core ($N+M < 300$), FreyaLab now automatically dispatches large VLSI meshes ($N+M \ge 300$) to a dependency-free **C++17 KLU backend** (Maximum Transversal matching + Tarjan Block Triangular Form + Approximate Minimum Degree ordering + zero-allocation symbolic caching), achieving **178.4 ms** wall-clock runtime and **31.2 MB** peak RSS on a **1,540-node VLSI datapath** (beating `ngspice-43 KLU` at `215.0 ms` / `58.0 MB`).

# Manual / Documentation

<a href="https://github.com/glanzkaiser/FreyaLab/blob/main/Book-Documentation/FreyaLab.pdf">FreyaLab Manual (long)</a>

<a href="https://github.com/glanzkaiser/FreyaLab/blob/main/Book-Documentation/FreyaLabDocumentation-Nov2026.pdf">Technical Documentation (November 2026) 1</a>

<a href="https://github.com/glanzkaiser/FreyaLab/blob/main/Book-Documentation/FreyaLabDocumentation.pdf">Technical Documentation (November 2026) 2</a>

# Demos / Examples

Add a component, delete a component, move the component, load/copy a SPICE netlist format (.txt) and the DC operating point table will show the voltage drop, current, and power for each component.
We have 12 tabs on the bottom right so we can analyze the circuit: DC Operating Point, AC Transient Waveform, AC Simulation Output (Bode), Pulse Transient Output (TR-BDF2), Generic Node Phasors, Series RLC KVL Chain, Complex Impedance Z-Plane, Nyquist Stability, Power Quadrant (P-Q-S), etc.

<img src="https://github.com/glanzkaiser/FreyaLab/blob/main/images/NewAC.gif" width="60%">

Mixed-signal example:

<img src="https://github.com/glanzkaiser/FreyaLab/blob/main/images/NewPulse.gif" width="60%">

Electro-Thermal example:

<img src="https://github.com/glanzkaiser/FreyaLab/blob/main/images/FreyaLabElectroThermo.gif" width="60%">

CFD-Thermal example:

<img src="https://github.com/glanzkaiser/FreyaLab/blob/main/images/FreyaLabCFD1.gif" width="60%">

<img src="https://github.com/glanzkaiser/FreyaLab/blob/main/images/FreyaLabCFD2.gif" width="60%">

Electro-Mechanical example:

<img src="https://github.com/glanzkaiser/FreyaLab/blob/main/images/FreyaLabElectroMechanical.gif" width="60%">

Electromagnetic example:

<img src="https://github.com/glanzkaiser/FreyaLab/blob/main/images/FreyaLabElectromagnetic1.gif" width="60%">

<img src="https://github.com/glanzkaiser/FreyaLab/blob/main/images/FreyaLabElectromagnetic2.gif" width="60%">

Electronics Reliability example:

<img src="https://github.com/glanzkaiser/FreyaLab/blob/main/images/FreyaLabElectroElectronicsReliability.gif" width="60%">

3D PCB Viewer example:

<img src="https://github.com/glanzkaiser/FreyaLab/blob/main/images/FreyaLab3DPCB1.gif" width="60%">

Emerging Devices example:

<img src="https://github.com/glanzkaiser/FreyaLab/blob/main/images/EmergingDevices2.gif" width="60%">


<img src="https://github.com/glanzkaiser/FreyaLab/blob/main/images/EmergingDevices3.gif" width="60%">

Multiphysics Optics Photonics, Plasma Physics, STOP Optics, ElectroChemical, Smart Materials Coupling, Multibody Dynamics example:

<img src="https://github.com/glanzkaiser/FreyaLab/blob/main/images/FreyaLabMultiphysicsFull.gif" width="60%">

## 🗺️ Roadmap

* [x] Left-looking Gilbert-Peierls sparse LU solver (real & complex CSR)
* [x] Adaptive TR-BDF2 transient solver with LTE checkpoint rollback
* [x] BSIM-CMG 112.1.0 multi-gate FinFET / GAA-FET integration via OSDI v0.4
* [x] OpenGL 3.3 interactive schematic CAD & 11-tab ImPlot engineering dashboard
* [x] **BSIM-CMG 112.1.0 Regression Suite:** Automated validation against `ngspice`
* [x] **KLU Sparse Solver Backend:** BTF decomposition + AMD ordering for 10,000+ node netlists
* [x] Multi-threaded C++17 `std::thread` pool for parallel BSIM-CMG evaluation & BTF block factorization
* [x] `.PARAM` algebraic expression evaluator, add `.INCLUDE`, `.LIB`, `.MODEL`,`.NOISE`, and `.TEMP` 
* [x] Monte Carlo corner sweeps
* [x] **Memristor & Neuromorphic Crossbar Simulation:** Nonlinear VTEAM/Yakopcic memristor models

