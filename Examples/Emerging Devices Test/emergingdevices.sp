* ============================================================================
* FreyaLab 3D Compute-in-Memory (CiM) Heterogeneous Stack Demo
*   TIER=0 (Bottom Logic Plane) : Steep-Slope NCFET, 1D CNTFET & 2D MoS2 Sense Amp
*   TIER=1 (Top Memory Plane)   : FeFET, HP TiO2 Memristor, ReRAM & STT-MRAM Crossbar
*   Vertical Interconnects      : Cu-Cu Hybrid Bond / Nano-TSV Links
* ============================================================================
.PARAM VDD=0.95 L_GATE=14n R_TSV=0.045 C_OX=10f
.TEMP 27

* --- Power Supply & Wordline / Bitline Read-Write Pulses ---
VDD_SUP Tier0_VDD 0 DC {VDD}
VWL_PULSE WL_IN 0 PULSE(0 {VDD} 200p 30p 30p 1.2n 2.4n)
VBL_READ  BL_IN 0 PULSE(0.00 0.80 400p 30p 30p 1.0n 2.4n)

* ============================================================================
* TIER=0: PERIPHERAL WORDLINE DRIVERS & SENSE AMPLIFIER (POST-SILICON LOGIC)
* ============================================================================
.SUBCKT CIM_PERIPHERY_T0 VDD_RAIL WL_SRC BL_SRC WL_DRV_A WL_DRV_B SA_IN SA_OUT
* 1. Steep-Slope Negative-Capacitance FET (NCFET) Wordline Driver A
M_WL1 WL_DRV_A WL_SRC VDD_RAIL VDD_RAIL PNCFET W=0.6u L={L_GATE} TFE=5n VTH0=0.25
M_WL1_PD WL_DRV_A WL_SRC 0 0 NNCFET W=0.4u L={L_GATE} TFE=5n VTH0=0.25

* 2. 1D Ballistic Carbon Nanotube FET (CNTFET) Wordline Driver B
R_WL2_PU VDD_RAIL WL_DRV_B 15k
M_WL2 WL_DRV_B WL_SRC 0 0 CNTFET TUBES=10 DIAMETER=1.5n PITCH=4n L={L_GATE}

* 3. 2D Monolayer MoS2 Sense Amplifier Stage
M_SA SA_OUT SA_IN 0 0 MOS2 W=12u L={L_GATE} VTH0=0.15 MU0=0.0048
R_SA_LOAD VDD_RAIL SA_OUT 120k
.ENDS


* ============================================================================
* TIER=1: NON-VOLATILE COMPUTE-IN-MEMORY (CiM) CROSSBAR CELL ARRAY
* ============================================================================
.SUBCKT CIM_ARRAY_T1 WL_A WL_B BL_TOP SUM_LINE
* 4. Hysteretic HZO Ferroelectric FET (FeFET) Analog Weight Cell
M_CIM_FE SUM_LINE WL_A BL_TOP 0 FEFET W=0.5u L=20n VTH0=0.42 MW=0.65 VC=1.10 POL=0.8

* 5. HP TiO2 Nonlinear Ion-Drift Memristor Synapse Cell
R_CIM_MEM BL_TOP SUM_LINE MEMRISTOR RON=150 ROFF=12k DFILM=10n MUV=1e-14 P=2 X0=0.45

* 6. Oxide Conductive-Filament ReRAM Synapse Cell
R_CIM_RERAM WL_B SUM_LINE RERAM GMIN=0.2n GMAX=1.8n VSET=0.85 VRESET=-0.80 GAP=0.75n

* 7. STT-MRAM Magnetic Tunnel Junction (MTJ) Weight Cell
R_CIM_MRAM SUM_LINE 0 MRAM RP=4.5k TMR=1.85 IC0=45u TAU=1.5n MAG=-0.65
.ENDS

* --- Instantiate Stacked 3D-IC Tiers ---
X_T0_LOGIC Tier0_VDD WL_IN BL_IN WL_A_T0 WL_B_T0 SUM_T0 OUT CIM_PERIPHERY_T0 TIER=0
X_T1_ENVM  WL_A_T1   WL_B_T1 BL_T1 SUM_T1                 CIM_ARRAY_T1     TIER=1

* --- Vertical Cu-Cu Hybrid Bond / Nano-TSV Interconnects ---
TSV_WLA WL_A_T0 WL_A_T1 R={R_TSV}     L=3p C={C_OX}
TSV_WLB WL_B_T0 WL_B_T1 R={R_TSV}     L=3p C={C_OX}
TSV_BL  BL_IN   BL_T1   R={R_TSV*0.8} L=4p C={C_OX}
TSV_SUM SUM_T1  SUM_T0  R={R_TSV*0.7} L=3p C={C_OX}

C_OUT_LOAD OUT 0 12f

* --- Transient & Compute-in-Memory MAC Readout Measurements ---
.TRAN 10p 5n
.MEASURE TRAN tpd_cim_mac   TRIG V(WL_IN) VAL={VDD*0.5} RISE=1 TARG V(OUT) VAL={VDD*0.5} FALL=1
.MEASURE TRAN v_sum_peak    MAX  V(SUM_T1) FROM=200p TO=5n
.END
