* ============================================================================
* FreyaLab Large-Scale VLSI Datapath & 2D RC Interconnect Mesh (482 MNA Eqs)
* Triggers Adaptive BTF + AMD KLU Solver Backend (totalSize >= 300)
* ============================================================================

* Smooth power-up ramp from 0V to 1.8V over 20ps so dV/dt is finite at t=0
VDD 1 0 PWL(0p 0.0 20p 1.8)
VCLK 2 0 PULSE(0.0 1.8 100p 50p 50p 500p 1000p)
VDAT 3 0 PULSE(0.0 1.8 250p 50p 50p 700p 1400p)

* ============================================================================
* LEVEL 1 SUBCIRCUIT: Distributed Pi-Model RC Interconnect Segment (3 internal nodes)
* Pins: IN=10, OUT=20
* ============================================================================
.SUBCKT RC_SEG 10 20
R1 10 11 12.5
C1 11 0  4.0f
R2 11 12 12.5
C2 12 0  4.0f
R3 12 20 12.5
C3 20 0  4.0f
.ENDS RC_SEG

* ============================================================================
* LEVEL 2 SUBCIRCUIT: Mixed-Signal Datapath Slice (CMOS Gates + Cross-Coupled RC)
* Pins: A=10, B=20, Y1=30, Y2=40, SUP=50
* ============================================================================
.SUBCKT LOGIC_SLICE 10 20 30 40 50
* Feed-forward behavioral logic stage (decomposes into singleton BTF blocks)
M_NAND 10 20 101 NAND VHIGH=1.8 VTHRESH=0.9
C_101  101 0 1.5f
M_XOR  10 20 102 XOR  VHIGH=1.8 VTHRESH=0.9
C_102  102 0 1.5f
M_INV1 101   103 NOT  VHIGH=1.8 VTHRESH=0.9
C_103  103 0 1.5f
M_NOR  102 103 104 NOR  VHIGH=1.8 VTHRESH=0.9
C_104  104 0 1.5f

* Distributed RC routing corridors + 2D horizontal/vertical mesh cross-coupling
XRC1 103 105 RC_SEG
XRC2 104 106 RC_SEG
RMESH_CROSS 105 106 85.0
CMESH_COUP  105 106 2.5f

* Output CMOS FinFET Buffer Stage (loads BSIM-CMG OSDI or Phase-1 fallback)
MP_OUT 30 105 50 50 FINFET TYPE=PMOS L=14n TFIN=7n HFIN=30n NFIN=4 EOT=0.9n VTH0=-0.28
MN_OUT 30 105 0  0  FINFET TYPE=NMOS L=14n TFIN=7n HFIN=30n NFIN=4 EOT=0.9n VTH0=0.28
RGMIN_P 30 50 100G
RGMIN_N 30 0  100G
CL1     30 0  5.0f

M_BUF2 106 40 NOT VHIGH=1.8 VTHRESH=0.9
CL2    40  0  5.0f
.ENDS LOGIC_SLICE


* ============================================================================
* LEVEL 3 SUBCIRCUIT: 4-Stage Cascaded Datapath Bank (~58 nodes per bank)
* Pins: IN1=10, IN2=20, OUT1=30, OUT2=40, SUP=50
* ============================================================================
.SUBCKT DATAPATH_BANK 10 20 30 40 50
XS1 10 20 201 202 50 LOGIC_SLICE
XS2 201 202 203 204 50 LOGIC_SLICE
XS3 203 204 205 206 50 LOGIC_SLICE
XS4 205 206 30  40  50 LOGIC_SLICE
.ENDS DATAPATH_BANK

* ============================================================================
* TOP-LEVEL: 8 Parallel Banks + Global 2D Grid Cross-Tie Resistors (482 Eqs)
* ============================================================================
XBANK0 2  3  10 11 1 DATAPATH_BANK
XBANK1 10 3  12 13 1 DATAPATH_BANK
XBANK2 12 11 14 15 1 DATAPATH_BANK
XBANK3 14 13 16 17 1 DATAPATH_BANK
XBANK4 16 15 18 19 1 DATAPATH_BANK
XBANK5 18 17 20 21 1 DATAPATH_BANK
XBANK6 20 19 22 23 1 DATAPATH_BANK
XBANK7 22 21 24 25 1 DATAPATH_BANK

* Global 2D Mesh Cross-Ties (Exercises AMD Fill-Reducing Ordering)
RTIE_02 10 14 2.5k
RTIE_13 12 16 2.5k
RTIE_46 18 22 2.5k
RTIE_57 20 24 2.5k
CTIE_OUT 24 0 10.0f

.PROBE V(2) V(3) V(10) V(16) V(24)
* Transient Simulation Directive (TR-BDF2 with Use Initial Conditions)
.TRAN 0.1p 2000p UIC
.END
