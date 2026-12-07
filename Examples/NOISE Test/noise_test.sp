* ============================================================================
* FreyaLab Small-Signal Adjoint .NOISE Test Netlist
* Topology: Common-Source FinFET Low-Noise Amplifier (LNA) with RC Load
* Tests: .TEMP, .PARAM, .MODEL, .OP, .AC, and Adjoint .NOISE V(out) VIN
* ============================================================================

.TEMP 27

* --- Circuit Design Parameters ---
.PARAM VDD_SUPPLY = 1.2
.PARAM VBIAS_GATE = 0.46
.PARAM R_SOURCE   = 50.0
.PARAM R_LOAD     = 1.0k
.PARAM R_DEGEN    = 20.0
.PARAM C_LOAD     = 1.0p

* --- Foundry FinFET Model Card ---
.MODEL LNA_NFET NMOS (
+ L=14n
+ TFIN=7n
+ HFIN=30n
+ NFIN=16
+ EOT=0.8n
+ VTH0=0.35
+ U0=0.040
+ VSAT=1.1e5
+ )

* --- Power Supply & Small-Signal AC Input ---
VDD vdd 0 DC {VDD_SUPPLY}
VIN in_src 0 DC {VBIAS_GATE} AC 1.0 0.0

* --- Input Matching Resistor & Common-Source FinFET Stage ---
RIN  in_src gate {R_SOURCE}
M1   out    gate src 0 LNA_NFET
RS   src    0    {R_DEGEN}
RD   vdd    out  {R_LOAD}
CL   out    0    {C_LOAD}

* --- Analysis Directives ---
.OP
.AC DEC 20 10 10e9
.NOISE V(out) VIN DEC 20 10 10e9
.END