* ============================================================================
* FreyaLab Sub-2nm CFET (Complementary FET: Stacked nGAA-on-pGAA) DTCO Netlist
*   Tier 0 (Bottom): p-Channel GAA Nanosheet (PGAAFET) + Backside PDN
*   Tier 1 (Top)   : n-Channel GAA Nanosheet (NGAAFET) Stacked Vertically
*   Vertical Links : Sub-micron Cu-Cu Hybrid Bond / Nano-TSV Interconnects
* ============================================================================
.PARAM NFIN_D0=3 NFIN_D1=3 L_GATE=10n VDD=0.70 R_TSV=0.045 C_OX=8f
.TEMP 27

* --- Backside Power Supply & High-Speed Input Stimulus ---
VDD_BSPDN Tier0_VDD 0 DC {VDD}
VIN_DRV   Tier0_IN  0 PULSE(0 {VDD} 200p 25p 25p 800p 1.6n)

* --- Sub-2nm GAA Nanosheet Device Models (BSIM-CMG GEOMOD=2) ---
.MODEL PGAA_SUB2NM PGAAFET (L={L_GATE} VTH0=-0.24 U0=0.024)
.MODEL NGAA_SUB2NM NGAAFET (L={L_GATE} VTH0=0.22  U0=0.042)

* --- Bottom CFET Tier (TIER=0): pGAA Pull-Up Plane ---
.SUBCKT CFET_BOTTOM_PGAA VDD_RAIL GATE_IN DRAIN_OUT
M_P_BOT DRAIN_OUT GATE_IN VDD_RAIL VDD_RAIL PGAA_SUB2NM L={L_GATE} NFIN={NFIN_D0}
.ENDS

* --- Top CFET Tier (TIER=1): Stacked nGAA Pull-Down Plane ---
.SUBCKT CFET_TOP_NGAA GND_RAIL GATE_IN DRAIN_OUT
M_N_TOP DRAIN_OUT GATE_IN GND_RAIL GND_RAIL NGAA_SUB2NM L={L_GATE} NFIN={NFIN_D1}
.ENDS

* --- Stage 1 CFET Inverter (Vertical nGAA-on-pGAA Pair) ---
X_CFET1_P Tier0_VDD Tier0_IN  Tier0_N1 CFET_BOTTOM_PGAA TIER=0
X_CFET1_N 0         Tier1_IN  Tier1_N1 CFET_TOP_NGAA    TIER=1

* Vertical Local Interconnects inside CFET Cell 1 (Shared Gate & Vertical Drain)
TSV_GATE1 Tier0_IN  Tier1_IN  R={R_TSV}     L=2p C={C_OX}
TSV_DRAIN1 Tier0_N1 Tier1_N1  R={R_TSV*0.8} L=2p C={C_OX}

* --- Stage 2 CFET Buffer (Driven by Stage 1 Output) ---
X_CFET2_P Tier1_VDD Tier1_N1  Tier0_OUT CFET_BOTTOM_PGAA TIER=0
X_CFET2_N 0         Tier1_G2  OUT       CFET_TOP_NGAA    TIER=1

* Vertical Power & Intra-Cell Hybrid Bonds for Stage 2
TSV_VDD2   Tier0_VDD Tier1_VDD R={R_TSV*0.5} L=4p C={C_OX*1.5}
TSV_GATE2  Tier1_N1  Tier1_G2  R={R_TSV}     L=2p C={C_OX}
TSV_DRAIN2 Tier0_OUT OUT       R={R_TSV*0.8} L=2p C={C_OX}

* Capacitive Fan-Out Load (fF-scale BEOL + Next-Stage Gate)
C_FANOUT OUT 0 6f

* --- Transient & DTCO Performance Measurements ---
.TRAN 5p 4n
.MEASURE TRAN tpd_cfet_fall TRIG V(Tier0_IN) VAL={VDD*0.5} RISE=1 TARG V(Tier1_N1) VAL={VDD*0.5} FALL=1
.MEASURE TRAN tpd_cfet_rise TRIG V(Tier1_N1) VAL={VDD*0.5} FALL=1 TARG V(OUT)      VAL={VDD*0.5} RISE=1
.MEASURE TRAN vdd_bspdn_min MIN  V(Tier1_VDD) FROM=200p TO=4n
.END
