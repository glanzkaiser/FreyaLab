.TEMP 85
.PARAM VDD=0.70
.PARAM L_GATE=10n
.PARAM NFIN_N=3
.PARAM NFIN_P=4
.PARAM WSHEET_VAL=18n
.PARAM TSHEET_VAL=5n

* Gate-All-Around Nanosheet Model Cards (GEOMOD=2, Metal-Gate Workfunction PHIG)
.MODEL NGAA_3NM NGAAFET (GEOMOD=2 L={L_GATE} WSHEET={WSHEET_VAL} TFIN={TSHEET_VAL} EOT=0.65n PHIG=4.22 U0=0.036)
.MODEL PGAA_3NM PGAAFET (GEOMOD=2 L={L_GATE} WSHEET={WSHEET_VAL} TFIN={TSHEET_VAL} EOT=0.65n PHIG=4.82 U0=0.028)

* Supply & High-Speed Input Stimulus
VDD_SRC vdd 0 DC {VDD}
VIN in 0 PULSE(0 {VDD} 15p 4p 4p 60p 150p)

* Two-Stage GAA Nanosheet Buffer Chain (Stage 1 -> Stage 2)
Mp1 mid in vdd vdd PGAA_3NM L={L_GATE} NFIN={NFIN_P}
Mn1 mid in 0 0 NGAA_3NM L={L_GATE} NFIN={NFIN_N}
Cmid mid 0 0.5f

Mp2 out mid vdd vdd PGAA_3NM L={L_GATE} NFIN={2*NFIN_P}
Mn2 out mid 0 0 NGAA_3NM L={L_GATE} NFIN={2*NFIN_N}
Cload out 0 1.5f

* Transient Switching & Automated .MEASURE Delay Extraction
.TRAN 0.5p 300p
.MEASURE TRAN tpd_stage1 TRIG V(in) VAL={0.5*VDD} RISE=1 TARG V(mid) VAL={0.5*VDD} FALL=1
.MEASURE TRAN tpd_total TRIG V(in) VAL={0.5*VDD} RISE=1 TARG V(out) VAL={0.5*VDD} RISE=1
.MEASURE TRAN vout_rms RMS V(out) FROM=0 TO=300p

.END
