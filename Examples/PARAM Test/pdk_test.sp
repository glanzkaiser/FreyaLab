* FreyaLab PDK Integration Test Netlist (SkyWater 130nm / ASAP7 Style Tests)
* Tests: .PARAM expressions, multi-line .MODEL cards, 4-pin .SUBCKT, PULSE sources, and multi-mode .DC / .AC / .TRAN execution

* 1. Parameterized PDK Design Variables (.PARAM)
.PARAM VDD_NOM = 0.7
.PARAM VDD_HALF = {VDD_NOM * 0.5}
.PARAM L_GATE = 7n
.PARAM T_FIN = 6.5n
.PARAM H_FIN = 32n
.PARAM NFIN_N = 3
.PARAM NFIN_P = {2 * NFIN_N}
.PARAM C_WIRE = {1.5f + 0.5f}
.PARAM R_WIRE = 45.0
.PARAM T_RISE = 15p
.PARAM T_FALL = 15p
.PARAM T_PW = 250p
.PARAM T_PER = {2 * T_PW + T_RISE + T_FALL}

* 2. Multi-Line Foundry .MODEL Cards with '+' Continuations
.MODEL ASAP7_NFET NMOS (
+ L = L_GATE
+ TFIN = T_FIN
+ HFIN = H_FIN
+ EOT = 0.75n
+ PHIG = 4.16
+ U0 = 0.042
+ VSAT = 1.2e5
+ )

.MODEL ASAP7_PFET PMOS (
+ L = L_GATE
+ TFIN = T_FIN
+ HFIN = H_FIN
+ EOT = 0.75n
+ PHIG = 4.84
+ U0 = 0.028
+ VSAT = 1.0e5
+ )


* 3. Hierarchical 4-Terminal CMOS Inverter Subcircuit (.SUBCKT)
* Ports: IN(10), OUT(20), VDD_PIN(30), VSS_PIN(40)
.SUBCKT PDK_INV 10 20 30 40
MP1 20 10 30 30 ASAP7_PFET NFIN=NFIN_P
MN1 20 10 40 40 ASAP7_NFET NFIN=NFIN_N
RPAR 20 21 R_WIRE
CLOAD 21 40 C_WIRE
.ENDS PDK_INV

* 4. Top-Level Power Supply & Multi-Stimulus Input
VDD 1 0 DC VDD_NOM
VIN 2 0 DC VDD_HALF AC 1.0 0.0 PULSE(0.0 VDD_NOM 50p T_RISE T_FALL T_PW T_PER)

* 5. 3-Stage Cascaded PDK Inverter Chain (Nodes: 2 -> 3 -> 4 -> 5)
XINV1 2 3 1 0 PDK_INV
XINV2 3 4 1 0 PDK_INV
XINV3 4 5 1 0 PDK_INV

* 6. Multi-Mode Circuit Analysis Directives
.DC VIN 0.0 {VDD_NOM} 0.02
.AC DEC 20 10e6 50e9
.TRAN 5p 1200p

.END
