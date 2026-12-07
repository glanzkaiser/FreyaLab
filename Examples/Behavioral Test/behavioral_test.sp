* ============================================================================
* FreyaLab Behavioral B-Source Test Netlist (Dual-Number Auto-Diff Jacobian)
* Tests: Bname N+ N- V=<expr>, Bname N+ N- I=<expr>, .PARAM, .DC, and .TRAN
* ============================================================================

.TEMP 27

* --- Global Circuit Parameters ---
.PARAM V_GAIN   = 1.65
.PARAM V_OFFSET = 1.65
.PARAM V_REF    = 0.50
.PARAM P_LOAD   = 0.005
.PARAM R_OUT    = 100.0
.PARAM C_OUT    = 10p

* --- Differential Input Sources (DC + Transient Pulse) ---
VREF in_n 0 DC {V_REF}
VIN  in_p 0 DC 0.0 PULSE(0.0 1.0 20n 5n 5n 40n 100n)

* --- 1. Behavioral Voltage Source (V = f(V(in_p), V(in_n))) ---
* Smooth hyperbolic tangent differential amplifier with 1.65 V common-mode
BAMP amp_raw 0 V = {V_GAIN} * tanh(5.0 * (V(in_p) - V(in_n))) + {V_OFFSET}

* --- Output RC Network ---
ROUT amp_raw out {R_OUT}
COUT out     0   {C_OUT}

* --- 2. Behavioral Current Source (I = f(V(out))) ---
* Constant-power nonlinear sink: I = P_LOAD / max(V(out), 0.2)
BPLOAD out 0 I = {P_LOAD} / max(V(out), 0.2)

* --- Analysis Directives (.DC Transfer Curve + .TRAN Step Response) ---
.DC VIN 0.0 1.0 0.05
.TRAN 0.5n 200n
.END
