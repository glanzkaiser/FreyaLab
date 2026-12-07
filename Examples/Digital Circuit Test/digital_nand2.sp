* ==============================================================================
* FREYALAB BENCHMARK NETLIST: 2-INPUT STATIC CMOS NAND GATE (DIGITAL CIRCUITS)
* File: digital_nand2.sp
* Description: Complementary pull-up/pull-down logic gate with full truth-table
*              transient excitation, DC VTC sweep support, and fan-out load.
* ==============================================================================

.TEMP 27.0

* ------------------------------------------------------------------------------
* 1. POWER SUPPLY & MULTI-MODE LOGIC INPUT STIMULI
* ------------------------------------------------------------------------------
* Nominal 1.8V CMOS Logic Supply Rail
VDD_SRC VDD 0 DC 1.8

* Input A (VA): Fast toggle (Period = 20ns, Pulse Width = 9ns)
* Configured with DC 0.9V (switching midpoint) and AC 1.0V for small-signal gain
VA IN_A 0 DC 0.9 AC 1.0 0.0 PULSE(0.0 1.8 2n 200p 200p 9.6n 20n)

* Input B (VB): Slow toggle (Period = 40ns, Pulse Width = 19ns)
* Covers all 4 input states (AB = 00 -> 10 -> 01 -> 11) over 40ns
VB IN_B 0 DC 1.8 PULSE(0.0 1.8 12n 200p 200p 19.6n 40n)

* ------------------------------------------------------------------------------
* 2. 2-INPUT CMOS NAND GATE TOPOLOGY (COMPLEMENTARY PULL-UP / PULL-DOWN)
* ------------------------------------------------------------------------------
* Pull-Up Network (PUN): Two PMOS transistors in parallel between VDD and Y_OUT
* Sized Wp = 1.0u (2x Wn) to balance lower hole mobility against series NMOS
MP_A Y_OUT IN_A VDD VDD CMOS_PMOS L=180n W=1.0u
MP_B Y_OUT IN_B VDD VDD CMOS_PMOS L=180n W=1.0u

* Pull-Down Network (PDN): Two NMOS transistors in series between Y_OUT and GND
* Sized Wn = 0.5u; N_MID is the internal stacked series node
MN_A Y_OUT IN_A N_MID 0 CMOS_NMOS L=180n W=0.5u
MN_B N_MID IN_B 0     0 CMOS_NMOS L=180n W=0.5u

* ------------------------------------------------------------------------------
* 3. FAN-OUT CAPACITIVE LOAD & BLEED RESISTANCE
* ------------------------------------------------------------------------------
* Models standard fan-out gate capacitance of downstream logic stages (FO4)
C_LOAD Y_OUT 0 20f
R_BLEED Y_OUT 0 100MEG

* ------------------------------------------------------------------------------
* 4. STANDARD CMOS LEVEL-1 / BSIM COMPACT DEVICE MODELS
* ------------------------------------------------------------------------------
.MODEL CMOS_NMOS NMOS (LEVEL=1 VTO=0.45 KP=180u GAMMA=0.4 PHI=0.7 LAMBDA=0.05)
.MODEL CMOS_PMOS PMOS (LEVEL=1 VTO=-0.45 KP=90u GAMMA=0.4 PHI=0.7 LAMBDA=0.05)

* ------------------------------------------------------------------------------
* 5. ANALYSIS DIRECTIVES (COMPATIBLE WITH FREYALAB MAIN.CPP)
* ------------------------------------------------------------------------------
.OP
.DC VA 0.0 1.8 0.05
.AC DEC 20 1e3 1e9
.TRAN 50p 40n

.END

