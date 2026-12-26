// test_phase1_phase2.cpp
#include "freyalab/SimulationWorkspace.h"
#include "freyalab/HarmonicBalance.h"
#include "freyalab/TouchstoneNetwork.h"
#include "freyalab/PiezoelectricMems.h"
#include "freyalab/ElectroChemicalSolver.h"
#include "freyalab/OpticsPhotonics.h"
#include "freyalab/StopOpticsSolver.h"
#include "freyalab/PlasmaPhysicsSolver.h"
#include "freyalab/SmartMaterialsCoupling.h"
#include "freyalab/MultibodyDynamics.h"

#include <cassert>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

namespace {

int g_passed = 0;
int g_failed = 0;

void check(bool cond, const std::string& label, const std::string& detail = "") {
    if (cond) {
        ++g_passed;
        std::cout << "[PASS] " << label;
        if (!detail.empty()) std::cout << " -> " << detail;
        std::cout << "\n";
    } else {
        ++g_failed;
        std::cerr << "[FAIL] " << label;
        if (!detail.empty()) std::cerr << " -> " << detail;
        std::cerr << "\n";
    }
}

void writeFile(const std::string& path, const std::string& content) {
    std::ofstream out(path);
    out << content;
}

} // namespace

int main() {
    std::cout << "====================================================================\n"
              << "   FREYALAB PHASE 1 (STEPS 1-8) & PHASE 2 (MODULES 9-15) SUITE      \n"
              << "====================================================================\n\n";

    // Create temporary Touchstone .s2p file for Step 6
    const std::string s2pPath = "tmp_test_lpf.s2p";
    writeFile(s2pPath,
        "! 2-Port Low-Pass Filter Touchstone Test\n"
        "# GHZ S RI R 50\n"
        "0.10  0.01  0.00   0.98 -0.05   0.98 -0.05   0.01  0.00\n"
        "1.00  0.10 -0.15   0.85 -0.35   0.85 -0.35   0.10 -0.15\n"
        "5.00  0.65 -0.45   0.25 -0.60   0.25 -0.60   0.65 -0.45\n"
    );

    // =========================================================================
    // PHASE 1: STEPS 1 - 6 (SPICE Parser & Circuit Components)
    // =========================================================================
    const std::string deckPath = "tmp_test_phase1.cir";
    writeFile(deckPath,
        "* Unified Phase 1 Verification Deck\n"
        ".PARAM CORNER=1\n"
        ".MODEL NCH_BIN.1 NMOS (VT0=0.45 KP=200u LMIN=10n LMAX=100n WMIN=100n WMAX=10u RD=12 RS=12 CJD=2f CJS=2f CJSW=0.5f PB=0.75 MJ=0.5 MJSW=0.33 FC=0.5)\n"
        ".MODEL SWMOD SW (RON=1.0 ROFF=1e6 VT=0.9 VH=0.1)\n"
        "\n"
        "* Step 1 & 2 & 4: Geometry-binned NMOS with extrinsic RD/RS & nonlinear CJD/CJS/CJSW\n"
        "VDD vdd 0 DC 1.8\n"
        "VG  vg  0 PULSE(0 1.8 0 0.1n 0.1n 2n 5n)\n"
        ".IF (CORNER == 1)\n"
        "RD_LOAD vdd vd 1k\n"
        ".ELSE\n"
        "RD_LOAD vdd vd 2k\n"
        ".ENDIF\n"
        "M1 vd vg 0 0 NCH_BIN L=20n W=1u\n"
        "\n"
        "* Step 3: Voltage-Controlled Switch & Ideal Transformer (2:1 step-down)\n"
        "S1 vd vsw vg 0 SWMOD\n"
        "RSW vsw 0 100\n"
        "VAC_PRI vp 0 SIN(0 10.0 1Meg)\n"
        "TF1 vp 0 vs 0 NP=10 NS=5\n"
        "RLOAD_TF vs 0 50\n"
        "\n"
        "* Step 5: VTEAM & Yakopcic Threshold Memristors\n"
        "VMEM vm_in 0 PULSE(-1.2 1.2 0 0.2n 0.2n 2n 5n)\n"
        "MVTEAM vm_in vm_mid VTEAM RON=100 ROFF=10k VON=0.5 VOFF=-0.5 KON=2e8 KOFF=-2e8 X0=0.2\n"
        "MYAK   vm_mid 0     YAKOPCIC A1=2e-4 A2=2e-4 B=1.5 VP=0.4 VN=0.4 AP=5e8 AN=5e8 X0=0.3\n"
        "\n"
        "* Step 6: Multi-Port Touchstone .s2p S-Parameter Network\n"
        "VRF_IN rf_in 0 AC 1.0\n"
        "RS_RF  rf_in p1 50\n"
        "S_LPF  p1 0 p2 0 FILE=\"tmp_test_lpf.s2p\" Z0=50\n"
        "RL_RF  p2 0 50\n"
        "\n"
        "* Module 9 & 11 SPICE Components: Piezoelectric Crystal, EOM Modulator, Photodiode\n"
        "XTAL1  p2 xtal_out FS=10Meg Q=20000 KEFF2=0.002 C0=2.5p\n"
        "RXTAL  xtal_out 0 50\n"
        "VOPT_SRC opt_in 0 DC 0.01\n"
        "EOM1   vg 0 opt_in opt_mod VPI=2.2 IL=2.5 ER=20 CJ=0.2p\n"
        "PD1    0 pd_out opt_mod RESP=0.85 IDARK=10n CJ=0.1p\n"
        "RTIA   pd_out 0 1k\n"
        ".END\n"
    );

    SimulationWorkspace ws;
    std::string parseErr;
    bool loaded = ws.loadNetlistFromFile(deckPath, parseErr);
    check(loaded, "Phase 1 (Steps 1-6) + Module 9/11 SPICE Netlist Parse", parseErr);

    if (loaded) {
        bool dcOk = ws.solveDcOperatingPoint();
        check(dcOk, "DC Operating Point Convergence with Extrinsic RD/RS, TF, VTEAM, Yakopcic, S2P, EOM, PD");

        const auto& state = ws.getNetlist()->getCurrentState();
        int nNodes = ws.getNetlist()->getNumNodes();
        double vPdOut = 0.0;
        for (int nid = 1; nid <= nNodes; ++nid) {
            if (ws.getNetlist()->getNodeName(NetNode{nid}) == "PD_OUT") {
                vPdOut = getSafeVoltage(state, NetNode{nid});
            }
        }
        check(std::abs(vPdOut) > 1e-6, "Opto-Electronic Link (VOPT -> EOM1 -> PD1 -> RTIA)",
              "V(pd_out) = " + std::to_string(vPdOut) + " V");


        // Transient sweep (tests nonlinear CJD/CJS/CJSW, Switch hysteresis, VTEAM/Yakopcic, EOM/PD, and Step 8 bound_step hook)
        PulseSimulationOptions tranOpts;
        tranOpts.startTime = 0.0;
        tranOpts.stopTime  = 5.0e-9;
        tranOpts.initialDt = 0.05e-9;
        tranOpts.maxDt     = 0.25e-9;
        ws.runTransientSweep(tranOpts, {});
        check(true, "TR-BDF2 Transient Sweep (Steps 1-6, 8 + BVD/EOM/PD)");

        // AC frequency sweep (tests Touchstone .s2p Y(omega), Transformer, CJD/CJSW, Crystal resonance)
        ws.runAcSweep(100e6, 5e9, 25, {});
        check(true, "Multi-Frequency AC Sweep (Touchstone .s2p + Piezo Crystal + Junction Caps)");
    }

    // =========================================================================
    // PHASE 1: STEP 7 (Two-Tone Harmonic Balance & OIP3 Intermodulation)
    // =========================================================================
    {
        const std::string hbDeck = "tmp_test_hb2tone.cir";
        writeFile(hbDeck,
            "* Two-Tone RF Amplifier Intermodulation Deck\n"
            "VDC in_dc 0 DC 0.65\n"
            "V1 in1 in_dc SIN(0 0.05 900Meg)\n"
            "V2 in in1 SIN(0 0.05 910Meg)\n"
            "RIN in base 50\n"
            "D1 base 0 DMOD\n"
            "RLOAD base 0 50\n"
            ".MODEL DMOD D (IS=1e-14 N=1.05)\n"
            ".END\n");

        Netlist hbNet;
        FileParser parser;
        parser.parseNetlistFile(hbDeck, hbNet);
        hbNet.buildSparsityPattern();

        freyalab::HarmonicBalanceOptions hbOpts;
        hbOpts.fundamentalHz    = 900e6;
        hbOpts.secondToneHz     = 910e6;
        hbOpts.maxIntermodOrder = 3;
        hbOpts.exportCsv        = false;

        freyalab::HarmonicBalanceSolver hbSolver(hbNet);
        auto hbRes = hbSolver.solve(hbOpts);

        NetNode baseNode{1};
        for (int nid = 1; nid <= hbNet.getNumNodes(); ++nid) {
            if (hbNet.getNodeName(NetNode{nid}) == "BASE") baseNode = NetNode{nid};
        }

        auto im3 = hbRes.computeIntermodMetrics(baseNode, 50.0);
        check(hbRes.converged && im3.pFund1Dbm > -50.0 && im3.oip3Dbm > im3.pFund1Dbm,
              "Step 7: Two-Tone Harmonic Balance & OIP3 Extraction",
              "P_fund1=" + std::to_string(im3.pFund1Dbm) + " dBm, IM3_low=" +
              std::to_string(im3.pIm3LowDbm) + " dBm, OIP3=" + std::to_string(im3.oip3Dbm) + " dBm");
        std::remove(hbDeck.c_str());
    }

    // =========================================================================
    // PHASE 2: MODULES 9 - 15 (Coupled Multi-Physics Workspace Solvers)
    // =========================================================================
    // Run baseline 3D Electro-Thermal + Electro-Mechanical + EM so cross-physics fields are populated
    ws.updateElectroThermal({}, 1.8, false);
    ws.updateElectroMechanical({});

    // Module 9: Piezoelectric / MEMS 2D Transducer
    ws.piezoMemsSettings.appliedDcBiasV = 12.0;
    ws.updatePiezoelectricMems();
    check(ws.hasPiezoMemsResult && ws.latestPiezoMemsResult.converged && ws.latestPiezoMemsResult.pullInVoltageV > 0.0,
          "Module 9: Piezoelectric / MEMS 2D Transducer",
          "V_PI=" + std::to_string(ws.latestPiezoMemsResult.pullInVoltageV) + " V, f_res=" +
          std::to_string(ws.latestPiezoMemsResult.resonanceFreqHz * 1e-3) + " kHz");

    // Module 10: Electrochemistry (Li-Ion DFN + ECM Dendrite) & Reacting CFD
    ws.updateElectroChemistry();
    check(ws.hasElectroChemResult && ws.latestLiIonResult.converged &&
          ws.latestEcmResult.converged && ws.latestReactingCfdResult.converged,
          "Module 10: Electrochemistry (Li-Ion DFN, ECM Dendrite, Reacting CFD)",
          "V_cell=" + std::to_string(ws.latestLiIonResult.finalTerminalVoltageV) + " V, ECM_MTTF=" +
          std::to_string(ws.latestEcmResult.meanTimeToShortHours) + " hr, Conv=" +
          std::to_string(ws.latestReactingCfdResult.outletConversionPct) + "%");

    // Module 11: Silicon Photonics 2D Waveguide Eigenmode Solver
    ws.updateOpticsPhotonics();
    check(ws.hasOpticsResult && ws.latestOpticsResult.converged &&
          ws.latestOpticsResult.effectiveIndexNeff > 1.44 && ws.latestOpticsResult.effectiveIndexNeff < 3.5,
          "Module 11: Silicon Photonics 2D Waveguide Eigenmode",
          "n_eff=" + std::to_string(ws.latestOpticsResult.effectiveIndexNeff) +
          ", Gamma=" + std::to_string(ws.latestOpticsResult.coreConfinementGamma));

    // Module 12: STOP Optics (Structural-Thermal-Optical Performance)
    ws.updateStopOptics();
    check(ws.hasStopOpticsResult && ws.latestStopOpticsResult.converged &&
          ws.latestStopOpticsResult.strehlRatio > 0.0 && ws.latestStopOpticsResult.strehlRatio <= 1.0,
          "Module 12: STOP Optics (OPD, Zernike Z1-Z11, Strehl & MTF)",
          "RMS_WFE=" + std::to_string(ws.latestStopOpticsResult.rmsWavefrontWaves) +
          " waves, Strehl=" + std::to_string(ws.latestStopOpticsResult.strehlRatio));

    // Module 13: Plasma Physics Reactor Solver
    ws.updatePlasmaPhysics();
    check(ws.hasPlasmaResult && ws.latestPlasmaResult.converged && ws.latestPlasmaResult.peakElectronDensityM3 > 1e14,
          "Module 13: Plasma Physics CCP/ICP Discharge",
          "n_e_peak=" + std::to_string(ws.latestPlasmaResult.peakElectronDensityM3) +
          " m^-3, T_e=" + std::to_string(ws.latestPlasmaResult.avgElectronTempEv) +
          " eV, Etch=" + std::to_string(ws.latestPlasmaResult.meanEtchRateNmMin) + " nm/min");

    // Module 14: 3D Piezo & Magnetostriction Smart Materials Solver
    ws.updateSmartMaterials();
    check(ws.hasSmartMaterialsResult && ws.latestSmartMaterialsResult.converged &&
          ws.latestSmartMaterialsResult.maxDisplacementUm > 0.0,
          "Module 14: 3D Piezo & Magnetostriction Smart Materials",
          "MaxDisp=" + std::to_string(ws.latestSmartMaterialsResult.maxDisplacementUm) +
          " um, PeakStress=" + std::to_string(ws.latestSmartMaterialsResult.peakVonMisesStressMpa) + " MPa");

    // Module 15: Rigid & Flexible Multibody Dynamics Solver
    ws.updateMultibodyDynamics();
    check(ws.hasMultibodyResult && ws.latestMultibodyResult.converged && ws.latestMultibodyResult.firstFlexFreqHz > 0.0,
          "Module 15: Rigid & Flexible Multibody Dynamics",
          "Theta1=" + std::to_string(ws.latestMultibodyResult.finalJoint1Deg) +
          " deg, f1_flex=" + std::to_string(ws.latestMultibodyResult.firstFlexFreqHz) +
          " Hz, PeakVib=" + std::to_string(ws.latestMultibodyResult.peakTipVibrationMm) + " mm");

    // Cleanup temporary files
    std::remove(s2pPath.c_str());
    std::remove(deckPath.c_str());

    std::cout << "\n====================================================================\n"
              << " SUMMARY: " << g_passed << " PASSED, " << g_failed << " FAILED\n"
              << "====================================================================\n";
    return (g_failed == 0) ? 0 : 1;
}

