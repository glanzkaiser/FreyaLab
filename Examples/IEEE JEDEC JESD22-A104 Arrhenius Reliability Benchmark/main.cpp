// main_jedec_reliability.cpp
// Benchmark 4: IEEE / JEDEC JESD22-A104 & Arrhenius Physics-of-Failure Reliability Sweep
#include "freyalab/ElectronicsReliability.h"
#include "freyalab/ElectroMechanical.h"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

int main() {
    std::cout << "================================================================================\n";
    std::cout << "  PhD Benchmark 4: IEEE / JEDEC Physics-of-Failure & Weibull Survival Benchmark\n";
    std::cout << "================================================================================\n";

    // Solve coupled 3D BGA/3D-IC package warpage at nominal operating reference
    ElectroMechanicalConfig mechCfg;
    mechCfg.preset       = MechanicalStructurePreset::BGA_PACKAGE_WARPAGE;
    mechCfg.mode         = ElectroMechCouplingMode::DIRECT_ELECTRIC_CONDUCTION;
    mechCfg.ambientTempK = 358.15; // 85 C worst-case thermal excursion
    ElectroMechanicalSolver mechSolver(mechCfg);
    ElectroMechanicalResult mechRes = mechSolver.solve();

    const std::vector<std::pair<OperatingEnvironmentProfile, std::string>> profiles = {
        { OperatingEnvironmentProfile::CONSUMER_INDOOR,      "Consumer Indoor (5 yr)"      },
        { OperatingEnvironmentProfile::DATA_CENTER_SERVER,   "Data Center Server (10 yr)"  },
        { OperatingEnvironmentProfile::AUTOMOTIVE_UNDERHOOD, "Automotive Underhood (15 yr)" },
        { OperatingEnvironmentProfile::AEROSPACE_AVIONICS,   "Aerospace Avionics (20 yr)"   }
    };

    std::ofstream summaryCsv("jedec_reliability_summary.csv");
    summaryCsv << "EnvironmentProfile,TargetYears,BoardLifeYears,SurvivalAtTargetPct,WeakestComponent,GoverningMechanism,"
               << "SolderYears,VibYears,PthTsvYears,SemiWearoutYears,CafYears\n";

    std::ofstream weibullCsv("jedec_weibull_curves.csv");
    weibullCsv << "EnvironmentProfile,TimeYears,SurvivalProbPct\n";

    std::cout << std::left  << std::setw(28) << "JEDEC / IEEE Profile"
              << std::right << std::setw(11) << "Life(yr)"
              << std::setw(11) << "R(t_tgt)%"
              << std::setw(11) << "Solder(yr)"
              << std::setw(11) << "TSV(yr)"
              << std::setw(11) << "Semi(yr)"
              << "  " << std::left << std::setw(18) << "Governing Mode" << "\n";
    std::cout << std::string(105, '-') << "\n";

    for (const auto& [prof, label] : profiles) {
        ReliabilityConfig cfg = ElectronicsReliabilityPredictor::createPresetConfig(prof);

        // Realistic operating junction temperatures (environment ambient + self-heating rise)
        double tLogic = 48.0, tTsv = 45.0, tVrm = 52.0;
        if (prof == OperatingEnvironmentProfile::DATA_CENTER_SERVER) {
            tLogic = 64.0; tTsv = 60.0; tVrm = 68.0;
        } else if (prof == OperatingEnvironmentProfile::AUTOMOTIVE_UNDERHOOD) {
            tLogic = 105.0; tTsv = 100.0; tVrm = 112.0;
        } else if (prof == OperatingEnvironmentProfile::AEROSPACE_AVIONICS) {
            tLogic = 88.0; tTsv = 84.0; tVrm = 94.0;
        }

        // Derated 3D-IC + TSV + VRM electrical stress profile
        std::vector<ComponentElectricalStress> stresses = {
            { "U1_3DIC_LOGIC", "BGA",       0.50, 0.50, 0.75, 1.20, 2.5, 1.875, 6.0, tLogic, 10.0, 0.35, true  },
            { "TSV_ARRAY_VDD", "VIA_ARRAY", 0.48, 0.50, 0.75, 1.20, 1.2, 0.120, 0.5, tTsv,    2.0, 0.15, false },
            { "Q1_VRM_FET",    "FINFET",    0.25, 0.30, 1.50, 2.50, 3.5, 0.950, 3.0, tVrm,    5.0, 0.20, false }
        };

        ElectronicsReliabilityPredictor predictor(cfg);
        ReliabilityReport rep = predictor.evaluate(stresses, mechRes, tVrm, 1600.0);
        std::cout << std::fixed << std::setprecision(2)
                  << std::left  << std::setw(28) << label
                  << std::right << std::setw(11) << rep.overallBoardLifeYears
                  << std::setw(11) << rep.boardReliabilityAtTargetPct
                  << std::setw(11) << rep.minSolderFatigueYears
                  << std::setw(11) << rep.minPthTraceYears
                  << std::setw(11) << rep.minSemiWearoutYears
                  << "  " << std::left << std::setw(18) << rep.governingFailureMechanism << "\n";

        summaryCsv << "\"" << label << "\"," << cfg.targetServiceYears << ","
                   << rep.overallBoardLifeYears << "," << rep.boardReliabilityAtTargetPct << ",\""
                   << rep.weakestComponent << "\",\"" << rep.governingFailureMechanism << "\","
                   << rep.minSolderFatigueYears << "," << rep.minVibrationShockYears << ","
                   << rep.minPthTraceYears << "," << rep.minSemiWearoutYears << ","
                   << rep.minCafMigrationYears << "\n";

        for (size_t k = 0; k < rep.timeAxisYears.size(); ++k) {
            weibullCsv << "\"" << label << "\"," << rep.timeAxisYears[k] << "," << rep.survivalProbPct[k] << "\n";
        }
    }

    std::cout << std::string(105, '=') << "\n";
    std::cout << "Exported JEDEC summary & 25-point Weibull survival curves to:\n"
              << "  - jedec_reliability_summary.csv\n"
              << "  - jedec_weibull_curves.csv\n";
    return 0;
}
