#include "freyalab/Netlist.h"
#include "freyalab/FileParser.h"
#include "freyalab/PulseCircuit.h"
#include <iostream>
#include <vector>
#include <utility>

int main() {
    Netlist netlist;
    FileParser parser;

    // 1. Read the plain text netlist file 
    parser.parseNetlistFile("netlist.txt", netlist);

    // 2. Set up solver parameters for the switching timeline
    PulseSimulationOptions options;
    options.startTime   = 0.0;
    options.stopTime    = 100e-6; // 100 microseconds window
    options.initialDt   = 10e-9;  // 10 nanoseconds starting step
    options.minDt       = 1e-15;
    options.maxDt       = 1e-6;

    // Ensure the MNA matrix patterns are allocated before analyzing the topology
    netlist.buildSparsityPattern();

    PulseCircuit pulseSim(netlist);

    // 3. AUTONOMOUS NODE DISCOVERY (Type-safe NetNode pairs)
    std::vector<std::pair<NetNode, NetNode>> dynamicMonitorPairs;
    pulseSim.autoGenerateMonitorPairs(dynamicMonitorPairs);

    // 4. Run the modern paired differential transient simulation pipeline
    std::cout << "[INFO]: Triggering dynamic grid transient analysis using discovered pairs...\n";
    pulseSim.runPulseTransientAnalysis(options, dynamicMonitorPairs);

    return 0;
}
