#pragma once

#include "freyalab/Netlist.h"
#include "freyalab/FileParser.h"
#include <map>
#include <string>
#include <vector>

// Standard multi-channel 2D vertex footprint
struct Vertex2D {
    float x, y;
    float r, g, b;
};

struct VisualComponent {
    std::string name;                        // Unique descriptor identifier matching netlist primitives
    std::string typeStr;                     // Device type name descriptor matching class signatures
    float posX = 0.0f;                       // Localized model space horizontal coordinate
    float posY = 0.0f;                       // Localized model space vertical coordinate
    float rotationAngle = 0.0f;              // Orientation parameter transformation degree tracking offset
    bool isSelected = false;                 // State tracking highlighting context flags
    double scalarValue = 0.0;                // Real electrical rating scale metrics
    std::vector<std::string> connectedNodes; // Sequence tracking terminal connections
};

// ============================================================================
// HIGH-PERFORMANCE MULTI-STIMULUS INDEPENDENT SIGNAL SOURCE TYPES
// ============================================================================
enum class StimulusType {
    DC_SINGLE,      // Pure static constant DC voltage bias emitter
    AC_SINUSOID,    // Small-signal frequency phasor sweep carrier
    PULSE_SQUARE    // High-speed transient switching pulse square wave
};

class FreyaLabVisualizer {
public:
    // Constructor 1: Pointer-binding framework
    explicit FreyaLabVisualizer(Netlist* netlistInstance);

    // Constructor 2: Reference wrapper overload
    explicit FreyaLabVisualizer(Netlist& netlistInstance);

    ~FreyaLabVisualizer() = default;

    // Prevent copy mechanics to isolate hardware-bound OpenGL contexts safely
    FreyaLabVisualizer(const FreyaLabVisualizer&) = delete;
    FreyaLabVisualizer& operator=(const FreyaLabVisualizer&) = delete;

    // --- Public UI Dashboard and Interaction Execution Tracks ---
    void runInterfaceWorkspace();
    void executeActiveSimulation();
    void synchronizeVisualsFromNetlist(bool reparseFromBuffer = true);
    void regenerateNetlistTextFromVisuals();

public:
    // ========================================================================
    // PUBLIC WORKSPACE STATE STORAGE CELLS & DATA REGISTERS
    // ========================================================================
    Netlist* netlistPtr = nullptr;
    FileParser parser;

    std::string rawNetlistBuffer;
    std::map<std::string, VisualComponent> visualComponents;
    std::string selectedCompName;

    const char* getActiveSolverBackendName() const {
        return (netlistPtr && netlistPtr->isUsingKluBackend())
            ? "BTF + AMD KLU (Sparse Cache)"
            : "Direct Left-Looking CSR LU";
    }

    float zoomLevel = 1.0f;
    float scrollOffsetX = 0.0f;
    float scrollOffsetY = 0.0f;

private:
    // ========================================================================
    // BACKEND HARDWARE INFRASTRUCTURE REGISTERS FOR STIMULUS MULTIPLEXING
    // ========================================================================
    StimulusType activeStimulus = StimulusType::DC_SINGLE;

    // Dynamic tracking cells for user parameter updates inside ImGui controls
    float stimDcVolt = 5.0f;
    float stimAcMag = 1.0f;
    float stimAcPhase = 0.0f;
    float stimPulseLow = 0.0f;
    float stimPulseHigh = 5.0f;
    float stimPulseWidth = 10.0f;   // Microseconds (10 us)
    float stimPulsePeriod = 20.0f;  // Microseconds (20 us)
};

