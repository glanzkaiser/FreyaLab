#pragma once

#include "freyalab/Netlist.h"
#include "freyalab/FileParser.h"
#include <string>
#include <vector>
#include <map>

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
    PULSE_SQUARE,   // High-speed transient switching pulse square wave
    SIN_WAVE,       // Damped / undamped sinusoidal transient source SIN(...)
    PWL_WAVE,       // Piecewise-linear arbitrary transient source PWL(...)
    EXP_WAVE,       // Double-exponential transient pulse EXP(...)
    SFFM_WAVE,      // Single-frequency FM transient source SFFM(...)
    AM_WAVE         // Amplitude-modulated transient source AM(...)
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
    
    void handleCanvasInteraction(float /*mouseX*/, float /*yMouse*/, int /*viewW*/, int /*viewH*/, 
                                 bool /*isClick*/, bool /*isDragging*/, float /*dragDx*/, float /*dragDy*/) {}
    void renderDashboardGUI() {}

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

    int analysisTypeActive = 0; // 0 = Pure DC, 1 = Pulse (TR-BDF2), 2 = AC Sweep (Bode)

    float zoomLevel = 1.0f;
    float scrollOffsetX = 0.0f;
    float scrollOffsetY = 0.0f;

    // --- Interactive Vector Backing Stores (ImPlot Backends) ---
    std::vector<double> plotTimeSteps;
    std::vector<double> plotInputWaveform;
    std::vector<double> plotOutputWaveform;
    std::vector<double> plotFrequencies;
    std::vector<double> plotBodeMagnitudeDb;
    std::vector<double> plotNyquistReal;
    std::vector<double> plotNyquistImag;

    // --- Complex Power & Power Factor Metrics (Tabs 9 & 10) ---
    double plotActivePowerP = 0.0;
    double plotReactivePowerQ = 0.0;
    double plotApparentPowerS = 0.0;
    double plotPowerFactor = 1.0;

private:
    void buildSchematicGeometry(const Netlist& /*targetNetlist*/, std::vector<Vertex2D>& /*geometryVertices*/) {}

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
    float stimPulseWidth = 10.0f;   // Dalam mikrodetik (10 us) agar cocok dengan slider ImGui
    float stimPulsePeriod = 20.0f;  // Dalam mikrodetik (20 us) agar cocok dengan slider ImGui

    // SIN(VO VA FREQ TD THETA PHASE)
    float stimSinOffset = 0.0f;
    float stimSinAmp    = 2.5f;
    float stimSinFreqHz = 50000.0f; // 50 kHz default

    // EXP(V1 V2 TD1 TAU1 TD2 TAU2)
    float stimExpV1     = 0.0f;
    float stimExpV2     = 5.0f;
    float stimExpTau1Us = 2.0f;
    float stimExpTau2Us = 5.0f;

    // SFFM(VO VA FC MDI FS) & AM(SA OC FM FC TD)
    float stimCarrierHz = 500000.0f; // 500 kHz carrier
    float stimModHz     = 50000.0f;  // 50 kHz modulating frequency
    float stimModIndex  = 2.0f;      // FM MDI or AM modulation depth

    // PWL(t1 v1 t2 v2 ...)
    std::string stimPwlSpec = "0 0 2u 5 6u 5 8u 1.5 14u 4 18u 0";
};


