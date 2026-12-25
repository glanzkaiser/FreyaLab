// Visualization12Tabs.cpp
#include <freyalab/glad/glad.h>
#include "freyalab/VisualizationPointer.h"
#include "freyalab/Netlist.h"
#include "freyalab/3DPCB.h"
#include "freyalab/KLU.h"
#include "freyalab/CircuitComponents.h"
#include "freyalab/DCCircuit.h"
#include "freyalab/PulseCircuit.h"
#include "freyalab/ACCircuit.h"
#include "freyalab/LogicGates.h"
#include "freyalab/NoiseCircuit.h"
#include "freyalab/BSIM.h"
#include "freyalab/ReinforcementLearning.h"
#include "freyalab/PiezoelectricMems.h"
#include "freyalab/OpticsPhotonics.h"
#include "freyalab/PlasmaPhysicsSolver.h"
#include <GLFW/glfw3.h>
#include "freyalab/imgui/imgui.h"
#include "freyalab/imgui/imgui_impl_glfw.h"
#include "freyalab/imgui/imgui_impl_opengl3.h"
#include "freyalab/imgui/implot.h"
#include <gtk-3.0/gtk/gtk.h>
#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include <cctype>
#include <vector>
#include <cstring>
#include <map>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static std::string openNetlistFileDialogGtk() {
    if (!gtk_init_check(nullptr, nullptr)) return "";

    GtkWidget* dialog = gtk_file_chooser_dialog_new(
        "Load SPICE Netlist (.txt, .cir, .sp)",
        nullptr,
        GTK_FILE_CHOOSER_ACTION_OPEN,
        "_Cancel", GTK_RESPONSE_CANCEL,
        "_Open",   GTK_RESPONSE_ACCEPT,
        nullptr
    );

    GtkFileFilter* spiceFilter = gtk_file_filter_new();
    gtk_file_filter_set_name(spiceFilter, "SPICE Netlists (*.txt, *.cir, *.sp)");
    gtk_file_filter_add_pattern(spiceFilter, "*.txt");
    gtk_file_filter_add_pattern(spiceFilter, "*.TXT");
    gtk_file_filter_add_pattern(spiceFilter, "*.cir");
    gtk_file_filter_add_pattern(spiceFilter, "*.CIR");
    gtk_file_filter_add_pattern(spiceFilter, "*.sp");
    gtk_file_filter_add_pattern(spiceFilter, "*.SP");
    gtk_file_chooser_add_filter(GTK_FILE_CHOOSER(dialog), spiceFilter);

    GtkFileFilter* allFilter = gtk_file_filter_new();
    gtk_file_filter_set_name(allFilter, "All Files (*.*)");
    gtk_file_filter_add_pattern(allFilter, "*");
    gtk_file_chooser_add_filter(GTK_FILE_CHOOSER(dialog), allFilter);

    std::string chosenPath;
    if (gtk_dialog_run(GTK_DIALOG(dialog)) == GTK_RESPONSE_ACCEPT) {
        char* filename = gtk_file_chooser_get_filename(GTK_FILE_CHOOSER(dialog));
        if (filename) {
            chosenPath = filename;
            g_free(filename);
        }
    }
    gtk_widget_destroy(dialog);
    while (gtk_events_pending()) {
        gtk_main_iteration();
    }
    return chosenPath;
}

static std::string saveNetlistFileDialogGtk() {
    if (!gtk_init_check(nullptr, nullptr)) return "";

    GtkWidget* dialog = gtk_file_chooser_dialog_new(
        "Save SPICE Netlist (.cir, .sp, .txt)",
        nullptr,
        GTK_FILE_CHOOSER_ACTION_SAVE,
        "_Cancel", GTK_RESPONSE_CANCEL,
        "_Save",   GTK_RESPONSE_ACCEPT,
        nullptr
    );
    gtk_file_chooser_set_do_overwrite_confirmation(GTK_FILE_CHOOSER(dialog), TRUE);
    gtk_file_chooser_set_current_name(GTK_FILE_CHOOSER(dialog), "circuit_design.cir");

    GtkFileFilter* spiceFilter = gtk_file_filter_new();
    gtk_file_filter_set_name(spiceFilter, "SPICE Netlists (*.cir, *.sp, *.txt)");
    gtk_file_filter_add_pattern(spiceFilter, "*.cir");
    gtk_file_filter_add_pattern(spiceFilter, "*.sp");
    gtk_file_filter_add_pattern(spiceFilter, "*.txt");
    gtk_file_chooser_add_filter(GTK_FILE_CHOOSER(dialog), spiceFilter);

    std::string savePath;
    if (gtk_dialog_run(GTK_DIALOG(dialog)) == GTK_RESPONSE_ACCEPT) {
        char* filename = gtk_file_chooser_get_filename(GTK_FILE_CHOOSER(dialog));
        if (filename) {
            savePath = filename;
            g_free(filename);
        }
    }
    gtk_widget_destroy(dialog);
    while (gtk_events_pending()) {
        gtk_main_iteration();
    }
    return savePath;
}

// ============================================================================
// IMPLOT v1.1 COMPATIBILITY WRAPPERS
// ============================================================================

static inline void PlotLineStyled(const char* label, const double* xs, const double* ys, int count, const ImVec4& color, float weight = 2.0f) {
    ImPlotSpec spec;
    spec.LineColor = color;
    spec.LineWeight = weight;
    ImPlot::PlotLine(label, xs, ys, count, spec);
}
static inline void PlotStairsStyled(const char* label, const double* xs, const double* ys, int count, const ImVec4& color, float weight = 2.5f) {
    ImPlotSpec spec;
    spec.LineColor = color;
    spec.LineWeight = weight;
    ImPlot::PlotStairs(label, xs, ys, count, spec);
}

static inline void PlotScatterStyled(const char* label, const double* xs, const double* ys, int count, ImPlotMarker marker, float size, const ImVec4& color) {
    ImPlotSpec spec;
    spec.Marker = marker;
    spec.MarkerSize = size;
    spec.MarkerFillColor = color;
    spec.MarkerLineColor = color;
    ImPlot::PlotScatter(label, xs, ys, count, spec);
}

// ============================================================================
// FREYALAB VISUALIZER CONSTRUCTORS & DATA STRUCTURES
// ============================================================================
FreyaLabVisualizer::FreyaLabVisualizer(Netlist* netlistInstance)
    : netlistPtr(netlistInstance),
      selectedCompName(""),
      analysisTypeActive(0),
      zoomLevel(1.0f),
      scrollOffsetX(0.0f),
      scrollOffsetY(0.0f),
      plotActivePowerP(0.0),
      plotReactivePowerQ(0.0),
      plotApparentPowerS(0.0),
      plotPowerFactor(1.0),
      stimPulseWidth(10.0f),
      stimPulsePeriod(20.0f) {}

FreyaLabVisualizer::FreyaLabVisualizer(Netlist& netlistInstance) : FreyaLabVisualizer(&netlistInstance) {}

static bool g_netlistParseSuccess = true;
static std::string g_parserErrorMessage = "";
static std::vector<std::complex<double>> g_latestAcNodePhasors;
static float g_acTestFrequencyHz = 10000.0f; // Default 10 kHz AC test frequency

// Live DC Newton-Raphson convergence diagnostics
static bool g_dcConverged = false;
static int g_dcNrIterations = 0;
static double g_dcResidualNorm = 0.0;
static std::vector<double> g_dcOperatingState;

static const char* vertexShaderSource = R"(
    #version 330 core
    layout (location = 0) in vec2 aPos;
    layout (location = 1) in vec3 aColor;
    out vec3 ourColor;
    uniform mat4 projection;
    void main() {
        gl_Position = projection * vec4(aPos, 0.0, 1.0);
        ourColor = aColor;
    }
)";

static const char* fragmentShaderSource = R"(
    #version 330 core
    in vec3 ourColor;
    out vec4 FragColor;
    void main() {
        FragColor = vec4(ourColor, 1.0);
    }
)";

static GLuint compileShaders() {
    GLuint vertexShader = glCreateShader(GL_VERTEX_SHADER);
    glShaderSource(vertexShader, 1, &vertexShaderSource, NULL);
    glCompileShader(vertexShader);
    GLuint fragmentShader = glCreateShader(GL_FRAGMENT_SHADER);
    glShaderSource(fragmentShader, 1, &fragmentShaderSource, NULL);
    glCompileShader(fragmentShader);
    GLuint shaderProgram = glCreateProgram();
    glAttachShader(shaderProgram, vertexShader);
    glAttachShader(shaderProgram, fragmentShader);
    glLinkProgram(shaderProgram);
    glDeleteShader(vertexShader);
    glDeleteShader(fragmentShader);
    return shaderProgram;
}

static void appendLineGL(std::vector<Vertex2D>& vertices, float x1, float y1, float x2, float y2, float r, float g, float b, float thickness = 2.0f) {
    float dx = x2 - x1; float dy = y2 - y1;
    float len = std::sqrt(dx * dx + dy * dy);
    if (len < 1e-6f) return;
    float nx = -dy / len * (thickness * 0.5f);
    float ny = dx / len * (thickness * 0.5f);
    vertices.push_back({x1 + nx, y1 + ny, r, g, b});
    vertices.push_back({x2 + nx, y2 + ny, r, g, b});
    vertices.push_back({x2 - nx, y2 - ny, r, g, b});
    vertices.push_back({x1 + nx, y1 + ny, r, g, b});
    vertices.push_back({x2 - nx, y2 - ny, r, g, b});
    vertices.push_back({x1 - nx, y1 - ny, r, g, b});
}

static void appendCircleGL(std::vector<Vertex2D>& vertices, float cx, float cy, float radius, float r, float g, float b, int segments = 12) {
    for (int i = 0; i < segments; ++i) {
        float angle1 = (i / (float)segments) * 2.0f * (float)M_PI;
        float angle2 = ((i + 1) / (float)segments) * 2.0f * (float)M_PI;
        vertices.push_back({cx, cy, r, g, b});
        vertices.push_back({cx + radius * std::cos(angle1), cy + radius * std::sin(angle1), r, g, b});
        vertices.push_back({cx + radius * std::cos(angle2), cy + radius * std::sin(angle2), r, g, b});
    }
}

struct PinWorldPos {
    float x;
    float y;
};

static std::vector<PinWorldPos> getComponentWorldPins(const VisualComponent& vc, float blockW = 120.0f, float blockH = 60.0f) {
    float cx = vc.posX + blockW * 0.5f;
    float cy = vc.posY + blockH * 0.5f;
    float rad = vc.rotationAngle * static_cast<float>(M_PI) / 180.0f;
    float cosA = std::cos(rad);
    float sinA = std::sin(rad);

    auto toWorld = [&](float lx, float ly) -> PinWorldPos {
        return { cx + (lx * cosA - ly * sinA), cy + (lx * sinA + ly * cosA) };
    };

    bool isTwoInputGate = (
        vc.typeStr == "AND" || vc.typeStr == "NAND" ||
        vc.typeStr == "OR"  || vc.typeStr == "NOR"  ||
        vc.typeStr == "XOR" || vc.typeStr == "XNOR"
    );
    bool isThreeTerm = (
        vc.typeStr == "MOSFET" || vc.typeStr == "FinFET" ||
        vc.typeStr == "GAAFET" || vc.typeStr == "RibbonFET" ||
        vc.typeStr == "MoS2"   || vc.typeStr == "CNTFET" ||
        vc.typeStr == "NCFET"  || vc.typeStr == "FeFET" ||
        vc.typeStr == "BJT"
    );


    if (isTwoInputGate) {
        // Pin 0: In A (-60, -12), Pin 1: In B (-60, 12), Pin 2: Out Y (60, 0)
        return { toWorld(-60.0f, -12.0f), toWorld(-60.0f, 12.0f), toWorld(60.0f, 0.0f) };
    }
    if (isThreeTerm) {
        // Pin 0: Drain/Collector (25, -24), Pin 1: Gate/Base (-60, 0), Pin 2: Source/Emitter (25, 24)
        return { toWorld(25.0f, -24.0f), toWorld(-60.0f, 0.0f), toWorld(25.0f, 24.0f) };
    }
    if (vc.typeStr == "TransmissionLine") {
        // Pin 0: P1+ (-60, -12), Pin 1: P1- (-60, 12), Pin 2: P2+ (60, -12), Pin 3: P2- (60, 12)
        return {
            toWorld(-60.0f, -12.0f),
            toWorld(-60.0f,  12.0f),
            toWorld( 60.0f, -12.0f),
            toWorld( 60.0f,  12.0f)
        };
    }
    if (vc.typeStr == "Switch" || vc.typeStr == "Transformer" ||
        vc.typeStr == "Touchstone" || vc.typeStr == "EOM") {
        // 4-Terminal: Pin 0 (-60, -12), Pin 1 (-60, 12), Pin 2 (60, -12), Pin 3 (60, 12)
        return {
            toWorld(-60.0f, -12.0f),
            toWorld(-60.0f,  12.0f),
            toWorld( 60.0f, -12.0f),
            toWorld( 60.0f,  12.0f)
        };
    }
    if (vc.typeStr == "Photodiode") {
        // 3-Terminal: Anode (25, -24), Optical In (-60, 0), Cathode (25, 24)
        return { toWorld(25.0f, -24.0f), toWorld(25.0f, 24.0f), toWorld(-60.0f, 0.0f) };
    }
    // Default 2-Terminal: Pin 0 Left (-60, 0), Pin 1 Right (60, 0)
    return { toWorld(-60.0f, 0.0f), toWorld(60.0f, 0.0f) };

}


static void drawVisualSchematicGL(
    const std::map<std::string, VisualComponent>& visualComponents,
    float zoomLevel, float scrollOffsetX, float scrollOffsetY,
    int schematicWidth, int schematicHeight,
    GLuint globalVAO, GLuint globalVBO)
{
    std::vector<Vertex2D> vertices;

    // 1. Background Grid (40.0f spacing matching grid-snap)
    float gridStep = 40.0f;
    float worldLeft   = -scrollOffsetX / zoomLevel;
    float worldRight  = (static_cast<float>(schematicWidth) - scrollOffsetX) / zoomLevel;
    float worldTop    = -scrollOffsetY / zoomLevel;
    float worldBottom = (static_cast<float>(schematicHeight) - scrollOffsetY) / zoomLevel;

    float startX = std::floor(worldLeft / gridStep) * gridStep;
    float startY = std::floor(worldTop / gridStep) * gridStep;

    for (float gx = startX; gx <= worldRight; gx += gridStep) {
        appendLineGL(vertices, gx, worldTop, gx, worldBottom, 0.17f, 0.17f, 0.21f, 1.0f / zoomLevel);
    }
    for (float gy = startY; gy <= worldBottom; gy += gridStep) {
        appendLineGL(vertices, worldLeft, gy, worldRight, gy, 0.17f, 0.17f, 0.21f, 1.0f / zoomLevel);
    }

    // 2. Render Distinct Circuit Symbols
    float blockW = 120.0f;
    float blockH = 60.0f;

    for (const auto& pair : visualComponents) {
        const auto& vc = pair.second;
        float cx = vc.posX + blockW * 0.5f;
        float cy = vc.posY + blockH * 0.5f;

        float rad = vc.rotationAngle * static_cast<float>(M_PI) / 180.0f;
        float cosA = std::cos(rad);
        float sinA = std::sin(rad);

        // Local-to-world rotation helper
        auto rotPt = [&](float lx, float ly) -> std::pair<float, float> {
            return { cx + lx * cosA - ly * sinA, cy + lx * sinA + ly * cosA };
        };

        // Helper to draw a line in local component space
        auto drawLocalLine = [&](float x1, float y1, float x2, float y2, float r, float g, float b, float thick) {
            auto p1 = rotPt(x1, y1);
            auto p2 = rotPt(x2, y2);
            appendLineGL(vertices, p1.first, p1.second, p2.first, p2.second, r, g, b, thick);
        };

        // Helper to draw a circle in local component space
        auto drawLocalCircle = [&](float lx, float ly, float radius, float r, float g, float b, int segs = 16) {
            auto p = rotPt(lx, ly);
            appendCircleGL(vertices, p.first, p.second, radius, r, g, b, segs);
        };

        float thick = vc.isSelected ? 3.0f : 2.2f;
        float leadR = 0.78f, leadG = 0.80f, leadB = 0.85f;

        // Default highlight vs category colors
        float r = vc.isSelected ? 1.0f : 0.30f;
        float g = vc.isSelected ? 0.85f : 0.75f;
        float b = vc.isSelected ? 0.20f : 0.95f;

        bool isThreeTerminal = false;

        auto addLine = [&](float x1, float y1, float x2, float y2) {
            drawLocalLine(x1, y1, x2, y2, leadR, leadG, leadB, thick);
        };
        // --------------------------------------------------------------------
        // A. RESISTOR (Zigzag IEEE Symbol)
        // --------------------------------------------------------------------
        if (vc.typeStr == "Resistor") {
            if (!vc.isSelected) { r = 0.95f; g = 0.65f; b = 0.25f; }
            drawLocalLine(-60.0f, 0.0f, -30.0f, 0.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine( 30.0f, 0.0f,  60.0f, 0.0f, leadR, leadG, leadB, 2.0f);

            const float zx[] = { -30.0f, -24.0f, -14.0f, -4.0f, 6.0f, 16.0f, 24.0f, 30.0f };
            const float zy[] = {   0.0f, -12.0f,  12.0f,-12.0f,12.0f,-12.0f, 12.0f,  0.0f };
            for (int i = 0; i < 7; ++i) {
                drawLocalLine(zx[i], zy[i], zx[i + 1], zy[i + 1], r, g, b, thick);
            }
        }
        // --------------------------------------------------------------------
        // B. CAPACITOR (Parallel Plates)
        // --------------------------------------------------------------------
        else if (vc.typeStr == "Capacitor") {
            if (!vc.isSelected) { r = 0.25f; g = 0.85f; b = 0.95f; }
            drawLocalLine(-60.0f, 0.0f, -7.0f, 0.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine(  7.0f, 0.0f, 60.0f, 0.0f, leadR, leadG, leadB, 2.0f);

            drawLocalLine(-7.0f, -18.0f, -7.0f, 18.0f, r, g, b, thick + 0.6f);
            drawLocalLine( 7.0f, -18.0f,  7.0f, 18.0f, r, g, b, thick + 0.6f);
        }
        // --------------------------------------------------------------------
        // C. INDUCTOR (4-Loop Coils)
        // --------------------------------------------------------------------
        else if (vc.typeStr == "Inductor") {
            if (!vc.isSelected) { r = 0.45f; g = 0.90f; b = 0.55f; }
            drawLocalLine(-60.0f, 0.0f, -32.0f, 0.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine( 32.0f, 0.0f,  60.0f, 0.0f, leadR, leadG, leadB, 2.0f);

            int coils = 4;
            float coilWidth = 64.0f / coils;
            int arcSegs = 10;
            for (int c = 0; c < coils; ++c) {
                float startCoilX = -32.0f + c * coilWidth;
                float centerCoilX = startCoilX + coilWidth * 0.5f;
                float radius = coilWidth * 0.5f;
                for (int s = 0; s < arcSegs; ++s) {
                    float a1 = static_cast<float>(M_PI) * (1.0f - (float)s / arcSegs);
                    float a2 = static_cast<float>(M_PI) * (1.0f - (float)(s + 1) / arcSegs);
                    drawLocalLine(centerCoilX + radius * std::cos(a1), -radius * 1.3f * std::sin(a1),
                                  centerCoilX + radius * std::cos(a2), -radius * 1.3f * std::sin(a2),
                                  r, g, b, thick);
                }
            }
        }
        // --------------------------------------------------------------------
        // D. VOLTAGE SOURCE (Circle with + and - Polarity)
        // --------------------------------------------------------------------
        else if (vc.typeStr == "V_Source") {
            if (!vc.isSelected) { r = 0.30f; g = 0.95f; b = 0.50f; }
            drawLocalLine(-60.0f, 0.0f, -22.0f, 0.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine( 22.0f, 0.0f,  60.0f, 0.0f, leadR, leadG, leadB, 2.0f);

            // Outer circle ring
            int segs = 24;
            float radCircle = 22.0f;
            for (int s = 0; s < segs; ++s) {
                float a1 = (s / (float)segs) * 2.0f * (float)M_PI;
                float a2 = ((s + 1) / (float)segs) * 2.0f * (float)M_PI;
                drawLocalLine(radCircle * std::cos(a1), radCircle * std::sin(a1),
                              radCircle * std::cos(a2), radCircle * std::sin(a2), r, g, b, thick);
            }
            // '+' symbol on left terminal side (-10, 0)
            drawLocalLine(-14.0f,  0.0f, -6.0f, 0.0f, r, g, b, thick);
            drawLocalLine(-10.0f, -4.0f,-10.0f, 4.0f, r, g, b, thick);
            // '-' symbol on right terminal side (+10, 0)
            drawLocalLine(  6.0f,  0.0f, 14.0f, 0.0f, r, g, b, thick);
        }
        // --------------------------------------------------------------------
        // E. DIODE (Triangle + Cathode Bar)
        // --------------------------------------------------------------------
        else if (vc.typeStr == "Diode") {
            if (!vc.isSelected) { r = 0.95f; g = 0.45f; b = 0.55f; }
            drawLocalLine(-60.0f, 0.0f, -14.0f, 0.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine( 14.0f, 0.0f,  60.0f, 0.0f, leadR, leadG, leadB, 2.0f);

            // Triangle anode
            drawLocalLine(-14.0f, -14.0f, -14.0f, 14.0f, r, g, b, thick);
            drawLocalLine(-14.0f, -14.0f,  14.0f,  0.0f, r, g, b, thick);
            drawLocalLine(-14.0f,  14.0f,  14.0f,  0.0f, r, g, b, thick);
            // Cathode bar
            drawLocalLine( 14.0f, -14.0f,  14.0f, 14.0f, r, g, b, thick + 0.5f);
        }
        // --------------------------------------------------------------------
        // F. PLANAR MOSFET (Gate + Insulated Oxide + Channel + Drain/Source)
        // --------------------------------------------------------------------
        else if (vc.typeStr == "MOSFET") {
            isThreeTerminal = true;
            if (!vc.isSelected) { r = 0.85f; g = 0.50f; b = 1.0f; }
            // Gate lead & plate
            drawLocalLine(-60.0f,   0.0f, -16.0f,   0.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine(-16.0f, -16.0f, -16.0f,  16.0f, r, g, b, thick);
            // Channel bar
            drawLocalLine( -8.0f, -18.0f,  -8.0f,  18.0f, r, g, b, thick);
            // Drain (top-right) & Source (bottom-right)
            drawLocalLine( -8.0f, -12.0f,  25.0f, -12.0f, r, g, b, thick);
            drawLocalLine( 25.0f, -12.0f,  25.0f, -24.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine( -8.0f,  12.0f,  25.0f,  12.0f, r, g, b, thick);
            drawLocalLine( 25.0f,  12.0f,  25.0f,  24.0f, leadR, leadG, leadB, 2.0f);
            // Source arrow
            drawLocalLine(  4.0f,   8.0f,  12.0f,  12.0f, r, g, b, 1.8f);
            drawLocalLine(  4.0f,  16.0f,  12.0f,  12.0f, r, g, b, 1.8f);
        }
        // --------------------------------------------------------------------
        // G. FINFET (3D Multi-Fin Vertical Channel Bars + Tri-Gate Wrap)
        // --------------------------------------------------------------------
        else if (vc.typeStr == "FinFET") {
            isThreeTerminal = true;
            if (!vc.isSelected) { r = 0.20f; g = 0.90f; b = 0.85f; }
            // Gate input & wrap-around gate bar
            drawLocalLine(-60.0f,   0.0f, -20.0f,   0.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine(-20.0f, -18.0f, -20.0f,  18.0f, r, g, b, thick + 0.5f);
            // Triple vertical silicon fins (distinguishing FinFET from planar MOSFET)
            drawLocalLine(-12.0f, -16.0f, -12.0f,  16.0f, 1.0f, 0.75f, 0.30f, 2.0f);
            drawLocalLine( -6.0f, -16.0f,  -6.0f,  16.0f, 1.0f, 0.75f, 0.30f, 2.0f);
            drawLocalLine(  0.0f, -16.0f,   0.0f,  16.0f, 1.0f, 0.75f, 0.30f, 2.0f);
            // Drain (top-right) & Source (bottom-right) connections
            drawLocalLine(-12.0f, -14.0f,  25.0f, -14.0f, r, g, b, thick);
            drawLocalLine( 25.0f, -14.0f,  25.0f, -24.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine(-12.0f,  14.0f,  25.0f,  14.0f, r, g, b, thick);
            drawLocalLine( 25.0f,  14.0f,  25.0f,  24.0f, leadR, leadG, leadB, 2.0f);
        }
        // --------------------------------------------------------------------
        // H. GAAFET / RIBBONFET (Gate-All-Around Nanosheet Concentric Rings)
        // --------------------------------------------------------------------
        else if (vc.typeStr == "GAAFET" || vc.typeStr == "RibbonFET") {
            isThreeTerminal = true;
            if (!vc.isSelected) { r = 0.95f; g = 0.35f; b = 0.85f; }
            // Gate lead into full-surround Gate-All-Around ring
            drawLocalLine(-60.0f, 0.0f, -22.0f, 0.0f, leadR, leadG, leadB, 2.0f);
            int segs = 20;
            float outerR = 16.0f;
            for (int s = 0; s < segs; ++s) {
                float a1 = (s / (float)segs) * 2.0f * (float)M_PI;
                float a2 = ((s + 1) / (float)segs) * 2.0f * (float)M_PI;
                drawLocalLine(-6.0f + outerR * std::cos(a1), outerR * std::sin(a1),
                              -6.0f + outerR * std::cos(a2), outerR * std::sin(a2), r, g, b, thick);
            }
            // Stacked horizontal nanosheet channels enclosed inside the gate
            drawLocalLine(-16.0f, -6.0f,  4.0f, -6.0f, 0.30f, 0.95f, 1.0f, 2.2f);
            drawLocalLine(-16.0f,  0.0f,  4.0f,  0.0f, 0.30f, 0.95f, 1.0f, 2.2f);
            drawLocalLine(-16.0f,  6.0f,  4.0f,  6.0f, 0.30f, 0.95f, 1.0f, 2.2f);

            // Drain (top-right) & Source (bottom-right)
            drawLocalLine(  4.0f, -12.0f, 25.0f, -12.0f, r, g, b, thick);
            drawLocalLine( 25.0f, -12.0f, 25.0f, -24.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine(  4.0f,  12.0f, 25.0f,  12.0f, r, g, b, thick);
            drawLocalLine( 25.0f,  12.0f, 25.0f,  24.0f, leadR, leadG, leadB, 2.0f);
        }
        // --------------------------------------------------------------------
        // H2. MoS2, CNTFET, NCFET, FeFET, Memristor, ReRAM, MRAM
        // --------------------------------------------------------------------
        else if (vc.typeStr == "MoS2") {
	    isThreeTerminal = true;
            // IEEE IGFET + 2D Atomic Monolayer Sheet Channel
            addLine(-60.0f, 0.0f, -15.0f, 0.0f);
            addLine(-15.0f, -16.0f, -15.0f, 16.0f);
            // 2D MoS2 monolayer dual-rail channel bar
            addLine(-7.0f, -18.0f, -7.0f, 18.0f);
            addLine(-4.0f, -18.0f, -4.0f, 18.0f);
            // Drain, Source & 2D sheet contact stubs
            addLine(-4.0f, -12.0f, 25.0f, -12.0f);
            addLine(25.0f, -12.0f, 25.0f, -24.0f);
            addLine(-4.0f, 12.0f, 25.0f, 12.0f);
            addLine(25.0f, 12.0f, 25.0f, 24.0f);
            addLine(-4.0f, 0.0f, 16.0f, 0.0f);
            addLine(16.0f, 0.0f, 16.0f, 12.0f);
        }
        else if (vc.typeStr == "CNTFET") {
	    isThreeTerminal = true;
            // IEEE Gate + 3 Parallel 1D Carbon Nanotube Channels
            addLine(-60.0f, 0.0f, -16.0f, 0.0f);
            addLine(-16.0f, -18.0f, -16.0f, 18.0f);
            // Source & Drain vertical manifolds
            addLine(16.0f, -24.0f, 16.0f, -6.0f);
            addLine(16.0f, -16.0f, 25.0f, -16.0f);
            addLine(25.0f, -16.0f, 25.0f, -24.0f);
            addLine(16.0f, 6.0f, 16.0f, 24.0f);
            addLine(16.0f, 16.0f, 25.0f, 16.0f);
            addLine(25.0f, 16.0f, 25.0f, 24.0f);
            // 3 Parallel 1D Carbon Nanotubes bridging S/D
            addLine(-10.0f, -12.0f, 16.0f, -12.0f);
            addLine(-10.0f,   0.0f, 16.0f,   0.0f);
            addLine(-10.0f,  12.0f, 16.0f,  12.0f);
            addLine(-10.0f, -12.0f, -10.0f, 12.0f);
        }
        else if (vc.typeStr == "NCFET") {
	    isThreeTerminal = true;
            // IEEE Steep-Slope Negative-Capacitance FET (Gate + P-E Hysteresis Loop)
            addLine(-60.0f, 0.0f, -28.0f, 0.0f);
            // Ferroelectric negative-capacitance diamond / bow-tie symbol
            addLine(-28.0f, 0.0f, -21.0f, -9.0f);
            addLine(-21.0f, -9.0f, -14.0f, 0.0f);
            addLine(-14.0f, 0.0f, -21.0f, 9.0f);
            addLine(-21.0f, 9.0f, -28.0f, 0.0f);
            // Internal MOS gate & channel
            addLine(-12.0f, -16.0f, -12.0f, 16.0f);
            addLine(-6.0f, -18.0f, -6.0f, -8.0f);
            addLine(-6.0f, -5.0f, -6.0f, 5.0f);
            addLine(-6.0f, 8.0f, -6.0f, 18.0f);
            addLine(-6.0f, -13.0f, 25.0f, -13.0f);
            addLine(25.0f, -13.0f, 25.0f, -24.0f);
            addLine(-6.0f, 13.0f, 25.0f, 13.0f);
            addLine(25.0f, 13.0f, 25.0f, 24.0f);
        }
        else if (vc.typeStr == "FeFET") {
	    isThreeTerminal = true;
            // IEEE Ferroelectric Memory FET (Thick HZO Gate Box + Polarization Arrow)
            addLine(-60.0f, 0.0f, -24.0f, 0.0f);
            // Ferroelectric HZO dielectric box between gate and channel
            addLine(-24.0f, -15.0f, -12.0f, -15.0f);
            addLine(-12.0f, -15.0f, -12.0f,  15.0f);
            addLine(-12.0f,  15.0f, -24.0f,  15.0f);
            addLine(-24.0f,  15.0f, -24.0f, -15.0f);
            // Up/down remnant polarization dipole arrow inside HZO box
            addLine(-18.0f, -10.0f, -18.0f, 10.0f);
            addLine(-21.0f, -6.0f,  -18.0f, -10.0f);
            addLine(-15.0f, -6.0f,  -18.0f, -10.0f);
            addLine(-21.0f,  6.0f,  -18.0f,  10.0f);
            addLine(-15.0f,  6.0f,  -18.0f,  10.0f);
            // Channel & Drain/Source terminals
            addLine(-7.0f, -18.0f, -7.0f, 18.0f);
            addLine(-7.0f, -13.0f, 25.0f, -13.0f);
            addLine(25.0f, -13.0f, 25.0f, -24.0f);
            addLine(-7.0f,  13.0f, 25.0f,  13.0f);
            addLine(25.0f,  13.0f, 25.0f,  24.0f);
        }
        else if (vc.typeStr == "Memristor") {
            // IEEE / Chua Standard Pinched-Hysteresis Memristor Symbol
            addLine(-60.0f, 0.0f, -28.0f, 0.0f);
            addLine( 28.0f, 0.0f,  60.0f, 0.0f);
            // Outer rectangular body
            addLine(-28.0f, -12.0f,  28.0f, -12.0f);
            addLine( 28.0f, -12.0f,  28.0f,  12.0f);
            addLine( 28.0f,  12.0f, -28.0f,  12.0f);
            addLine(-28.0f,  12.0f, -28.0f, -12.0f);
            // Thick polarity bar on left (+) terminal
            addLine(-25.0f, -12.0f, -25.0f, 12.0f);
            addLine(-22.0f, -12.0f, -22.0f, 12.0f);
            // Classic stepped square-wave internal memristance trace
            addLine(-22.0f,  0.0f, -14.0f,  0.0f);
            addLine(-14.0f,  0.0f, -14.0f, -6.0f);
            addLine(-14.0f, -6.0f,  -4.0f, -6.0f);
            addLine( -4.0f, -6.0f,  -4.0f,  6.0f);
            addLine( -4.0f,  6.0f,   6.0f,  6.0f);
            addLine(  6.0f,  6.0f,   6.0f, -6.0f);
            addLine(  6.0f, -6.0f,  16.0f, -6.0f);
            addLine( 16.0f, -6.0f,  16.0f,  0.0f);
            addLine( 16.0f,  0.0f,  28.0f,  0.0f);
        }
        else if (vc.typeStr == "ReRAM") {
            // IEEE Oxide Filamentary ReRAM Cell (Top/Bottom Electrodes + Conductive Filament Gap)
            addLine(-60.0f, 0.0f, -24.0f, 0.0f);
            addLine( 24.0f, 0.0f,  60.0f, 0.0f);
            // Dielectric switching oxide box
            addLine(-24.0f, -13.0f,  24.0f, -13.0f);
            addLine( 24.0f, -13.0f,  24.0f,  13.0f);
            addLine( 24.0f,  13.0f, -24.0f,  13.0f);
            addLine(-24.0f,  13.0f, -24.0f, -13.0f);
            // Conical conductive filament from left electrode + tunneling gap before right electrode
            addLine(-24.0f, -8.0f,  4.0f, -2.0f);
            addLine(  4.0f, -2.0f,  4.0f,  2.0f);
            addLine(  4.0f,  2.0f, -24.0f, 8.0f);
            // Tunneling gap vertical indicator line
            addLine( 12.0f, -8.0f, 12.0f, 8.0f);
        }
        else if (vc.typeStr == "MRAM") {
            // IEEE STT-MRAM Magnetic Tunnel Junction (Free Layer | MgO Barrier | Pinned Layer)
            addLine(-60.0f, 0.0f, -24.0f, 0.0f);
            addLine( 24.0f, 0.0f,  60.0f, 0.0f);
            // Free ferromagnetic layer box (left) with bidirectional arrow
            addLine(-24.0f, -14.0f, -4.0f, -14.0f);
            addLine( -4.0f, -14.0f, -4.0f,  14.0f);
            addLine( -4.0f,  14.0f, -24.0f, 14.0f);
            addLine(-24.0f,  14.0f, -24.0f, -14.0f);
            addLine(-20.0f,   0.0f,  -8.0f,  0.0f);
            addLine(-16.0f,  -4.0f, -20.0f,  0.0f);
            addLine(-16.0f,   4.0f, -20.0f,  0.0f);
            addLine(-12.0f,  -4.0f,  -8.0f,  0.0f);
            addLine(-12.0f,   4.0f,  -8.0f,  0.0f);
            // MgO Tunnel Barrier (center double vertical lines)
            addLine(  0.0f, -15.0f,   0.0f, 15.0f);
            // Pinned reference layer box (right) with fixed arrow
            addLine(  4.0f, -14.0f,  24.0f, -14.0f);
            addLine( 24.0f, -14.0f,  24.0f,  14.0f);
            addLine( 24.0f,  14.0f,   4.0f,  14.0f);
            addLine(  4.0f,  14.0f,   4.0f, -14.0f);
            addLine(  8.0f,   0.0f,  20.0f,  0.0f);
            addLine( 16.0f,  -4.0f,  20.0f,  0.0f);
            addLine( 16.0f,   4.0f,  20.0f,  0.0f);
        }

        // --------------------------------------------------------------------
        // I. BJT (Base Vertical Bar + Angled Collector & Emitter Arrow)
        // --------------------------------------------------------------------
        else if (vc.typeStr == "BJT") {
            isThreeTerminal = true;
            if (!vc.isSelected) { r = 0.95f; g = 0.60f; b = 0.35f; }
            // Base lead & bar
            drawLocalLine(-60.0f,   0.0f, -12.0f,   0.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine(-12.0f, -16.0f, -12.0f,  16.0f, r, g, b, thick + 0.5f);
            // Collector (top-right)
            drawLocalLine(-12.0f,  -7.0f,  25.0f, -20.0f, r, g, b, thick);
            drawLocalLine( 25.0f, -20.0f,  25.0f, -24.0f, leadR, leadG, leadB, 2.0f);
            // Emitter (bottom-right) + arrow
            drawLocalLine(-12.0f,   7.0f,  25.0f,  20.0f, r, g, b, thick);
            drawLocalLine( 25.0f,  20.0f,  25.0f,  24.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine( 12.0f,  19.0f,  20.0f,  18.0f, r, g, b, 2.0f);
            drawLocalLine( 16.0f,  12.0f,  20.0f,  18.0f, r, g, b, 2.0f);
        }
	// --------------------------------------------------------------------
        // I2. IEEE LOGIC GATES (NOT, AND, NAND, OR, NOR, XOR, XNOR)
        // --------------------------------------------------------------------
        else if (vc.typeStr == "NOT" || vc.typeStr == "AND" || vc.typeStr == "NAND" ||
                 vc.typeStr == "OR"  || vc.typeStr == "NOR" || vc.typeStr == "XOR"  || vc.typeStr == "XNOR") {
            if (!vc.isSelected) { r = 0.25f; g = 0.90f; b = 0.70f; }

            bool isSingleInput = (vc.typeStr == "NOT");
            bool hasBubble = (vc.typeStr == "NOT" || vc.typeStr == "NAND" || vc.typeStr == "NOR" || vc.typeStr == "XNOR");
            bool isXorFamily = (vc.typeStr == "XOR" || vc.typeStr == "XNOR");

            if (isSingleInput) {
                drawLocalLine(-60.0f, 0.0f, -20.0f, 0.0f, leadR, leadG, leadB, 2.0f);
            } else {
                float inputStopX = (vc.typeStr == "OR" || vc.typeStr == "NOR") ? -18.0f : (isXorFamily ? -23.0f : -22.0f);
                drawLocalLine(-60.0f, -12.0f, inputStopX, -12.0f, leadR, leadG, leadB, 2.0f);
                drawLocalLine(-60.0f,  12.0f, inputStopX,  12.0f, leadR, leadG, leadB, 2.0f);
            }

            float outStartX = hasBubble ? 28.0f : 20.0f;
            drawLocalLine(outStartX, 0.0f, 60.0f, 0.0f, leadR, leadG, leadB, 2.0f);

            if (vc.typeStr == "NOT") {
                drawLocalLine(-20.0f, -18.0f, -20.0f, 18.0f, r, g, b, thick);
                drawLocalLine(-20.0f, -18.0f,  18.0f,  0.0f, r, g, b, thick);
                drawLocalLine(-20.0f,  18.0f,  18.0f,  0.0f, r, g, b, thick);
            } else if (vc.typeStr == "AND" || vc.typeStr == "NAND") {
                drawLocalLine(-22.0f, -20.0f, -22.0f, 20.0f, r, g, b, thick);
                drawLocalLine(-22.0f, -20.0f,   0.0f, -20.0f, r, g, b, thick);
                drawLocalLine(-22.0f,  20.0f,   0.0f,  20.0f, r, g, b, thick);
                int arcSegs = 20;
                float radius = 20.0f;
                for (int s = 0; s < arcSegs; ++s) {
                    float a1 = -0.5f * static_cast<float>(M_PI) + (s / (float)arcSegs) * static_cast<float>(M_PI);
                    float a2 = -0.5f * static_cast<float>(M_PI) + ((s + 1) / (float)arcSegs) * static_cast<float>(M_PI);
                    drawLocalLine(radius * std::cos(a1), radius * std::sin(a1),
                                  radius * std::cos(a2), radius * std::sin(a2), r, g, b, thick);
                }
            } else {
                int curveSegs = 16;
                for (int s = 0; s < curveSegs; ++s) {
                    float t1 = -1.0f + 2.0f * (s / (float)curveSegs);
                    float t2 = -1.0f + 2.0f * ((s + 1) / (float)curveSegs);
                    float x1 = -22.0f + 6.0f * (1.0f - t1 * t1);
                    float y1 = 20.0f * t1;
                    float x2 = -22.0f + 6.0f * (1.0f - t2 * t2);
                    float y2 = 20.0f * t2;
                    drawLocalLine(x1, y1, x2, y2, r, g, b, thick);
                    if (isXorFamily) {
                        drawLocalLine(x1 - 6.0f, y1, x2 - 6.0f, y2, r, g, b, thick);
                    }
                }
                for (int s = 0; s < curveSegs; ++s) {
                    float u1 = s / (float)curveSegs;
                    float u2 = (s + 1) / (float)curveSegs;
                    float x1 = -22.0f + 42.0f * u1;
                    float y1 = 20.0f * (1.0f - u1 * u1);
                    float x2 = -22.0f + 42.0f * u2;
                    float y2 = 20.0f * (1.0f - u2 * u2);
                    drawLocalLine(x1, -y1, x2, -y2, r, g, b, thick);
                    drawLocalLine(x1,  y1, x2,  y2, r, g, b, thick);
                }
            }

            if (hasBubble) {
                int bSegs = 16;
                float bRad = 4.5f;
                float bCenterX = 23.5f;
                for (int s = 0; s < bSegs; ++s) {
                    float a1 = (s / (float)bSegs) * 2.0f * static_cast<float>(M_PI);
                    float a2 = ((s + 1) / (float)bSegs) * 2.0f * static_cast<float>(M_PI);
                    drawLocalLine(bCenterX + bRad * std::cos(a1), bRad * std::sin(a1),
                                  bCenterX + bRad * std::cos(a2), bRad * std::sin(a2), r, g, b, thick);
                }
            }

            if (isSingleInput) {
                drawLocalCircle(-60.0f, 0.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
                drawLocalCircle( 60.0f, 0.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
            } else {
                drawLocalCircle(-60.0f, -12.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
                drawLocalCircle(-60.0f,  12.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
                drawLocalCircle( 60.0f,   0.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
            }
            continue;
        }
        // --------------------------------------------------------------------
        // I3. LOSSY TRANSMISSION LINE (Coaxial / Microstrip 4-Port Glyph)
        // --------------------------------------------------------------------
        else if (vc.typeStr == "TransmissionLine") {
            if (!vc.isSelected) { r = 0.25f; g = 0.85f; b = 0.95f; } // RF Cyan-Teal

            // Port 1 (Left: P1+ at y=-12, P1- at y=+12) & Port 2 (Right: P2+ at y=-12, P2- at y=+12)
            drawLocalLine(-60.0f, -12.0f, -32.0f, -12.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine(-60.0f,  12.0f, -32.0f,  12.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine( 32.0f, -12.0f,  60.0f, -12.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine( 32.0f,  12.0f,  60.0f,  12.0f, leadR, leadG, leadB, 2.0f);

            // Outer coaxial shield / microstrip top & bottom planes
            drawLocalLine(-32.0f, -16.0f,  32.0f, -16.0f, r, g, b, thick);
            drawLocalLine(-32.0f,  16.0f,  32.0f,  16.0f, r, g, b, thick);

            // Center inner signal conductor bar
            drawLocalLine(-32.0f,   0.0f,  32.0f,   0.0f, 1.0f, 0.78f, 0.25f, 2.2f);

            // Left & Right elliptical coaxial cross-section rings at x = -32 and x = +32
            int ringSegs = 20;
            float rx = 6.5f;
            float ry = 16.0f;
            for (int s = 0; s < ringSegs; ++s) {
                float a1 = (s / (float)ringSegs) * 2.0f * static_cast<float>(M_PI);
                float a2 = ((s + 1) / (float)ringSegs) * 2.0f * static_cast<float>(M_PI);
                // Left port aperture
                drawLocalLine(-32.0f + rx * std::cos(a1), ry * std::sin(a1),
                              -32.0f + rx * std::cos(a2), ry * std::sin(a2), r, g, b, thick);
                // Right port aperture
                drawLocalLine( 32.0f + rx * std::cos(a1), ry * std::sin(a1),
                               32.0f + rx * std::cos(a2), ry * std::sin(a2), r, g, b, thick);
            }

            // Four terminal pin dots (P1+, P1-, P2+, P2-)
            drawLocalCircle(-60.0f, -12.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
            drawLocalCircle(-60.0f,  12.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
            drawLocalCircle( 60.0f, -12.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
            drawLocalCircle( 60.0f,  12.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
            continue;
        }
        // I4. INDEPENDENT CURRENT SOURCE (Circle + Directional Arrow)
        else if (vc.typeStr == "I_Source") {
            if (!vc.isSelected) { r = 0.25f; g = 0.85f; b = 1.0f; }
            drawLocalLine(-60.0f, 0.0f, -22.0f, 0.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine( 22.0f, 0.0f,  60.0f, 0.0f, leadR, leadG, leadB, 2.0f);
            for (int s = 0; s < 24; ++s) {
                float a1 = (s / 24.0f) * 2.0f * static_cast<float>(M_PI);
                float a2 = ((s + 1) / 24.0f) * 2.0f * static_cast<float>(M_PI);
                drawLocalLine(22.0f * std::cos(a1), 22.0f * std::sin(a1),
                              22.0f * std::cos(a2), 22.0f * std::sin(a2), r, g, b, thick);
            }
            drawLocalLine(-13.0f, 0.0f, 13.0f, 0.0f, r, g, b, thick);
            drawLocalLine(  6.0f, -6.0f, 13.0f, 0.0f, r, g, b, thick);
            drawLocalLine(  6.0f,  6.0f, 13.0f, 0.0f, r, g, b, thick);
        }
        // I5. VOLTAGE-CONTROLLED SWITCH (4-Terminal SPST Switch + Control Sense)
        else if (vc.typeStr == "Switch") {
            if (!vc.isSelected) { r = 1.0f; g = 0.65f; b = 0.25f; }
            drawLocalLine(-60.0f, -12.0f, -18.0f, -12.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine( 18.0f, -12.0f,  60.0f, -12.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine(-60.0f,  12.0f, -14.0f,  12.0f, leadR, leadG, leadB, 1.8f);
            drawLocalLine( 14.0f,  12.0f,  60.0f,  12.0f, leadR, leadG, leadB, 1.8f);
            drawLocalLine(-18.0f, -12.0f,  14.0f, -22.0f, r, g, b, thick + 0.4f);
            drawLocalCircle(-18.0f, -12.0f, 3.0f, r, g, b, 10);
            drawLocalCircle( 18.0f, -12.0f, 3.0f, r, g, b, 10);
            drawLocalLine(  0.0f,  -4.0f,   0.0f,  12.0f, 0.4f, 0.85f, 1.0f, 1.5f);
            drawLocalCircle(-60.0f, -12.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
            drawLocalCircle(-60.0f,  12.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
            drawLocalCircle( 60.0f, -12.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
            drawLocalCircle( 60.0f,  12.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
            continue;
        }
        // I6. IDEAL TRANSFORMER (Dual Coupled Coils + Magnetic Core Bars)
        else if (vc.typeStr == "Transformer") {
            if (!vc.isSelected) { r = 0.95f; g = 0.78f; b = 0.30f; }
            drawLocalLine(-60.0f, -12.0f, -14.0f, -12.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine(-60.0f,  12.0f, -14.0f,  12.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine( 14.0f, -12.0f,  60.0f, -12.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine( 14.0f,  12.0f,  60.0f,  12.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine( -3.0f, -18.0f,  -3.0f,  18.0f, 0.7f, 0.8f, 0.95f, 2.0f);
            drawLocalLine(  3.0f, -18.0f,   3.0f,  18.0f, 0.7f, 0.8f, 0.95f, 2.0f);
            for (int c = 0; c < 3; ++c) {
                float yc = -8.0f + c * 8.0f;
                for (int s = 0; s < 8; ++s) {
                    float a1 = -0.5f * static_cast<float>(M_PI) + (s / 8.0f) * static_cast<float>(M_PI);
                    float a2 = -0.5f * static_cast<float>(M_PI) + ((s + 1) / 8.0f) * static_cast<float>(M_PI);
                    drawLocalLine(-14.0f + 6.0f * std::cos(a1), yc + 4.0f * std::sin(a1),
                                  -14.0f + 6.0f * std::cos(a2), yc + 4.0f * std::sin(a2), r, g, b, thick);
                    drawLocalLine( 14.0f - 6.0f * std::cos(a1), yc + 4.0f * std::sin(a1),
                                   14.0f - 6.0f * std::cos(a2), yc + 4.0f * std::sin(a2), r, g, b, thick);
                }
            }
            drawLocalCircle(-60.0f, -12.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
            drawLocalCircle(-60.0f,  12.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
            drawLocalCircle( 60.0f, -12.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
            drawLocalCircle( 60.0f,  12.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
            continue;
        }
        // I7. PIEZOELECTRIC CRYSTAL / FBAR RESONATOR
        else if (vc.typeStr == "Crystal") {
            if (!vc.isSelected) { r = 0.65f; g = 0.85f; b = 1.0f; }
            drawLocalLine(-60.0f, 0.0f, -14.0f, 0.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine( 14.0f, 0.0f,  60.0f, 0.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine(-14.0f, -15.0f, -14.0f, 15.0f, r, g, b, thick);
            drawLocalLine( 14.0f, -15.0f,  14.0f, 15.0f, r, g, b, thick);
            drawLocalLine( -8.0f, -18.0f,   8.0f, -18.0f, 0.3f, 0.95f, 0.85f, thick);
            drawLocalLine(  8.0f, -18.0f,   8.0f,  18.0f, 0.3f, 0.95f, 0.85f, thick);
            drawLocalLine(  8.0f,  18.0f,  -8.0f,  18.0f, 0.3f, 0.95f, 0.85f, thick);
            drawLocalLine( -8.0f,  18.0f,  -8.0f, -18.0f, 0.3f, 0.95f, 0.85f, thick);
        }
        // I8. ELECTRO-OPTIC MODULATOR (MZM Dual-Arm Interferometer)
        else if (vc.typeStr == "EOM") {
            if (!vc.isSelected) { r = 0.95f; g = 0.45f; b = 0.95f; }
            drawLocalLine(-60.0f, -12.0f, -26.0f, -12.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine(-60.0f,  12.0f, -26.0f,  12.0f, 0.35f, 0.95f, 1.0f, 2.0f);
            drawLocalLine( 26.0f,  12.0f,  60.0f,  12.0f, 0.35f, 0.95f, 1.0f, 2.0f);
            drawLocalLine(-26.0f,  12.0f, -14.0f,   2.0f, r, g, b, thick);
            drawLocalLine(-14.0f,   2.0f,  14.0f,   2.0f, r, g, b, thick);
            drawLocalLine( 14.0f,   2.0f,  26.0f,  12.0f, r, g, b, thick);
            drawLocalLine(-26.0f,  12.0f, -14.0f,  20.0f, r, g, b, thick);
            drawLocalLine(-14.0f,  20.0f,  14.0f,  20.0f, r, g, b, thick);
            drawLocalLine( 14.0f,  20.0f,  26.0f,  12.0f, r, g, b, thick);
            drawLocalCircle(-60.0f, -12.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
            drawLocalCircle(-60.0f,  12.0f, 3.8f, 0.3f, 0.95f, 1.0f, 12);
            drawLocalCircle( 60.0f, -12.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
            drawLocalCircle( 60.0f,  12.0f, 3.8f, 0.3f, 0.95f, 1.0f, 12);
            continue;
        }
        // I9. PHOTODIODE (Diode + Incoming Photon Arrows)
        else if (vc.typeStr == "Photodiode") {
            if (!vc.isSelected) { r = 0.35f; g = 0.95f; b = 0.85f; }
            drawLocalLine(-60.0f,   0.0f, -24.0f,   0.0f, 0.35f, 0.95f, 1.0f, 2.0f);
            drawLocalLine( 25.0f, -24.0f,  25.0f, -12.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine( 25.0f,  12.0f,  25.0f,  24.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine( 12.0f, -12.0f,  38.0f, -12.0f, r, g, b, thick);
            drawLocalLine( 12.0f, -12.0f,  25.0f,  12.0f, r, g, b, thick);
            drawLocalLine( 38.0f, -12.0f,  25.0f,  12.0f, r, g, b, thick);
            drawLocalLine( 12.0f,  12.0f,  38.0f,  12.0f, r, g, b, thick + 0.5f);
            drawLocalLine(-18.0f,  -5.0f,  -4.0f,  -2.0f, 1.0f, 0.85f, 0.25f, 1.8f);
            drawLocalLine(-18.0f,   5.0f,  -4.0f,   8.0f, 1.0f, 0.85f, 0.25f, 1.8f);
            drawLocalCircle(-60.0f,   0.0f, 3.8f, 0.35f, 0.95f, 1.0f, 12);
            drawLocalCircle( 25.0f, -24.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
            drawLocalCircle( 25.0f,  24.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
            continue;
        }
        // I10. NONLINEAR RF PLASMA SHEATH CHAMBER (Parallel Electrodes + Glow Wave)
        else if (vc.typeStr == "PlasmaSheath") {
            if (!vc.isSelected) { r = 0.85f; g = 0.35f; b = 1.0f; } // Ionized Violet-Magenta
            drawLocalLine(-60.0f, 0.0f, -22.0f, 0.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine( 22.0f, 0.0f,  60.0f, 0.0f, leadR, leadG, leadB, 2.0f);

            // Chamber enclosure & RF chuck / showerhead electrodes
            drawLocalLine(-22.0f, -16.0f, -22.0f, 16.0f, r, g, b, thick + 0.6f);
            drawLocalLine( 22.0f, -16.0f,  22.0f, 16.0f, r, g, b, thick + 0.6f);
            drawLocalLine(-22.0f, -16.0f,  22.0f, -16.0f, 0.45f, 0.55f, 0.75f, 1.5f);
            drawLocalLine(-22.0f,  16.0f,  22.0f,  16.0f, 0.45f, 0.55f, 0.75f, 1.5f);

            // Ionized plasma glow wave between sheaths
            for (int s = 0; s < 16; ++s) {
                float t1 = s / 16.0f;
                float t2 = (s + 1) / 16.0f;
                float y1 = -12.0f + 24.0f * t1;
                float y2 = -12.0f + 24.0f * t2;
                float x1 = 6.0f * std::sin(t1 * 4.0f * static_cast<float>(M_PI));
                float x2 = 6.0f * std::sin(t2 * 4.0f * static_cast<float>(M_PI));
                drawLocalLine(x1, y1, x2, y2, 0.35f, 0.90f, 1.0f, 2.0f);
            }
        }
        // --------------------------------------------------------------------
        // J. DEFAULT / LOGIC GATE / GENERIC PRIMITIVE BLOCK
        // --------------------------------------------------------------------
        else {
            drawLocalLine(-60.0f,   0.0f, -32.0f,   0.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine( 32.0f,   0.0f,  60.0f,   0.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine(-32.0f, -16.0f,  32.0f, -16.0f, r, g, b, thick);
            drawLocalLine( 32.0f, -16.0f,  32.0f,  16.0f, r, g, b, thick);
            drawLocalLine( 32.0f,  16.0f, -32.0f,  16.0f, r, g, b, thick);
            drawLocalLine(-32.0f,  16.0f, -32.0f, -16.0f, r, g, b, thick);
        }

        // 3. Terminal Pin Dots (2-pin vs 3-pin devices)
        if (isThreeTerminal) {
            drawLocalCircle(-60.0f,   0.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12); // Gate / Base
            drawLocalCircle( 25.0f, -24.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12); // Drain / Collector
            drawLocalCircle( 25.0f,  24.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12); // Source / Emitter
        } else {
            drawLocalCircle(-60.0f, 0.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
            drawLocalCircle( 60.0f, 0.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
        }
    }
   
    // ========================================================================
    // 3.5. MANHATTAN ORTHOGONAL NET WIRING (ORIENTATION-AWARE)
    // ========================================================================
    struct OrientedPin {
        float x, y;
        float outX, outY; // Arah keluar pin menjauhi badan komponen
    };
    std::map<std::string, std::vector<OrientedPin>> netPinsMap;

    for (const auto& pair : visualComponents) {
        const auto& vc = pair.second;
        float cx = vc.posX + blockW * 0.5f;
        float cy = vc.posY + blockH * 0.5f;
        std::vector<PinWorldPos> worldPins = getComponentWorldPins(vc, blockW, blockH);

        for (size_t i = 0; i < vc.connectedNodes.size() && i < worldPins.size(); ++i) {
            std::string netName = vc.connectedNodes[i];
            std::string lowerNet = netName;
            std::transform(lowerNet.begin(), lowerNet.end(), lowerNet.begin(),
                           [](unsigned char c) { return static_cast<char>(std::tolower(c)); });

            if (lowerNet == "0" || lowerNet == "gnd" || lowerNet == "ground") continue;

            float dx = worldPins[i].x - cx;
            float dy = worldPins[i].y - cy;
            float outX = 0.0f, outY = 0.0f;
            if (std::abs(dx) >= std::abs(dy)) {
                outX = (dx >= 0.0f) ? 1.0f : -1.0f;
            } else {
                outY = (dy >= 0.0f) ? 1.0f : -1.0f;
            }

            netPinsMap[netName].push_back({ worldPins[i].x, worldPins[i].y, outX, outY });
        }
    }

    float wireR = 0.25f, wireG = 0.85f, wireB = 0.45f; // PCB green trace color
    float wireThickness = 2.0f;

    for (const auto& netPair : netPinsMap) {
        const auto& pins = netPair.second;
        if (pins.size() < 2) continue;

        // Urutkan pin berdasarkan jarak terdekat (Nearest-Neighbor) agar kabel tidak saling silang
        std::vector<OrientedPin> ordered;
        std::vector<bool> visited(pins.size(), false);
        ordered.reserve(pins.size());

        // Mulai dari pin paling kiri-atas
        size_t startIdx = 0;
        for (size_t i = 1; i < pins.size(); ++i) {
            if (pins[i].x < pins[startIdx].x - 1.0f ||
               (std::abs(pins[i].x - pins[startIdx].x) <= 1.0f && pins[i].y < pins[startIdx].y)) {
                startIdx = i;
            }
        }
        ordered.push_back(pins[startIdx]);
        visited[startIdx] = true;

        while (ordered.size() < pins.size()) {
            const auto& curr = ordered.back();
            size_t bestIdx = 0;
            float bestDist = FLT_MAX;
            for (size_t i = 0; i < pins.size(); ++i) {
                if (visited[i]) continue;
                float dist = std::abs(pins[i].x - curr.x) + std::abs(pins[i].y - curr.y);
                if (dist < bestDist) {
                    bestDist = dist;
                    bestIdx = i;
                }
            }
            visited[bestIdx] = true;
            ordered.push_back(pins[bestIdx]);
        }

        for (size_t i = 0; i < ordered.size() - 1; ++i) {
            const auto& p1 = ordered[i];
            const auto& p2 = ordered[i + 1];

            // Stub kecil (16px) keluar lurus dari ujung pin agar tidak memotong badan komponen
            float stubLen = 16.0f;
            float sx1 = p1.x + p1.outX * stubLen;
            float sy1 = p1.y + p1.outY * stubLen;
            float sx2 = p2.x + p2.outX * stubLen;
            float sy2 = p2.y + p2.outY * stubLen;

            appendLineGL(vertices, p1.x, p1.y, sx1, sy1, wireR, wireG, wireB, wireThickness);
            appendLineGL(vertices, p2.x, p2.y, sx2, sy2, wireR, wireG, wireB, wireThickness);

            float spanX = std::abs(sx2 - sx1);
            float spanY = std::abs(sy2 - sy1);

            if (spanX >= spanY) {
                // Rute Z-Horizontal
                float midX = (sx1 + sx2) * 0.5f;
                appendLineGL(vertices, sx1, sy1, midX, sy1, wireR, wireG, wireB, wireThickness);
                appendLineGL(vertices, midX, sy1, midX, sy2, wireR, wireG, wireB, wireThickness);
                appendLineGL(vertices, midX, sy2, sx2, sy2, wireR, wireG, wireB, wireThickness);
            } else {
                // Rute Z-Vertikal (rapi untuk komponen yang diputar 90 / 270 derajat)
                float midY = (sy1 + sy2) * 0.5f;
                appendLineGL(vertices, sx1, sy1, sx1, midY, wireR, wireG, wireB, wireThickness);
                appendLineGL(vertices, sx1, midY, sx2, midY, wireR, wireG, wireB, wireThickness);
                appendLineGL(vertices, sx2, midY, sx2, sy2, wireR, wireG, wireB, wireThickness);
            }

            // Titik solder persimpangan jika 3+ pin terhubung ke net yang sama
            if (ordered.size() > 2 && i > 0) {
                appendCircleGL(vertices, p1.x, p1.y, 4.2f, wireR, wireG, wireB, 12);
            }
        }
    }


    if (vertices.empty()) return;

    // 4. Upload to GPU & Render Batch
    glBindVertexArray(globalVAO);
    glBindBuffer(GL_ARRAY_BUFFER, globalVBO);
    glBufferData(GL_ARRAY_BUFFER, vertices.size() * sizeof(Vertex2D), vertices.data(), GL_DYNAMIC_DRAW);

    glVertexAttribPointer(0, 2, GL_FLOAT, GL_FALSE, sizeof(Vertex2D), (void*)0);
    glEnableVertexAttribArray(0);
    glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, sizeof(Vertex2D), (void*)(2 * sizeof(float)));
    glEnableVertexAttribArray(1);

    glDrawArrays(GL_TRIANGLES, 0, static_cast<GLsizei>(vertices.size()));
    glBindVertexArray(0);
}

// ============================================================================
// TOPOLOGY PROBE HELPER
// ============================================================================
static void discoverGenericProbeNodes(Netlist* netlistPtr, const std::string& selectedCompName, NetNode& detectedInputNode, NetNode& detectedOutputNode) {
    detectedInputNode = NetNode{0}; detectedOutputNode = NetNode{0};
    if (!netlistPtr) return;
    NetNode fallbackDcNode{0};
    netlistPtr->inspectComponents([&detectedInputNode, &fallbackDcNode](Component& comp, MnaIndex extraIdx) {
        (void)extraIdx;
        if (!detectedInputNode.isGround()) return;
        ComponentType cType = comp.getType();
        if (cType == ComponentType::VOLTAGE_SOURCE || cType == ComponentType::AC_SOURCE_DEVICE || cType == ComponentType::CURRENT_SOURCE) {
            NetNode termNode{0};
            for (const NetNode& n : comp.getNodes()) {
                if (!n.isGround()) { termNode = n; break; }
            }
            if (termNode.isGround()) return;

            if (const auto* vSrc = dynamic_cast<const VoltageSource*>(&comp)) {
                SourceType sType = vSrc->getSourceType();
                bool isDynamicWave = (sType != SourceType::DC && sType != SourceType::AC);
                if (vSrc->getAcMagnitude() > 0.0 || vSrc->isPulse || isDynamicWave) {
                    detectedInputNode = termNode;
                    return;
                }
            }

            if (fallbackDcNode.isGround()) {
                fallbackDcNode = termNode;
            }
        }
    });
    if (detectedInputNode.isGround()) {
        detectedInputNode = fallbackDcNode;
    }

    int totalNodes = netlistPtr->getNumNodes();
    if (detectedInputNode.isGround() && totalNodes >= 1) detectedInputNode = NetNode{1};
    if (!selectedCompName.empty()) {
        netlistPtr->inspectComponents([&](Component& comp, MnaIndex extraIdx) {
            (void)extraIdx; if (comp.getName() == selectedCompName) {
                for (const NetNode& n : comp.getNodes()) { if (!n.isGround() && n != detectedInputNode) { detectedOutputNode = n; break; } }
            }
        });
    }
    if (detectedOutputNode.isGround()) {
        for (int i = 1; i <= totalNodes; ++i) {
            NetNode candidate{i}; std::string label = netlistPtr->getNodeName(candidate);
            std::transform(label.begin(), label.end(), label.begin(), [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
            if (label == "OUT" || label == "VOUT" || label == "OUTPUT" || label == "LOAD" || label == "Y") { detectedOutputNode = candidate; break; }
        }
    }
    if (detectedOutputNode.isGround()) {
        for (int i = totalNodes; i >= 1; --i) { NetNode candidate{i}; if (candidate != detectedInputNode) { detectedOutputNode = candidate; break; } }
        if (detectedOutputNode.isGround()) detectedOutputNode = detectedInputNode;
    }
}
// ============================================================================
// REGENERATE SPICE TEXT & BACKEND SYNCHRONIZATION
// ============================================================================
static std::string resolveTargetStimulusSource(
    const std::map<std::string, VisualComponent>& visualComponents,
    const std::string& selectedCompName) {
    auto selIt = visualComponents.find(selectedCompName);
    if (selIt != visualComponents.end() && selIt->second.typeStr == "V_Source") {
        return selIt->first;
    }
    if (visualComponents.find("V1") != visualComponents.end() &&
        visualComponents.at("V1").typeStr == "V_Source") {
        return "V1";
    }
    for (const auto& pair : visualComponents) {
        if (pair.second.typeStr == "V_Source") {
            return pair.first;
        }
    }
    return "";
}

void FreyaLabVisualizer::regenerateNetlistTextFromVisuals() {
    // 1. Ekstrak dan simpan kembali baris direktif (.PARAM, .MODEL, .TRAN, dll.) dari buffer lama
    std::vector<std::string> preservedDirectives;
    if (!rawNetlistBuffer.empty()) {
        std::istringstream oldStream(rawNetlistBuffer);
        std::string line;
        bool inDirectiveContinuation = false;

        while (std::getline(oldStream, line)) {
            size_t first = line.find_first_not_of(" \t\r\n");
            if (first == std::string::npos) continue;

            if (line[first] == '.') {
                preservedDirectives.push_back(line);
                inDirectiveContinuation = true;
            } else if (line[first] == '+' && inDirectiveContinuation) {
                preservedDirectives.push_back(line);
            } else {
                inDirectiveContinuation = false;
            }
        }
    }

    // 2. Bangun ulang daftar komponen dari kanvas visual
    std::string targetStimulusSource = resolveTargetStimulusSource(visualComponents, selectedCompName);
    std::stringstream ss;
    for (const auto& pair : visualComponents) {
        const auto& vc = pair.second;
        ss << vc.name;
        for (const auto& node : vc.connectedNodes) {
            std::string lowerNode = node;
            std::transform(lowerNode.begin(), lowerNode.end(), lowerNode.begin(),
                           [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
            if (lowerNode == "gnd" || lowerNode == "ground" || lowerNode == "0") ss << " 0";
            else ss << " " << node;
        }
        if (vc.typeStr == "V_Source" && vc.name == targetStimulusSource) {
            if (activeStimulus == StimulusType::DC_SINGLE) {
                ss << " DC " << stimDcVolt;
            } else if (activeStimulus == StimulusType::AC_SINUSOID) {
                float safeAcMag = (stimAcMag > 0.0f) ? stimAcMag : 1.0f;
                ss << " AC " << safeAcMag << " " << stimAcPhase;
            } else if (activeStimulus == StimulusType::PULSE_SQUARE) {
                float edgeTime = std::max(10e-9f, (stimPulseWidth * 1e-6f) * 0.02f);
                ss << " PULSE(" << stimPulseLow << " " << stimPulseHigh << " 0 "
                   << edgeTime << " " << edgeTime << " "
                   << (stimPulseWidth * 1e-6f) << " " << (stimPulsePeriod * 1e-6f) << ")";
            } else if (activeStimulus == StimulusType::SIN_WAVE) {
                ss << " SIN(" << stimSinOffset << " " << stimSinAmp << " " << stimSinFreqHz << " 0 0 0)";
            } else if (activeStimulus == StimulusType::EXP_WAVE) {
                float tau1S = std::max(1e-9f, stimExpTau1Us * 1e-6f);
                float tau2S = std::max(1e-9f, stimExpTau2Us * 1e-6f);
                ss << " EXP(" << stimExpV1 << " " << stimExpV2 << " 0 "
                   << tau1S << " " << (tau1S * 2.5f) << " " << tau2S << ")";
            } else if (activeStimulus == StimulusType::SFFM_WAVE) {
                ss << " SFFM(" << stimSinOffset << " " << stimSinAmp << " "
                   << stimCarrierHz << " " << stimModIndex << " " << stimModHz << ")";
            } else if (activeStimulus == StimulusType::AM_WAVE) {
                ss << " AM(" << stimSinAmp << " 1.0 " << stimModHz << " " << stimCarrierHz << " 0)";
            } else if (activeStimulus == StimulusType::PWL_WAVE) {
                ss << " PWL(" << stimPwlSpec << ")";
            }
        } else if (vc.typeStr == "V_Source") {
            ss << " DC " << vc.scalarValue;
        } else if (vc.typeStr == "Resistor" || vc.typeStr == "Capacitor" || vc.typeStr == "Inductor") {
            ss << " " << std::scientific << vc.scalarValue;
        } else if (vc.typeStr == "Diode") {
            ss << " DDEFAULT";
        } else if (vc.typeStr == "MOSFET") {
            ss << " nmos";
        } else if (vc.typeStr == "FinFET") {
            ss << " FINFET VTH0=" << vc.scalarValue;
        } else if (vc.typeStr == "RibbonFET") {
            ss << " NRIBBON VTH0=" << vc.scalarValue;
        } else if (vc.typeStr == "GAAFET") {
            ss << " NGAA VTH0=" << vc.scalarValue;
        } else if (vc.typeStr == "MoS2") {
            ss << " NMOS2 VTH0=" << vc.scalarValue;
        } else if (vc.typeStr == "CNTFET") {
            ss << " NCNTFET VTH0=" << vc.scalarValue;
        } else if (vc.typeStr == "NCFET") {
            ss << " NNCFET VTH0=" << vc.scalarValue;
        } else if (vc.typeStr == "MRAM") {
            ss << " MRAM";
        } else if (vc.typeStr == "ReRAM") {
            ss << " RERAM";
        } else if (vc.typeStr == "FeFET") {
            ss << " FEFET VTH0=" << vc.scalarValue;
        } else if (vc.typeStr == "Memristor") {
            ss << " MEMRISTOR";
        } else if (vc.typeStr == "BJT") {
            ss << " npn";
        } else if (vc.typeStr == "TransmissionLine") {
            // Preserve characteristic impedance Z0 = sqrt(L/C) when regenerating default parameters
            ss << " R=10.0 L=250n G=0 C=100p LEN=0.1";
        } else if (vc.typeStr == "I_Source") {
            ss << " DC " << vc.scalarValue;
        } else if (vc.typeStr == "Switch") {
            ss << " SWDEFAULT";
        } else if (vc.typeStr == "Transformer") {
            ss << " N=" << (vc.scalarValue > 1e-6 ? vc.scalarValue : 1.0);
        } else if (vc.typeStr == "Crystal") {
            ss << " FS=" << (vc.scalarValue > 1.0 ? vc.scalarValue : 10e6) << " Q=10000 KEFF2=0.002 C0=2p";
        } else if (vc.typeStr == "EOM") {
            ss << " VPI=" << (vc.scalarValue > 0.05 ? vc.scalarValue : 2.5) << " IL=2.0 ER=20 CJ=0.2p";
        } else if (vc.typeStr == "Photodiode") {
            ss << " RESP=" << (vc.scalarValue > 1e-3 ? vc.scalarValue : 0.85) << " IDARK=10n CJ=0.1p";
        } else if (vc.typeStr == "PlasmaSheath") {
            ss << " C0=" << (vc.scalarValue > 1e-15 ? vc.scalarValue : 45e-12) << " R=12 VREF=15 ISAT=0.08 TE=3.0";
        } else if (vc.typeStr == "NOT" || vc.typeStr == "AND" || vc.typeStr == "NAND" ||
                   vc.typeStr == "OR"  || vc.typeStr == "NOR" || vc.typeStr == "XOR"  || vc.typeStr == "XNOR") {
            ss << " " << vc.typeStr;
        }
        ss << "\n";
    }

    // 3. Gabungkan kembali direktif SPICE di bagian bawah netlist
    if (!preservedDirectives.empty()) {
        ss << "\n";
        for (const auto& dirLine : preservedDirectives) {
            ss << dirLine << "\n";
        }
    }

    rawNetlistBuffer = ss.str();
}

void FreyaLabVisualizer::synchronizeVisualsFromNetlist(bool reparseFromBuffer) {
    if (!netlistPtr) return;

    auto populateVisualsFrom = [this, reparseFromBuffer](Netlist& sourceNetlist) {
        std::map<std::string, VisualComponent> retainedLayouts = visualComponents;
        visualComponents.clear();
        int indexOffset = 0;

        sourceNetlist.inspectComponents([this, &sourceNetlist, &indexOffset, &retainedLayouts](Component& comp, MnaIndex extraIdx) {
            (void)extraIdx;
            VisualComponent vc;
            vc.name = comp.getName();
            vc.scalarValue = comp.getValue();

            if (dynamic_cast<freyalab::PiezoelectricResonator*>(&comp)) {
                vc.typeStr = "Crystal";
            } else if (dynamic_cast<freyalab::ElectroOpticModulator*>(&comp)) {
                vc.typeStr = "EOM";
            } else if (dynamic_cast<freyalab::PhotodiodeComponent*>(&comp)) {
                vc.typeStr = "Photodiode";
            } else if (dynamic_cast<freyalab::PlasmaSheathComponent*>(&comp)) {
                vc.typeStr = "PlasmaSheath";
            } else if (auto* gateComp = dynamic_cast<BehaviorLogicGateComponent*>(&comp)) {
                switch (gateComp->getGateType()) {
                    case GateType::NOT:  vc.typeStr = "NOT";       break;
                    case GateType::AND:  vc.typeStr = "AND";       break;
                    case GateType::NAND: vc.typeStr = "NAND";      break;
                    case GateType::OR:   vc.typeStr = "OR";        break;
                    case GateType::NOR:  vc.typeStr = "NOR";       break;
                    case GateType::XOR:  vc.typeStr = "XOR";       break;
                    case GateType::XNOR: vc.typeStr = "XNOR";      break;
                    default:             vc.typeStr = "LogicGate"; break;
                }
            } else {
                switch (comp.getType()) {
                    case ComponentType::RESISTOR:                  vc.typeStr = "Resistor";         break;
                    case ComponentType::VOLTAGE_SOURCE:            vc.typeStr = "V_Source";         break;
                    case ComponentType::CURRENT_SOURCE:            vc.typeStr = "I_Source";         break;
                    case ComponentType::VOLTAGE_CONTROLLED_SWITCH: vc.typeStr = "Switch";           break;
                    case ComponentType::IDEAL_TRANSFORMER:         vc.typeStr = "Transformer";      break;
                    case ComponentType::CAPACITOR:                 vc.typeStr = "Capacitor";        break;
                    case ComponentType::INDUCTOR:                  vc.typeStr = "Inductor";         break;
                    case ComponentType::DIODE:                     vc.typeStr = "Diode";            break;
                    case ComponentType::MOSFET:                    vc.typeStr = "MOSFET";           break;
                    case ComponentType::FINFET:                    vc.typeStr = "FinFET";           break;
                    case ComponentType::RIBBONFET:                 vc.typeStr = "RibbonFET";        break;
                    case ComponentType::GAA_FET:                   vc.typeStr = "GAAFET";           break;
                    case ComponentType::MOS2_FET:                  vc.typeStr = "MoS2";             break;
                    case ComponentType::CNTFET:                    vc.typeStr = "CNTFET";           break;
                    case ComponentType::NCFET:                     vc.typeStr = "NCFET";            break;
                    case ComponentType::MRAM_CELL:                 vc.typeStr = "MRAM";             break;
                    case ComponentType::RERAM_CELL:                vc.typeStr = "ReRAM";            break;
                    case ComponentType::FEFET_CELL:                vc.typeStr = "FeFET";            break;
                    case ComponentType::MEMRISTOR_CELL:            vc.typeStr = "Memristor";        break;
                    case ComponentType::BJT:                       vc.typeStr = "BJT";              break;
                    case ComponentType::TRANSMISSION_LINE:         vc.typeStr = "TransmissionLine"; break;
                    case ComponentType::DIGITAL_IC:                vc.typeStr = "LogicGate";        break;
                    default:                                       vc.typeStr = "Primitive";        break;
                }
            }

            for (const NetNode& node : comp.getNodes()) {
                if (node.isGround()) {
                    vc.connectedNodes.push_back("GND");
                } else {
                    std::string nodeLabel = sourceNetlist.getNodeName(node);
                    if (nodeLabel.rfind("Node_", 0) == 0) {
                        nodeLabel = nodeLabel.substr(5);
                    }
                    vc.connectedNodes.push_back(nodeLabel);
                }
            }

            auto it = retainedLayouts.find(vc.name);
            if (it != retainedLayouts.end()) {
                vc.posX = it->second.posX;
                vc.posY = it->second.posY;
                vc.rotationAngle = it->second.rotationAngle;
                vc.isSelected = it->second.isSelected;
            } else {
                vc.posX = 80.0f + (indexOffset % 3) * 200.0f;
                vc.posY = 60.0f + (indexOffset / 3) * 140.0f;
                vc.rotationAngle = 0.0f;
                vc.isSelected = false;
            }
            visualComponents[vc.name] = vc;
            indexOffset++;
        });

        // Sync left-panel stimulus sliders & active analysis mode from the target VoltageSource
        std::string targetSrcName = resolveTargetStimulusSource(visualComponents, selectedCompName);
        if (!targetSrcName.empty()) {
            sourceNetlist.inspectComponents([this, &targetSrcName, reparseFromBuffer](Component& comp, MnaIndex) {
                if (comp.getName() != targetSrcName) return;
                if (const auto* vSrc = dynamic_cast<const VoltageSource*>(&comp)) {
                    stimDcVolt = static_cast<float>(vSrc->getValue());
                    SourceType sType = vSrc->getSourceType();
                    if (sType == SourceType::PULSE || vSrc->isPulse) {
                        activeStimulus     = StimulusType::PULSE_SQUARE;
                        analysisTypeActive = 1;
                        stimPulseLow       = static_cast<float>(vSrc->getPulseV1());
                        stimPulseHigh      = static_cast<float>(vSrc->getPulseV2());
                        stimPulseWidth     = static_cast<float>(vSrc->getPulsePw() * 1e6);
                        stimPulsePeriod    = static_cast<float>(vSrc->getPulsePer() * 1e6);
                    } else if (sType == SourceType::SIN) {
                        activeStimulus     = StimulusType::SIN_WAVE;
                        analysisTypeActive = 1;
                        const auto& sp     = vSrc->getSinParameters();
                        stimSinOffset      = static_cast<float>(sp.vo);
                        stimSinAmp         = static_cast<float>(sp.va);
                        stimSinFreqHz      = static_cast<float>(sp.freq);
                    } else if (sType == SourceType::EXP) {
                        activeStimulus     = StimulusType::EXP_WAVE;
                        analysisTypeActive = 1;
                        const auto& ep     = vSrc->getExpParameters();
                        stimExpV1          = static_cast<float>(ep.v1);
                        stimExpV2          = static_cast<float>(ep.v2);
                        stimExpTau1Us      = static_cast<float>(ep.tau1 * 1e6);
                        stimExpTau2Us      = static_cast<float>(ep.tau2 * 1e6);
                    } else if (sType == SourceType::SFFM) {
                        activeStimulus     = StimulusType::SFFM_WAVE;
                        analysisTypeActive = 1;
                        const auto& fp     = vSrc->getSffmParameters();
                        stimSinOffset      = static_cast<float>(fp.vo);
                        stimSinAmp         = static_cast<float>(fp.va);
                        stimCarrierHz      = static_cast<float>(fp.fc);
                        stimModIndex       = static_cast<float>(fp.mdi);
                        stimModHz          = static_cast<float>(fp.fs);
                    } else if (sType == SourceType::AM) {
                        activeStimulus     = StimulusType::AM_WAVE;
                        analysisTypeActive = 1;
                        const auto& ap     = vSrc->getAmParameters();
                        stimSinAmp         = static_cast<float>(ap.sa);
                        stimModHz          = static_cast<float>(ap.fm);
                        stimCarrierHz      = static_cast<float>(ap.fc);
                    } else if (sType == SourceType::PWL) {
                        activeStimulus     = StimulusType::PWL_WAVE;
                        analysisTypeActive = 1;
                    } else if (sType == SourceType::AC) {
                        activeStimulus     = StimulusType::AC_SINUSOID;
                        analysisTypeActive = 2;
                        if (vSrc->getAcMagnitude() > 0.0) {
                            stimAcMag = static_cast<float>(vSrc->getAcMagnitude());
                        }
                        stimAcPhase = static_cast<float>(vSrc->getAcPhase());
                    } else {
                        activeStimulus     = StimulusType::DC_SINGLE;
                        analysisTypeActive = 0;
                    }
                }
            });
        }
        freyalab::Pcb3DViewer::markDirty();
    };

    if (!reparseFromBuffer) {
        populateVisualsFrom(*netlistPtr);
        g_netlistParseSuccess = true;
        g_parserErrorMessage = "";
        return;
    }

    if (rawNetlistBuffer.empty() && netlistPtr->getTotalSystemSize() > 0) {
        netlistPtr->buildSparsityPattern();
        populateVisualsFrom(*netlistPtr);
        regenerateNetlistTextFromVisuals();
        g_netlistParseSuccess = true;
        g_parserErrorMessage = "";
        return;
    }

    std::ofstream tmpFile("tmp_gui_netlist.ckt");
    if (!tmpFile.is_open()) {
        g_netlistParseSuccess = false;
        g_parserErrorMessage = "Failed to open temporary netlist file stream.";
        return;
    }
    tmpFile << rawNetlistBuffer;
    tmpFile.close();

    try {
        FileParser freshParser;
        netlistPtr->clear();
        freshParser.parseNetlistFile("tmp_gui_netlist.ckt", *netlistPtr);
        netlistPtr->buildSparsityPattern();
        populateVisualsFrom(*netlistPtr);

        g_netlistParseSuccess = true;
        g_parserErrorMessage = "";
    } catch (const std::exception& e) {
        g_netlistParseSuccess = false;
        g_parserErrorMessage = e.what();
    }
}

// ============================================================================
// CORE ACCURATE TRANSIENT AND PHASOR MATHEMATICAL SIMULATION DISPATCHER
// ============================================================================
void FreyaLabVisualizer::executeActiveSimulation() {
    plotTimeSteps.clear();
    plotInputWaveform.clear();
    plotOutputWaveform.clear();
    plotFrequencies.clear();
    plotBodeMagnitudeDb.clear();
    plotNyquistReal.clear();
    plotNyquistImag.clear();
    
    if (!netlistPtr) return;
    int systemSize = netlistPtr->getTotalSystemSize();
    if (systemSize <= 0) return;

    // Solve DC Operating Point via DCCircuit and record actual NR convergence telemetry
    try {
        DCCircuit dcOpSolver(*netlistPtr);
        g_dcConverged    = dcOpSolver.solveMna();
        g_dcNrIterations = netlistPtr->getLastNrIterations();
        g_dcResidualNorm = netlistPtr->getLastResidualNorm();
	g_dcOperatingState = netlistPtr->getCurrentState();
    } catch (...) {
        g_dcConverged    = false;
        g_dcNrIterations = 0;
        g_dcResidualNorm = 0.0;
	g_dcOperatingState.clear();
    }

    NetNode inputNode{0};
    NetNode outputNode{0};
    discoverGenericProbeNodes(netlistPtr, selectedCompName, inputNode, outputNode);

    // Reset & compute baseline DC power (scaled by 2.0 so Tab 9's rmsP = plotActivePowerP * 0.5 equals exact DC P)
    plotActivePowerP   = 0.0;
    plotReactivePowerQ = 0.0;
    plotApparentPowerS = 0.0;
    plotPowerFactor    = 1.0;

    std::string targetSrcName = resolveTargetStimulusSource(visualComponents, selectedCompName);
    if (g_dcConverged && !targetSrcName.empty() && !g_dcOperatingState.empty()) {
        netlistPtr->inspectComponents([&](Component& comp, MnaIndex extraIdx) {
            if (comp.getName() == targetSrcName && extraIdx.isValid() &&
                static_cast<size_t>(extraIdx.idx) < g_dcOperatingState.size()) {
                double vDc = comp.getValue();
                double iDc = -g_dcOperatingState[extraIdx.idx];
                double pDc = vDc * iDc;
                plotActivePowerP   = 2.0 * pDc;
                plotReactivePowerQ = 0.0;
                plotApparentPowerS = 2.0 * std::abs(pDc);
                plotPowerFactor    = 1.0;
            }
        });
    }

    // --- MODE 0: PURE DC STEADY-STATE WAVEFORM & LOGIC PROBE UPDATE ---
    if (analysisTypeActive == 0) {
        if (g_dcConverged && !g_dcOperatingState.empty()) {
            double vInDc  = getSafeVoltage(g_dcOperatingState, inputNode);
            double vOutDc = getSafeVoltage(g_dcOperatingState, outputNode);
            int numDcSamples = 50;
            double spanUs = 20.0;
            for (int k = 0; k <= numDcSamples; ++k) {
                plotTimeSteps.push_back((spanUs * k) / numDcSamples);
                plotInputWaveform.push_back(vInDc);
                plotOutputWaveform.push_back(vOutDc);
            }
        }
    }
    // --- MODE 1: ADAPTIVE PULSE TRANSIENT SIMULATION (TR-BDF2) ---
    else if (analysisTypeActive == 1) {
        try {
            PulseCircuit pulseAnalyzer(*netlistPtr);
            if (pulseAnalyzer.isPulseCircuit()) {
                // Cari MNA extra row index dari sumber tegangan target untuk membaca arus sesaat I_src(t)
                MnaIndex targetSrcExtraIdx{};
                if (!targetSrcName.empty()) {
                    netlistPtr->inspectComponents([&](Component& comp, MnaIndex extraIdx) {
                        if (comp.getName() == targetSrcName && extraIdx.isValid()) {
                            targetSrcExtraIdx = extraIdx;
                        }
                    });
                }
                double transientEnergyJ = 0.0;
                double transientSpanSec = 0.0;

                PulseSimulationOptions pulseOptions;
                double periodSec = std::max(1e-7, static_cast<double>(stimPulsePeriod) * 1e-6);
                if (activeStimulus == StimulusType::SIN_WAVE && stimSinFreqHz > 0.0f) {
                    periodSec = 1.0 / static_cast<double>(stimSinFreqHz);
                } else if ((activeStimulus == StimulusType::SFFM_WAVE || activeStimulus == StimulusType::AM_WAVE) && stimModHz > 0.0f) {
                    periodSec = 1.0 / static_cast<double>(stimModHz);
                } else if (activeStimulus == StimulusType::EXP_WAVE) {
                    periodSec = std::max(1e-8, static_cast<double>(stimExpTau1Us + stimExpTau2Us) * 1e-6);
                }

                pulseOptions.startTime = 0.0;
                pulseOptions.stopTime  = 3.0 * periodSec;
                pulseOptions.initialDt = periodSec / 200.0;
                pulseOptions.minDt     = 1e-16;
                pulseOptions.maxDt     = periodSec / 20.0;
                pulseOptions.relTol    = 1e-3;
                pulseOptions.absTol    = 1e-6;
                pulseOptions.maxIterations = 80;
                
                netlistPtr->buildSparsityPattern();
                double t = pulseOptions.startTime;
                double dt = pulseOptions.initialDt;
                const double gamma = 2.0 - std::sqrt(2.0);
                
                MnaMatrixContext ctx = netlistPtr->makeMatrixContext(t, 0.0, 0);
                ctx.historicStepV = &netlistPtr->getStateV();
                ctx.midpointStepV = &netlistPtr->getStateV();
                ctx.currentIterV  = &netlistPtr->getStateV();

                if (netlistPtr->runNewtonRaphson(ctx, 100, pulseOptions.relTol, pulseOptions.absTol)) {
                    netlistPtr->getHistoricV() = netlistPtr->getStateV();
                    netlistPtr->getMidpointV() = netlistPtr->getStateV();
                    ctx.currentIterV  = &netlistPtr->getStateV();
                    ctx.historicStepV = &netlistPtr->getHistoricV();
                    ctx.midpointStepV = &netlistPtr->getMidpointV();
                    
                    netlistPtr->commitComponentHistories(ctx);
                    
                    while (t < pulseOptions.stopTime) {
                        if (t + dt > pulseOptions.stopTime) dt = pulseOptions.stopTime - t;
                        
                        std::vector<double> backupState = netlistPtr->getStateV();
                        netlistPtr->saveAllComponentCheckpoints();

                        // PHASE 1 (TR Midpoint)
                        ctx.time = t + gamma * dt; ctx.dt = dt; ctx.orderStep = 1;
                        ctx.historicStepV = &netlistPtr->getHistoricV();
                        ctx.midpointStepV = nullptr;
                        ctx.currentIterV  = &netlistPtr->getStateV();
                        if (!netlistPtr->runNewtonRaphson(ctx, pulseOptions.maxIterations, pulseOptions.relTol, pulseOptions.absTol)) {
                            if (dt <= pulseOptions.minDt * 1.01) {
                                // Fallback: try once with relaxed tolerance at floor timestep before aborting
                                if (!netlistPtr->runNewtonRaphson(ctx, 150, pulseOptions.relTol * 10.0, pulseOptions.absTol * 10.0)) {
                                    std::cerr << "[GUI Solver Warning] TR midpoint stalled at t = " << (t * 1e6) << " us. Stopping sweep gracefully.\n";
                                    break;
                                }
                            } else {
                                dt = std::max(dt * 0.5, pulseOptions.minDt);
                                netlistPtr->getStateV() = backupState;
                                netlistPtr->restoreAllComponentCheckpoints();
                                continue;
                            }
                        }

                        // Record converged TR midpoint state (n + gamma) into component history
                        netlistPtr->getMidpointV() = netlistPtr->getStateV();
                        ctx.currentIterV = &netlistPtr->getMidpointV();
                        netlistPtr->commitComponentHistories(ctx);

                        // PHASE 2 (BDF2 Composite Step)
                        ctx.time = t + dt; ctx.dt = dt; ctx.orderStep = 2;
                        ctx.midpointStepV = &netlistPtr->getMidpointV();
                        ctx.historicStepV = &netlistPtr->getHistoricV();
                        ctx.currentIterV  = &netlistPtr->getStateV();
                        if (!netlistPtr->runNewtonRaphson(ctx, pulseOptions.maxIterations, pulseOptions.relTol, pulseOptions.absTol)) {
                            if (dt <= pulseOptions.minDt * 1.01) {
                                if (!netlistPtr->runNewtonRaphson(ctx, 150, pulseOptions.relTol * 10.0, pulseOptions.absTol * 10.0)) {
                                    std::cerr << "[GUI Solver Warning] BDF2 step stalled at t = " << (t * 1e6) << " us. Stopping sweep gracefully.\n";
                                    break;
                                }
                            } else {
                                dt = std::max(dt * 0.5, pulseOptions.minDt);
                                netlistPtr->getStateV() = backupState;
                                netlistPtr->restoreAllComponentCheckpoints();
                                continue;
                            }
                        }

                        double error = netlistPtr->estimateLocalTruncationError(dt, gamma, pulseOptions.relTol, pulseOptions.absTol);
                        if (error > 1.0 && dt > pulseOptions.minDt) {
                            dt = std::max(dt * 0.5, pulseOptions.minDt);
                            netlistPtr->getStateV() = backupState;
                            netlistPtr->restoreAllComponentCheckpoints();
                            continue;
                        }
                        
                        const auto& state = netlistPtr->getCurrentState();
                        double vInStep  = getSafeVoltage(state, inputNode);
                        double vOutStep = getSafeVoltage(state, outputNode);
                        plotTimeSteps.push_back((t + dt) * 1e6);
                        plotInputWaveform.push_back(vInStep);
                        plotOutputWaveform.push_back(vOutStep);

                        // Akumulasi energi sesaat E = integral( V_in(t) * I_src(t) dt ) untuk Tab 9 (P-Q-S)
                        if (targetSrcExtraIdx.isValid() &&
                            static_cast<size_t>(targetSrcExtraIdx.idx) < state.size()) {
                            double iSrcStep = -state[targetSrcExtraIdx.idx];
                            transientEnergyJ += (vInStep * iSrcStep) * dt;
                            transientSpanSec += dt;
                        }
                        
                        t += dt;
                        ctx.time = t; ctx.dt = dt; ctx.orderStep = 2;
                        ctx.currentIterV = &netlistPtr->getStateV();
                        netlistPtr->commitComponentHistories(ctx);
                        netlistPtr->getHistoricV() = netlistPtr->getStateV();           

                        if (error < 0.5) {
                            double factor = 0.9 * std::pow(1.0 / (error + 1e-6), 1.0 / 3.0);
                            dt = std::min(dt * std::max(0.1, std::min(factor, 2.0)), pulseOptions.maxDt);
                        }
                    }
                    if (transientSpanSec > 1e-18) {
                        double pAvg = transientEnergyJ / transientSpanSec;
                        plotActivePowerP   = 2.0 * pAvg; // Tab 9 menghitung rmsP = plotActivePowerP * 0.5
                        plotReactivePowerQ = 0.0;
                        plotApparentPowerS = std::abs(plotActivePowerP);
                        plotPowerFactor    = 1.0;
                    }
                }
            }
        } 
        catch (const std::exception& e) {
            std::cerr << "[GUI Solver Error] Pulse execution failure: " << e.what() << std::endl;
        }
    }
        // --- MODE 2: PHASOR DOMAIN COMPLEX FREQUENCY RESPONSE (BODE SWEEP) ---
    else if (analysisTypeActive == 2) {

        CsrMatrixComplex A_complex, L_complex, U_complex;
        std::vector<int> P_complex;
        A_complex.initializeFromPattern(netlistPtr->getGMatrix());

        bool useKlu = netlistPtr->isUsingKluBackend();
        if (!useKlu) {
            L_complex.initializeFromPattern(netlistPtr->getGMatrix());
            U_complex.initializeFromPattern(netlistPtr->getGMatrix());
            P_complex.resize(systemSize, 0);
        }

        std::vector<std::complex<double>> B_complex(systemSize, std::complex<double>(0.0, 0.0));
        const std::vector<double>& dcState = netlistPtr->getCurrentState();

        double startFreq = 10.0; double stopFreq = 100e6; int pointsCount = 100;
        double logStart = std::log10(startFreq); double logStop = std::log10(stopFreq);
        double logStep = (pointsCount > 1) ? (logStop - logStart) / (pointsCount - 1) : 0.0;

        MnaIndex outMna = MnaIndex::fromNetNode(outputNode);
        MnaIndex inMna  = MnaIndex::fromNetNode(inputNode);
        int outMnaIdx = outMna.isValid() ? outMna.idx : -1;
        int inMnaIdx  = inMna.isValid()  ? inMna.idx  : -1;

        MnaIndex sourceExtraRowIdx{};
        netlistPtr->inspectComponents([&sourceExtraRowIdx](Component& comp, MnaIndex extraIdx) {
            if (comp.getType() == ComponentType::VOLTAGE_SOURCE) {
                if (const auto* vSrc = dynamic_cast<const VoltageSource*>(&comp)) {
                    if (vSrc->getAcMagnitude() > 0.0) {
                        sourceExtraRowIdx = extraIdx;
                    } else if (!sourceExtraRowIdx.isValid()) {
                        sourceExtraRowIdx = extraIdx;
                    }
                }
            }
        });

        const double activeTempC = netlistPtr->getTemperatureCelsius();

        // 1. Frequency Sweep for Bode & Nyquist (10 Hz to 100 MHz)
        for (int i = 0; i < pointsCount; ++i) {
            double freq = std::pow(10.0, logStart + i * logStep);
            double omega = 2.0 * M_PI * freq;
            A_complex.zero();
            std::fill(B_complex.begin(), B_complex.end(), std::complex<double>(0.0, 0.0));

            netlistPtr->inspectComponents([&A_complex, &B_complex, omega, &dcState, activeTempC](Component& comp, MnaIndex extraIdx) {
                (void)extraIdx; comp.stampAC(A_complex, B_complex, omega, dcState, activeTempC);
            });

            for (int r = 0; r < systemSize; ++r) {
                A_complex.addValue(r, r, std::complex<double>(1e-20, 0.0));
            }

            try {
                std::vector<std::complex<double>> X_complex;
                bool solved = false;

                if (useKlu) {
                    if (KluSolver::factorizeNumericComplex(A_complex, netlistPtr->getKluCache())) {
                        X_complex = KluSolver::solveNumericComplex(netlistPtr->getKluCache(), B_complex);
                        solved = true;
                    }
                } else {
                    P_complex.assign(systemSize, 0);
                    if (CircuitMath::luFactorizeComplex(A_complex, L_complex, U_complex, P_complex)) {
                        X_complex = CircuitMath::luSolveComplex(L_complex, U_complex, P_complex, B_complex);
                        solved = true;
                    }
                }

                if (solved && X_complex.size() == static_cast<size_t>(systemSize)) {
                    std::complex<double> vOut_phasor(0.0, 0.0);
                    std::complex<double> vIn_phasor(1.0, 0.0);

                    if (outMnaIdx >= 0 && static_cast<size_t>(outMnaIdx) < X_complex.size()) vOut_phasor = X_complex[outMnaIdx];
                    if (inMnaIdx >= 0 && static_cast<size_t>(inMnaIdx) < X_complex.size())   vIn_phasor = X_complex[inMnaIdx];

                    if (std::abs(vIn_phasor) < 1e-20) vIn_phasor = std::complex<double>(1e-20, 0.0);
                    std::complex<double> hTransfer = vOut_phasor / vIn_phasor;

                    double magnitude = std::abs(hTransfer);
                    double magnitudeDb = 20.0 * std::log10(std::max(magnitude, 1e-12));

                    plotFrequencies.push_back(std::log10(freq));
                    plotBodeMagnitudeDb.push_back(magnitudeDb);
                    plotNyquistReal.push_back(hTransfer.real());
                    plotNyquistImag.push_back(hTransfer.imag());
                }
            } catch (...) { continue; }
        }

        // 2. Evaluate exact MNA phasors, power, and Tab 2 waveforms at the user-selected AC Test Frequency
        double testFreq = std::max(1.0, static_cast<double>(g_acTestFrequencyHz));
        double testOmega = 2.0 * M_PI * testFreq;

        A_complex.zero();
        std::fill(B_complex.begin(), B_complex.end(), std::complex<double>(0.0, 0.0));

        netlistPtr->inspectComponents([&A_complex, &B_complex, testOmega, &dcState, activeTempC](Component& comp, MnaIndex extraIdx) {
            (void)extraIdx;
            comp.stampAC(A_complex, B_complex, testOmega, dcState, activeTempC);
        });

        for (int r = 0; r < systemSize; ++r) {
            A_complex.addValue(r, r, std::complex<double>(1e-20, 0.0));
        }

        try {
            std::vector<std::complex<double>> X_test;
            bool testSolved = false;

            if (useKlu) {
                if (KluSolver::factorizeNumericComplex(A_complex, netlistPtr->getKluCache())) {
                    X_test = KluSolver::solveNumericComplex(netlistPtr->getKluCache(), B_complex);
                    testSolved = true;
                }
            } else {
                P_complex.assign(systemSize, 0);
                if (CircuitMath::luFactorizeComplex(A_complex, L_complex, U_complex, P_complex)) {
                    X_test = CircuitMath::luSolveComplex(L_complex, U_complex, P_complex, B_complex);
                    testSolved = true;
                }
            }

            if (testSolved && X_test.size() == static_cast<size_t>(systemSize)) {
                g_latestAcNodePhasors = X_test;

                // Update Complex Power (P, Q, S, PF) at g_acTestFrequencyHz
                if (sourceExtraRowIdx.isValid() && static_cast<size_t>(sourceExtraRowIdx.idx) < X_test.size()) {
                    double vMag   = static_cast<double>(stimAcMag);
                    double vPhase = static_cast<double>(stimAcPhase) * M_PI / 180.0;
                    netlistPtr->inspectComponents([&](Component& comp, MnaIndex extraIdx) {
                        if (extraIdx == sourceExtraRowIdx) {
                            if (const auto* vSrc = dynamic_cast<const VoltageSource*>(&comp)) {
                                if (vSrc->getAcMagnitude() > 0.0) {
                                    vMag   = vSrc->getAcMagnitude();
                                    vPhase = vSrc->getAcPhase() * M_PI / 180.0;
                                }
                            }
                        }
                    });
                    std::complex<double> vSourcePhasor(vMag * std::cos(vPhase), vMag * std::sin(vPhase));
                    std::complex<double> iSourcePhasor = -X_test[sourceExtraRowIdx.idx];
                    std::complex<double> complexPowerS = vSourcePhasor * std::conj(iSourcePhasor);

                    plotActivePowerP = complexPowerS.real();
                    plotReactivePowerQ = complexPowerS.imag();
                    plotApparentPowerS = std::abs(complexPowerS);
                    plotPowerFactor = (plotApparentPowerS > 1e-12) ? plotActivePowerP / plotApparentPowerS : 1.0;
                }

                // Populate steady-state AC time-domain waveforms for Tab 2
                double periodSec = 1.0 / testFreq;
                double totalDurationSec = 3.0 * periodSec; // 3 full cycles
                int numTimeSamples = 300;

                std::complex<double> vInPhasor(static_cast<double>(stimAcMag), 0.0);
                std::complex<double> vOutPhasor(0.0, 0.0);

                if (inMnaIdx >= 0 && static_cast<size_t>(inMnaIdx) < X_test.size()) {
                    vInPhasor = X_test[inMnaIdx];
                }
                if (outMnaIdx >= 0 && static_cast<size_t>(outMnaIdx) < X_test.size()) {
                    vOutPhasor = X_test[outMnaIdx];
                }

                double inMag = std::abs(vInPhasor);
                double inPhase = std::arg(vInPhasor);
                double outMag = std::abs(vOutPhasor);
                double outPhase = std::arg(vOutPhasor);

                for (int k = 0; k <= numTimeSamples; ++k) {
                    double tSec = (totalDurationSec * k) / numTimeSamples;
                    double omegaT = 2.0 * M_PI * testFreq * tSec;

                    plotTimeSteps.push_back(tSec * 1e6); // Microseconds (us)
                    plotInputWaveform.push_back(inMag * std::sin(omegaT + inPhase));
                    plotOutputWaveform.push_back(outMag * std::sin(omegaT + outPhase));
                }
            }
        } catch (...) {}
    } // <--- End of "else if (analysisTypeActive == 2)"
} // <--- End of "FreyaLabVisualizer::executeActiveSimulation()"


// ============================================================================
// MAIN REVOLUTIONARY GUI GRAPHICAL INTEGRATION WORKSPACE LOOP
// ============================================================================
void FreyaLabVisualizer::runInterfaceWorkspace() {
    if (!glfwInit()) return;

    int windowWidth = 1440, windowHeight = 900;
    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);
    glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
#ifdef __APPLE__
    glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GL_TRUE);
#endif

    GLFWwindow* window = glfwCreateWindow(windowWidth, windowHeight, "FreyaLab Mixed-Signal Interactive CAD Simulator", nullptr, nullptr);
    if (!window) { glfwTerminate(); return; }
    glfwMakeContextCurrent(window);
    glfwSwapInterval(1);
    gladLoadGLLoader((GLADloadproc)glfwGetProcAddress);

    IMGUI_CHECKVERSION(); ImGui::CreateContext(); ImPlot::CreateContext();
    ImGuiIO& io = ImGui::GetIO(); (void)io;
    io.ConfigFlags |= ImGuiConfigFlags_NavEnableKeyboard;

    ImGui::StyleColorsDark();
    ImGui_ImplGlfw_InitForOpenGL(window, true);
    ImGui_ImplOpenGL3_Init("#version 330 core");

    GLuint shaderProgram = compileShaders();
    GLint projLoc = glGetUniformLocation(shaderProgram, "projection");
    GLuint globalVAO, globalVBO;
    glGenVertexArrays(1, &globalVAO); glGenBuffers(1, &globalVBO);

    if (stimPulseWidth < 0.01f) stimPulseWidth = 10.0f;
    if (stimPulsePeriod < 0.02f) stimPulsePeriod = 20.0f;

    synchronizeVisualsFromNetlist();
    if (g_netlistParseSuccess) executeActiveSimulation();

    // ✅ FIXED (16 KB character buffer):
    static char textBuffer[16384];
    std::memset(textBuffer, 0, sizeof(textBuffer));
    std::strncpy(textBuffer, rawNetlistBuffer.c_str(), std::min(sizeof(textBuffer) - 1, rawNetlistBuffer.length()));

    static bool isDraggingComponent = false;
    static std::string activeDraggedCompKey = "";
    static float dragGrabOffsetWorldX = 0.0f, dragGrabOffsetWorldY = 0.0f;
    static bool isSimulationPaused = false;

    while (!glfwWindowShouldClose(window)) {
        glfwPollEvents();
        ImGui_ImplOpenGL3_NewFrame(); ImGui_ImplGlfw_NewFrame(); ImGui::NewFrame();
        glfwGetFramebufferSize(window, &windowWidth, &windowHeight);

        int schematicWidth = windowWidth - 420;
        int schematicHeight = (int)(windowHeight * 0.55f);
        ImVec2 schematicWindowPos = ImVec2(420.0f, 0.0f);

        float blockW = 120.0f, blockH = 60.0f;
        ImVec2 mousePosGlobal = ImGui::GetMousePos();
        float localMouseX = mousePosGlobal.x - schematicWindowPos.x;
        float localMouseY = mousePosGlobal.y - schematicWindowPos.y;
        float worldGridX = (localMouseX - scrollOffsetX) / zoomLevel;
        float worldGridY = (localMouseY - scrollOffsetY) / zoomLevel;

        if (!io.WantCaptureMouse) {
            zoomLevel += io.MouseWheel * 0.05f;
            if (zoomLevel < 0.2f) zoomLevel = 0.2f;

            if (ImGui::IsMouseDragging(ImGuiMouseButton_Right)) {
                scrollOffsetX += io.MouseDelta.x;
                scrollOffsetY += io.MouseDelta.y;
            }

            if (ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
                bool componentHitFound = false;
                for (auto& pair : visualComponents) {
                    auto& vc = pair.second;
                    float cx = vc.posX + blockW * 0.5f;
                    float cy = vc.posY + blockH * 0.5f;
                    float rad = -vc.rotationAngle * static_cast<float>(M_PI) / 180.0f;
                    float dx = worldGridX - cx;
                    float dy = worldGridY - cy;
                    float localX = dx * std::cos(rad) - dy * std::sin(rad);
                    float localY = dx * std::sin(rad) + dy * std::cos(rad);

                    if (!componentHitFound && std::abs(localX) <= blockW * 0.5f && std::abs(localY) <= blockH * 0.5f) {
                        componentHitFound = true;
                        isDraggingComponent = true;
                        activeDraggedCompKey = pair.first;
                        dragGrabOffsetWorldX = worldGridX - vc.posX;
                        dragGrabOffsetWorldY = worldGridY - vc.posY;
                        vc.isSelected = true;
                        selectedCompName = pair.first;
                    } else {
                        vc.isSelected = false;
                    }
                }
                if (!componentHitFound) {
                    activeDraggedCompKey = "";
                    isDraggingComponent = false;
                }
            }

            if (isDraggingComponent && ImGui::IsMouseDragging(ImGuiMouseButton_Left)) {
                if (!activeDraggedCompKey.empty() && visualComponents.find(activeDraggedCompKey) != visualComponents.end()) {
                    auto& vc = visualComponents[activeDraggedCompKey];
                    float targetWorldX = worldGridX - dragGrabOffsetWorldX;
                    float targetWorldY = worldGridY - dragGrabOffsetWorldY;

                    int rotDeg = static_cast<int>(std::round(vc.rotationAngle)) % 360;
                    if (rotDeg < 0) rotDeg += 360;
                    bool isVertical = (rotDeg == 90 || rotDeg == 270);
                    float effHalfW = isVertical ? (blockH * 0.5f) : (blockW * 0.5f);
                    float effHalfH = isVertical ? (blockW * 0.5f) : (blockH * 0.5f);

                    float minAllowedWorldX = (0.0f - scrollOffsetX) / zoomLevel;
                    float minAllowedWorldY = (0.0f - scrollOffsetY) / zoomLevel;
                    float maxAllowedWorldX = (static_cast<float>(schematicWidth) - scrollOffsetX) / zoomLevel;
                    float maxAllowedWorldY = (static_cast<float>(schematicHeight) - scrollOffsetY) / zoomLevel;

                    float targetCx = std::max(minAllowedWorldX + effHalfW,
                                     std::min(targetWorldX + blockW * 0.5f, maxAllowedWorldX - effHalfW));
                    float targetCy = std::max(minAllowedWorldY + effHalfH,
                                     std::min(targetWorldY + blockH * 0.5f, maxAllowedWorldY - effHalfH));

                    vc.posX = targetCx - blockW * 0.5f;
                    vc.posY = targetCy - blockH * 0.5f;
                }
            }
            if (isDraggingComponent && ImGui::IsMouseReleased(ImGuiMouseButton_Left)) {
                if (!activeDraggedCompKey.empty() && visualComponents.find(activeDraggedCompKey) != visualComponents.end()) {
                    auto& vc = visualComponents[activeDraggedCompKey];

                    // Selaraskan titik pusat komponen ke kelipatan grid 20px agar ujung pin (±60px) tepat di persimpangan grid 40px
                    float cx = std::round((vc.posX + blockW * 0.5f) / 20.0f) * 20.0f;
                    float cy = std::round((vc.posY + blockH * 0.5f) / 20.0f) * 20.0f;
                    vc.posX = cx - blockW * 0.5f;
                    vc.posY = cy - blockH * 0.5f;

                    freyalab::Pcb3DViewer::markDirty();
                }
                isDraggingComponent = false;
                activeDraggedCompKey = "";
            }
        }

        if (!io.WantCaptureKeyboard && !ImGui::IsAnyItemHovered()) {
            if (localMouseX >= 0 && localMouseX <= (float)schematicWidth && localMouseY >= 0 && localMouseY <= (float)schematicHeight) {
                char componentKeyTriggered = '\0';
                std::string namePrefix = ""; std::string defaultClassType = ""; double defaultScalarValue = 0.0;

                if (ImGui::IsKeyPressed(ImGuiKey_R)) {
                    componentKeyTriggered = 'R'; namePrefix = "R"; defaultClassType = "Resistor"; defaultScalarValue = 1000.0;
                } else if (ImGui::IsKeyPressed(ImGuiKey_C)) {
                    componentKeyTriggered = 'C'; namePrefix = "C"; defaultClassType = "Capacitor"; defaultScalarValue = 10e-6;
                } else if (ImGui::IsKeyPressed(ImGuiKey_L)) {
                    componentKeyTriggered = 'L'; namePrefix = "L"; defaultClassType = "Inductor"; defaultScalarValue = 1e-3;
                } else if (ImGui::IsKeyPressed(ImGuiKey_V)) {
                    componentKeyTriggered = 'V'; namePrefix = "V"; defaultClassType = "V_Source"; defaultScalarValue = 5.0;
                }

                if (componentKeyTriggered != '\0') {
                    int uniqueID = 1; 
                    std::string finalName = namePrefix + std::to_string(uniqueID);
                    while (visualComponents.find(finalName) != visualComponents.end()) {
                        uniqueID++; 
                        finalName = namePrefix + std::to_string(uniqueID);
                    }
                    VisualComponent newComponent;
                    newComponent.name = finalName; 
                    newComponent.typeStr = defaultClassType;
                    newComponent.scalarValue = defaultScalarValue; 
                    newComponent.rotationAngle = 0.0f; 
                    newComponent.isSelected = true;

                    for (auto& pair : visualComponents) pair.second.isSelected = false;

                    float targetX = worldGridX - blockW * 0.5f; 
                    float targetY = worldGridY - blockH * 0.5f;
                    newComponent.posX = std::round(targetX / 40.0f) * 40.0f;
                    newComponent.posY = std::round(targetY / 40.0f) * 40.0f;
                    
                    int maxNodeNumericId = 0;
                    for (const auto& pair : visualComponents) {
                        for (const std::string& nodeStr : pair.second.connectedNodes) {
                            try {
                                int nodeVal = std::stoi(nodeStr);
                                if (nodeVal > maxNodeNumericId) maxNodeNumericId = nodeVal;
                            } catch (...) {}
                        }
                    }
                    
                    if (namePrefix == "V") {
                        newComponent.connectedNodes = { std::to_string(maxNodeNumericId + 1), "GND" };
                    } else {
                        newComponent.connectedNodes = { std::to_string(maxNodeNumericId + 1), std::to_string(maxNodeNumericId + 2) };
                    }

                    visualComponents[finalName] = newComponent; 
                    selectedCompName = finalName;

                    regenerateNetlistTextFromVisuals();
                    std::memset(textBuffer, 0, sizeof(textBuffer));
                    std::strncpy(textBuffer, rawNetlistBuffer.c_str(), std::min(sizeof(textBuffer) - 1, rawNetlistBuffer.length()));
                    synchronizeVisualsFromNetlist();
                    if (g_netlistParseSuccess) executeActiveSimulation();
                }

                if (ImGui::IsKeyPressed(ImGuiKey_Tab, false)) {
                    std::string componentToRotate = "";
                    for (const auto& pair : visualComponents) { 
                        if (pair.second.isSelected) { componentToRotate = pair.first; break; } 
                    }
                    if (componentToRotate.empty() && !selectedCompName.empty()) {
                        componentToRotate = selectedCompName;
                    }

                    auto rotIt = visualComponents.find(componentToRotate);
                    if (rotIt != visualComponents.end()) {
                        auto& vc = rotIt->second;
                        vc.rotationAngle = std::fmod(vc.rotationAngle + 90.0f, 360.0f);

                        // Pertahankan titik pusat komponen tetap selaras pada grid 20px
                        float cx = std::round((vc.posX + blockW * 0.5f) / 20.0f) * 20.0f;
                        float cy = std::round((vc.posY + blockH * 0.5f) / 20.0f) * 20.0f;
                        vc.posX = cx - blockW * 0.5f;
                        vc.posY = cy - blockH * 0.5f;

                        freyalab::Pcb3DViewer::markDirty();
                    }
                }

                if (ImGui::IsKeyPressed(ImGuiKey_Delete) || ImGui::IsKeyPressed(ImGuiKey_Backspace)) {
                    std::string componentToDelete = "";
                    for (const auto& pair : visualComponents) { 
                        if (pair.second.isSelected) { componentToDelete = pair.first; break; } 
                    }
                    if (componentToDelete.empty() && !visualComponents.empty()) componentToDelete = selectedCompName;

                    if (!componentToDelete.empty() && visualComponents.find(componentToDelete) != visualComponents.end()) {
                        visualComponents.erase(componentToDelete); 
                        selectedCompName = "";
                        
                        regenerateNetlistTextFromVisuals();
                        std::memset(textBuffer, 0, sizeof(textBuffer));
                        std::strncpy(textBuffer, rawNetlistBuffer.c_str(), std::min(sizeof(textBuffer) - 1, rawNetlistBuffer.length()));
                        synchronizeVisualsFromNetlist();
                        if (g_netlistParseSuccess) executeActiveSimulation();
                    }
                }
            }
        }

        bool paramChanged = false;
        // --- PANEL 1: NETLIST TEXT WORKSPACE EDITOR ---
        ImGui::SetNextWindowPos(ImVec2(0.0f, 0.0f), ImGuiCond_Always);
        ImGui::SetNextWindowSize(ImVec2(420.0f, static_cast<float>(windowHeight)), ImGuiCond_Always);
        ImGui::Begin("FreyaLab Simulation Blueprint Layer", nullptr, ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoResize);

        int totalEqs = netlistPtr ? netlistPtr->getTotalSystemSize() : 0;
        ImGui::Text("MNA Matrix Size: %d equations", totalEqs);
        ImGui::TextColored(ImVec4(0.2f, 0.85f, 0.65f, 1.0f),
                           "Linear Solver: %s",
                           getActiveSolverBackendName());
        ImGui::Separator();

	ImGui::SeparatorText("Live Text Compiler");
        if (ImGui::InputTextMultiline("##editor", textBuffer, sizeof(textBuffer), ImVec2(-1.0f, 320.0f), ImGuiInputTextFlags_AllowTabInput)) {
            rawNetlistBuffer = textBuffer;
            synchronizeVisualsFromNetlist();
            if (!isSimulationPaused && g_netlistParseSuccess) executeActiveSimulation();
        }

        if (!g_netlistParseSuccess) {
            ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(1.0f, 0.4f, 0.4f, 1.0f));
            ImGui::TextWrapped("Syntax Compilation Failure:\n%s", g_parserErrorMessage.c_str());
            ImGui::PopStyleColor();
        } else {
            if (isSimulationPaused) ImGui::TextColored(ImVec4(1.0f, 0.6f, 0.2f, 1.0f), "Engine Paused (Calculations Frozen)");
            else ImGui::TextColored(ImVec4(0.4f, 1.0f, 0.4f, 1.0f), "Netlist Synced Successfully");
        }

        ImGui::SeparatorText("Workspace Mutators");
        if (ImGui::Checkbox("Pause Engine Background Solver", &isSimulationPaused)) {
            if (!isSimulationPaused && g_netlistParseSuccess) executeActiveSimulation();
        }

        ImGui::Spacing();
        ImGui::PushStyleVar(ImGuiStyleVar_FrameRounding, 16.0f); // Rounded pill-shaped button ends

        float halfBtnW = (ImGui::GetContentRegionAvail().x - ImGui::GetStyle().ItemSpacing.x) * 0.5f;

        // --- LOAD NETLIST (.txt / .cir / .sp) ---
        ImGui::PushStyleColor(ImGuiCol_Button,        ImVec4(0.16f, 0.46f, 0.34f, 0.95f));
        ImGui::PushStyleColor(ImGuiCol_ButtonHovered, ImVec4(0.22f, 0.58f, 0.44f, 1.00f));
        ImGui::PushStyleColor(ImGuiCol_ButtonActive,  ImVec4(0.12f, 0.38f, 0.28f, 1.00f));
        if (ImGui::Button("Load Netlist...", ImVec2(halfBtnW, 32.0f))) {
            std::string filePath = openNetlistFileDialogGtk();
            if (!filePath.empty()) {
                std::ifstream inFile(filePath);
                if (inFile.is_open()) {
                    std::stringstream ss;
                    ss << inFile.rdbuf();
                    rawNetlistBuffer = ss.str();

                    std::memset(textBuffer, 0, sizeof(textBuffer));
                    std::strncpy(textBuffer, rawNetlistBuffer.c_str(),
                                 std::min(sizeof(textBuffer) - 1, rawNetlistBuffer.length()));
                    selectedCompName = "";
                    synchronizeVisualsFromNetlist();
                    if (g_netlistParseSuccess) {
                        executeActiveSimulation();
                    }
                } else {
                    g_netlistParseSuccess = false;
                    g_parserErrorMessage = "Unable to open file: " + filePath;
                }
            }
        }
        ImGui::PopStyleColor(3);

        ImGui::SameLine();

        // --- SAVE NETLIST (.cir / .sp / .txt) ---
        ImGui::PushStyleColor(ImGuiCol_Button,        ImVec4(0.26f, 0.38f, 0.56f, 0.95f));
        ImGui::PushStyleColor(ImGuiCol_ButtonHovered, ImVec4(0.34f, 0.48f, 0.70f, 1.00f));
        ImGui::PushStyleColor(ImGuiCol_ButtonActive,  ImVec4(0.20f, 0.30f, 0.46f, 1.00f));
        if (ImGui::Button("Save Netlist...", ImVec2(halfBtnW, 32.0f))) {
            std::string savePath = saveNetlistFileDialogGtk();
            if (!savePath.empty()) {
                std::ofstream outFile(savePath);
                if (outFile.is_open()) {
                    outFile << textBuffer;
                    outFile.close();
                } else {
                    g_netlistParseSuccess = false;
                    g_parserErrorMessage = "Failed to write file: " + savePath;
                }
            }
        }
        ImGui::PopStyleColor(3);

        ImGui::Spacing();
        if (ImGui::Button("Manual Solver Execution Override", ImVec2(-1.0f, 34.0f))) {
            synchronizeVisualsFromNetlist(); 
            if (g_netlistParseSuccess) executeActiveSimulation();
        }

        ImGui::Spacing();
        ImGui::PushStyleColor(ImGuiCol_Button,        ImVec4(0.12f, 0.44f, 0.62f, 0.95f));
        ImGui::PushStyleColor(ImGuiCol_ButtonHovered, ImVec4(0.16f, 0.56f, 0.78f, 1.00f));
        ImGui::PushStyleColor(ImGuiCol_ButtonActive,  ImVec4(0.10f, 0.36f, 0.52f, 1.00f));
        if (ImGui::Button("Load 3D-IC + TSV Demo", ImVec2(-1.0f, 32.0f))) {
            rawNetlistBuffer =
                "* FreyaLab 3D-IC Two-Tier Stacked Die + TSV Demo (Tier 0 Logic -> Tier 1 Cache)\n"
                ".PARAM NFIN_D0=4 NFIN_D1=3 L_GATE=14n VDD=0.85 R_TSV=0.080 C_OX=25f\n"
                ".TEMP 27\n"
                "VDD_PKG Tier0_VDD 0 DC {VDD}\n"
                "VIN_DRV Tier0_IN  0 PULSE(0 {VDD} 1n 50p 50p 2n 4n)\n"
                "\n"
                ".SUBCKT LOGIC_DRIVER VDD_NODE IN OUT\n"
                "M_P1 OUT IN VDD_NODE VDD_NODE PFINFET L={L_GATE} NFIN={NFIN_D0}\n"
                "M_N1 OUT IN 0        0        NFINFET L={L_GATE} NFIN={NFIN_D0}\n"
                ".ENDS\n"
                "\n"
                ".SUBCKT CACHE_RECEIVER VDD_NODE IN OUT\n"
                "M_P2 OUT IN VDD_NODE VDD_NODE PFINFET L={L_GATE} NFIN={NFIN_D1}\n"
                "M_N2 OUT IN 0        0        NFINFET L={L_GATE} NFIN={NFIN_D1}\n"
                "C_LOAD OUT 0 25f\n"
                ".ENDS\n"
                "\n"
                "X_DIE0 Tier0_VDD Tier0_IN  Tier0_OUT LOGIC_DRIVER   TIER=0\n"
                "X_DIE1 Tier1_VDD Tier1_IN  OUT       CACHE_RECEIVER TIER=1\n"
                "\n"
                "TSV_VDD Tier0_VDD Tier1_VDD R={R_TSV*0.5} L=12p C={C_OX*1.5}\n"
                "TSV_SIG Tier0_OUT Tier1_IN  R={R_TSV}     L=18p C={C_OX}\n"
                "\n"
                ".TRAN 20p 12n\n"
                ".MEASURE TRAN tpd_3d_intertier TRIG V(Tier0_IN) VAL={VDD*0.5} RISE=1 TARG V(OUT) VAL={VDD*0.5} RISE=1\n"
                ".MEASURE TRAN vdd_tier1_min    MIN  V(Tier1_VDD) FROM=1n TO=12n\n"
                ".END\n";

            std::memset(textBuffer, 0, sizeof(textBuffer));
            std::strncpy(textBuffer, rawNetlistBuffer.c_str(),
                         std::min(sizeof(textBuffer) - 1, rawNetlistBuffer.length()));
            selectedCompName = "";
            synchronizeVisualsFromNetlist();
            if (g_netlistParseSuccess) {
                executeActiveSimulation();
            }
        }
        ImGui::PopStyleColor(3);
        ImGui::PopStyleVar(); // Restore FrameRounding

        ImGui::SeparatorText("Simulation Options Configuration");

        int lastAnalysisType = analysisTypeActive;
        ImGui::RadioButton("Pure DC Operating Point", &analysisTypeActive, 0);
        ImGui::RadioButton("TR-BDF2 Transient Time-Sweep", &analysisTypeActive, 1);
        ImGui::RadioButton("Small-Signal AC Frequency Bode", &analysisTypeActive, 2);
        
        if (analysisTypeActive != lastAnalysisType) {
            int chosenMode = analysisTypeActive;
            if (chosenMode == 0) {
                activeStimulus = StimulusType::DC_SINGLE;
            } else if (chosenMode == 1) {
                if (activeStimulus == StimulusType::DC_SINGLE || activeStimulus == StimulusType::AC_SINUSOID) {
                    activeStimulus = StimulusType::PULSE_SQUARE;
                }
            } else if (chosenMode == 2) {
                activeStimulus = StimulusType::AC_SINUSOID;
                if (stimAcMag <= 0.0f) stimAcMag = 1.0f;
            }
            StimulusType chosenStimulus = activeStimulus;

            regenerateNetlistTextFromVisuals();
            std::memset(textBuffer, 0, sizeof(textBuffer));
            std::strncpy(textBuffer, rawNetlistBuffer.c_str(), std::min(sizeof(textBuffer) - 1, rawNetlistBuffer.length()));
            synchronizeVisualsFromNetlist(true);

            // Kunci pilihan user agar tidak ditimpa balik oleh parser netlist
            analysisTypeActive = chosenMode;
            activeStimulus     = chosenStimulus;

            if (!isSimulationPaused && g_netlistParseSuccess) executeActiveSimulation();
        }


        ImGui::Spacing();
        ImGui::SeparatorText("Input Stimulus Source Configuration");

        std::string activeTargetSrc = resolveTargetStimulusSource(visualComponents, selectedCompName);
        if (!activeTargetSrc.empty()) {
            ImGui::TextColored(ImVec4(0.35f, 0.85f, 1.0f, 1.0f), "Target Source: %s", activeTargetSrc.c_str());
        } else {
            ImGui::TextColored(ImVec4(1.0f, 0.55f, 0.25f, 1.0f), "Target Source: None (Add a V-Source)");
        }

        const char* stimulusNames[] = {
            "Pure DC Voltage Source",
            "AC Sinusoidal Phasor",
            "Transient Pulse Wave (PULSE)",
            "Transient Sine Wave (SIN)",
            "Piecewise Linear (PWL)",
            "Double Exponential (EXP)",
            "Single-Freq FM (SFFM)",
            "Amplitude Modulated (AM)"
        };

        int currentStimIdx = std::max(0, std::min(7, static_cast<int>(activeStimulus)));
        if (ImGui::BeginCombo("Stimulus Type", stimulusNames[currentStimIdx])) {
            for (int n = 0; n < 8; n++) {
                bool isSelected = (currentStimIdx == n);
                if (ImGui::Selectable(stimulusNames[n], isSelected)) {
                    StimulusType chosenStimulus = static_cast<StimulusType>(n);
                    int chosenMode = 1;
                    if (chosenStimulus == StimulusType::DC_SINGLE) {
                        chosenMode = 0;
                    } else if (chosenStimulus == StimulusType::AC_SINUSOID) {
                        chosenMode = 2;
                        if (stimAcMag <= 0.0f) stimAcMag = 1.0f;
                    }

                    activeStimulus     = chosenStimulus;
                    analysisTypeActive = chosenMode;

                    regenerateNetlistTextFromVisuals();
                    std::memset(textBuffer, 0, sizeof(textBuffer));
                    std::strncpy(textBuffer, rawNetlistBuffer.c_str(), std::min(sizeof(textBuffer) - 1, rawNetlistBuffer.length()));
                    synchronizeVisualsFromNetlist(true);

                    // Kunci pilihan user agar tidak ditimpa balik oleh parser netlist
                    activeStimulus     = chosenStimulus;
                    analysisTypeActive = chosenMode;

                    if (!isSimulationPaused && g_netlistParseSuccess) executeActiveSimulation();
                }
                if (isSelected) ImGui::SetItemDefaultFocus();
            }
            ImGui::EndCombo();
        }

        // 2. Stimulus-specific parameter sliders
        bool sliderReleased = false;
        if (activeStimulus == StimulusType::DC_SINGLE) {
            if (ImGui::DragFloat("DC Voltage (V)", &stimDcVolt, 0.1f, -100.0f, 100.0f, "%.2f V")) paramChanged = true;
            sliderReleased |= ImGui::IsItemDeactivatedAfterEdit();
        } else if (activeStimulus == StimulusType::AC_SINUSOID) {
            if (ImGui::DragFloat("AC Magnitude", &stimAcMag, 0.1f, 0.01f, 100.0f, "%.2f V")) {
                if (stimAcMag < 0.01f) stimAcMag = 0.01f;
                paramChanged = true;
            }
            sliderReleased |= ImGui::IsItemDeactivatedAfterEdit();
            if (ImGui::DragFloat("AC Phase (Deg)", &stimAcPhase, 1.0f, -360.0f, 360.0f, "%.1f deg")) paramChanged = true;
            sliderReleased |= ImGui::IsItemDeactivatedAfterEdit();
        } else if (activeStimulus == StimulusType::PULSE_SQUARE) {
            if (ImGui::DragFloat("V_Low (V)", &stimPulseLow, 0.1f, -100.0f, 100.0f, "%.2f V")) paramChanged = true;
            sliderReleased |= ImGui::IsItemDeactivatedAfterEdit();
            if (ImGui::DragFloat("V_High (V)", &stimPulseHigh, 0.1f, -100.0f, 100.0f, "%.2f V")) paramChanged = true;
            sliderReleased |= ImGui::IsItemDeactivatedAfterEdit();

            float maxAllowedWidth = std::max(0.001f, stimPulsePeriod - 0.001f);
            if (ImGui::DragFloat("Pulse Width (us)", &stimPulseWidth, 0.1f, 0.001f, maxAllowedWidth, "%.3f us")) {
                paramChanged = true;
            }
            sliderReleased |= ImGui::IsItemDeactivatedAfterEdit();

            if (ImGui::DragFloat("Period (us)", &stimPulsePeriod, 0.1f, 0.002f, 2000.0f, "%.3f us")) {
                if (stimPulseWidth >= stimPulsePeriod) stimPulseWidth = std::max(0.001f, stimPulsePeriod * 0.5f);
                paramChanged = true;
            }
            sliderReleased |= ImGui::IsItemDeactivatedAfterEdit();
        } else if (activeStimulus == StimulusType::SIN_WAVE) {
            if (ImGui::DragFloat("DC Offset Vo (V)", &stimSinOffset, 0.05f, -50.0f, 50.0f, "%.2f V")) paramChanged = true;
            sliderReleased |= ImGui::IsItemDeactivatedAfterEdit();
            if (ImGui::DragFloat("Amplitude Va (V)", &stimSinAmp, 0.05f, 0.0f, 50.0f, "%.2f V")) paramChanged = true;
            sliderReleased |= ImGui::IsItemDeactivatedAfterEdit();
            if (ImGui::DragFloat("Frequency (Hz)", &stimSinFreqHz, 500.0f, 1.0f, 1e9f, "%.1f Hz")) paramChanged = true;
            sliderReleased |= ImGui::IsItemDeactivatedAfterEdit();
        } else if (activeStimulus == StimulusType::EXP_WAVE) {
            if (ImGui::DragFloat("Initial V1 (V)", &stimExpV1, 0.05f, -50.0f, 50.0f, "%.2f V")) paramChanged = true;
            sliderReleased |= ImGui::IsItemDeactivatedAfterEdit();
            if (ImGui::DragFloat("Pulsed V2 (V)", &stimExpV2, 0.05f, -50.0f, 50.0f, "%.2f V")) paramChanged = true;
            sliderReleased |= ImGui::IsItemDeactivatedAfterEdit();
            if (ImGui::DragFloat("Rise Tau1 (us)", &stimExpTau1Us, 0.1f, 0.001f, 500.0f, "%.3f us")) paramChanged = true;
            sliderReleased |= ImGui::IsItemDeactivatedAfterEdit();
            if (ImGui::DragFloat("Fall Tau2 (us)", &stimExpTau2Us, 0.1f, 0.001f, 500.0f, "%.3f us")) paramChanged = true;
            sliderReleased |= ImGui::IsItemDeactivatedAfterEdit();
        } else if (activeStimulus == StimulusType::SFFM_WAVE || activeStimulus == StimulusType::AM_WAVE) {
            if (ImGui::DragFloat("Amplitude (V)", &stimSinAmp, 0.05f, 0.0f, 50.0f, "%.2f V")) paramChanged = true;
            sliderReleased |= ImGui::IsItemDeactivatedAfterEdit();
            if (ImGui::DragFloat("Carrier Fc (Hz)", &stimCarrierHz, 1000.0f, 10.0f, 1e9f, "%.0f Hz")) paramChanged = true;
            sliderReleased |= ImGui::IsItemDeactivatedAfterEdit();
            if (ImGui::DragFloat("Mod Freq Fm (Hz)", &stimModHz, 500.0f, 1.0f, 1e8f, "%.0f Hz")) paramChanged = true;
            sliderReleased |= ImGui::IsItemDeactivatedAfterEdit();
            if (activeStimulus == StimulusType::SFFM_WAVE) {
                if (ImGui::DragFloat("Mod Index (MDI)", &stimModIndex, 0.1f, 0.0f, 20.0f, "%.2f")) paramChanged = true;
                sliderReleased |= ImGui::IsItemDeactivatedAfterEdit();
            }
        } else if (activeStimulus == StimulusType::PWL_WAVE) {
            static char pwlBuf[512] = "";
            static std::string lastSyncedPwl;
            if (lastSyncedPwl != stimPwlSpec) {
                std::strncpy(pwlBuf, stimPwlSpec.c_str(), sizeof(pwlBuf) - 1);
                pwlBuf[sizeof(pwlBuf) - 1] = '\0';
                lastSyncedPwl = stimPwlSpec;
            }
            if (ImGui::InputText("PWL (t v ...)", pwlBuf, sizeof(pwlBuf))) {
                stimPwlSpec = pwlBuf;
                lastSyncedPwl = stimPwlSpec;
                paramChanged = true;
            }
            sliderReleased |= ImGui::IsItemDeactivatedAfterEdit();
        }

        static double lastSimTriggerTime = 0.0;
        if (paramChanged || sliderReleased) {
            StimulusType lockedStimulus = activeStimulus;
            int lockedAnalysisMode      = analysisTypeActive;

            regenerateNetlistTextFromVisuals();
            std::memset(textBuffer, 0, sizeof(textBuffer));
            std::strncpy(textBuffer, rawNetlistBuffer.c_str(), std::min(sizeof(textBuffer) - 1, rawNetlistBuffer.length()));

            double now = glfwGetTime();
            if (sliderReleased || (now - lastSimTriggerTime) > 0.12) {
                lastSimTriggerTime = now;
                synchronizeVisualsFromNetlist();

                // Kunci pilihan user agar tidak ditimpa balik oleh parser netlist
                activeStimulus     = lockedStimulus;
                analysisTypeActive = lockedAnalysisMode;

                if (!isSimulationPaused && g_netlistParseSuccess) executeActiveSimulation();
            }
        }

        // Bottom-left 3D PCB Viewer launcher button
        float remainingY = ImGui::GetContentRegionAvail().y;
        if (remainingY > 44.0f) {
            ImGui::SetCursorPosY(ImGui::GetCursorPosY() + remainingY - 38.0f);
        }
        ImGui::PushStyleVar(ImGuiStyleVar_FrameRounding, 16.0f);
        ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0.14f, 0.48f, 0.28f, 1.0f));
        ImGui::PushStyleColor(ImGuiCol_ButtonHovered, ImVec4(0.18f, 0.62f, 0.36f, 1.0f));
        if (ImGui::Button("View 3D Circuit Board (OpenGL Window)", ImVec2(-1.0f, 34.0f))) {
            freyalab::Pcb3DViewer::openOrFocus(visualComponents, g_dcOperatingState);
        }
        ImGui::PopStyleColor(2);
        ImGui::PopStyleVar();


        ImGui::End();

        // --- PANEL 4: TRANSPARENT GRAPHICAL TEXT HUD LAYER ---
        ImGui::SetNextWindowPos(ImVec2(420.0f, 0.0f), ImGuiCond_Always);
        ImGui::SetNextWindowSize(ImVec2(static_cast<float>(schematicWidth), static_cast<float>(schematicHeight)), ImGuiCond_Always);
        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0.0f, 0.0f));
        ImGui::Begin("OverlayCanvasLabelHUD", nullptr, ImGuiWindowFlags_NoBackground | ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoInputs);

        // 1. Component Name and Scalar Value Labels (Rotation-Aware)
        for (const auto& pair : visualComponents) {
            const auto& vc = pair.second;
            float cx = ((vc.posX + blockW * 0.5f) * zoomLevel) + scrollOffsetX;
            float cy = ((vc.posY + blockH * 0.5f) * zoomLevel) + scrollOffsetY;

            int rotDeg = static_cast<int>(std::round(vc.rotationAngle)) % 360;
            if (rotDeg < 0) rotDeg += 360;
            bool isVertical = (rotDeg == 90 || rotDeg == 270);

            bool hasScalarLabel = (
                vc.typeStr == "Resistor" || vc.typeStr == "Capacitor" ||
                vc.typeStr == "Inductor" || vc.typeStr == "V_Source"
            );

            ImVec2 nameSize = ImGui::CalcTextSize(vc.name.c_str());
            char valBuf[32] = "";
            ImVec2 valSize(0.0f, 0.0f);
            if (hasScalarLabel) {
                std::snprintf(valBuf, sizeof(valBuf), "%.2e", vc.scalarValue);
                valSize = ImGui::CalcTextSize(valBuf);
            }

            if (isVertical) {
                float rightOffsetX = cx + (blockH * 0.5f + 8.0f) * zoomLevel;
                ImGui::SetCursorPos(ImVec2(rightOffsetX, cy - nameSize.y - 2.0f));
                ImGui::TextColored(ImVec4(1.0f, 1.0f, 1.0f, 1.0f), "%s", vc.name.c_str());
                if (hasScalarLabel) {
                    ImGui::SetCursorPos(ImVec2(rightOffsetX, cy + 2.0f));
                    ImGui::TextColored(ImVec4(0.75f, 0.75f, 0.75f, 1.0f), "%s", valBuf);
                }
            } else {
                ImGui::SetCursorPos(ImVec2(cx - nameSize.x * 0.5f, cy - (blockH * 0.5f) * zoomLevel - nameSize.y - 4.0f));
                ImGui::TextColored(ImVec4(1.0f, 1.0f, 1.0f, 1.0f), "%s", vc.name.c_str());
                if (hasScalarLabel) {
                    ImGui::SetCursorPos(ImVec2(cx - valSize.x * 0.5f, cy + (blockH * 0.5f) * zoomLevel + 4.0f));
                    ImGui::TextColored(ImVec4(0.75f, 0.75f, 0.75f, 1.0f), "%s", valBuf);
                }
            }
        }

        // 2. Pin / Node Labels (N:1, GND, etc.)
        std::map<std::string, std::vector<std::pair<float, float>>> rotatedNodePositions;
        for (const auto& pair : visualComponents) {
            const auto& vc = pair.second;
            std::vector<PinWorldPos> worldPins = getComponentWorldPins(vc, blockW, blockH);

            for (size_t i = 0; i < vc.connectedNodes.size() && i < worldPins.size(); ++i) {
                rotatedNodePositions[vc.connectedNodes[i]].push_back({
                    (worldPins[i].x * zoomLevel) + scrollOffsetX,
                    (worldPins[i].y * zoomLevel) + scrollOffsetY
                });
            }
        }

        for (const auto& nodePair : rotatedNodePositions) {
            const std::string& nodeName = nodePair.first;
            std::string lowerNodeName = nodeName;
            std::transform(lowerNodeName.begin(), lowerNodeName.end(), lowerNodeName.begin(),
                           [](unsigned char c) { return static_cast<char>(std::tolower(c)); });

            for (const auto& pt : nodePair.second) {
                // Fine-tune pin label offset relative to the green pin dot
                ImGui::SetCursorPos(ImVec2(pt.first + 6.0f * zoomLevel, pt.second - 16.0f * zoomLevel));
                if (lowerNodeName == "0" || lowerNodeName == "gnd" || lowerNodeName == "ground") {
                    ImGui::TextColored(ImVec4(0.3f, 1.0f, 0.3f, 0.85f), "GND");
                } else {
                    ImGui::TextColored(ImVec4(0.4f, 0.8f, 1.0f, 0.85f), "N:%s", nodeName.c_str());
                }
            }
        }
        ImGui::End(); 
        ImGui::PopStyleVar();

        // --- PANEL 4B: SCHEMATIC VIEWPORT PAN D-PAD & ZOOM CONTROLS ---
        float dpadWidth = 108.0f;
        float dpadHeight = 144.0f;
        ImGui::SetNextWindowPos(ImVec2(static_cast<float>(windowWidth) - dpadWidth - 15.0f, 15.0f), ImGuiCond_Always);
        ImGui::SetNextWindowSize(ImVec2(dpadWidth, dpadHeight), ImGuiCond_Always);
        ImGui::SetNextWindowBgAlpha(0.65f);
        ImGui::Begin("##SchematicPanDpad", nullptr,
                     ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoResize |
                     ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoScrollbar |
                     ImGuiWindowFlags_NoSavedSettings);

        float panSpeed = 25.0f;
        float btnSize = 28.0f;
        ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(4.0f, 4.0f));
        ImGui::PushButtonRepeat(true); // Hold-to-pan and hold-to-zoom

        // Row 1: UP Button (Centered)
        ImGui::SetCursorPosX((dpadWidth - btnSize) * 0.5f);
        if (ImGui::ArrowButton("##pan_up", ImGuiDir_Up)) {
            scrollOffsetY += panSpeed;
        }

        // Row 2: LEFT, RESET, RIGHT Buttons
        ImGui::SetCursorPosX((dpadWidth - (btnSize * 3.0f + 8.0f)) * 0.5f);
        if (ImGui::ArrowButton("##pan_left", ImGuiDir_Left)) {
            scrollOffsetX += panSpeed;
        }
        ImGui::SameLine();
        if (ImGui::Button("R", ImVec2(btnSize, btnSize))) {
            scrollOffsetX = 0.0f;
            scrollOffsetY = 0.0f;
            zoomLevel = 1.0f;
        }
        if (ImGui::IsItemHovered()) {
            ImGui::SetTooltip("Reset View & Zoom");
        }
        ImGui::SameLine();
        if (ImGui::ArrowButton("##pan_right", ImGuiDir_Right)) {
            scrollOffsetX -= panSpeed;
        }

        // Row 3: DOWN Button (Centered)
        ImGui::SetCursorPosX((dpadWidth - btnSize) * 0.5f);
        if (ImGui::ArrowButton("##pan_down", ImGuiDir_Down)) {
            scrollOffsetY -= panSpeed;
        }

        // Helper lambda to zoom around the center of the schematic viewport
        auto applyViewportCenteredZoom = [&](float zoomDelta) {
            float oldZoom = zoomLevel;
            float newZoom = std::max(0.2f, std::min(zoomLevel + zoomDelta, 5.0f));
            if (std::abs(newZoom - oldZoom) > 1e-5f) {
                float viewCenterX = static_cast<float>(schematicWidth) * 0.5f;
                float viewCenterY = static_cast<float>(schematicHeight) * 0.5f;
                scrollOffsetX = viewCenterX - ((viewCenterX - scrollOffsetX) / oldZoom) * newZoom;
                scrollOffsetY = viewCenterY - ((viewCenterY - scrollOffsetY) / oldZoom) * newZoom;
                zoomLevel = newZoom;
            }
        };

        // Row 4: ZOOM OUT (-) and ZOOM IN (+) Buttons
        float zoomBtnWidth = (btnSize * 3.0f + 4.0f) * 0.5f;
        ImGui::SetCursorPosX((dpadWidth - (zoomBtnWidth * 2.0f + 4.0f)) * 0.5f);
        if (ImGui::Button("-", ImVec2(zoomBtnWidth, btnSize))) {
            applyViewportCenteredZoom(-0.08f);
        }
        if (ImGui::IsItemHovered()) {
            ImGui::SetTooltip("Zoom Out (%.0f%%)", zoomLevel * 100.0f);
        }
        ImGui::SameLine();
        if (ImGui::Button("+", ImVec2(zoomBtnWidth, btnSize))) {
            applyViewportCenteredZoom(+0.08f);
        }
        if (ImGui::IsItemHovered()) {
            ImGui::SetTooltip("Zoom In (%.0f%%)", zoomLevel * 100.0f);
        }

        ImGui::PopButtonRepeat();
        ImGui::PopStyleVar();
        ImGui::End();
	
	// --- PANEL 5: SCHEMATIC INSPECTOR AND COMPONENT MUTATOR ---
        ImGui::SetNextWindowPos(ImVec2(435.0f, 25.0f), ImGuiCond_FirstUseEver);
        ImGui::SetNextWindowSize(ImVec2(340.0f, 180.0f), ImGuiCond_FirstUseEver);
        ImGui::Begin("Schematic Component Inspector");
        
        if (visualComponents.empty()) {
            ImGui::Text("No active elements map loaded.");
        } else {
            if (selectedCompName.empty() || visualComponents.find(selectedCompName) == visualComponents.end()) {
                selectedCompName = visualComponents.begin()->first;
            }
            if (ImGui::BeginCombo("Select Target", selectedCompName.c_str())) {
                for (const auto& pair : visualComponents) {
                    if (ImGui::Selectable(pair.first.c_str(), selectedCompName == pair.first)) {
                        selectedCompName = pair.first;
                        for (auto& p : visualComponents) p.second.isSelected = (p.first == selectedCompName);
                    }
                }
                ImGui::EndCombo();
            }
            auto& activeComp = visualComponents[selectedCompName];
            float valTemp = static_cast<float>(activeComp.scalarValue);
            if (ImGui::InputFloat("Param Value", &valTemp, 0.1f, 1.0f, "%.3e")) {
                StimulusType lockedStimulus = activeStimulus;
                int lockedAnalysisMode      = analysisTypeActive;

                activeComp.scalarValue = valTemp;
                if (activeComp.typeStr == "V_Source" &&
                    activeComp.name == resolveTargetStimulusSource(visualComponents, selectedCompName) &&
                    activeStimulus == StimulusType::DC_SINGLE) {
                    stimDcVolt = valTemp;
                }

                regenerateNetlistTextFromVisuals();
                std::memset(textBuffer, 0, sizeof(textBuffer)); 
                std::strncpy(textBuffer, rawNetlistBuffer.c_str(), std::min(sizeof(textBuffer) - 1, rawNetlistBuffer.length()));
                synchronizeVisualsFromNetlist();

                // Kunci pilihan user agar tidak ditimpa balik oleh parser netlist
                activeStimulus     = lockedStimulus;
                analysisTypeActive = lockedAnalysisMode;

                if (!isSimulationPaused && g_netlistParseSuccess) executeActiveSimulation();
            }

            ImGui::Spacing();
            if (ImGui::Button("Delete Selected Primitive Component", ImVec2(-1.0f, 30.0f))) {
                visualComponents.erase(selectedCompName); 
                regenerateNetlistTextFromVisuals();
                std::memset(textBuffer, 0, sizeof(textBuffer)); 
                std::strncpy(textBuffer, rawNetlistBuffer.c_str(), std::min(sizeof(textBuffer) - 1, rawNetlistBuffer.length()));
                synchronizeVisualsFromNetlist(); 
                if (!isSimulationPaused && g_netlistParseSuccess) executeActiveSimulation();
                
                if (!visualComponents.empty()) {
                    selectedCompName = visualComponents.begin()->first;
                    visualComponents[selectedCompName].isSelected = true;
                } else {
                    selectedCompName = "";
                }
            }
        }
        ImGui::End();

        // --- PANEL 3: NATIVE CORE SCHEMATIC VIEWPORT VIEW ---
        glViewport(420, windowHeight - schematicHeight, schematicWidth, schematicHeight);
        glEnable(GL_SCISSOR_TEST); 
        glScissor(420, windowHeight - schematicHeight, schematicWidth, schematicHeight);
        glClearColor(0.10f, 0.10f, 0.13f, 1.0f); 
        glClear(GL_COLOR_BUFFER_BIT);
        glDisable(GL_SCISSOR_TEST);
        
        glUseProgram(shaderProgram);
        float left   = -scrollOffsetX / zoomLevel;
        float right  = (static_cast<float>(schematicWidth) - scrollOffsetX) / zoomLevel;
        float top    = -scrollOffsetY / zoomLevel;
        float bottom = (static_cast<float>(schematicHeight) - scrollOffsetY) / zoomLevel;

        float orthoMatrix[16] = {
            2.0f / (right - left),           0.0f,                            0.0f,  0.0f,
            0.0f,                            2.0f / (top - bottom),           0.0f,  0.0f,
            0.0f,                            0.0f,                           -1.0f,  0.0f,
           -(right + left) / (right - left), -(top + bottom) / (top - bottom),0.0f,  1.0f
        };
        glUniformMatrix4fv(projLoc, 1, GL_FALSE, orthoMatrix);
        drawVisualSchematicGL(visualComponents, zoomLevel, scrollOffsetX, scrollOffsetY, schematicWidth, schematicHeight, globalVAO, globalVBO);
        // Helper lambda: places the next widget on the same line ONLY if it fits in the current window width
        auto SmartSameLine = [](float nextItemEstimatedWidth) {
            float windowVisibleX2 = ImGui::GetWindowPos().x + ImGui::GetWindowContentRegionMax().x;
            float lastButtonX2 = ImGui::GetItemRectMax().x;
            float nextButtonX2 = lastButtonX2 + ImGui::GetStyle().ItemSpacing.x + nextItemEstimatedWidth;
            if (nextButtonX2 < windowVisibleX2) {
                ImGui::SameLine();
            }
        };

        // --- PANEL 2: DASHBOARD METRICS ANALYSIS TABS ---
        float dashLeftX = std::min(420.0f, static_cast<float>(windowWidth) * 0.38f);
        ImGui::SetNextWindowPos(ImVec2(dashLeftX, static_cast<float>(windowHeight) * 0.55f), ImGuiCond_Always);
        ImGui::SetNextWindowSize(ImVec2(std::max(240.0f, static_cast<float>(windowWidth) - dashLeftX),
                                        std::max(180.0f, static_cast<float>(windowHeight) * 0.45f)), ImGuiCond_Always);
        ImGui::Begin("Analysis Output Metrics Dashboard", nullptr, ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoResize);

        ImGuiTabBarFlags tabBarFlags = ImGuiTabBarFlags_FittingPolicyScroll |
                                       ImGuiTabBarFlags_Reorderable |
                                       ImGuiTabBarFlags_TabListPopupButton;

        if (ImGui::BeginTabBar("MetricDashboardTabs", tabBarFlags)) {
            // ================================================================
            // TAB 1: DC OPERATING POINT
            // ================================================================
            if (ImGui::BeginTabItem("DC Operating Point")) {
                int totalSystemSize = netlistPtr ? netlistPtr->getTotalSystemSize() : 0;
                const std::vector<double>& activeState = !g_dcOperatingState.empty()
                    ? g_dcOperatingState
                    : (netlistPtr ? netlistPtr->getCurrentState() : std::vector<double>{});
                if (totalSystemSize == 0 || activeState.size() < static_cast<size_t>(totalSystemSize)) {
                    ImGui::TextColored(ImVec4(1.0f, 0.4f, 0.4f, 1.0f), "No active convergence dataset found.");
                } else {
                    float diagPanelH = ImGui::GetTextLineHeightWithSpacing() * 2.4f + 16.0f;
                    float tableH = std::max(100.0f, ImGui::GetContentRegionAvail().y - diagPanelH - 28.0f);

                    ImGuiTableFlags dcTableFlags = ImGuiTableFlags_Borders | ImGuiTableFlags_RowBg |
                                                   ImGuiTableFlags_ScrollY | ImGuiTableFlags_ScrollX |
                                                   ImGuiTableFlags_Resizable | ImGuiTableFlags_SizingStretchProp;

                    if (ImGui::BeginTable("dctable", 5, dcTableFlags, ImVec2(0.0f, tableH))) {
                        ImGui::TableSetupScrollFreeze(1, 1); // Keep header row & Component Name visible while scrolling
                        ImGui::TableSetupColumn("Component Name");
                        ImGui::TableSetupColumn("Type");
                        ImGui::TableSetupColumn("Node Pins");
                        ImGui::TableSetupColumn("Voltage Drop (V)");
                        ImGui::TableSetupColumn("Power Level (W)");
                        ImGui::TableHeadersRow();

                        SimulationContext dcSimCtx = netlistPtr->makeSimulationContext(activeState, 0.0, 0, 0.0);

                        netlistPtr->inspectComponents([this, &activeState, &dcSimCtx](Component& comp, MnaIndex extraIdx) {
                            ImGui::TableNextRow();
                            ImGui::TableNextColumn(); ImGui::TextUnformatted(comp.getName().c_str());
                            ImGui::TableNextColumn();
                            std::string typeStr;
                            if (auto* gateComp = dynamic_cast<BehaviorLogicGateComponent*>(&comp)) {
                                switch (gateComp->getGateType()) {
                                    case GateType::NOT:  typeStr = "NOT Gate";   break;
                                    case GateType::AND:  typeStr = "AND Gate";   break;
                                    case GateType::NAND: typeStr = "NAND Gate";  break;
                                    case GateType::OR:   typeStr = "OR Gate";    break;
                                    case GateType::NOR:  typeStr = "NOR Gate";   break;
                                    case GateType::XOR:  typeStr = "XOR Gate";   break;
                                    case GateType::XNOR: typeStr = "XNOR Gate";  break;
                                    default:             typeStr = "Logic Gate"; break;
                                }
                            } else {
                                switch (comp.getType()) {
                                    case ComponentType::RESISTOR:          typeStr = "Resistor";         break;
                                    case ComponentType::DIODE:             typeStr = "Diode";            break;
                                    case ComponentType::CAPACITOR:         typeStr = "Capacitor";        break;
                                    case ComponentType::INDUCTOR:          typeStr = "Inductor";         break;
                                    case ComponentType::MOSFET:            typeStr = "MOSFET";           break;
                                    case ComponentType::FINFET:            typeStr = "FinFET";           break;
                                    case ComponentType::RIBBONFET:         typeStr = "RibbonFET";        break;
                                    case ComponentType::GAA_FET:           typeStr = "GAAFET";           break;
                                    case ComponentType::MOS2_FET:          typeStr = "MoS2";             break;
                                    case ComponentType::CNTFET:            typeStr = "CNTFET";           break;
                                    case ComponentType::NCFET:             typeStr = "NCFET";            break;
                                    case ComponentType::MRAM_CELL:         typeStr = "MRAM";             break;
                                    case ComponentType::RERAM_CELL:        typeStr = "ReRAM";            break;
                                    case ComponentType::FEFET_CELL:        typeStr = "FeFET";            break;
                                    case ComponentType::MEMRISTOR_CELL:    typeStr = "Memristor";        break;
                                    case ComponentType::BJT:               typeStr = "BJT";              break;
                                    case ComponentType::VOLTAGE_SOURCE:    typeStr = "V-Source";         break;
                                    case ComponentType::TRANSMISSION_LINE: typeStr = "TransmissionLine"; break;
                                    case ComponentType::DIGITAL_IC:        typeStr = "Logic Gate";       break;
                                    default:                               typeStr = "Primitive";        break;
                                }
                            }

                            ImGui::TextUnformatted(typeStr.c_str());
                            ImGui::TableNextColumn();

                            std::stringstream nodeStream;
                            const auto& nodes = comp.getNodes();
                            for (size_t i = 0; i < nodes.size(); ++i) {
                                nodeStream << (nodes[i].isGround() ? "GND" : netlistPtr->getNodeName(nodes[i]));
                                if (i < nodes.size() - 1) nodeStream << ",";
                            }
                            ImGui::TextUnformatted(nodeStream.str().c_str());

                            double vDrop = comp.calculateVoltageDrop(activeState);
                            double current = comp.calculateCurrent(dcSimCtx, extraIdx);
                            double power = std::abs(vDrop * current);

                            ImGui::TableNextColumn(); ImGui::Text("%.4e V", vDrop);
                            ImGui::TableNextColumn(); ImGui::Text("%.4e W", power);
                        });
                        ImGui::EndTable();
                    }

                    ImGui::Spacing();
                    ImGui::SeparatorText("Mathematical Core & Convergence Rates");

                    ImGui::BeginChild("SolverDiagnostics", ImVec2(-1.0f, 0.0f), ImGuiChildFlags_Borders, ImGuiWindowFlags_NoScrollbar);
                    if (ImGui::BeginTable("##DiagTable", 3, ImGuiTableFlags_SizingStretchSame)) {
                        ImGui::TableNextRow();
                        ImGui::TableNextColumn();
                        if (g_dcConverged) {
                            ImGui::TextColored(ImVec4(0.3f, 1.0f, 0.4f, 1.0f), "Status: CONVERGED");
                        } else {
                            ImGui::TextColored(ImVec4(1.0f, 0.35f, 0.35f, 1.0f), "Status: DIVERGED");
                        }
                        ImGui::TableNextColumn();
                        ImGui::Text("Newton-Raphson: %d loops", g_dcNrIterations);
                        ImGui::TableNextColumn();
                        ImGui::Text("Residual Norm: %.4e", g_dcResidualNorm);
                        ImGui::EndTable();
                    }
                    ImGui::EndChild();
                }
                ImGui::EndTabItem();
            }

            // ================================================================
            // TAB 2: AC TRANSIENT WAVEFORM
            // ================================================================
            if (ImGui::BeginTabItem("AC Transient Waveform")) {
                if (ImPlot::BeginPlot("AC Time Domain Waveforms", ImVec2(-1.0f, -1.0f))) {
                    ImPlot::SetupAxes("Time (us)", "Potential Amplitude (V)",
                                      ImPlotAxisFlags_AutoFit, ImPlotAxisFlags_AutoFit);
                    int nPts = static_cast<int>(plotTimeSteps.size());
                    if (nPts > 0 && analysisTypeActive == 2) {
                        if (static_cast<int>(plotInputWaveform.size()) >= nPts) {
                            ImPlot::PlotLine("Node Input Trace", plotTimeSteps.data(), plotInputWaveform.data(), nPts);
                        }
                        if (static_cast<int>(plotOutputWaveform.size()) >= nPts) {
                            ImPlot::PlotLine("Node Output Trace", plotTimeSteps.data(), plotOutputWaveform.data(), nPts);
                        }
                    }
                    if (ImPlot::IsPlotHovered()) {
                        ImPlotPoint mouseCoord = ImPlot::GetPlotMousePos();
                        ImGui::BeginTooltip();
                        ImGui::Text("Time: %.3f us", mouseCoord.x);
                        ImGui::Text("Volt: %.3f V", mouseCoord.y);
                        ImGui::EndTooltip();
                    }
                    ImPlot::EndPlot();
                }
                ImGui::EndTabItem();
            }

            // ================================================================
            // TAB 3: AC SIMULATION OUTPUT (BODE)
            // ================================================================
            if (ImGui::BeginTabItem("AC Simulation Output (Bode)")) {
                if (ImPlot::BeginPlot("Small-Signal AC Frequency Response", ImVec2(-1.0f, -1.0f))) {
                    ImPlot::SetupAxes("Frequency Log10(Hz)", "Magnitude Response (dB)",
                                      ImPlotAxisFlags_AutoFit, ImPlotAxisFlags_AutoFit);
                    int nFreq = static_cast<int>(plotFrequencies.size());
                    if (nFreq > 0 && analysisTypeActive == 2 &&
                        static_cast<int>(plotBodeMagnitudeDb.size()) >= nFreq) {
                        ImPlot::PlotLine("V(out) Phasor Curve", plotFrequencies.data(), plotBodeMagnitudeDb.data(), nFreq);
                    }
                    if (ImPlot::IsPlotHovered()) {
                        ImPlotPoint mouseCoord = ImPlot::GetPlotMousePos();
                        ImGui::BeginTooltip();
                        ImGui::Text("Freq: 10^%.2f Hz (%.1f Hz)", mouseCoord.x, std::pow(10.0, mouseCoord.x));
                        ImGui::Text("Gain: %.2f dB", mouseCoord.y);
                        ImGui::EndTooltip();
                    }
                    ImPlot::EndPlot();
                }
                ImGui::EndTabItem();
            }

            // ================================================================
            // TAB 4: PULSE TRANSIENT OUTPUT (TR-BDF2)
            // ================================================================
            if (ImGui::BeginTabItem("Pulse Transient Output (TR-BDF2)")) {
                if (ImPlot::BeginPlot("Pulse Transient Response", ImVec2(-1.0f, -1.0f))) {
                    ImPlot::SetupAxes("Time (us)", "Amplitude (V)",
                                      ImPlotAxisFlags_AutoFit, ImPlotAxisFlags_AutoFit);
                    int nPts = static_cast<int>(plotTimeSteps.size());
                    if (nPts > 0 && analysisTypeActive == 1) {
                        if (static_cast<int>(plotInputWaveform.size()) >= nPts) {
                            ImPlot::PlotLine("Input Pulses", plotTimeSteps.data(), plotInputWaveform.data(), nPts);
                        }
                        if (static_cast<int>(plotOutputWaveform.size()) >= nPts) {
                            ImPlot::PlotLine("Output Switched Response", plotTimeSteps.data(), plotOutputWaveform.data(), nPts);
                        }
                    }
                    if (ImPlot::IsPlotHovered()) {
                        ImPlotPoint mouseCoord = ImPlot::GetPlotMousePos();
                        ImGui::BeginTooltip();
                        ImGui::Text("Time: %.3f us", mouseCoord.x);
                        ImGui::Text("Volt: %.3f V", mouseCoord.y);
                        ImGui::EndTooltip();
                    }
                    ImPlot::EndPlot();
                }
                ImGui::EndTabItem();
            }

            // ================================================================
            // TAB 5: GENERIC NODE PHASORS (EXACT MNA COMPLEX VOLTAGES + SINE PROJECTION)
            // ================================================================
            if (ImGui::BeginTabItem("Generic Node Phasors")) {
                double clockTime = glfwGetTime();
                double wtRotation = 2.0 * M_PI * 0.20 * clockTime;
                double currentAngleRad = std::fmod(wtRotation, 2.0 * M_PI);
                double currentAngleDeg = currentAngleRad * 180.0 / M_PI;

                ImVec4 vectorColors[] = {
                    ImVec4(0.2f, 0.7f, 1.0f, 1.0f),
                    ImVec4(0.2f, 0.9f, 0.4f, 1.0f),
                    ImVec4(1.0f, 0.4f, 0.4f, 1.0f),
                    ImVec4(0.9f, 0.8f, 0.2f, 1.0f),
                    ImVec4(0.8f, 0.4f, 1.0f, 1.0f),
                    ImVec4(0.3f, 0.9f, 0.9f, 1.0f)
                };
                int maxColors = 6;

                struct NodePhasorData {
                    std::string label;
                    double mag;
                    double phaseRad;
                    double rotX;
                    double rotY;
                    ImVec4 color;
                };

                std::vector<NodePhasorData> activePhasors;
                double sumCascadeRadius = 0.0;
                double maxSingleMag = 1.0;

                if (netlistPtr && analysisTypeActive == 2 && !g_latestAcNodePhasors.empty()) {
                    int numNodes = netlistPtr->getNumNodes();
                    for (int nodeIdx = 1; nodeIdx <= numNodes; ++nodeIdx) {
                        NetNode nNode{nodeIdx};
                        MnaIndex mnaIdx = MnaIndex::fromNetNode(nNode);
                        if (mnaIdx.isValid() && static_cast<size_t>(mnaIdx.idx) < g_latestAcNodePhasors.size()) {
                            std::complex<double> vPhasor = g_latestAcNodePhasors[mnaIdx.idx];
                            double mag = std::abs(vPhasor);
                            double phaseRad = std::arg(vPhasor);

                            double rotX = mag * std::cos(phaseRad + currentAngleRad);
                            double rotY = mag * std::sin(phaseRad + currentAngleRad);

                            std::string nodeName = netlistPtr->getNodeName(nNode);
                            if (nodeName.rfind("Node_", 0) == 0) nodeName = nodeName.substr(5);

                            NodePhasorData entry;
                            entry.label = "V(" + nodeName + ")";
                            entry.mag = mag;
                            entry.phaseRad = phaseRad;
                            entry.rotX = rotX;
                            entry.rotY = rotY;
                            entry.color = vectorColors[(nodeIdx - 1) % maxColors];

                            activePhasors.push_back(entry);
                            sumCascadeRadius += mag;
                            if (mag > maxSingleMag) maxSingleMag = mag;
                        }
                    }
                }

                double availW = ImGui::GetContentRegionAvail().x;
                double availH = std::max(120.0, static_cast<double>(ImGui::GetContentRegionAvail().y - (ImGui::GetTextLineHeightWithSpacing() + 4.0f)));
                double phasorLimit = std::max(sumCascadeRadius, 1.0) * 1.15;
                double waveLimit = maxSingleMag * 1.20;

                // Side-by-side when wide (>= 620px), stacked vertically when narrow
                bool sideBySidePhasor = (availW >= 620.0);
                float leftPlotW  = sideBySidePhasor ? static_cast<float>(availW * 0.36) : static_cast<float>(availW);
                float leftPlotH  = sideBySidePhasor ? static_cast<float>(availH)        : std::max(130.0f, static_cast<float>(availH * 0.48));
                float rightPlotH = sideBySidePhasor ? static_cast<float>(availH)        : std::max(130.0f, static_cast<float>(availH * 0.52 - 4.0));

                // ============================================================
                // LEFT / TOP PLOT: EXACT MNA ROTATING NODE PHASORS
                // ============================================================
                if (ImPlot::BeginPlot("Exact Node Phasor Space", ImVec2(leftPlotW, leftPlotH), ImPlotFlags_Equal)) {
                    ImPlot::SetupAxes("Real (In-Phase)", "Imaginary (Quadrature)");
                    ImPlot::SetupAxesLimits(-phasorLimit, phasorLimit, -phasorLimit, phasorLimit, ImPlotCond_Always);

                    std::vector<double> cascadeX = { 0.0 };
                    std::vector<double> cascadeY = { 0.0 };
                    double accumulatedX = 0.0;
                    double accumulatedY = 0.0;

                    for (const auto& np : activePhasors) {
                        double startX = accumulatedX;
                        double startY = accumulatedY;
                        accumulatedX += np.rotX;
                        accumulatedY += np.rotY;

                        cascadeX.push_back(accumulatedX);
                        cascadeY.push_back(accumulatedY);

                        double arrowX[] = { startX, accumulatedX };
                        double arrowY[] = { startY, accumulatedY };
                        PlotLineStyled(np.label.c_str(), arrowX, arrowY, 2, np.color, 3.0f);

                        double headX[] = { accumulatedX };
                        double headY[] = { accumulatedY };
                        PlotScatterStyled(("##head_" + np.label).c_str(), headX, headY, 1, ImPlotMarker_Circle, 4.5f, np.color);
                    }

                    if (cascadeX.size() > 1) {
                        PlotLineStyled("Cascade Sum", cascadeX.data(), cascadeY.data(),
                                       static_cast<int>(cascadeX.size()), ImVec4(0.85f, 0.85f, 0.85f, 0.45f), 1.5f);
                    }

                    ImPlot::EndPlot();
                }

                if (sideBySidePhasor) {
                    ImGui::SameLine();
                }

                // ============================================================
                // RIGHT / BOTTOM PLOT: TIME-DOMAIN NODE SINE WAVEFORMS
                // ============================================================
                if (ImPlot::BeginPlot("Exact Node Waveforms in Time Domain", ImVec2(-1.0f, rightPlotH))) {
                    ImPlot::SetupAxes("Phase Angle wt (Degrees)", "Voltage Amplitude (V)");
                    ImPlot::SetupAxesLimits(0.0, 360.0, -waveLimit, waveLimit, ImPlotCond_Always);

                    const int wavePts = 180;
                    double degAxis[wavePts + 1];
                    for (int i = 0; i <= wavePts; ++i) {
                        degAxis[i] = (360.0 * i) / wavePts;
                    }

                    for (const auto& np : activePhasors) {
                        double waveY[wavePts + 1];
                        for (int i = 0; i <= wavePts; ++i) {
                            double rad = degAxis[i] * M_PI / 180.0;
                            waveY[i] = np.mag * std::sin(rad + np.phaseRad);
                        }

                        PlotLineStyled(np.label.c_str(), degAxis, waveY, wavePts + 1, np.color, 2.5f);

                        // Live tracking dot on each node's sine wave
                        double dotX[] = { currentAngleDeg };
                        double dotY[] = { np.rotY };
                        PlotScatterStyled(("##wdot_" + np.label).c_str(), dotX, dotY, 1, ImPlotMarker_Circle, 4.5f, np.color);
                    }

                    // Vertical wt sweep cursor
                    double cursorX[] = { currentAngleDeg, currentAngleDeg };
                    double cursorY[] = { -waveLimit, waveLimit };
                    PlotLineStyled("##wt_cursor_tab5", cursorX, cursorY, 2, ImVec4(1.0f, 0.3f, 0.3f, 0.5f), 1.2f);

                    ImPlot::EndPlot();
                }

                // Bottom Status Bar (Wrapped)
                if (analysisTypeActive != 2 || activePhasors.empty()) {
                    ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(1.0f, 0.6f, 0.2f, 1.0f));
                    ImGui::TextWrapped("Switch to 'Small-Signal AC Frequency Bode' mode to display live MNA node phasors.");
                    ImGui::PopStyleColor();
                } else {
                    ImGui::TextWrapped("Solved Nodes: %zu  |  Evaluated at Mid-Sweep Frequency (%.1f Hz)",
                                       activePhasors.size(), g_acTestFrequencyHz);
                }

                ImGui::EndTabItem();
            }

            // ================================================================
            // TAB 6: SERIES RLC KVL CHAIN (EXACT MNA COMPONENT DROPS + SINE PROJECTION)
            // ================================================================
            if (ImGui::BeginTabItem("Series RLC KVL Chain")) {
                double clockTime = glfwGetTime();
                double wtRotation = 2.0 * M_PI * 0.20 * clockTime;
                double currentAngleRad = std::fmod(wtRotation, 2.0 * M_PI);
                double currentAngleDeg = currentAngleRad * 180.0 / M_PI;

                struct ComponentPhasorDrop {
                    std::string label;
                    std::complex<double> phasor;
                    double mag;
                    double phaseRad;
                    double rotX;
                    double rotY;
                    ImVec4 color;
                    bool isSource;
                };

                std::vector<ComponentPhasorDrop> passiveDrops;
                ComponentPhasorDrop sourceDrop{ "Total Source V(1)", {0.0, 0.0}, 0.0, 0.0, 0.0, 0.0, ImVec4(0.2f, 0.7f, 1.0f, 1.0f), false };

                ImVec4 palette[] = {
                    ImVec4(0.2f, 0.9f, 0.4f, 1.0f), // Green (Resistor)
                    ImVec4(1.0f, 0.4f, 0.4f, 1.0f), // Red (Inductor)
                    ImVec4(0.8f, 0.4f, 1.0f, 1.0f), // Purple (Capacitor)
                    ImVec4(0.9f, 0.8f, 0.2f, 1.0f), // Yellow
                    ImVec4(0.3f, 0.9f, 0.9f, 1.0f)  // Cyan
                };
                int colorIdx = 0;

                if (netlistPtr && analysisTypeActive == 2 && !g_latestAcNodePhasors.empty()) {
                    auto getNodeComplexV = [&](const NetNode& n) -> std::complex<double> {
                        if (n.isGround()) return std::complex<double>(0.0, 0.0);
                        MnaIndex mnaIdx = MnaIndex::fromNetNode(n);
                        if (mnaIdx.isValid() && static_cast<size_t>(mnaIdx.idx) < g_latestAcNodePhasors.size()) {
                            return g_latestAcNodePhasors[mnaIdx.idx];
                        }
                        return std::complex<double>(0.0, 0.0);
                    };

                    netlistPtr->inspectComponents([&](Component& comp, MnaIndex extraIdx) {
                        (void)extraIdx;
                        const auto& nodes = comp.getNodes();
                        if (nodes.size() < 2) return;

                        std::complex<double> vDrop = getNodeComplexV(nodes[0]) - getNodeComplexV(nodes[1]);
                        double mag = std::abs(vDrop);
                        double phaseRad = std::arg(vDrop);
                        double rotX = mag * std::cos(phaseRad + currentAngleRad);
                        double rotY = mag * std::sin(phaseRad + currentAngleRad);

                        ComponentType cType = comp.getType();
                        if (cType == ComponentType::VOLTAGE_SOURCE || cType == ComponentType::AC_SOURCE_DEVICE) {
                            if (!sourceDrop.isSource) {
                                sourceDrop.label = "Total Source " + comp.getName();
                                sourceDrop.phasor = vDrop;
                                sourceDrop.mag = mag;
                                sourceDrop.phaseRad = phaseRad;
                                sourceDrop.rotX = rotX;
                                sourceDrop.rotY = rotY;
                                sourceDrop.isSource = true;
                            }
                        } else if (cType == ComponentType::RESISTOR || cType == ComponentType::CAPACITOR ||
                                   cType == ComponentType::INDUCTOR || cType == ComponentType::DIODE) {
                            ImVec4 cColor = palette[colorIdx % 5];
                            if (cType == ComponentType::RESISTOR)  cColor = ImVec4(0.2f, 0.9f, 0.4f, 1.0f);
                            if (cType == ComponentType::INDUCTOR)  cColor = ImVec4(1.0f, 0.4f, 0.4f, 1.0f);
                            if (cType == ComponentType::CAPACITOR) cColor = ImVec4(0.8f, 0.4f, 1.0f, 1.0f);
                            colorIdx++;

                            passiveDrops.push_back({
                                "Drop V(" + comp.getName() + ")",
                                vDrop, mag, phaseRad, rotX, rotY, cColor, false
                            });
                        }
                    });
                }

                // Compute dynamic axis bounds from exact magnitudes
                double totalChainLength = 0.0;
                double maxWaveAmp = sourceDrop.mag;
                for (const auto& d : passiveDrops) {
                    totalChainLength += d.mag;
                    if (d.mag > maxWaveAmp) maxWaveAmp = d.mag;
                }
                double limitPhasor = std::max({ sourceDrop.mag, totalChainLength, 1.0 }) * 1.15;
                double limitWave = std::max(maxWaveAmp, 1.0) * 1.20;

                double availW = ImGui::GetContentRegionAvail().x;
                double availH = std::max(120.0, static_cast<double>(ImGui::GetContentRegionAvail().y - (ImGui::GetTextLineHeightWithSpacing() + 4.0f)));

                // Side-by-side when wide (>= 620px), stacked vertically when narrow
                bool sideBySideKvl = (availW >= 620.0);
                float leftKvlW  = sideBySideKvl ? static_cast<float>(availW * 0.36) : static_cast<float>(availW);
                float leftKvlH  = sideBySideKvl ? static_cast<float>(availH)        : std::max(130.0f, static_cast<float>(availH * 0.48));
                float rightKvlH = sideBySideKvl ? static_cast<float>(availH)        : std::max(130.0f, static_cast<float>(availH * 0.52 - 4.0));

                // ============================================================
                // LEFT / TOP PLOT: EXACT MNA KVL PHASOR CHAIN
                // ============================================================
                if (ImPlot::BeginPlot("Exact KVL Rotating Phasor", ImVec2(leftKvlW, leftKvlH), ImPlotFlags_Equal)) {
                    ImPlot::SetupAxes("Real (In-Phase)", "Imaginary (Quadrature)");
                    ImPlot::SetupAxesLimits(-limitPhasor, limitPhasor, -limitPhasor, limitPhasor, ImPlotCond_Always);

                    // Reference Circle for Source Magnitude
                    if (sourceDrop.isSource) {
                        const int circlePts = 64;
                        double circX[circlePts + 1], circY[circlePts + 1];
                        for (int i = 0; i <= circlePts; ++i) {
                            double theta = (2.0 * M_PI * i) / circlePts;
                            circX[i] = sourceDrop.mag * std::cos(theta);
                            circY[i] = sourceDrop.mag * std::sin(theta);
                        }
                        PlotLineStyled("##kvl_ref_circle", circX, circY, circlePts + 1, ImVec4(0.6f, 0.6f, 0.7f, 0.30f), 1.0f);

                        double pSrcX[] = { 0.0, sourceDrop.rotX };
                        double pSrcY[] = { 0.0, sourceDrop.rotY };
                        PlotLineStyled(sourceDrop.label.c_str(), pSrcX, pSrcY, 2, sourceDrop.color, 3.5f);
                    }

                    // Tip-to-Tail KVL Sum of Passive Component Drops
                    std::vector<double> chainX = { 0.0 };
                    std::vector<double> chainY = { 0.0 };
                    double accX = 0.0;
                    double accY = 0.0;

                    for (const auto& drop : passiveDrops) {
                        double startX = accX;
                        double startY = accY;
                        accX += drop.rotX;
                        accY += drop.rotY;

                        chainX.push_back(accX);
                        chainY.push_back(accY);

                        double segX[] = { startX, accX };
                        double segY[] = { startY, accY };
                        PlotLineStyled(drop.label.c_str(), segX, segY, 2, drop.color, 2.5f);
                    }

                    if (chainX.size() > 1) {
                        PlotLineStyled("KVL Closed Trajectory", chainX.data(), chainY.data(),
                                       static_cast<int>(chainX.size()), ImVec4(0.9f, 0.8f, 0.2f, 0.65f), 1.5f);

                        double endX[] = { accX };
                        double endY[] = { accY };
                        PlotScatterStyled("##kvl_tip", endX, endY, 1, ImPlotMarker_Plus, 6.0f, ImVec4(0.9f, 0.8f, 0.2f, 1.0f));
                    }

                    // Horizontal projection bridge to right edge
                    if (sourceDrop.isSource) {
                        double bridgeX[] = { sourceDrop.rotX, limitPhasor };
                        double bridgeY[] = { sourceDrop.rotY, sourceDrop.rotY };
                        PlotLineStyled("##kvl_proj_left", bridgeX, bridgeY, 2, ImVec4(1.0f, 0.3f, 0.3f, 0.85f), 1.5f);
                    }

                    ImPlot::EndPlot();
                }

                if (sideBySideKvl) {
                    ImGui::SameLine();
                }

                // ============================================================
                // RIGHT / BOTTOM PLOT: EXACT COMPONENT VOLTAGE DROP WAVEFORMS
                // ============================================================
                if (ImPlot::BeginPlot("Component Voltage Drops in Time Domain", ImVec2(-1.0f, rightKvlH))) {
                    ImPlot::SetupAxes("Phase Angle wt (Degrees)", "Voltage Drop (V)");
                    ImPlot::SetupAxesLimits(0.0, 360.0, -limitWave, limitWave, ImPlotCond_Always);

                    const int wavePts = 180;
                    double degAxis[wavePts + 1];
                    for (int i = 0; i <= wavePts; ++i) {
                        degAxis[i] = (360.0 * i) / wavePts;
                    }

                    // Source Waveform
                    if (sourceDrop.isSource) {
                        double waveSrc[wavePts + 1];
                        for (int i = 0; i <= wavePts; ++i) {
                            double rad = degAxis[i] * M_PI / 180.0;
                            waveSrc[i] = sourceDrop.mag * std::sin(rad + sourceDrop.phaseRad);
                        }
                        PlotLineStyled(sourceDrop.label.c_str(), degAxis, waveSrc, wavePts + 1, sourceDrop.color, 3.0f);

                        // Horizontal projection line from 0 deg to current wt angle
                        double projX[] = { 0.0, currentAngleDeg };
                        double projY[] = { sourceDrop.rotY, sourceDrop.rotY };
                        PlotLineStyled("Projection", projX, projY, 2, ImVec4(1.0f, 0.3f, 0.3f, 0.9f), 1.8f);

                        double dotX[] = { currentAngleDeg };
                        double dotY[] = { sourceDrop.rotY };
                        PlotScatterStyled("##kvl_live_src", dotX, dotY, 1, ImPlotMarker_Circle, 5.0f, ImVec4(1.0f, 0.3f, 0.3f, 1.0f));
                    }

                    // Each Component's Exact Voltage Drop Sine Wave
                    for (const auto& drop : passiveDrops) {
                        double waveDrop[wavePts + 1];
                        for (int i = 0; i <= wavePts; ++i) {
                            double rad = degAxis[i] * M_PI / 180.0;
                            waveDrop[i] = drop.mag * std::sin(rad + drop.phaseRad);
                        }
                        PlotLineStyled(drop.label.c_str(), degAxis, waveDrop, wavePts + 1, drop.color, 2.2f);
                        double dDotX[] = { currentAngleDeg };
                        double dDotY[] = { drop.rotY };
                        PlotScatterStyled(("##kvl_dot_" + drop.label).c_str(), dDotX, dDotY, 1, ImPlotMarker_Circle, 4.0f, drop.color);
                    }

                    // Vertical wt sweep cursor
                    double cursorX[] = { currentAngleDeg, currentAngleDeg };
                    double cursorY[] = { -limitWave, limitWave };
                    PlotLineStyled("##kvl_wt_cursor", cursorX, cursorY, 2, ImVec4(1.0f, 0.3f, 0.3f, 0.5f), 1.2f);

                    ImPlot::EndPlot();
                }

                // Bottom Status Bar (Wrapped)
                if (analysisTypeActive != 2 || !sourceDrop.isSource) {
                    ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(1.0f, 0.6f, 0.2f, 1.0f));
                    ImGui::TextWrapped("Switch to 'Small-Signal AC Frequency Bode' mode to compute live KVL component drops.");
                    ImGui::PopStyleColor();
                } else {
                    int sourceCount = 0;
                    bool hasActiveOrMultiTerminal = false;
                    std::map<int, int> nodeDegree;

                    netlistPtr->inspectComponents([&](Component& comp, MnaIndex extraIdx) {
                        (void)extraIdx;
                        ComponentType cType = comp.getType();
                        if (cType == ComponentType::VOLTAGE_SOURCE || cType == ComponentType::AC_SOURCE_DEVICE ||
                            cType == ComponentType::CURRENT_SOURCE) {
                            sourceCount++;
                        } else if (cType != ComponentType::RESISTOR && cType != ComponentType::CAPACITOR &&
                                   cType != ComponentType::INDUCTOR && cType != ComponentType::DIODE) {
                            hasActiveOrMultiTerminal = true;
                        }
                        for (const NetNode& n : comp.getNodes()) {
                            nodeDegree[n.id]++;
                        }
                    });

                    bool isMultiBranch = (sourceCount > 1) || hasActiveOrMultiTerminal;
                    if (!isMultiBranch) {
                        for (const auto& deg : nodeDegree) {
                            if (deg.second > 2) {
                                isMultiBranch = true;
                                break;
                            }
                        }
                    }

                    std::complex<double> sumPassive(0.0, 0.0);
                    for (const auto& d : passiveDrops) sumPassive += d.phasor;
                    double kvlResidual = std::abs(sourceDrop.phasor - sumPassive);

                    if (isMultiBranch) {
                        ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(1.0f, 0.78f, 0.25f, 1.0f));
                        ImGui::TextWrapped("Multi-Branch / Active Network (%zu passive drops summed across parallel/active branches; single-loop KVL N/A)",
                                           passiveDrops.size());
                        ImGui::PopStyleColor();
                    } else {
                        ImGui::TextWrapped("Source |V| = %.3f V  |  Passive Components: %zu  |  KVL Loop Residual |V_src - Sum(V_drop)| = %.2e V",
                                           sourceDrop.mag, passiveDrops.size(), kvlResidual);
                    }
                }

                ImGui::EndTabItem();
            }

            // ================================================================
            // TAB 7: COMPLEX IMPEDANCE Z-PLANE (LIVE MNA SOLVER + SINE PROJECTION)
            // ================================================================
            if (ImGui::BeginTabItem("Complex Impedance Z-Plane")) {
                double netR = 0.0;
                double netX = 0.0;

                // Pull live R and X directly from the MNA AC solver results
                if (netlistPtr && analysisTypeActive == 2 && !plotFrequencies.empty()) {
                    double vMag = static_cast<double>(stimAcMag);
                    double vPhase = static_cast<double>(stimAcPhase) * M_PI / 180.0;
                    std::complex<double> vSourcePhasor(vMag * std::cos(vPhase), vMag * std::sin(vPhase));
                    std::complex<double> complexPowerS(plotActivePowerP, plotReactivePowerQ);

                    std::complex<double> iSourcePhasor = (vMag > 1e-12)
                        ? std::conj(complexPowerS / vSourcePhasor)
                        : std::complex<double>(0.0, 0.0);

                    std::complex<double> inputImpedanceZ = (std::abs(iSourcePhasor) > 1e-12)
                        ? (vSourcePhasor / iSourcePhasor)
                        : std::complex<double>(0.0, 0.0);

                    netR = inputImpedanceZ.real();
                    netX = inputImpedanceZ.imag();
                }

                double magZ = std::sqrt(netR * netR + netX * netX);
                double thetaZRad = std::atan2(netX, netR);
                double thetaZDeg = thetaZRad * 180.0 / M_PI;

                // Animated phase angle wt (0 to 360 degrees)
                double clockTime = glfwGetTime();
                double currentAngleRad = std::fmod(2.0 * M_PI * 0.20 * clockTime, 2.0 * M_PI);
                double currentAngleDeg = currentAngleRad * 180.0 / M_PI;

                // Normalized unit current I(t) and scaled voltage V(t)
                double iMag = 1.0;
                double vMagNorm = (magZ > 1e-9) ? 1.25 : 1.0;
                double instI = iMag * std::sin(currentAngleRad);
                double instV = vMagNorm * std::sin(currentAngleRad + thetaZRad);

                double availW = ImGui::GetContentRegionAvail().x;
                double availH = std::max(120.0, static_cast<double>(ImGui::GetContentRegionAvail().y - (ImGui::GetTextLineHeightWithSpacing() + 4.0f)));
                double zAxisLimit = std::max(magZ, 10.0) * 1.25;
                double waveLimit = std::max(vMagNorm, 1.2) * 1.2;

                // Side-by-side when wide (>= 620px), stacked vertically when narrow
                bool sideBySideZ = (availW >= 620.0);
                float leftZW  = sideBySideZ ? static_cast<float>(availW * 0.36) : static_cast<float>(availW);
                float leftZH  = sideBySideZ ? static_cast<float>(availH)        : std::max(130.0f, static_cast<float>(availH * 0.48));
                float rightZH = sideBySideZ ? static_cast<float>(availH)        : std::max(130.0f, static_cast<float>(availH * 0.52 - 4.0));

                // ============================================================
                // LEFT / TOP PLOT: LIVE COMPLEX IMPEDANCE Z-PLANE
                // ============================================================
                if (ImPlot::BeginPlot("Impedance Z-Plane (R + jX)", ImVec2(leftZW, leftZH), ImPlotFlags_Equal)) {
                    ImPlot::SetupAxes("Resistance R (Ohms)", "Reactance X (Ohms)");
                    double minR = std::min(0.0, netR) - zAxisLimit * 0.25;
                    double maxR = std::max(0.0, netR) + zAxisLimit * 1.05;
                    ImPlot::SetupAxesLimits(minR, maxR, -zAxisLimit, zAxisLimit, ImPlotCond_Always);

                    // Resistance component along Real axis
                    double rX[] = { 0.0, netR };
                    double rY[] = { 0.0, 0.0 };
                    PlotLineStyled("Resistance (R)", rX, rY, 2, ImVec4(0.2f, 0.7f, 1.0f, 1.0f), 2.5f);

                    // Reactance component (+jXL inductive up, -jXC capacitive down)
                    double xX[] = { netR, netR };
                    double xY[] = { 0.0, netX };
                    ImVec4 xColor = (netX >= 0.0) ? ImVec4(1.0f, 0.4f, 0.4f, 1.0f) : ImVec4(0.8f, 0.4f, 1.0f, 1.0f);
                    PlotLineStyled(netX >= 0.0 ? "Inductive (+jX)" : "Capacitive (-jX)", xX, xY, 2, xColor, 2.5f);

                    // Resultant Impedance Vector Z
                    double zX[] = { 0.0, netR };
                    double zY[] = { 0.0, netX };
                    PlotLineStyled("Impedance (Z)", zX, zY, 2, ImVec4(0.2f, 0.9f, 0.4f, 1.0f), 3.5f);

                    double dotX[] = { netR };
                    double dotY[] = { netX };
                    PlotScatterStyled("##z_tip", dotX, dotY, 1, ImPlotMarker_Circle, 5.0f, ImVec4(1.0f, 1.0f, 1.0f, 1.0f));

                    ImPlot::EndPlot();
                }

                if (sideBySideZ) {
                    ImGui::SameLine();
                }

                // ============================================================
                // RIGHT / BOTTOM PLOT: V(t) vs I(t) PHASE-SHIFTED SINE WAVES
                // ============================================================
                if (ImPlot::BeginPlot("Time-Domain V(t) & I(t) Phase Shift", ImVec2(-1.0f, rightZH))) {
                    ImPlot::SetupAxes("Phase Angle wt (Degrees)", "Normalized Amplitude");
                    ImPlot::SetupAxesLimits(0.0, 360.0, -waveLimit, waveLimit, ImPlotCond_Always);

                    const int wavePts = 180;
                    double degAxis[wavePts + 1];
                    double waveI[wavePts + 1];
                    double waveV[wavePts + 1];

                    for (int i = 0; i <= wavePts; ++i) {
                        double deg = (360.0 * i) / wavePts;
                        double rad = deg * M_PI / 180.0;
                        degAxis[i] = deg;
                        waveI[i] = iMag * std::sin(rad);
                        waveV[i] = vMagNorm * std::sin(rad + thetaZRad);
                    }

                    PlotLineStyled("Current I(t)", degAxis, waveI, wavePts + 1, ImVec4(0.2f, 0.7f, 1.0f, 1.0f), 2.5f);
                    PlotLineStyled("Voltage V(t)", degAxis, waveV, wavePts + 1, ImVec4(0.2f, 0.9f, 0.4f, 1.0f), 3.0f);

                    double cursorX[] = { currentAngleDeg, currentAngleDeg };
                    double cursorY[] = { -waveLimit, waveLimit };
                    PlotLineStyled("##wt_cursor", cursorX, cursorY, 2, ImVec4(1.0f, 0.3f, 0.3f, 0.5f), 1.2f);

                    double liveIX[] = { currentAngleDeg }; double liveIY[] = { instI };
                    PlotScatterStyled("##dot_i", liveIX, liveIY, 1, ImPlotMarker_Circle, 5.0f, ImVec4(0.2f, 0.7f, 1.0f, 1.0f));

                    double liveVX[] = { currentAngleDeg }; double liveVY[] = { instV };
                    PlotScatterStyled("##dot_v", liveVX, liveVY, 1, ImPlotMarker_Circle, 5.0f, ImVec4(0.2f, 0.9f, 0.4f, 1.0f));

                    ImPlot::EndPlot();
                }

                // Bottom Status Bar (Wrapped)
                if (analysisTypeActive != 2 || plotFrequencies.empty()) {
                    ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(1.0f, 0.6f, 0.2f, 1.0f));
                    ImGui::TextWrapped("Switch to 'Small-Signal AC Frequency Bode' mode to compute live MNA impedance.");
                    ImGui::PopStyleColor();
                } else {
                    ImGui::TextWrapped("|Z| = %.2f Ohms  |  R = %.2f Ohms  |  X = %.2f Ohms  |  Phase Angle = %.2f deg (%s)",
                                       magZ, netR, netX, thetaZDeg,
                                       (netX > 0.01 ? "Voltage Leads Current - Inductive" :
                                       (netX < -0.01 ? "Voltage Lags Current - Capacitive" : "In-Phase - Purely Resistive")));
                }

                ImGui::EndTabItem();
            }

            // ================================================================
            // TAB 8: NYQUIST STABILITY
            // ================================================================
            if (ImGui::BeginTabItem("Nyquist Stability")) {
                bool unstableEncirclement = false;
                int nNyq = static_cast<int>(plotNyquistReal.size());
                bool hasNyquistData = (nNyq > 0 && static_cast<int>(plotNyquistImag.size()) >= nNyq);

                float footerReserveH = ImGui::GetTextLineHeightWithSpacing() + 4.0f;
                float nyquistPlotHeight = std::max(120.0f, ImGui::GetContentRegionAvail().y - footerReserveH);

                if (ImPlot::BeginPlot("##nyquist_plot", ImVec2(-1.0f, nyquistPlotHeight), ImPlotFlags_Equal)) {
                    ImPlot::SetupAxes("Real Component [Re(H)]", "Imaginary Component [Im(H)]",
                                      ImPlotAxisFlags_AutoFit, ImPlotAxisFlags_AutoFit);
                    double critX[] = { -1.0 };
                    double critY[] = { 0.0 };
                    PlotScatterStyled("Critical Point (-1, j0)", critX, critY, 1, ImPlotMarker_Cross, 6.0f, ImVec4(1.0f, 0.2f, 0.2f, 1.0f));

                    if (hasNyquistData && analysisTypeActive == 2) {
                        ImPlot::PlotLine("Locus Trajectory H(jw)", plotNyquistReal.data(), plotNyquistImag.data(), nNyq);

                        double currentVecX[] = { 0.0, plotNyquistReal.back() };
                        double currentVecY[] = { 0.0, plotNyquistImag.back() };
                        PlotLineStyled("Current State Vector", currentVecX, currentVecY, 2, ImVec4(1.0f, 0.6f, 0.2f, 0.9f), 2.0f);

                        for (int i = 0; i < nNyq; ++i) {
                            if (plotNyquistReal[i] <= -1.0 && std::abs(plotNyquistImag[i]) < 0.05) {
                                unstableEncirclement = true;
                                break;
                            }
                        }
                    }
                    ImPlot::EndPlot();
                }

                if (hasNyquistData) {
                    if (unstableEncirclement) {
                        ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(1.0f, 0.3f, 0.3f, 1.0f));
                        ImGui::TextWrapped("CRITICAL STABILITY WARNING: System rolls over close to (-1, j0)!");
                        ImGui::PopStyleColor();
                    } else {
                        ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(0.3f, 1.0f, 0.3f, 1.0f));
                        ImGui::TextWrapped("SYSTEM STABLE: Encirclement check cleared.");
                        ImGui::PopStyleColor();
                    }
                } else {
                    ImGui::TextDisabled("Run Small-Signal AC Frequency Bode to evaluate Nyquist stability.");
                }
                ImGui::EndTabItem();
            }

            // ================================================================
            // TAB 9: POWER QUADRANT (P-Q-S)
            // ================================================================
            if (ImGui::BeginTabItem("Power Quadrant (P-Q-S)")) {
                double rmsP = plotActivePowerP * 0.5;
                double rmsQ = plotReactivePowerQ * 0.5;
                double apparentPowerS = std::sqrt(rmsP * rmsP + rmsQ * rmsQ);

                ImVec2 avail = ImGui::GetContentRegionAvail();
                bool sideBySidePqs = (avail.x >= 540.0f);
                float pqsPlotW = sideBySidePqs ? (avail.x * 0.56f) : avail.x;
                float pqsPlotH = sideBySidePqs ? avail.y : std::max(120.0f, avail.y - (ImGui::GetTextLineHeightWithSpacing() * 4.5f + 12.0f));

                if (ImPlot::BeginPlot("##pqs_power_plot", ImVec2(pqsPlotW, pqsPlotH), ImPlotFlags_Equal)) {
                    ImPlot::SetupAxes("Real Active Power P (Watts)", "Reactive Power Q (VAR)",
                                      ImPlotAxisFlags_AutoFit, ImPlotAxisFlags_AutoFit);
                    double pX[] = { 0.0, rmsP };
                    double pY[] = { 0.0, 0.0 };
                    PlotLineStyled("Active Power (P)", pX, pY, 2, ImVec4(0.2f, 0.9f, 0.4f, 1.0f), 3.0f);

                    double qX[] = { rmsP, rmsP };
                    double qY[] = { 0.0, rmsQ };
                    ImVec4 qColor = (rmsQ >= 0.0) ? ImVec4(1.0f, 0.4f, 0.4f, 1.0f) : ImVec4(0.2f, 0.5f, 1.0f, 1.0f);
                    PlotLineStyled(rmsQ >= 0.0 ? "Reactive Inductive (+Q)" : "Reactive Capacitive (-Q)", qX, qY, 2, qColor, 3.0f);

                    double sX[] = { 0.0, rmsP };
                    double sY[] = { 0.0, rmsQ };
                    PlotLineStyled("Apparent Power (S)", sX, sY, 2, ImVec4(0.9f, 0.8f, 0.2f, 1.0f), 3.5f);

                    double pathX[] = { 0.0, rmsP, rmsP, 0.0 };
                    double pathY[] = { 0.0, 0.0, rmsQ, 0.0 };
                    PlotLineStyled("Power Boundary Profile", pathX, pathY, 4, ImVec4(1.0f, 1.0f, 1.0f, 0.25f), 1.0f);

                    ImPlot::EndPlot();
                }

                if (sideBySidePqs) {
                    ImGui::SameLine();
                }

                ImGui::BeginChild("##PqsMetricsPane", ImVec2(0.0f, sideBySidePqs ? avail.y : 0.0f), ImGuiChildFlags_Borders);
                ImGui::TextColored(ImVec4(0.95f, 0.80f, 0.35f, 1.0f), "Complex Power Triangle Telemetry");
                ImGui::Separator();
                ImGui::TextWrapped("Active Power (P)    : %.4f W", rmsP);
                ImGui::TextWrapped("Reactive Power (Q)  : %.4f VAR", rmsQ);
                ImGui::TextWrapped("Apparent Power (S)  : %.4f VA", apparentPowerS);
                ImGui::TextWrapped("Network Power Factor: %.4f (%s)", plotPowerFactor, (rmsQ >= 0.0 ? "Lagging/Inductive" : "Leading/Capacitive"));
                ImGui::EndChild();

                ImGui::EndTabItem();
            }

            // ================================================================
            // TAB 10: DIGITAL LOGIC ANALYZER (STACKED TIMING DIAGRAM + GATE EVALUATOR)
            // ================================================================
            if (ImGui::BeginTabItem("Digital Logic Analyzer")) {
                static float logicThresholdV = 2.5f;
                static int selectedGateIdx = 1; // Default: AND
                static bool autoSyncNetlistGate = true;

                const char* gateNames[] = { "NOT", "AND", "OR", "XOR", "NAND", "NOR", "XNOR" };
                const GateType gateEnums[] = {
                    GateType::NOT, GateType::AND, GateType::OR,
                    GateType::XOR, GateType::NAND, GateType::NOR, GateType::XNOR
                };

                // Detect if a BehaviorLogicGateComponent exists in the active netlist
                BehaviorLogicGateComponent* activeGateComp = nullptr;
                if (netlistPtr) {
                    netlistPtr->inspectComponents([&](Component& comp, MnaIndex extraIdx) {
                        (void)extraIdx;
                        if (auto* g = dynamic_cast<BehaviorLogicGateComponent*>(&comp)) {
                            if (!activeGateComp || comp.getName() == selectedCompName) {
                                activeGateComp = g;
                            }
                        }
                    });
                }

                // Auto-sync dropdown to the netlist gate type if enabled
                if (autoSyncNetlistGate && activeGateComp) {
                    GateType netlistGateType = activeGateComp->getGateType();
                    for (int gIdx = 0; gIdx < 7; ++gIdx) {
                        if (gateEnums[gIdx] == netlistGateType) {
                            selectedGateIdx = gIdx;
                            break;
                        }
                    }
                }

                float threshW = std::min(150.0f, ImGui::GetContentRegionAvail().x * 0.42f);
                ImGui::SetNextItemWidth(threshW);
                ImGui::SliderFloat("CMOS Threshold (V)", &logicThresholdV, 0.5f, 4.5f, "%.2f V");

                if (activeGateComp) {
                    SmartSameLine(130.0f);
                    ImGui::Checkbox("Sync Netlist Gate", &autoSyncNetlistGate);
                }

                SmartSameLine(140.0f);
                ImGui::BeginDisabled(autoSyncNetlistGate && activeGateComp != nullptr);
                ImGui::SetNextItemWidth(100.0f);
                ImGui::Combo("Gate", &selectedGateIdx, gateNames, 7);
                ImGui::EndDisabled();

                // Live discrete logic states from latest waveform samples
                double latestVA = plotInputWaveform.empty() ? 0.0 : plotInputWaveform.back();
                double latestVB = plotOutputWaveform.empty() ? 0.0 : plotOutputWaveform.back();
                uint8_t bitA = (latestVA >= logicThresholdV) ? 1 : 0;
                uint8_t bitB = (latestVB >= logicThresholdV) ? 1 : 0;
                uint8_t gateOut = LogicGates::evaluateScalarGate(gateEnums[selectedGateIdx], latestVA, latestVB, logicThresholdV);

                SmartSameLine(200.0f);
                ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(0.3f, 0.95f, 0.7f, 1.0f));
                if (activeGateComp) {
                    ImGui::TextWrapped("| Netlist [%s: %s]  A=%u, Out=%u",
                                       activeGateComp->getName().c_str(), gateNames[selectedGateIdx], bitA, bitB);
                } else {
                    ImGui::TextWrapped("| Virtual Gate: A=%u, B=%u -> %s=%u",
                                       bitA, bitB, gateNames[selectedGateIdx], gateOut);
                }
                ImGui::PopStyleColor();

                float analyzerHeight = std::max(140.0f, ImGui::GetContentRegionAvail().y - 4.0f);

                if (ImPlot::BeginPlot("##digital_logic_analyzer", ImVec2(-1.0f, analyzerHeight))) {
                    ImPlot::SetupAxes("Time (us)", "Stacked Digital Channels");
                    ImPlot::SetupAxesLimits(0.0, plotTimeSteps.empty() ? 200.0 : plotTimeSteps.back(), -0.3, 4.4, ImPlotCond_Always);

                    const double yTicks[] = { 0.0, 0.8, 1.5, 2.3, 3.0, 3.8 };
                    const char* yLabels[] = { "Y:0", "Y:1", "B:0", "B:1", "A:0", "A:1" };
                    ImPlot::SetupAxisTicks(ImAxis_Y1, yTicks, 6, yLabels);

                    if (!plotTimeSteps.empty() && plotTimeSteps.size() == plotInputWaveform.size()) {
                        size_t n = plotTimeSteps.size();
                        std::vector<double> chA(n), chB(n), chGateY(n);

                        for (size_t i = 0; i < n; ++i) {
                            double vA = plotInputWaveform[i];
                            double vB = (i < plotOutputWaveform.size()) ? plotOutputWaveform[i] : 0.0;

                            uint8_t logicA = (vA >= logicThresholdV) ? 1 : 0;
                            uint8_t logicB = (vB >= logicThresholdV) ? 1 : 0;
                            uint8_t logicY = LogicGates::evaluateScalarGate(gateEnums[selectedGateIdx], vA, vB, logicThresholdV);

                            chA[i]     = 3.0 + 0.8 * logicA;
                            chB[i]     = 1.5 + 0.8 * logicB;
                            chGateY[i] = 0.0 + 0.8 * logicY;
                        }

                        PlotStairsStyled("Channel A (Input)",      plotTimeSteps.data(), chA.data(),     static_cast<int>(n), ImVec4(0.2f, 0.75f, 1.0f, 1.0f), 2.5f);
                        PlotStairsStyled("Channel B (Probed Out)", plotTimeSteps.data(), chB.data(),     static_cast<int>(n), ImVec4(1.0f, 0.70f, 0.2f, 1.0f), 2.5f);
                        PlotStairsStyled("Evaluated Gate Y",       plotTimeSteps.data(), chGateY.data(), static_cast<int>(n), ImVec4(0.2f, 0.95f, 0.5f, 1.0f), 3.0f);
                    }

                    if (ImPlot::IsPlotHovered()) {
                        ImPlotPoint mouseCoord = ImPlot::GetPlotMousePos();
                        ImGui::BeginTooltip();
                        ImGui::Text("Time: %.3f us", mouseCoord.x);
                        ImGui::EndTooltip();
                    }
                    ImPlot::EndPlot();
                }
                ImGui::EndTabItem();
            }

            // ================================================================
            // TAB 11: BSIM-CMG MULTI-GATE ID-VGS & GM CURVE TRACER (WIRED TO BSIM.h)
            // ================================================================
            if (ImGui::BeginTabItem("BSIM-CMG Curve Tracer")) {
                static int geomodIdx = 0;        // 0 = Tri-Gate FinFET (GEOMOD=1), 1 = GAA Nanosheet (GEOMOD=2)
                static bool isNmos = true;
                static int nFin = 4;
                static float gateLengthNm = 14.0f;
                static float vdsBias = 0.70f;
                static float vth0 = 0.35f;

                float geoComboW = std::min(220.0f, ImGui::GetContentRegionAvail().x * 0.45f);
                const char* geoItems[] = { "Tri-Gate FinFET (GEOMOD=1)", "GAA Nanosheet / RibbonFET (GEOMOD=2)" };
                ImGui::SetNextItemWidth(geoComboW);
                ImGui::Combo("3D Architecture", &geomodIdx, geoItems, 2);

                SmartSameLine(95.0f);
                ImGui::Checkbox("N-Channel", &isNmos);

                SmartSameLine(130.0f);
                ImGui::SetNextItemWidth(90.0f);
                ImGui::SliderInt("NFIN", &nFin, 1, 20);

                SmartSameLine(155.0f);
                ImGui::SetNextItemWidth(110.0f);
                ImGui::SliderFloat("L (nm)", &gateLengthNm, 3.0f, 45.0f, "%.1f nm");

                SmartSameLine(160.0f);
                ImGui::SetNextItemWidth(110.0f);
                ImGui::SliderFloat("V_DS (V)", &vdsBias, 0.05f, 1.20f, "%.2f V");

                // Configure BsimCmgFet device (uses bsimcmg.osdi if loaded, else Phase-1 analytical kernel)
                BsimCmgParameters bsimParams;
                bsimParams.geomod = (geomodIdx == 0) ? MultiGateGeometry::FINFET_TRIGATE : MultiGateGeometry::GAA_NANOSHEET;
                bsimParams.isNChannel = isNmos;
                bsimParams.NFIN = nFin;
                bsimParams.L = static_cast<double>(gateLengthNm) * 1e-9;
                bsimParams.VTH0 = static_cast<double>(vth0);
                bsimParams.ambientTempCelsius = netlistPtr ? netlistPtr->getTemperatureCelsius() : 27.0;

                ComponentType devSubType = (geomodIdx == 0) ? ComponentType::FINFET : ComponentType::GAA_FET;
                // Terminals: Drain=Node 1, Gate=Node 2, Source=GND, Bulk=GND
                BsimCmgFet probeFet("M_TRACE", { NetNode{1}, NetNode{2}, NetNode{0}, NetNode{0} }, devSubType, bsimParams);

                constexpr int sweepPts = 80;
                std::vector<double> vgsAxis(sweepPts), idsMicroAmp(sweepPts), gmMicroSiemens(sweepPts);
                double maxIds = 0.0;
                double peakGm = 0.0;

                double polarity = isNmos ? 1.0 : -1.0;
                std::vector<double> sweepState(2, 0.0);
                sweepState[0] = polarity * static_cast<double>(vdsBias); // V_D = +V_DS (NMOS) or -V_DS (PMOS)
                SimulationContext simCtx = netlistPtr
                    ? netlistPtr->makeSimulationContext(sweepState, 0.0, 0, 0.0)
                    : SimulationContext{ sweepState, 0.0, 0, 0.0 };

                for (int i = 0; i < sweepPts; ++i) {
                    double vgs = polarity * ((1.0 * i) / (sweepPts - 1)); // Sweep 0 -> +1V (NMOS) or 0 -> -1V (PMOS)
                    vgsAxis[i] = std::abs(vgs);
                    sweepState[1] = vgs;

                    double ids = std::abs(probeFet.calculateCurrent(simCtx));
                    idsMicroAmp[i] = ids * 1e6; // Convert A -> uA
                    if (idsMicroAmp[i] > maxIds) maxIds = idsMicroAmp[i];
                }

                // Compute transconductance gm = dI_D / dV_GS via central finite differences
                for (int i = 0; i < sweepPts; ++i) {
                    int iPrev = std::max(0, i - 1);
                    int iNext = std::min(sweepPts - 1, i + 1);
                    double dV = vgsAxis[iNext] - vgsAxis[iPrev];
                    double dI = (idsMicroAmp[iNext] - idsMicroAmp[iPrev]) * 1e-6;
                    gmMicroSiemens[i] = (dV > 1e-9) ? (dI / dV) * 1e6 : 0.0; // uS
                    if (gmMicroSiemens[i] > peakGm) peakGm = gmMicroSiemens[i];
                }

                float footerReserveH = ImGui::GetTextLineHeightWithSpacing() + 4.0f;
                float availW = ImGui::GetContentRegionAvail().x;
                float bsimTotalH = std::max(120.0f, ImGui::GetContentRegionAvail().y - footerReserveH);

                // Side-by-side when wide (>= 580px), stacked vertically when narrow
                bool sideBySideBsim = (availW >= 580.0f);
                float leftBsimW  = sideBySideBsim ? ((availW - ImGui::GetStyle().ItemSpacing.x) * 0.5f) : availW;
                float leftBsimH  = sideBySideBsim ? bsimTotalH : std::max(115.0f, bsimTotalH * 0.50f - 2.0f);
                float rightBsimH = sideBySideBsim ? bsimTotalH : std::max(115.0f, bsimTotalH * 0.50f - 2.0f);

                // Left / Top Plot: Drain Current I_D vs V_GS
                if (ImPlot::BeginPlot("Transfer Curve I_D vs V_GS", ImVec2(leftBsimW, leftBsimH))) {
                    ImPlot::SetupAxes("Gate-Source Voltage V_GS (V)", "Drain Current I_D (uA)", ImPlotAxisFlags_AutoFit, ImPlotAxisFlags_AutoFit);
                    PlotLineStyled("I_D (uA)", vgsAxis.data(), idsMicroAmp.data(), sweepPts, ImVec4(0.20f, 0.90f, 0.85f, 1.0f), 2.8f);
                    ImPlot::EndPlot();
                }

                if (sideBySideBsim) {
                    ImGui::SameLine();
                }

                // Right / Bottom Plot: Transconductance g_m vs V_GS
                if (ImPlot::BeginPlot("Transconductance g_m vs V_GS", ImVec2(-1.0f, rightBsimH))) {
                    ImPlot::SetupAxes("Gate-Source Voltage V_GS (V)", "Transconductance g_m (uS)", ImPlotAxisFlags_AutoFit, ImPlotAxisFlags_AutoFit);
                    PlotLineStyled("g_m (uS)", vgsAxis.data(), gmMicroSiemens.data(), sweepPts, ImVec4(1.0f, 0.65f, 0.25f, 1.0f), 2.8f);
                    ImPlot::EndPlot();
                }

                ImGui::TextWrapped("Backend: %s  |  W_eff: %.1f nm  |  I_on (Vgs=1V): %.2f uA  |  Peak g_m: %.2f uS",
                                   probeFet.isUsingOsdi() ? "BSIM-CMG 112.1.0 (OSDI v0.4)" : "Built-In Phase-1 Multi-Gate Kernel",
                                   probeFet.getEffectiveWidth() * 1e9, maxIds, peakGm);

                ImGui::EndTabItem();
            }

            // ================================================================
            // TAB 12: AI CIRCUIT SIZING OPTIMIZER (SURROGATE-ASSISTED OPENMP RL)
            // ================================================================
            if (ImGui::BeginTabItem("AI Circuit Sizing RL")) {
                static int rlGeomIdx = 0;          // 0 = Tri-Gate FinFET, 1 = GAA Nanosheet
                static int rlGenerations = 20;
                static int rlPopSize = 24;
                static float targetFtGhz = 120.0f;
                static bool useSurrogate = true;
                static bool rl3dDtcoMode = true;   // Co-optimize 2-Tier 3D-IC + TSV + Junction Temp
                static bool rlUseBspdnSoic = true; // Use BSPDN + SoIC hybrid bond thermal resistance
                static bool rlUseSowGrid = false;  // Evaluate 3x3 System-on-Wafer (SoW) reticle crosstalk

                static bool hasRlResult = false;
                static freyalab::SizingEpisodeResult lastRlResult;
                static std::vector<double> genAxis;
                static double optIonUa = 0.0, optPeakGmUs = 0.0, optFtGhz = 0.0;
                static double optTsvDroopMv = 0.0, optTsvDelayPs = 0.0, optTier1TempC = 27.0;
                static bool lastRunWas3dDtco = false;

                float techComboW = std::min(210.0f, ImGui::GetContentRegionAvail().x * 0.45f);
                const char* rlGeoItems[] = { "Tri-Gate FinFET (GEOMOD=1)", "GAA Nanosheet / RibbonFET (GEOMOD=2)" };
                ImGui::SetNextItemWidth(techComboW);
                ImGui::Combo("Target Tech", &rlGeomIdx, rlGeoItems, 2);

                SmartSameLine(135.0f);
                ImGui::SetNextItemWidth(95.0f);
                ImGui::SliderInt("Gens", &rlGenerations, 5, 60);

                SmartSameLine(155.0f);
                ImGui::SetNextItemWidth(95.0f);
                ImGui::SliderInt("Pop/Gen", &rlPopSize, 8, 64);

                SmartSameLine(160.0f);
                ImGui::SetNextItemWidth(105.0f);
                ImGui::SliderFloat("Min f_T", &targetFtGhz, 20.0f, 350.0f, "%.0f GHz");

                SmartSameLine(115.0f);
                ImGui::Checkbox("MLP Surrogate", &useSurrogate);

                SmartSameLine(135.0f);
                ImGui::Checkbox("3D-IC+TSV+Thermal", &rl3dDtcoMode);

                if (rl3dDtcoMode) {
                    SmartSameLine(115.0f);
                    ImGui::Checkbox("BSPDN+SoIC", &rlUseBspdnSoic);

                    SmartSameLine(125.0f);
                    if (ImGui::Checkbox("3x3 SoW Reticle", &rlUseSowGrid) && rlUseSowGrid) {
                        rlUseBspdnSoic = true; // SoW inherently includes wafer backside PDN + hybrid bonding
                    }
                }

                SmartSameLine(145.0f);
                if (ImGui::Button("Run OpenMP RL Sizing")) {
                    std::vector<freyalab::DesignParamSpec> space;
                    if (rl3dDtcoMode) {
                        space = {
                            {"NFIN_D0", 1.0,    16.0,    true},   // Tier 0 Driver Fin/Sheet Count
                            {"NFIN_D1", 1.0,    16.0,    true},   // Tier 1 Receiver Fin/Sheet Count
                            {"L_GATE",  5e-9,   30e-9,   false},  // Physical Gate Length (5 nm - 30 nm)
                            {"VDD",     0.50,   1.00,    false},  // Supply Voltage (0.50 V - 1.00 V)
                            {"R_TSV",   0.015,  0.250,   false},  // Vertical TSV Resistance (15 mOhm - 250 mOhm)
                            {"C_OX",    10e-15, 120e-15, false}   // TSV Oxide Liner Capacitance (10 fF - 120 fF)
                        };
                    } else {
                        space = {
                            {"NFIN",   1.0,   16.0,   true},
                            {"L_GATE", 5e-9,  30e-9,  false},
                            {"VDD",    0.50,  1.00,   false}
                        };
                    }

                    const MultiGateGeometry selGeo = (rlGeomIdx == 0)
                        ? MultiGateGeometry::FINFET_TRIGATE
                        : MultiGateGeometry::GAA_NANOSHEET;
                    const ComponentType selSubType = (rlGeomIdx == 0)
                        ? ComponentType::FINFET
                        : ComponentType::GAA_FET;
                    const double ambTempC = netlistPtr ? netlistPtr->getTemperatureCelsius() : 27.0;
                    const double reqFtHz  = static_cast<double>(targetFtGhz) * 1e9;
                    const bool is3dMode   = rl3dDtcoMode;
                    const bool useBspdn   = rlUseBspdnSoic;
                    const bool useSow     = rlUseSowGrid;

                    auto evalDeviceFom = [&](const std::vector<double>& p) -> double {
                        if (!is3dMode) {
                            BsimCmgParameters bp;
                            bp.geomod = selGeo;
                            bp.isNChannel = true;
                            bp.NFIN = static_cast<int>(std::round(p[0]));
                            bp.L = p[1];
                            bp.ambientTempCelsius = ambTempC;

                            BsimCmgFet fet("M_RL", { NetNode{1}, NetNode{2}, NetNode{0}, NetNode{0} }, selSubType, bp);

                            double vdd = p[2];
                            double iOn  = std::max(1e-15, std::abs(fet.calculateCurrent(SimulationContext{ {vdd, vdd}, 0.0, 0, 0.0 })));
                            double iOff = std::max(1e-13, std::abs(fet.calculateCurrent(SimulationContext{ {vdd, 0.0}, 0.0, 0, 0.0 })));
                            double iHi  = std::abs(fet.calculateCurrent(SimulationContext{ {vdd, std::min(1.2, vdd + 0.005)}, 0.0, 0, 0.0 }));
                            double iLo  = std::abs(fet.calculateCurrent(SimulationContext{ {vdd, std::max(0.0, vdd - 0.005)}, 0.0, 0, 0.0 }));

                            double gm  = std::max(1e-9, (iHi - iLo) / 0.010);
                            double cgg = std::max(1e-18, 2.2e-15 * fet.getEffectiveWidth() * (bp.L / 14e-9) * 1e6);
                            double ft  = gm / (2.0 * M_PI * cgg);

                            double ftPenalty = (ft < reqFtHz) ? std::pow((reqFtHz - ft) / reqFtHz, 2.0) * 50.0 : 0.0;
                            return (std::log10(iOn / iOff) * (ft * 1e-9)) / (vdd * vdd + 0.05) - ftPenalty;
                        }

                        // --- 3D-IC Multi-Tier + TSV + Electro-Thermal Co-Evaluation ---
                        int nfinD0   = static_cast<int>(std::round(p[0]));
                        int nfinD1   = static_cast<int>(std::round(p[1]));
                        double lGate = p[2];
                        double vdd   = p[3];
                        double rTsv  = p[4];
                        double cOx   = p[5];

                        // 1. Estimate stacked Tier 0 & Tier 1 power & self-heating (with optional 3x3 SoW neighbor crosstalk)
                        double rThBase = useSow ? 1450.0 : (useBspdn ? 1800.0 : 2600.0);
                        double rThBond = useSow ?  380.0 : (useBspdn ?  450.0 : 1250.0);
                        double sowNeighborFactor = useSow ? 1.32 : 1.0;

                        BsimCmgParameters bp0, bp1;
                        bp0.geomod = selGeo; bp0.isNChannel = true; bp0.NFIN = nfinD0; bp0.L = lGate; bp0.ambientTempCelsius = ambTempC;
                        bp1.geomod = selGeo; bp1.isNChannel = true; bp1.NFIN = nfinD1; bp1.L = lGate; bp1.ambientTempCelsius = ambTempC;

                        BsimCmgFet fet0("M_D0", { NetNode{1}, NetNode{2}, NetNode{0}, NetNode{0} }, selSubType, bp0);
                        BsimCmgFet fet1("M_D1", { NetNode{3}, NetNode{4}, NetNode{0}, NetNode{0} }, selSubType, bp1);

                        double iOn0Nom = std::max(1e-15, std::abs(fet0.calculateCurrent(SimulationContext{ {vdd, vdd}, 0.0, 0, 0.0 })));
                        double iOn1Nom = std::max(1e-15, std::abs(fet1.calculateCurrent(SimulationContext{ {vdd, vdd}, 0.0, 0, 0.0 })));

                        double pTier0  = 0.25 * vdd * iOn0Nom * 120.0;
                        double pTier1  = 0.25 * vdd * iOn1Nom * 120.0;
                        double tTier0C = ambTempC + rThBase * sowNeighborFactor * (pTier0 + pTier1);
                        double tTier1C = tTier0C + rThBond * pTier1;

                        // 2. Re-evaluate Tier 0 & Tier 1 devices at their solved stacked junction temperatures
                        bp0.ambientTempCelsius = tTier0C;
                        bp1.ambientTempCelsius = tTier1C;
                        fet0.setAmbientTemperature(tTier0C);
                        fet1.setAmbientTemperature(tTier1C);

                        double vddTier1 = std::max(0.35, vdd - (iOn1Nom * 64.0 * rTsv));
                        double iOn0  = std::max(1e-15, std::abs(fet0.calculateCurrent(SimulationContext{ {vdd, vdd}, 0.0, 0, 0.0 })));
                        double iOff0 = std::max(1e-13, std::abs(fet0.calculateCurrent(SimulationContext{ {vdd, 0.0}, 0.0, 0, 0.0 })));
                        double iOn1  = std::max(1e-15, std::abs(fet1.calculateCurrent(SimulationContext{ {vddTier1, vddTier1}, 0.0, 0, 0.0 })));
                        double iOff1 = std::max(1e-13, std::abs(fet1.calculateCurrent(SimulationContext{ {vddTier1, 0.0}, 0.0, 0, 0.0 })));

                        double iHi1 = std::abs(fet1.calculateCurrent(SimulationContext{ {vddTier1, std::min(1.2, vddTier1 + 0.005)}, 0.0, 0, 0.0 }));
                        double iLo1 = std::abs(fet1.calculateCurrent(SimulationContext{ {vddTier1, std::max(0.0, vddTier1 - 0.005)}, 0.0, 0, 0.0 }));
                        double gm1  = std::max(1e-9, (iHi1 - iLo1) / 0.010);

                        double cgg1 = std::max(1e-18, 2.2e-15 * fet1.getEffectiveWidth() * (lGate / 14e-9) * 1e6);

                        // Effective inter-tier cutoff frequency including TSV RC loading
                        double tsvRcDelay = rTsv * (cOx + cgg1);
                        double ftEff = gm1 / (2.0 * M_PI * (cgg1 + 0.5 * cOx) + 2.0 * M_PI * gm1 * tsvRcDelay);
                        // Multi-objective DTCO penalties: f_T shortfall, Tier-1 hotspot > 85 C, and TSV IR-droop > 5% VDD
                        double ftPenalty    = (ftEff < reqFtHz) ? std::pow((reqFtHz - ftEff) / reqFtHz, 2.0) * 50.0 : 0.0;
                        double tempPenalty  = (tTier1C > 85.0) ? std::pow((tTier1C - 85.0) / 25.0, 2.0) * 35.0 : 0.0;
                        double droopRatio   = (vdd - vddTier1) / std::max(0.1, vdd);
                        double droopPenalty = (droopRatio > 0.05) ? std::pow((droopRatio - 0.05) / 0.05, 2.0) * 30.0 : 0.0;

                        double avgLogIonIoff = 0.5 * (std::log10(iOn0 / iOff0) + std::log10(iOn1 / iOff1));
                        return (avgLogIonIoff * (ftEff * 1e-9)) / (vdd * vdd + 0.05) - ftPenalty - tempPenalty - droopPenalty;
                    };

                    freyalab::ParallelCircuitSizerRL optimizer(space, 20261124ULL);
                    lastRlResult = optimizer.optimize(evalDeviceFom, rlGenerations, rlPopSize,
                                                      std::max(2, rlPopSize / 4), useSurrogate);
                    lastRunWas3dDtco = is3dMode;

                    genAxis.resize(lastRlResult.bestRewardHistory.size());
                    for (size_t g = 0; g < genAxis.size(); ++g) {
                        genAxis[g] = static_cast<double>(g + 1);
                    }

                    // Re-evaluate optimal point for clean telemetry readout
                    if (!is3dMode && lastRlResult.bestParams.size() >= 3) {
                        BsimCmgParameters bpOpt;
                        bpOpt.geomod = selGeo;
                        bpOpt.isNChannel = true;
                        bpOpt.NFIN = static_cast<int>(std::round(lastRlResult.bestParams[0]));
                        bpOpt.L = lastRlResult.bestParams[1];
                        bpOpt.ambientTempCelsius = ambTempC;
                        BsimCmgFet optFet("M_OPT", { NetNode{1}, NetNode{2}, NetNode{0}, NetNode{0} }, selSubType, bpOpt);

                        double vddOpt = lastRlResult.bestParams[2];
                        optIonUa = std::abs(optFet.calculateCurrent(SimulationContext{ {vddOpt, vddOpt}, 0.0, 0, 0.0 })) * 1e6;
                        double iHi = std::abs(optFet.calculateCurrent(SimulationContext{ {vddOpt, vddOpt + 0.005}, 0.0, 0, 0.0 }));
                        double iLo = std::abs(optFet.calculateCurrent(SimulationContext{ {vddOpt, vddOpt - 0.005}, 0.0, 0, 0.0 }));
                        optPeakGmUs = ((iHi - iLo) / 0.010) * 1e6;
                        double cggOpt = std::max(1e-18, 2.2e-15 * optFet.getEffectiveWidth() * (bpOpt.L / 14e-9) * 1e6);
                        optFtGhz = ((optPeakGmUs * 1e-6) / (2.0 * M_PI * cggOpt)) * 1e-9;
                        optTsvDroopMv = 0.0;
                        optTsvDelayPs = 0.0;
                        optTier1TempC = ambTempC;
                    } else if (is3dMode && lastRlResult.bestParams.size() >= 6) {
                        int nfinD0   = static_cast<int>(std::round(lastRlResult.bestParams[0]));
                        int nfinD1   = static_cast<int>(std::round(lastRlResult.bestParams[1]));
                        double lGate = lastRlResult.bestParams[2];
                        double vdd   = lastRlResult.bestParams[3];
                        double rTsv  = lastRlResult.bestParams[4];
                        double cOx   = lastRlResult.bestParams[5];

                        double rThBase = useSow ? 1450.0 : (useBspdn ? 1800.0 : 2600.0);
                        double rThBond = useSow ?  380.0 : (useBspdn ?  450.0 : 1250.0);
                        double sowNeighborFactor = useSow ? 1.32 : 1.0;

                        BsimCmgParameters bp0, bp1;
                        bp0.geomod = selGeo; bp0.isNChannel = true; bp0.NFIN = nfinD0; bp0.L = lGate; bp0.ambientTempCelsius = ambTempC;
                        bp1.geomod = selGeo; bp1.isNChannel = true; bp1.NFIN = nfinD1; bp1.L = lGate; bp1.ambientTempCelsius = ambTempC;
                        BsimCmgFet fet0("M_OPT0", { NetNode{1}, NetNode{2}, NetNode{0}, NetNode{0} }, selSubType, bp0);
                        BsimCmgFet fet1("M_OPT1", { NetNode{3}, NetNode{4}, NetNode{0}, NetNode{0} }, selSubType, bp1);

                        double iOn0Nom = std::max(1e-15, std::abs(fet0.calculateCurrent(SimulationContext{ {vdd, vdd}, 0.0, 0, 0.0 })));
                        double iOn1Nom = std::max(1e-15, std::abs(fet1.calculateCurrent(SimulationContext{ {vdd, vdd}, 0.0, 0, 0.0 })));
                        double tTier0C = ambTempC + rThBase * sowNeighborFactor * (0.25 * vdd * (iOn0Nom + iOn1Nom) * 120.0);
                        optTier1TempC  = tTier0C + rThBond * (0.25 * vdd * iOn1Nom * 120.0);

                        fet1.setAmbientTemperature(optTier1TempC);
                        optTsvDroopMv = (iOn1Nom * 64.0 * rTsv) * 1e3;
                        double vddTier1 = std::max(0.35, vdd - (optTsvDroopMv * 1e-3));
                        optIonUa = std::abs(fet1.calculateCurrent(SimulationContext{ {vddTier1, vddTier1}, 0.0, 0, 0.0 })) * 1e6;
                        double iHi1 = std::abs(fet1.calculateCurrent(SimulationContext{ {vddTier1, std::min(1.2, vddTier1 + 0.005)}, 0.0, 0, 0.0 }));
                        double iLo1 = std::abs(fet1.calculateCurrent(SimulationContext{ {vddTier1, std::max(0.0, vddTier1 - 0.005)}, 0.0, 0, 0.0 }));
                        optPeakGmUs = ((iHi1 - iLo1) / 0.010) * 1e6;

                        double cgg1 = std::max(1e-18, 2.2e-15 * fet1.getEffectiveWidth() * (lGate / 14e-9) * 1e6);
                        optTsvDelayPs = (rTsv * (cOx + cgg1)) * 1e12;
                        double ftEff = (optPeakGmUs * 1e-6) / (2.0 * M_PI * (cgg1 + 0.5 * cOx) + 2.0 * M_PI * (optPeakGmUs * 1e-6) * (optTsvDelayPs * 1e-12));
                        optFtGhz = ftEff * 1e-9;
                    }
                    hasRlResult = true;
                }

                float rlTotalH = std::max(120.0f, ImGui::GetContentRegionAvail().y - 4.0f);
                float rlAvailW = ImGui::GetContentRegionAvail().x;

                // Side-by-side when wide (>= 620px), stacked vertically when narrow
                bool sideBySideRl = (rlAvailW >= 620.0f);
                float leftRlPlotW  = sideBySideRl ? (rlAvailW * 0.56f) : rlAvailW;
                float leftRlPlotH  = sideBySideRl ? rlTotalH : std::max(115.0f, rlTotalH * 0.52f - 2.0f);
                float rightRlReadH = sideBySideRl ? rlTotalH : std::max(115.0f, rlTotalH * 0.48f - 2.0f);

                // Left / Top Plot: RL Policy Reward Convergence Curve
                if (ImPlot::BeginPlot("RL Policy Optimization Convergence", ImVec2(leftRlPlotW, leftRlPlotH))) {
                    ImPlot::SetupAxes("Generation", "Figure-of-Merit Reward", ImPlotAxisFlags_AutoFit, ImPlotAxisFlags_AutoFit);

                    int nGen = static_cast<int>(genAxis.size());
                    if (hasRlResult && nGen > 0) {
                        if (static_cast<int>(lastRlResult.bestRewardHistory.size()) >= nGen) {
                            PlotLineStyled("Best Episode Reward", genAxis.data(), lastRlResult.bestRewardHistory.data(),
                                           nGen, ImVec4(0.20f, 0.95f, 0.55f, 1.0f), 2.8f);
                        }
                        if (static_cast<int>(lastRlResult.meanRewardHistory.size()) >= nGen) {
                            PlotLineStyled("Mean Population Reward", genAxis.data(), lastRlResult.meanRewardHistory.data(),
                                           nGen, ImVec4(0.30f, 0.75f, 1.0f, 1.0f), 2.0f);
                        }
                    }
                    ImPlot::EndPlot();
                }

                if (sideBySideRl) {
                    ImGui::SameLine();
                }

                // Right / Bottom Panel: Optimal Discovered Sizing & Surrogate Diagnostics
                ImGui::BeginChild("RlOptimalReadout", ImVec2(-1.0f, rightRlReadH), ImGuiChildFlags_Borders);
                ImGui::SeparatorText(lastRunWas3dDtco ? "Optimal 3D-IC + TSV + DTCO Sizing" : "Optimal Multi-Gate Geometry");
                if (!hasRlResult || lastRlResult.bestParams.size() < 3) {
                    ImGui::TextWrapped("Click 'Run OpenMP RL Sizing' to co-optimize multi-gate geometry, vertical TSV parasitics, and junction temperature across OpenMP threads.");
                } else {
                    ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(0.25f, 0.95f, 0.65f, 1.0f));
                    ImGui::TextWrapped("Best FoM Reward : %.3f", lastRlResult.bestReward);
                    ImGui::PopStyleColor();
                    ImGui::Separator();

                    if (lastRunWas3dDtco && lastRlResult.bestParams.size() >= 6) {
                        ImGui::TextWrapped("Tier-0 NFIN_D0  : %d fins/sheets", static_cast<int>(std::round(lastRlResult.bestParams[0])));
                        ImGui::TextWrapped("Tier-1 NFIN_D1  : %d fins/sheets", static_cast<int>(std::round(lastRlResult.bestParams[1])));
                        ImGui::TextWrapped("Optimal L_gate  : %.2f nm", lastRlResult.bestParams[2] * 1e9);
                        ImGui::TextWrapped("Optimal V_DD    : %.3f V", lastRlResult.bestParams[3]);
                        ImGui::TextWrapped("Optimal R_TSV   : %.1f mOhm", lastRlResult.bestParams[4] * 1e3);
                        ImGui::TextWrapped("Optimal C_ox    : %.1f fF", lastRlResult.bestParams[5] * 1e15);
                        ImGui::Separator();
                        ImGui::TextWrapped("TSV IR-Droop    : %.2f mV", optTsvDroopMv);
                        ImGui::TextWrapped("TSV RC Delay    : %.2f ps", optTsvDelayPs);
                        const char* pkgTag = rlUseSowGrid ? "3x3 SoW" : (rlUseBspdnSoic ? "BSPDN+SoIC" : "Micro-Bump");
                        ImGui::TextWrapped("Tier-1 T_junc   : %.1f C (%s)", optTier1TempC, pkgTag);


                    } else {
                        ImGui::TextWrapped("Optimal NFIN    : %d fins/sheets", static_cast<int>(std::round(lastRlResult.bestParams[0])));
                       ImGui::TextWrapped("Optimal L_gate  : %.2f nm", lastRlResult.bestParams[1] * 1e9);
                        ImGui::TextWrapped("Optimal V_DD    : %.3f V", lastRlResult.bestParams[2]);
                    }
                    ImGui::Separator();
                    ImGui::TextWrapped("Drive I_on      : %.2f uA", optIonUa);
                    ImGui::TextWrapped("Peak g_m        : %.2f uS", optPeakGmUs);
                    ImGui::TextWrapped("Eff. Cutoff f_T : %.1f GHz", optFtGhz);
                    ImGui::Separator();
                    ImGui::TextWrapped("SPICE Evals     : %d (OpenMP)", lastRlResult.totalSimulations);
                    ImGui::TextWrapped("MLP Surrogate   : %s (MSE: %.4f)",
                                       useSurrogate ? "Active" : "Off", lastRlResult.surrogateFinalMse);

                    ImGui::Spacing();
                    ImGui::PushStyleVar(ImGuiStyleVar_FrameRounding, 14.0f);
                    ImGui::PushStyleColor(ImGuiCol_Button,        ImVec4(0.15f, 0.52f, 0.38f, 0.95f));
                    ImGui::PushStyleColor(ImGuiCol_ButtonHovered, ImVec4(0.20f, 0.66f, 0.48f, 1.00f));
                    ImGui::PushStyleColor(ImGuiCol_ButtonActive,  ImVec4(0.12f, 0.42f, 0.30f, 1.00f));

                    if (ImGui::Button("Apply .PARAM to Editor", ImVec2(-1.0f, 30.0f))) {
                        std::ostringstream paramBlock;
                        paramBlock << "* --- RL Optimal DTCO .PARAM ---\n";
                        if (lastRunWas3dDtco && lastRlResult.bestParams.size() >= 6) {
                            paramBlock << ".PARAM NFIN_D0=" << static_cast<int>(std::round(lastRlResult.bestParams[0]))
                                       << " NFIN_D1="      << static_cast<int>(std::round(lastRlResult.bestParams[1]))
                                       << " L_GATE="       << std::scientific << std::setprecision(4) << lastRlResult.bestParams[2]
                                       << " VDD="          << std::fixed << std::setprecision(4) << lastRlResult.bestParams[3]
                                       << " R_TSV="        << std::fixed << std::setprecision(4) << lastRlResult.bestParams[4]
                                       << " C_OX="         << std::scientific << std::setprecision(4) << lastRlResult.bestParams[5]
                                       << "\n";
                        } else {
                            paramBlock << ".PARAM NFIN="    << static_cast<int>(std::round(lastRlResult.bestParams[0]))
                                       << " L_GATE="       << std::scientific << std::setprecision(4) << lastRlResult.bestParams[1]
                                       << " VDD="          << std::fixed << std::setprecision(4) << lastRlResult.bestParams[2]
                                       << "\n";
                        }
                        paramBlock << "* ------------------------------\n";

                        std::string snippet = paramBlock.str();
                        ImGui::SetClipboardText(snippet.c_str());

                        // Hapus blok RL .PARAM lama jika sudah ada agar tidak duplikat
                        const std::string markerStart = "* --- RL Optimal DTCO .PARAM ---\n";
                        const std::string markerEnd   = "* ------------------------------\n";
                        size_t posStart = rawNetlistBuffer.find(markerStart);
                        if (posStart != std::string::npos) {
                            size_t posEnd = rawNetlistBuffer.find(markerEnd, posStart);
                            if (posEnd != std::string::npos) {
                                rawNetlistBuffer.erase(posStart, (posEnd + markerEnd.size()) - posStart);
                            }
                        }

                        // Sisipkan tepat setelah baris pertama (title card) netlist
                        size_t firstNewline = rawNetlistBuffer.find('\n');
                        if (firstNewline != std::string::npos) {
                            rawNetlistBuffer.insert(firstNewline + 1, snippet);
                        } else {
                            rawNetlistBuffer = snippet + rawNetlistBuffer;
                        }

                        std::memset(textBuffer, 0, sizeof(textBuffer));
                        std::strncpy(textBuffer, rawNetlistBuffer.c_str(),
                                     std::min(sizeof(textBuffer) - 1, rawNetlistBuffer.length()));
                        synchronizeVisualsFromNetlist();
                        if (!isSimulationPaused && g_netlistParseSuccess) {
                            executeActiveSimulation();
                        }
                    }

                    ImGui::PopStyleColor(3);
                    ImGui::PopStyleVar();
                }
                ImGui::EndChild();

                ImGui::EndTabItem();
            }

            ImGui::EndTabBar();
        }
        ImGui::End();

        // Swap full viewport back-buffer states
        glViewport(0, 0, windowWidth, windowHeight);
        ImGui::Render();
        ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
        glfwSwapBuffers(window);

        // Render secondary 3D PCB OpenGL window if open
        freyalab::Pcb3DViewer::updateAndRender(window, visualComponents, g_dcOperatingState);
    }

    // ============================================================================
    // APPLICATION TERMINATION RECOVERY AND RESOURCE CLEANUP PROTOCOLS
    // ============================================================================
    freyalab::Pcb3DViewer::shutdown(window);
    glfwMakeContextCurrent(window);
    visualComponents.clear();
    plotTimeSteps.clear();
    plotInputWaveform.clear();
    plotOutputWaveform.clear();
    plotFrequencies.clear();
    plotBodeMagnitudeDb.clear();
    plotNyquistReal.clear();
    plotNyquistImag.clear();
    g_latestAcNodePhasors.clear();
    g_latestAcNodePhasors.shrink_to_fit();
    g_dcOperatingState.clear();
    g_dcOperatingState.shrink_to_fit();


    // 1. Delete OpenGL resources while the OpenGL context is still active
    if (globalVBO != 0) {
        glDeleteBuffers(1, &globalVBO);
        globalVBO = 0;
    }
    if (globalVAO != 0) {
        glDeleteVertexArrays(1, &globalVAO);
        globalVAO = 0;
    }
    if (shaderProgram != 0) {
        glDeleteProgram(shaderProgram);
        shaderProgram = 0;
    }

    // 2. Shut down renderer & platform backends first
    ImGui_ImplOpenGL3_Shutdown();
    ImGui_ImplGlfw_Shutdown();

    // 3. Destroy ImPlot context, detach it, then destroy ImGui context
    ImPlot::DestroyContext();
    ImPlot::SetCurrentContext(nullptr);
    ImGui::DestroyContext();
    ImGui::SetCurrentContext(nullptr);

    // 4. Destroy the window and terminate GLFW
    glfwDestroyWindow(window);
    window = nullptr;
    glfwTerminate();

    // 5. Remove the temporary netlist file from disk to keep the workspace clean
    std::remove("tmp_gui_netlist.ckt");
}
