// VisualizationMultiPhysics.cpp
#include "freyalab/VisualizationElectroThermal.h"
#include "freyalab/Netlist.h"
#include "freyalab/KLU.h"
#include "freyalab/CircuitComponents.h"
#include "freyalab/PulseCircuit.h"
#include "freyalab/ACCircuit.h"
#include "freyalab/DCCircuit.h"
#include "freyalab/ElectroThermal.h"
#include "freyalab/ElectroMechanical.h"
#include "freyalab/ElectromagneticSimulation.h"
#include "freyalab/SimulationWorkspace.h"
#include "freyalab/ElectronicsReliability.h"
#include "freyalab/LayoutGeometry.h"
#include "freyalab/PiezoelectricMems.h"
#include "freyalab/ElectroChemicalSolver.h"
#include "freyalab/OpticsPhotonics.h"
#include "freyalab/StopOpticsSolver.h"
#include "freyalab/PlasmaPhysicsSolver.h"
#include "freyalab/SmartMaterialsCoupling.h"
#include "freyalab/MultibodyDynamics.h"
#include <freyalab/glad/glad.h>
#include <GLFW/glfw3.h>
#include "freyalab/imgui/imgui.h"
#include "freyalab/imgui/imgui_impl_glfw.h"
#include "freyalab/imgui/imgui_impl_opengl3.h"
#include <gtk-3.0/gtk/gtk.h>
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include <array>
#include <cfloat>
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
// FREYALAB VISUALIZER CONSTRUCTORS & PARSER STATE
// ============================================================================
FreyaLabVisualizer::FreyaLabVisualizer(Netlist* netlistInstance)
    : netlistPtr(netlistInstance),
      selectedCompName(""),
      zoomLevel(1.0f),
      scrollOffsetX(0.0f),
      scrollOffsetY(0.0f),
      stimPulseWidth(10.0f),
      stimPulsePeriod(20.0f) {}

FreyaLabVisualizer::FreyaLabVisualizer(Netlist& netlistInstance) : FreyaLabVisualizer(&netlistInstance) {}

static bool g_netlistParseSuccess = true;
static std::string g_parserErrorMessage = "";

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
    float dx = x2 - x1;
    float dy = y2 - y1;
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
        // SPICE order: Pin 0 = Out Y (60, 0), Pin 1 = In A (-60, -12), Pin 2 = In B (-60, 12)
        return { toWorld(60.0f, 0.0f), toWorld(-60.0f, -12.0f), toWorld(-60.0f, 12.0f) };
    }
    if (vc.typeStr == "NOT") {
        // SPICE order: Pin 0 = Out Y (60, 0), Pin 1 = In A (-60, 0)
        return { toWorld(60.0f, 0.0f), toWorld(-60.0f, 0.0f) };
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

        auto rotPt = [&](float lx, float ly) -> std::pair<float, float> {
            return { cx + lx * cosA - ly * sinA, cy + lx * sinA + ly * cosA };
        };

        auto drawLocalLine = [&](float x1, float y1, float x2, float y2, float r, float g, float b, float thick) {
            auto p1 = rotPt(x1, y1);
            auto p2 = rotPt(x2, y2);
            appendLineGL(vertices, p1.first, p1.second, p2.first, p2.second, r, g, b, thick);
        };

        auto drawLocalCircle = [&](float lx, float ly, float radius, float r, float g, float b, int segs = 16) {
            auto p = rotPt(lx, ly);
            appendCircleGL(vertices, p.first, p.second, radius, r, g, b, segs);
        };

        float thick = vc.isSelected ? 3.0f : 2.2f;
        float leadR = 0.78f, leadG = 0.80f, leadB = 0.85f;

        float r = vc.isSelected ? 1.0f : 0.30f;
        float g = vc.isSelected ? 0.85f : 0.75f;
        float b = vc.isSelected ? 0.20f : 0.95f;

        auto addLine = [&](float x1, float y1, float x2, float y2) {
            drawLocalLine(x1, y1, x2, y2, r, g, b, thick);
        };

        bool isThreeTerminal = false;

        // A. RESISTOR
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
        // B. CAPACITOR
        else if (vc.typeStr == "Capacitor") {
            if (!vc.isSelected) { r = 0.25f; g = 0.85f; b = 0.95f; }
            drawLocalLine(-60.0f, 0.0f, -7.0f, 0.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine(  7.0f, 0.0f, 60.0f, 0.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine(-7.0f, -18.0f, -7.0f, 18.0f, r, g, b, thick + 0.6f);
            drawLocalLine( 7.0f, -18.0f,  7.0f, 18.0f, r, g, b, thick + 0.6f);
        }
        // C. INDUCTOR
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
        // D. VOLTAGE SOURCE
        else if (vc.typeStr == "V_Source") {
            if (!vc.isSelected) { r = 0.30f; g = 0.95f; b = 0.50f; }
            drawLocalLine(-60.0f, 0.0f, -22.0f, 0.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine( 22.0f, 0.0f,  60.0f, 0.0f, leadR, leadG, leadB, 2.0f);

            int segs = 24;
            float radCircle = 22.0f;
            for (int s = 0; s < segs; ++s) {
                float a1 = (s / (float)segs) * 2.0f * (float)M_PI;
                float a2 = ((s + 1) / (float)segs) * 2.0f * (float)M_PI;
                drawLocalLine(radCircle * std::cos(a1), radCircle * std::sin(a1),
                              radCircle * std::cos(a2), radCircle * std::sin(a2), r, g, b, thick);
            }
            drawLocalLine(-14.0f,  0.0f, -6.0f, 0.0f, r, g, b, thick);
            drawLocalLine(-10.0f, -4.0f,-10.0f, 4.0f, r, g, b, thick);
            drawLocalLine(  6.0f,  0.0f, 14.0f, 0.0f, r, g, b, thick);
        }
        // E. DIODE
        else if (vc.typeStr == "Diode") {
            if (!vc.isSelected) { r = 0.95f; g = 0.45f; b = 0.55f; }
            drawLocalLine(-60.0f, 0.0f, -14.0f, 0.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine( 14.0f, 0.0f,  60.0f, 0.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine(-14.0f, -14.0f, -14.0f, 14.0f, r, g, b, thick);
            drawLocalLine(-14.0f, -14.0f,  14.0f,  0.0f, r, g, b, thick);
            drawLocalLine(-14.0f,  14.0f,  14.0f,  0.0f, r, g, b, thick);
            drawLocalLine( 14.0f, -14.0f,  14.0f, 14.0f, r, g, b, thick + 0.5f);
        }
        // F. PLANAR MOSFET
        else if (vc.typeStr == "MOSFET") {
            isThreeTerminal = true;
            if (!vc.isSelected) { r = 0.85f; g = 0.50f; b = 1.0f; }
            drawLocalLine(-60.0f,   0.0f, -16.0f,   0.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine(-16.0f, -16.0f, -16.0f,  16.0f, r, g, b, thick);
            drawLocalLine( -8.0f, -18.0f,  -8.0f,  18.0f, r, g, b, thick);
            drawLocalLine( -8.0f, -12.0f,  25.0f, -12.0f, r, g, b, thick);
            drawLocalLine( 25.0f, -12.0f,  25.0f, -24.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine( -8.0f,  12.0f,  25.0f,  12.0f, r, g, b, thick);
            drawLocalLine( 25.0f,  12.0f,  25.0f,  24.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine(  4.0f,   8.0f,  12.0f,  12.0f, r, g, b, 1.8f);
            drawLocalLine(  4.0f,  16.0f,  12.0f,  12.0f, r, g, b, 1.8f);
        }
        // G. FINFET
        else if (vc.typeStr == "FinFET") {
            isThreeTerminal = true;
            if (!vc.isSelected) { r = 0.20f; g = 0.90f; b = 0.85f; }
            drawLocalLine(-60.0f,   0.0f, -20.0f,   0.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine(-20.0f, -18.0f, -20.0f,  18.0f, r, g, b, thick + 0.5f);
            drawLocalLine(-12.0f, -16.0f, -12.0f,  16.0f, 1.0f, 0.75f, 0.30f, 2.0f);
            drawLocalLine( -6.0f, -16.0f,  -6.0f,  16.0f, 1.0f, 0.75f, 0.30f, 2.0f);
            drawLocalLine(  0.0f, -16.0f,   0.0f,  16.0f, 1.0f, 0.75f, 0.30f, 2.0f);
            drawLocalLine(-12.0f, -14.0f,  25.0f, -14.0f, r, g, b, thick);
            drawLocalLine( 25.0f, -14.0f,  25.0f, -24.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine(-12.0f,  14.0f,  25.0f,  14.0f, r, g, b, thick);
            drawLocalLine( 25.0f,  14.0f,  25.0f,  24.0f, leadR, leadG, leadB, 2.0f);
        }
        // H. GAAFET / RIBBONFET
        else if (vc.typeStr == "GAAFET" || vc.typeStr == "RibbonFET") {
            isThreeTerminal = true;
            if (!vc.isSelected) { r = 0.95f; g = 0.35f; b = 0.85f; }
            drawLocalLine(-60.0f, 0.0f, -22.0f, 0.0f, leadR, leadG, leadB, 2.0f);
            int segs = 20;
            float outerR = 16.0f;
            for (int s = 0; s < segs; ++s) {
                float a1 = (s / (float)segs) * 2.0f * (float)M_PI;
                float a2 = ((s + 1) / (float)segs) * 2.0f * (float)M_PI;
                drawLocalLine(-6.0f + outerR * std::cos(a1), outerR * std::sin(a1),
                              -6.0f + outerR * std::cos(a2), outerR * std::sin(a2), r, g, b, thick);
            }
            drawLocalLine(-16.0f, -6.0f,  4.0f, -6.0f, 0.30f, 0.95f, 1.0f, 2.2f);
            drawLocalLine(-16.0f,  0.0f,  4.0f,  0.0f, 0.30f, 0.95f, 1.0f, 2.2f);
            drawLocalLine(-16.0f,  6.0f,  4.0f,  6.0f, 0.30f, 0.95f, 1.0f, 2.2f);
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

        // I. BJT
        else if (vc.typeStr == "BJT") {
            isThreeTerminal = true;
            if (!vc.isSelected) { r = 0.95f; g = 0.60f; b = 0.35f; }
            drawLocalLine(-60.0f,   0.0f, -12.0f,   0.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine(-12.0f, -16.0f, -12.0f,  16.0f, r, g, b, thick + 0.5f);
            drawLocalLine(-12.0f,  -7.0f,  25.0f, -20.0f, r, g, b, thick);
            drawLocalLine( 25.0f, -20.0f,  25.0f, -24.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine(-12.0f,   7.0f,  25.0f,  20.0f, r, g, b, thick);
            drawLocalLine( 25.0f,  20.0f,  25.0f,  24.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine( 12.0f,  19.0f,  20.0f,  18.0f, r, g, b, 2.0f);
            drawLocalLine( 16.0f,  12.0f,  20.0f,  18.0f, r, g, b, 2.0f);
        }
        // I2. IEEE LOGIC GATES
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
        // I3. LOSSY TRANSMISSION LINE (Coaxial / Microstrip 4-Port Glyph)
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
        // J. DEFAULT / GENERIC PRIMITIVE BLOCK
        else {
            drawLocalLine(-60.0f,   0.0f, -32.0f,   0.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine( 32.0f,   0.0f,  60.0f,   0.0f, leadR, leadG, leadB, 2.0f);
            drawLocalLine(-32.0f, -16.0f,  32.0f, -16.0f, r, g, b, thick);
            drawLocalLine( 32.0f, -16.0f,  32.0f,  16.0f, r, g, b, thick);
            drawLocalLine( 32.0f,  16.0f, -32.0f,  16.0f, r, g, b, thick);
            drawLocalLine(-32.0f,  16.0f, -32.0f, -16.0f, r, g, b, thick);
        }

        // 3. Terminal Pin Dots
        if (isThreeTerminal) {
            drawLocalCircle(-60.0f,   0.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
            drawLocalCircle( 25.0f, -24.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
            drawLocalCircle( 25.0f,  24.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
        } else {
            drawLocalCircle(-60.0f, 0.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
            drawLocalCircle( 60.0f, 0.0f, 3.8f, 0.3f, 1.0f, 0.4f, 12);
        }
    }
    // 3.5. MANHATTAN ORTHOGONAL NET WIRING
    std::map<std::string, std::vector<PinWorldPos>> netPinsMap;

    for (const auto& pair : visualComponents) {
        const auto& vc = pair.second;
        std::vector<PinWorldPos> worldPins = getComponentWorldPins(vc, blockW, blockH);

        for (size_t i = 0; i < vc.connectedNodes.size() && i < worldPins.size(); ++i) {
            std::string netName = vc.connectedNodes[i];
            std::string lowerNet = netName;
            std::transform(lowerNet.begin(), lowerNet.end(), lowerNet.begin(),
                           [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
            if (lowerNet == "0" || lowerNet == "gnd" || lowerNet == "ground") continue;
            netPinsMap[netName].push_back(worldPins[i]);
        }
    }

    float wireR = 0.25f, wireG = 0.85f, wireB = 0.45f;
    float wireThickness = 2.0f;

    for (const auto& netPair : netPinsMap) {
        const auto& pins = netPair.second;
        if (pins.size() < 2) continue;

        std::vector<PinWorldPos> sortedPins = pins;
        std::sort(sortedPins.begin(), sortedPins.end(), [](const PinWorldPos& a, const PinWorldPos& b) {
            if (std::abs(a.x - b.x) > 1.0f) return a.x < b.x;
            return a.y < b.y;
        });

        for (size_t i = 0; i < sortedPins.size() - 1; ++i) {
            float x1 = sortedPins[i].x, y1 = sortedPins[i].y;
            float x2 = sortedPins[i + 1].x, y2 = sortedPins[i + 1].y;
            float midX = (x1 + x2) * 0.5f;

            appendLineGL(vertices, x1, y1, midX, y1, wireR, wireG, wireB, wireThickness);
            appendLineGL(vertices, midX, y1, midX, y2, wireR, wireG, wireB, wireThickness);
            appendLineGL(vertices, midX, y2, x2, y2, wireR, wireG, wireB, wireThickness);

            if (sortedPins.size() > 2 && i > 0) {
                appendCircleGL(vertices, x1, y1, 4.2f, wireR, wireG, wireB, 12);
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

static int g_etAnalysisTypeActive = 0; // 0 = Pure DC, 1 = TR-BDF2 Transient, 2 = Small-Signal AC Bode
static double g_etEffectiveStimVrms = 0.0;

// Compute analytic effective RMS voltage (V_rms) for cycle-averaged multiphysics power coupling
static double computeAnalyticStimulusVrms(
    StimulusType stimType, float dcVolt, float acMag,
    float pulseLow, float pulseHigh, float pulseWidthUs, float pulsePeriodUs,
    float sinOffset, float sinAmp, float expV1, float expV2,
    const std::string& pwlSpec) {
    switch (stimType) {
        case StimulusType::DC_SINGLE:
            return std::abs(static_cast<double>(dcVolt));
        case StimulusType::AC_SINUSOID:
            // SPICE AC phasor peak amplitude -> V_rms = V_peak / sqrt(2)
            return static_cast<double>(acMag) / std::sqrt(2.0);
        case StimulusType::PULSE_SQUARE: {
            double per  = std::max(1e-6, static_cast<double>(pulsePeriodUs));
            double duty = std::max(0.0, std::min(1.0, static_cast<double>(pulseWidthUs) / per));
            double vL   = static_cast<double>(pulseLow);
            double vH   = static_cast<double>(pulseHigh);
            return std::sqrt(duty * vH * vH + (1.0 - duty) * vL * vL);
        }
        case StimulusType::SIN_WAVE:
        case StimulusType::SFFM_WAVE: {
            double vo = static_cast<double>(sinOffset);
            double va = static_cast<double>(sinAmp);
            return std::sqrt(vo * vo + 0.5 * va * va);
        }
        case StimulusType::AM_WAVE: {
            // Fully modulated AM signal: V_rms = Ac * sqrt((1 + m^2 / 2) / 2)
            double va = static_cast<double>(sinAmp);
            return va * std::sqrt(0.75);
        }
        case StimulusType::EXP_WAVE: {
            double v1 = static_cast<double>(expV1);
            double v2 = static_cast<double>(expV2);
            return std::sqrt(0.5 * (v1 * v1 + v2 * v2));
        }
        case StimulusType::PWL_WAVE: {
            // Trapezoidal integration directly over (t_i, v_i) pairs in the PWL specification
            std::istringstream iss(pwlSpec);
            std::vector<std::pair<double, double>> pts;
            double tVal = 0.0, vVal = 0.0;
            while (iss >> tVal >> vVal) {
                pts.push_back({tVal, vVal});
            }
            if (pts.size() >= 2) {
                double areaSq = 0.0, span = 0.0;
                for (size_t i = 1; i < pts.size(); ++i) {
                    double dt = pts[i].first - pts[i - 1].first;
                    if (dt > 0.0) {
                        double v0 = pts[i - 1].second, v1 = pts[i].second;
                        areaSq += 0.5 * (v0 * v0 + v1 * v1) * dt;
                        span   += dt;
                    }
                }
                if (span > 1e-18) return std::sqrt(areaSq / span);
            }
            return std::abs(static_cast<double>(dcVolt));
        }
        default:
            return std::abs(static_cast<double>(dcVolt));
    }
}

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

static void discoverGenericProbeNodes(Netlist* netlistPtr, const std::string& selectedCompName,
                                      NetNode& detectedInputNode, NetNode& detectedOutputNode) {
    detectedInputNode = NetNode{0};
    detectedOutputNode = NetNode{0};
    if (!netlistPtr) return;
    NetNode fallbackDcNode{0};

    netlistPtr->inspectComponents([&detectedInputNode, &fallbackDcNode](Component& comp, MnaIndex) {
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
            if (fallbackDcNode.isGround()) fallbackDcNode = termNode;
        }
    });
    if (detectedInputNode.isGround()) detectedInputNode = fallbackDcNode;

    int totalNodes = netlistPtr->getNumNodes();
    if (detectedInputNode.isGround() && totalNodes >= 1) detectedInputNode = NetNode{1};

    if (!selectedCompName.empty()) {
        netlistPtr->inspectComponents([&](Component& comp, MnaIndex) {
            if (comp.getName() == selectedCompName) {
                for (const NetNode& n : comp.getNodes()) {
                    if (!n.isGround() && n != detectedInputNode) { detectedOutputNode = n; break; }
                }
            }
        });
    }
    if (detectedOutputNode.isGround()) {
        for (int i = 1; i <= totalNodes; ++i) {
            NetNode candidate{i};
            std::string label = netlistPtr->getNodeName(candidate);
            std::transform(label.begin(), label.end(), label.begin(), [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
            if (label == "OUT" || label == "VOUT" || label == "OUTPUT" || label == "LOAD" || label == "Y") {
                detectedOutputNode = candidate;
                break;
            }
        }
    }
    if (detectedOutputNode.isGround()) {
        for (int i = totalNodes; i >= 1; --i) {
            NetNode candidate{i};
            if (candidate != detectedInputNode) { detectedOutputNode = candidate; break; }
        }
        if (detectedOutputNode.isGround()) detectedOutputNode = detectedInputNode;
    }
}
// ============================================================================
// REGENERATE SPICE TEXT & BACKEND SYNCHRONIZATION
// ============================================================================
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

        sourceNetlist.inspectComponents([this, &sourceNetlist, &indexOffset, &retainedLayouts](Component& comp, MnaIndex) {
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
                    case ComponentType::RESISTOR:          		vc.typeStr = "Resistor";         break;
                    case ComponentType::VOLTAGE_SOURCE:			vc.typeStr = "V_Source";         break;
                    case ComponentType::CURRENT_SOURCE:			vc.typeStr = "I_Source";         break;
                    case ComponentType::VOLTAGE_CONTROLLED_SWITCH:	vc.typeStr = "Switch";           break;
                    case ComponentType::IDEAL_TRANSFORMER:       	vc.typeStr = "Transformer";      break;
                    case ComponentType::CAPACITOR:			vc.typeStr = "Capacitor";        break;
                    case ComponentType::INDUCTOR:			vc.typeStr = "Inductor";         break;
                    case ComponentType::DIODE:				vc.typeStr = "Diode";            break;
                    case ComponentType::MOSFET:				vc.typeStr = "MOSFET";           break;
                    case ComponentType::FINFET:				vc.typeStr = "FinFET";           break;
                    case ComponentType::RIBBONFET:			vc.typeStr = "RibbonFET";        break;
                    case ComponentType::GAA_FET:			vc.typeStr = "GAAFET";           break;
                    case ComponentType::MOS2_FET:			vc.typeStr = "MoS2";             break;
                    case ComponentType::CNTFET:				vc.typeStr = "CNTFET";           break;
                    case ComponentType::NCFET:				vc.typeStr = "NCFET";            break;
                    case ComponentType::MRAM_CELL:			vc.typeStr = "MRAM";             break;
                    case ComponentType::RERAM_CELL:			vc.typeStr = "ReRAM";            break;
                    case ComponentType::FEFET_CELL:			vc.typeStr = "FeFET";            break;
                    case ComponentType::MEMRISTOR_CELL:			vc.typeStr = "Memristor";        break;
                    case ComponentType::BJT:				vc.typeStr = "BJT";              break;
                    case ComponentType::TRANSMISSION_LINE:		vc.typeStr = "TransmissionLine"; break;
                    case ComponentType::DIGITAL_IC:			vc.typeStr = "LogicGate";        break;
                    default:						vc.typeStr = "Primitive";        break;
                }
            }

            for (const NetNode& node : comp.getNodes()) {
                if (node.isGround()) {
                    vc.connectedNodes.push_back("GND");
                } else {
                    std::string nodeLabel = sourceNetlist.getNodeName(node);
                    if (nodeLabel.rfind("Node_", 0) == 0) nodeLabel = nodeLabel.substr(5);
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
        // Sync UI stimulus parameters & active analysis mode from target VoltageSource
        std::string targetSrc = resolveTargetStimulusSource(visualComponents, selectedCompName);
        if (!targetSrc.empty()) {
            sourceNetlist.inspectComponents([this, &targetSrc, reparseFromBuffer](Component& comp, MnaIndex) {
                if (comp.getName() != targetSrc) return;
                if (const auto* vSrc = dynamic_cast<const VoltageSource*>(&comp)) {
                    stimDcVolt = static_cast<float>(vSrc->getValue());
                    SourceType sType = vSrc->getSourceType();
                    if (sType == SourceType::PULSE || vSrc->isPulse) {
                        activeStimulus         = StimulusType::PULSE_SQUARE;
                        g_etAnalysisTypeActive = 1;
                        stimPulseLow           = static_cast<float>(vSrc->getPulseV1());
                        stimPulseHigh          = static_cast<float>(vSrc->getPulseV2());
                        stimPulseWidth         = static_cast<float>(vSrc->getPulsePw() * 1e6);
                        stimPulsePeriod        = static_cast<float>(vSrc->getPulsePer() * 1e6);
                    } else if (sType == SourceType::SIN) {
                        activeStimulus         = StimulusType::SIN_WAVE;
                        g_etAnalysisTypeActive = 1;
                        const auto& sp         = vSrc->getSinParameters();
                        stimSinOffset          = static_cast<float>(sp.vo);
                        stimSinAmp             = static_cast<float>(sp.va);
                        stimSinFreqHz          = static_cast<float>(sp.freq);
                    } else if (sType == SourceType::EXP) {
                        activeStimulus         = StimulusType::EXP_WAVE;
                        g_etAnalysisTypeActive = 1;
                        const auto& ep         = vSrc->getExpParameters();
                        stimExpV1              = static_cast<float>(ep.v1);
                        stimExpV2              = static_cast<float>(ep.v2);
                        stimExpTau1Us          = static_cast<float>(ep.tau1 * 1e6);
                        stimExpTau2Us          = static_cast<float>(ep.tau2 * 1e6);
                    } else if (sType == SourceType::SFFM) {
                        activeStimulus         = StimulusType::SFFM_WAVE;
                        g_etAnalysisTypeActive = 1;
                        const auto& fp         = vSrc->getSffmParameters();
                        stimSinOffset          = static_cast<float>(fp.vo);
                        stimSinAmp             = static_cast<float>(fp.va);
                        stimCarrierHz          = static_cast<float>(fp.fc);
                        stimModIndex           = static_cast<float>(fp.mdi);
                        stimModHz              = static_cast<float>(fp.fs);
                    } else if (sType == SourceType::AM) {
                        activeStimulus         = StimulusType::AM_WAVE;
                        g_etAnalysisTypeActive = 1;
                        const auto& ap         = vSrc->getAmParameters();
                        stimSinAmp             = static_cast<float>(ap.sa);
                        stimModHz              = static_cast<float>(ap.fm);
                        stimCarrierHz          = static_cast<float>(ap.fc);
                    } else if (sType == SourceType::PWL) {
                        activeStimulus         = StimulusType::PWL_WAVE;
                        g_etAnalysisTypeActive = 1;
                    } else if (sType == SourceType::AC) {
                        if (reparseFromBuffer) {
                            activeStimulus         = StimulusType::AC_SINUSOID;
                            g_etAnalysisTypeActive = 2;
                        }
                        if (vSrc->getAcMagnitude() > 0.0) {
                            stimAcMag = static_cast<float>(vSrc->getAcMagnitude());
                        }
                        stimAcPhase = static_cast<float>(vSrc->getAcPhase());
                    } else {
                        if (reparseFromBuffer && g_etAnalysisTypeActive == 0 && activeStimulus != StimulusType::AC_SINUSOID) {
                            activeStimulus = StimulusType::DC_SINGLE;
                        }
                    }
                }
            });
        }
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
        netlistPtr->clear();
        parser.parseNetlistFile("tmp_gui_netlist.ckt", *netlistPtr);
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
// CORE DC OPERATING POINT SOLVER DISPATCHER (FEEDS ELECTRO-THERMAL COUPLER)
// ============================================================================
//Type .STEP PARAM RLOAD 1k 10k 1k or .STEP TEMP 25 125 25 anywhere in the Live SPICE Editor and click Run / Re-Simulate.
void FreyaLabVisualizer::executeActiveSimulation() {
    if (!netlistPtr) return;

    // 1. Write current editor text to a temporary SPICE file
    const std::string tempFile = "freyalab_live_workspace.cir";
    {
        std::ofstream out(tempFile);
        if (!out.is_open()) return;
        out << rawNetlistBuffer;
    }

    try {
        // 2. Probe parse to detect components, directives, and any .STEP command
        FileParser probeParser;
        Netlist probeNetlist;
        probeParser.parseNetlistFile(tempFile, probeNetlist);

        const StepDirective& step = probeNetlist.getStepDirective();
        if (step.active && step.stepVal > 1e-18) {
            double dir = (step.stopVal >= step.startVal) ? 1.0 : -1.0;
            int numSteps = static_cast<int>(
                std::floor(std::abs(step.stopVal - step.startVal) / step.stepVal + 1e-9)) + 1;
            numSteps = std::min(numSteps, 50); // Cap at 50 steps to keep UI responsive

            for (int s = 0; s < numSteps; ++s) {
                double curVal = step.startVal + dir * s * step.stepVal;
                FileParser stepParser;
                netlistPtr->clear();

                if (step.isTempSweep) {
                    netlistPtr->setTemperatureCelsius(curVal);
                } else {
                    stepParser.setParameterOverride(step.paramName, curVal);
                }

                stepParser.parseNetlistFile(tempFile, *netlistPtr);
                if (step.isTempSweep) {
                    netlistPtr->setTemperatureCelsius(curVal);
                }

                netlistPtr->buildSparsityPattern();
                if (netlistPtr->getTotalSystemSize() > 0) {
                    DCCircuit dcSolver(*netlistPtr);
                    dcSolver.solveMna();
                }
                netlistPtr->simulate(NetlistSimulationOptions{});
            }
        } else {
            // Standard single-run execution langsung pada *netlistPtr
            netlistPtr->clear();
            parser.parseNetlistFile(tempFile, *netlistPtr);
            netlistPtr->buildSparsityPattern();
            if (netlistPtr->getTotalSystemSize() > 0) {
                DCCircuit dcSolver(*netlistPtr);
                dcSolver.solveMna();
            }
            netlistPtr->simulate(NetlistSimulationOptions{});
        }

        // 2B. Jalankan solver mode spesifik jika user memilih TR-BDF2 (1) atau AC Bode (2)
        int systemSize = netlistPtr->getTotalSystemSize();
        if (systemSize > 0 && (g_etAnalysisTypeActive == 1 || g_etAnalysisTypeActive == 2)) {
            plotTimeSteps.clear();
            plotInputWaveform.clear();
            plotOutputWaveform.clear();
            plotFrequencies.clear();
            plotBodeMagnitudeDb.clear();
            plotNyquistReal.clear();
            plotNyquistImag.clear();

            NetNode inputNode{0}, outputNode{0};
            discoverGenericProbeNodes(netlistPtr, selectedCompName, inputNode, outputNode);

            if (g_etAnalysisTypeActive == 1) {
                PulseCircuit pulseAnalyzer(*netlistPtr);
                if (pulseAnalyzer.isPulseCircuit()) {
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

                            ctx.time = t + gamma * dt; ctx.dt = dt; ctx.orderStep = 1;
                            ctx.historicStepV = &netlistPtr->getHistoricV();
                            ctx.midpointStepV = nullptr;
                            ctx.currentIterV  = &netlistPtr->getStateV();
                            if (!netlistPtr->runNewtonRaphson(ctx, pulseOptions.maxIterations, pulseOptions.relTol, pulseOptions.absTol)) {
                                if (dt <= pulseOptions.minDt * 1.01) {
                                    if (!netlistPtr->runNewtonRaphson(ctx, 150, pulseOptions.relTol * 10.0, pulseOptions.absTol * 10.0)) break;
                                } else {
                                    dt = std::max(dt * 0.5, pulseOptions.minDt);
                                    netlistPtr->getStateV() = backupState;
                                    netlistPtr->restoreAllComponentCheckpoints();
                                    continue;
                                }
                            }

                            netlistPtr->getMidpointV() = netlistPtr->getStateV();
                            ctx.currentIterV = &netlistPtr->getMidpointV();
                            netlistPtr->commitComponentHistories(ctx);

                            ctx.time = t + dt; ctx.dt = dt; ctx.orderStep = 2;
                            ctx.midpointStepV = &netlistPtr->getMidpointV();
                            ctx.historicStepV = &netlistPtr->getHistoricV();
                            ctx.currentIterV  = &netlistPtr->getStateV();
                            if (!netlistPtr->runNewtonRaphson(ctx, pulseOptions.maxIterations, pulseOptions.relTol, pulseOptions.absTol)) {
                                if (dt <= pulseOptions.minDt * 1.01) {
                                    if (!netlistPtr->runNewtonRaphson(ctx, 150, pulseOptions.relTol * 10.0, pulseOptions.absTol * 10.0)) break;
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
                            plotTimeSteps.push_back((t + dt) * 1e6);
                            plotInputWaveform.push_back(getSafeVoltage(state, inputNode));
                            plotOutputWaveform.push_back(getSafeVoltage(state, outputNode));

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
                    }
                }
            } else if (g_etAnalysisTypeActive == 2) {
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

                double logStart = 1.0, logStop = 8.0; // 10 Hz to 100 MHz
                int pointsCount = 100;
                double logStep = (logStop - logStart) / (pointsCount - 1);
                int outMnaIdx = MnaIndex::fromNetNode(outputNode).isValid() ? MnaIndex::fromNetNode(outputNode).idx : -1;
                int inMnaIdx  = MnaIndex::fromNetNode(inputNode).isValid()  ? MnaIndex::fromNetNode(inputNode).idx  : -1;
                const double activeTempC = netlistPtr->getTemperatureCelsius();

                for (int i = 0; i < pointsCount; ++i) {
                    double freq = std::pow(10.0, logStart + i * logStep);
                    double omega = 2.0 * M_PI * freq;
                    A_complex.zero();
                    std::fill(B_complex.begin(), B_complex.end(), std::complex<double>(0.0, 0.0));

                    netlistPtr->inspectComponents([&](Component& comp, MnaIndex) {
                        comp.stampAC(A_complex, B_complex, omega, dcState, activeTempC);
                    });
                    for (int r = 0; r < systemSize; ++r) {
                        A_complex.addValue(r, r, std::complex<double>(1e-20, 0.0));
                    }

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
                        std::complex<double> vOut = (outMnaIdx >= 0 && static_cast<size_t>(outMnaIdx) < X_complex.size())
                            ? X_complex[outMnaIdx]
                            : std::complex<double>(0.0, 0.0);
                        std::complex<double> vIn  = (inMnaIdx >= 0 && static_cast<size_t>(inMnaIdx) < X_complex.size())
                            ? X_complex[inMnaIdx]
                            : std::complex<double>(1.0, 0.0);

                        if (std::abs(vIn) < 1e-20) vIn = std::complex<double>(1e-20, 0.0);
                        std::complex<double> H = vOut / vIn;

                        plotFrequencies.push_back(std::log10(freq));
                        plotBodeMagnitudeDb.push_back(20.0 * std::log10(std::max(std::abs(H), 1e-12)));
                        plotNyquistReal.push_back(H.real());
                        plotNyquistImag.push_back(H.imag());
                    }
                }
            }
        }
        // Compute effective V_rms via dt-weighted trapezoidal integration over TR-BDF2 steps
        if (g_etAnalysisTypeActive == 1 && plotTimeSteps.size() >= 2 && plotInputWaveform.size() == plotTimeSteps.size()) {
            double weightedSqSum = 0.0;
            double totalSpan = 0.0;
            for (size_t k = 1; k < plotTimeSteps.size(); ++k) {
                double dt = plotTimeSteps[k] - plotTimeSteps[k - 1];
                if (dt > 0.0) {
                    double v0 = plotInputWaveform[k - 1];
                    double v1 = plotInputWaveform[k];
                    weightedSqSum += 0.5 * (v0 * v0 + v1 * v1) * dt;
                    totalSpan += dt;
                }
            }
            g_etEffectiveStimVrms = (totalSpan > 1e-15)
                ? std::sqrt(weightedSqSum / totalSpan)
                : computeAnalyticStimulusVrms(activeStimulus, stimDcVolt, stimAcMag,
                                              stimPulseLow, stimPulseHigh, stimPulseWidth, stimPulsePeriod,
                                              stimSinOffset, stimSinAmp, stimExpV1, stimExpV2, stimPwlSpec);
        } else {
            g_etEffectiveStimVrms = computeAnalyticStimulusVrms(
                activeStimulus, stimDcVolt, stimAcMag,
                stimPulseLow, stimPulseHigh, stimPulseWidth, stimPulsePeriod,
                stimSinOffset, stimSinAmp, stimExpV1, stimExpV2, stimPwlSpec);
        }

        // 3. Synchronize schematic components & node labels with the updated Netlist
        synchronizeVisualsFromNetlist(false);
        g_netlistParseSuccess = true;
        g_parserErrorMessage = "";

    } catch (const std::exception& e) {
        g_netlistParseSuccess = false;
        g_parserErrorMessage = e.what();
        std::cerr << "[FreyaLab GUI Simulation Error]: " << e.what() << std::endl;
    }
}

// ============================================================================
// ELECTRO-THERMAL JET COLORMAP & ISOMETRIC 3D DIE HEAT-MAP RENDERER
// ============================================================================
static ImU32 evaluateThermalJetColor(double tNorm, float alpha = 1.0f) {
    float t = static_cast<float>(std::max(0.0, std::min(1.0, tNorm)));
    float r = std::max(0.0f, std::min(1.0f, 1.5f - std::abs(4.0f * t - 3.0f)));
    float g = std::max(0.0f, std::min(1.0f, 1.5f - std::abs(4.0f * t - 2.0f)));
    float b = std::max(0.0f, std::min(1.0f, 1.5f - std::abs(4.0f * t - 1.0f)));
    return IM_COL32(static_cast<int>(r * 255.0f),
                    static_cast<int>(g * 255.0f),
                    static_cast<int>(b * 255.0f),
                    static_cast<int>(alpha * 255.0f));
}

static void renderIsometricThermalDieMap(
    ImDrawList* drawList,
    const ImVec2& canvasOrigin,
    const ImVec2& canvasSize,
    const std::vector<double>& sliceTempK,
    int nx, int ny,
    double minK, double maxK,
    float yawDeg, float pitchDeg, float heightExaggeration,
    const std::vector<ThermalHeatSource>& dieBlocks)
{
    if (!drawList || sliceTempK.size() < static_cast<size_t>(nx * ny) || nx < 2 || ny < 2) return;

    double spanK = std::max(maxK - minK, 1e-3);
    float yawRad   = yawDeg * static_cast<float>(M_PI) / 180.0f;
    float pitchRad = pitchDeg * static_cast<float>(M_PI) / 180.0f;
    float cosY = std::cos(yawRad), sinY = std::sin(yawRad);
    float sinP = std::sin(pitchRad), cosP = std::cos(pitchRad);

    float scale = std::min(canvasSize.x * 0.48f, canvasSize.y * 0.58f);
    ImVec2 center(canvasOrigin.x + canvasSize.x * 0.45f, canvasOrigin.y + canvasSize.y * 0.56f);

    auto project3D = [&](float u, float v, float z) -> ImVec2 {
        float rx = u * cosY - v * sinY;
        float ry = u * sinY + v * cosY;
        float sx = center.x + rx * scale * 1.45f;
        float sy = center.y + (ry * sinP - z * cosP) * scale;
        return ImVec2(sx, sy);
    };

    auto sampleTempNorm = [&](int ix, int iy) -> double {
        int cx = std::max(0, std::min(ix, nx - 1));
        int cy = std::max(0, std::min(iy, ny - 1));
        return (sliceTempK[cy * nx + cx] - minK) / spanK;
    };

    // 1. Substrate / Package Base Extruded Side Skirts
    float slabThick = 0.032f;
    ImVec2 b00 = project3D(-0.5f, -0.5f, 0.0f);
    ImVec2 b10 = project3D( 0.5f, -0.5f, 0.0f);
    ImVec2 b11 = project3D( 0.5f,  0.5f, 0.0f);
    ImVec2 b01 = project3D(-0.5f,  0.5f, 0.0f);

    ImVec2 d00 = project3D(-0.5f, -0.5f, -slabThick);
    ImVec2 d10 = project3D( 0.5f, -0.5f, -slabThick);
    ImVec2 d11 = project3D( 0.5f,  0.5f, -slabThick);
    ImVec2 d01 = project3D(-0.5f,  0.5f, -slabThick);

    drawList->AddQuadFilled(b01, b11, d11, d01, IM_COL32(70, 95, 110, 230));
    drawList->AddQuadFilled(b10, b11, d11, d10, IM_COL32(50, 75, 90, 230));
    drawList->AddQuadFilled(b00, b01, d01, d00, IM_COL32(55, 80, 95, 230));

    // 2. Painter's Algorithm Back-to-Front Isometric FVM Surface Mesh
    struct QuadCell { int ix, iy; float depth; };
    std::vector<QuadCell> cells;
    cells.reserve((nx - 1) * (ny - 1));
    for (int iy = 0; iy < ny - 1; ++iy) {
        for (int ix = 0; ix < nx - 1; ++ix) {
            float u = (static_cast<float>(ix) + 0.5f) / (nx - 1) - 0.5f;
            float v = (static_cast<float>(iy) + 0.5f) / (ny - 1) - 0.5f;
            cells.push_back({ ix, iy, u * sinY + v * cosY });
        }
    }
    std::sort(cells.begin(), cells.end(), [](const QuadCell& a, const QuadCell& b) {
        return a.depth < b.depth;
    });

    for (const auto& cell : cells) {
        int ix = cell.ix, iy = cell.iy;
        float u0 = static_cast<float>(ix) / (nx - 1) - 0.5f;
        float u1 = static_cast<float>(ix + 1) / (nx - 1) - 0.5f;
        float v0 = static_cast<float>(iy) / (ny - 1) - 0.5f;
        float v1 = static_cast<float>(iy + 1) / (ny - 1) - 0.5f;

        double t00 = sampleTempNorm(ix, iy);
        double t10 = sampleTempNorm(ix + 1, iy);
        double t11 = sampleTempNorm(ix + 1, iy + 1);
        double t01 = sampleTempNorm(ix, iy + 1);
        double tAvg = 0.25 * (t00 + t10 + t11 + t01);

        ImVec2 p00 = project3D(u0, v0, static_cast<float>(t00) * heightExaggeration);
        ImVec2 p10 = project3D(u1, v0, static_cast<float>(t10) * heightExaggeration);
        ImVec2 p11 = project3D(u1, v1, static_cast<float>(t11) * heightExaggeration);
        ImVec2 p01 = project3D(u0, v1, static_cast<float>(t01) * heightExaggeration);

        drawList->AddQuadFilled(p00, p10, p11, p01, evaluateThermalJetColor(tAvg, 0.96f));
        drawList->AddQuad(p00, p10, p11, p01, IM_COL32(20, 25, 35, 45), 0.6f);
    }

    // 3. Raised 3D Silicon Die / Chiplet Blocks over Active Hotspot Components
    for (const auto& src : dieBlocks) {
        if (src.powerWatts <= 1e-9) continue;
        float cu = static_cast<float>(src.normX) - 0.5f;
        float cv = static_cast<float>(src.normY) - 0.5f;
        float halfW = 0.085f, halfH = 0.065f;

        float uA = std::max(-0.48f, cu - halfW);
        float uB = std::min( 0.48f, cu + halfW);
        float vA = std::max(-0.48f, cv - halfH);
        float vB = std::min( 0.48f, cv + halfH);

        int gx = static_cast<int>(src.normX * (nx - 1));
        int gy = static_cast<int>(src.normY * (ny - 1));
        double localT = sampleTempNorm(gx, gy);
        float baseZ = static_cast<float>(localT) * heightExaggeration;
        float dieH  = 0.036f;

        ImVec2 bot00 = project3D(uA, vA, baseZ);
        ImVec2 bot10 = project3D(uB, vA, baseZ);
        ImVec2 bot11 = project3D(uB, vB, baseZ);
        ImVec2 bot01 = project3D(uA, vB, baseZ);

        ImVec2 top00 = project3D(uA, vA, baseZ + dieH);
        ImVec2 top10 = project3D(uB, vA, baseZ + dieH);
        ImVec2 top11 = project3D(uB, vB, baseZ + dieH);
        ImVec2 top01 = project3D(uA, vB, baseZ + dieH);

        ImU32 topCol  = evaluateThermalJetColor(localT, 0.92f);
        ImU32 sideCol = evaluateThermalJetColor(localT * 0.85, 0.95f);
        ImU32 edgeCol = IM_COL32(25, 30, 40, 210);

        drawList->AddQuadFilled(bot01, bot11, top11, top01, sideCol);
        drawList->AddQuadFilled(bot10, bot11, top11, top10, sideCol);
        drawList->AddQuadFilled(top00, top10, top11, top01, topCol);

        drawList->AddQuad(top00, top10, top11, top01, edgeCol, 1.4f);
        drawList->AddLine(bot01, top01, edgeCol, 1.2f);
        drawList->AddLine(bot11, top11, edgeCol, 1.2f);
        drawList->AddLine(bot10, top10, edgeCol, 1.2f);

        char tag[64];
        std::snprintf(tag, sizeof(tag), "%s (%.1f mW)", src.componentName.c_str(), src.powerWatts * 1e3);
        drawList->AddText(ImVec2(top00.x, top00.y - 15.0f), IM_COL32(255, 255, 255, 235), tag);
    }

    // 4. Vertical Temperature (K) Jet Colorbar Legend
    float barX = canvasOrigin.x + 18.0f;
    float barY = canvasOrigin.y + canvasSize.y - 155.0f;
    float barW = 16.0f;
    float barH = 120.0f;
    int numBands = 32;

    drawList->AddText(ImVec2(barX - 4.0f, barY - 22.0f), IM_COL32(240, 245, 255, 255), "Temperature (K)");

    for (int i = 0; i < numBands; ++i) {
        double tTop = 1.0 - static_cast<double>(i) / numBands;
        double tBot = 1.0 - static_cast<double>(i + 1) / numBands;
        float y0 = barY + (barH * i) / numBands;
        float y1 = barY + (barH * (i + 1)) / numBands;
        drawList->AddRectFilled(ImVec2(barX, y0), ImVec2(barX + barW, y1),
                                evaluateThermalJetColor(0.5 * (tTop + tBot), 1.0f));
    }
    drawList->AddRect(ImVec2(barX, barY), ImVec2(barX + barW, barY + barH), IM_COL32(220, 225, 235, 220), 0.0f, 0, 1.0f);

    for (int tick = 0; tick <= 4; ++tick) {
        double frac = 1.0 - (0.25 * tick);
        double tempVal = minK + frac * (maxK - minK);
        float ty = barY + (barH * tick) / 4.0f - 6.0f;
        char label[32];
        std::snprintf(label, sizeof(label), "%.2e", tempVal);
        drawList->AddText(ImVec2(barX + barW + 7.0f, ty), IM_COL32(230, 235, 245, 255), label);
    }
}

// ============================================================================
// 3D FULL-WAVE EM & FAR-FIELD LOBE RENDERER
// ============================================================================
static void renderHfss3dRadiationAndFieldMap(
    ImDrawList* drawList,
    const ImVec2& canvasOrigin,
    const ImVec2& canvasSize,
    const EmSimulationResult& emRes,
    const EmSimulationConfig& emCfg,
    float yawDeg, float pitchDeg,
    bool showFarFieldLobes,
    bool showSurfaceEField,
    bool animateWave = false,
    float wavePhaseRad = 0.0f)
{
    int nx = emCfg.nx;
    int ny = emCfg.ny;
    if (!drawList || nx < 2 || ny < 2 ||
        emRes.surfaceEFieldVm.size() < static_cast<size_t>(nx * ny) ||
        emRes.conductorMask.size() < static_cast<size_t>(nx * ny)) return;

    double maxE = std::max(emRes.maxEFieldVm, 1e-6);


    float yawRad   = yawDeg * static_cast<float>(M_PI) / 180.0f;
    float pitchRad = pitchDeg * static_cast<float>(M_PI) / 180.0f;
    float cosY = std::cos(yawRad), sinY = std::sin(yawRad);
    float sinP = std::sin(pitchRad), cosP = std::cos(pitchRad);

    float scale = std::min(canvasSize.x * 0.44f, canvasSize.y * 0.56f);
    ImVec2 center(canvasOrigin.x + canvasSize.x * 0.48f, canvasOrigin.y + canvasSize.y * 0.62f);

    auto project3D = [&](float u, float v, float z) -> ImVec2 {
        float rx = u * cosY - v * sinY;
        float ry = u * sinY + v * cosY;
        float sx = center.x + rx * scale * 1.40f;
        float sy = center.y + (ry * sinP - z * cosP) * scale;
        return ImVec2(sx, sy);
    };

    // 1. Dielectric Substrate Slab Base
    float subThick = 0.045f;
    ImVec2 b00 = project3D(-0.55f, -0.45f, 0.0f);
    ImVec2 b10 = project3D( 0.55f, -0.45f, 0.0f);
    ImVec2 b11 = project3D( 0.55f,  0.45f, 0.0f);
    ImVec2 b01 = project3D(-0.55f,  0.45f, 0.0f);

    //ImVec2 d00 = project3D(-0.55f, -0.45f, -subThick);
    ImVec2 d10 = project3D( 0.55f, -0.45f, -subThick);
    ImVec2 d11 = project3D( 0.55f,  0.45f, -subThick);
    ImVec2 d01 = project3D(-0.55f,  0.45f, -subThick);

    drawList->AddQuadFilled(b00, b10, b11, b01, IM_COL32(130, 148, 165, 210));
    drawList->AddQuadFilled(b01, b11, d11, d01, IM_COL32(95, 112, 128, 235));
    drawList->AddQuadFilled(b10, b11, d11, d10, IM_COL32(75, 92, 108, 235));

    // 2. Surface Electric Field |E| (V/m) Heatmap & Copper Trace Overlay
    if (showSurfaceEField) {
        for (int iy = 0; iy < ny - 1; ++iy) {
            float v0 = (static_cast<float>(iy) / (ny - 1) - 0.5f) * 0.90f;
            float v1 = (static_cast<float>(iy + 1) / (ny - 1) - 0.5f) * 0.90f;
            for (int ix = 0; ix < nx - 1; ++ix) {
                float u0 = (static_cast<float>(ix) / (nx - 1) - 0.5f) * 1.10f;
                float u1 = (static_cast<float>(ix + 1) / (nx - 1) - 0.5f) * 1.10f;

                int idx = iy * nx + ix;
                double eNorm = emRes.surfaceEFieldVm[idx] / maxE;
                bool isCopper = (emRes.conductorMask[idx] > 0.5);

                if (animateWave) {
                    double uFrac = static_cast<double>(ix) / std::max(1, nx - 1);
                    double vFrac = static_cast<double>(iy) / std::max(1, ny - 1);
                    double kWave = (0.45 + 0.08 * emCfg.frequencyGHz) * 2.0 * M_PI;
                    double phaseRipple = 0.5 + 0.5 * std::cos(static_cast<double>(wavePhaseRad) - kWave * (uFrac + 0.25 * vFrac));
                    eNorm *= (0.18 + 0.82 * phaseRipple);
                }

                ImVec2 p00 = project3D(u0, v0, isCopper ? 0.008f : 0.002f);
                ImVec2 p10 = project3D(u1, v0, isCopper ? 0.008f : 0.002f);
                ImVec2 p11 = project3D(u1, v1, isCopper ? 0.008f : 0.002f);
                ImVec2 p01 = project3D(u0, v1, isCopper ? 0.008f : 0.002f);

                ImU32 col = evaluateThermalJetColor(eNorm, isCopper ? 0.92f : 0.65f);
                drawList->AddQuadFilled(p00, p10, p11, p01, col);
                if (isCopper) {
                    drawList->AddQuad(p00, p10, p11, p01, IM_COL32(180, 145, 45, 130), 0.7f);
                }
            }
        }
    }

    // 3. Spherical Coordinate Rings (Phi & Theta) + X/Y/Z Axes
    int ringSegs = 64;
    float ringR = 0.56f;
    for (int s = 0; s < ringSegs; ++s) {
        float a1 = (s / (float)ringSegs) * 2.0f * (float)M_PI;
        float a2 = ((s + 1) / (float)ringSegs) * 2.0f * (float)M_PI;
        // Azimuth Phi ring (Blue)
        drawList->AddLine(project3D(ringR * std::cos(a1), ringR * std::sin(a1), 0.02f),
                          project3D(ringR * std::cos(a2), ringR * std::sin(a2), 0.02f),
                          IM_COL32(45, 95, 235, 210), 1.6f);
        // Elevation Theta ring XZ (Red)
        drawList->AddLine(project3D(ringR * std::cos(a1), 0.0f, ringR * std::sin(a1)),
                          project3D(ringR * std::cos(a2), 0.0f, ringR * std::sin(a2)),
                          IM_COL32(225, 55, 55, 200), 1.5f);
        // Elevation Theta ring YZ (Green)
        drawList->AddLine(project3D(0.0f, ringR * std::cos(a1), ringR * std::sin(a1)),
                          project3D(0.0f, ringR * std::cos(a2), ringR * std::sin(a2)),
                          IM_COL32(45, 200, 75, 200), 1.5f);
    }

    ImVec2 orig = project3D(0.0f, 0.0f, 0.0f);
    ImVec2 axX  = project3D(0.68f, 0.0f, 0.0f);
    ImVec2 axY  = project3D(0.0f, 0.68f, 0.0f);
    ImVec2 axZ  = project3D(0.0f, 0.0f, 0.68f);
    drawList->AddLine(orig, axX, IM_COL32(235, 65, 65, 245), 2.0f);
    drawList->AddLine(orig, axY, IM_COL32(65, 215, 85, 245), 2.0f);
    drawList->AddLine(orig, axZ, IM_COL32(65, 125, 245, 245), 2.0f);
    drawList->AddText(ImVec2(axX.x + 4.0f, axX.y - 6.0f), IM_COL32(255, 255, 255, 240), "X");
    drawList->AddText(ImVec2(axY.x + 4.0f, axY.y - 6.0f), IM_COL32(255, 255, 255, 240), "Y");
    drawList->AddText(ImVec2(axZ.x + 4.0f, axZ.y - 8.0f), IM_COL32(255, 255, 255, 240), "Z (Theta)");

    // 4. 3D Far-Field Radiation Lobe Surface (Painter's Algorithm Back-to-Front)
    if (showFarFieldLobes && !emRes.farFieldGrid.empty()) {
        int nT = emRes.nTheta;
        int nP = emRes.nPhi;
        float maxLobeR = 0.58f;

        auto lobePt = [&](int it, int ip) -> std::pair<ImVec2, double> {
            int pWrapped = ip % nP;
            const auto& s = emRes.farFieldGrid[it * nP + pWrapped];
            double normGain = std::pow(s.gainLinear, 0.38);
            double wavePulse = animateWave
                ? (0.91 + 0.09 * std::cos(static_cast<double>(wavePhaseRad) - 4.0 * normGain))
                : 1.0;
            float r = static_cast<float>(normGain * wavePulse) * maxLobeR;
            float tRad = static_cast<float>(s.thetaDeg * M_PI / 180.0);
            float pRad = static_cast<float>(s.phiDeg * M_PI / 180.0);
            float u = r * std::sin(tRad) * std::cos(pRad);
            float v = r * std::sin(tRad) * std::sin(pRad);
            float z = r * std::cos(tRad);
            return { project3D(u, v, z), normGain };
        };

        struct LobeQuad { int it, ip; float depth; };
        std::vector<LobeQuad> quads;
        quads.reserve((nT - 1) * nP);
        for (int it = 0; it < nT - 1; ++it) {
            float tMid = static_cast<float>(emRes.farFieldGrid[it * nP].thetaDeg * M_PI / 180.0);
            for (int ip = 0; ip < nP; ++ip) {
                float pMid = static_cast<float>(emRes.farFieldGrid[it * nP + ip].phiDeg * M_PI / 180.0);
                float u = std::sin(tMid) * std::cos(pMid);
                float v = std::sin(tMid) * std::sin(pMid);
                quads.push_back({ it, ip, u * sinY + v * cosY });
            }
        }
        std::sort(quads.begin(), quads.end(), [](const LobeQuad& a, const LobeQuad& b) {
            return a.depth < b.depth;
        });

        for (const auto& q : quads) {
            auto p00 = lobePt(q.it, q.ip);
            auto p10 = lobePt(q.it + 1, q.ip);
            auto p11 = lobePt(q.it + 1, q.ip + 1);
            auto p01 = lobePt(q.it, q.ip + 1);
            double avgGain = 0.25 * (p00.second + p10.second + p11.second + p01.second);

            ImU32 fill = evaluateThermalJetColor(avgGain, 0.78f);
            drawList->AddQuadFilled(p00.first, p10.first, p11.first, p01.first, fill);
            drawList->AddQuad(p00.first, p10.first, p11.first, p01.first, IM_COL32(25, 35, 45, 55), 0.5f);
        }
    }

    // 5. HFSS/CST Telemetry Readout Box (Bottom-Left)
    float boxX = canvasOrigin.x + 12.0f;
    float boxY = canvasOrigin.y + canvasSize.y - 128.0f;
    drawList->AddRectFilled(ImVec2(boxX, boxY), ImVec2(boxX + 240.0f, boxY + 118.0f), IM_COL32(22, 26, 34, 225), 4.0f);
    drawList->AddRect(ImVec2(boxX, boxY), ImVec2(boxX + 240.0f, boxY + 118.0f), IM_COL32(90, 105, 125, 220), 4.0f);

    char infoBuf[256];
    std::snprintf(infoBuf, sizeof(infoBuf),
                  "Solver:     Full-Wave FEM/KLU\n"
                  "Frequency:  %.2f GHz\n"
                  "Return S11: %.2f dB\n"
                  "Max |E|:    %.2e V/m\n"
                  "Rlzd. Gain: %.2f dBi\n"
                  "Cu Loss:    %.2f dB",
                  emCfg.frequencyGHz, emRes.s11Db, emRes.maxEFieldVm,
                  emRes.realizedGainDb, emRes.thermalOhmicLossDb);
    drawList->AddText(ImVec2(boxX + 8.0f, boxY + 7.0f), IM_COL32(235, 242, 252, 255), infoBuf);

    // 6. Vertical Jet Colorbar Legend (Right Edge)
    float barX = canvasOrigin.x + canvasSize.x - 88.0f;
    float barY = canvasOrigin.y + 28.0f;
    float barW = 14.0f;
    float barH = std::max(90.0f, canvasSize.y - 60.0f);
    int bands = 32;

    drawList->AddText(ImVec2(barX - 10.0f, barY - 20.0f), IM_COL32(240, 245, 255, 255),
                      showFarFieldLobes ? "Gain (dBi)" : "|E| (V/m)");

    for (int i = 0; i < bands; ++i) {
        double tTop = 1.0 - static_cast<double>(i) / bands;
        double tBot = 1.0 - static_cast<double>(i + 1) / bands;
        float y0 = barY + (barH * i) / bands;
        float y1 = barY + (barH * (i + 1)) / bands;
        drawList->AddRectFilled(ImVec2(barX, y0), ImVec2(barX + barW, y1),
                                evaluateThermalJetColor(0.5 * (tTop + tBot), 1.0f));
    }
    drawList->AddRect(ImVec2(barX, barY), ImVec2(barX + barW, barY + barH), IM_COL32(220, 225, 235, 220));

    double scaleMax = showFarFieldLobes ? emRes.realizedGainDb : emRes.maxEFieldVm;
    double scaleMin = showFarFieldLobes ? (emRes.realizedGainDb - 40.0) : 0.0;
    for (int tick = 0; tick <= 4; ++tick) {
        double frac = 1.0 - (0.25 * tick);
        double val = scaleMin + frac * (scaleMax - scaleMin);
        float ty = barY + (barH * tick) / 4.0f - 6.0f;
        char lbl[32];
        if (showFarFieldLobes) std::snprintf(lbl, sizeof(lbl), "%.1f", val);
        else std::snprintf(lbl, sizeof(lbl), "%.2e", val);
        drawList->AddText(ImVec2(barX + barW + 6.0f, ty), IM_COL32(230, 235, 245, 255), lbl);
    }
}

// ============================================================================
// INLINE S11 -> AC COUPLED BODE MAGNITUDE PREVIEW (IMDRAWLIST)
// ============================================================================
static void renderInlineAcBodePreview(
    ImDrawList* drawList,
    const ImVec2& origin,
    const ImVec2& size,
    const std::vector<float>& freqGhz,
    const std::vector<float>& magDb,
    float activeMarkerFreqGhz)
{
    if (!drawList || size.x < 60.0f || size.y < 60.0f) return;

    drawList->AddRectFilled(origin, ImVec2(origin.x + size.x, origin.y + size.y), IM_COL32(22, 26, 34, 245), 4.0f);
    drawList->AddRect(origin, ImVec2(origin.x + size.x, origin.y + size.y), IM_COL32(75, 90, 115, 220), 4.0f);

    drawList->AddText(ImVec2(origin.x + 10.0f, origin.y + 6.0f),
                      IM_COL32(120, 220, 255, 255),
                      "Closed-Loop S11 -> AC Port Bode |V_port| (dB vs GHz)");

    if (freqGhz.size() < 2 || magDb.size() != freqGhz.size()) {
        drawList->AddText(ImVec2(origin.x + 14.0f, origin.y + size.y * 0.5f),
                          IM_COL32(180, 185, 195, 220),
                          "Waiting for S11 -> AC sweep...");
        return;
    }

    float padL = 44.0f, padR = 14.0f, padT = 26.0f, padB = 24.0f;
    ImVec2 plotMin(origin.x + padL, origin.y + padT);
    ImVec2 plotMax(origin.x + size.x - padR, origin.y + size.y - padB);
    float plotW = std::max(10.0f, plotMax.x - plotMin.x);
    float plotH = std::max(10.0f, plotMax.y - plotMin.y);

    float minDb = *std::min_element(magDb.begin(), magDb.end());
    float maxDb = *std::max_element(magDb.begin(), magDb.end());
    if (maxDb - minDb < 6.0f) {
        float mid = 0.5f * (minDb + maxDb);
        minDb = mid - 3.0f;
        maxDb = mid + 3.0f;
    } else {
        float margin = 0.1f * (maxDb - minDb);
        minDb -= margin;
        maxDb += margin;
    }

    float logFMin = std::log10(std::max(0.01f, freqGhz.front()));
    float logFMax = std::log10(std::max(freqGhz.front() + 0.01f, freqGhz.back()));
    float logFSpan = std::max(1e-4f, logFMax - logFMin);

    auto toScreen = [&](float fGHz, float db) -> ImVec2 {
        float u = (std::log10(std::max(0.01f, fGHz)) - logFMin) / logFSpan;
        float v = (db - minDb) / (maxDb - minDb);
        return ImVec2(plotMin.x + u * plotW, plotMax.y - v * plotH);
    };

    // Horizontal dB Gridlines & Labels
    for (int g = 0; g <= 4; ++g) {
        float frac = g / 4.0f;
        float y = plotMax.y - frac * plotH;
        float dbVal = minDb + frac * (maxDb - minDb);
        drawList->AddLine(ImVec2(plotMin.x, y), ImVec2(plotMax.x, y), IM_COL32(60, 70, 88, 130), 1.0f);
        char dbLbl[32];
        std::snprintf(dbLbl, sizeof(dbLbl), "%.1f", dbVal);
        drawList->AddText(ImVec2(origin.x + 6.0f, y - 6.0f), IM_COL32(180, 190, 205, 230), dbLbl);
    }

    // Vertical Decade Gridlines (1 GHz, 10 GHz, 100 GHz)
    const float decades[] = { 1.0f, 10.0f, 100.0f };
    for (float dFreq : decades) {
        if (dFreq >= freqGhz.front() * 0.99f && dFreq <= freqGhz.back() * 1.01f) {
            float x = toScreen(dFreq, minDb).x;
            drawList->AddLine(ImVec2(x, plotMin.y), ImVec2(x, plotMax.y), IM_COL32(60, 70, 88, 130), 1.0f);
            char fLbl[32];
            std::snprintf(fLbl, sizeof(fLbl), "%.0fG", dFreq);
            drawList->AddText(ImVec2(x - 10.0f, plotMax.y + 5.0f), IM_COL32(180, 190, 205, 230), fLbl);
        }
    }

    // Plot Bode Magnitude Polyline
    for (size_t i = 0; i + 1 < freqGhz.size(); ++i) {
        ImVec2 p1 = toScreen(freqGhz[i], magDb[i]);
        ImVec2 p2 = toScreen(freqGhz[i + 1], magDb[i + 1]);
        drawList->AddLine(p1, p2, IM_COL32(55, 235, 165, 255), 2.2f);
    }

    // Active EM Frequency Marker Line
    if (activeMarkerFreqGhz >= freqGhz.front() && activeMarkerFreqGhz <= freqGhz.back()) {
        float mx = toScreen(activeMarkerFreqGhz, minDb).x;
        drawList->AddLine(ImVec2(mx, plotMin.y), ImVec2(mx, plotMax.y), IM_COL32(255, 195, 65, 210), 1.4f);
    }

    // Interactive Mouse Hover Crosshair & Value Tooltip
    ImVec2 mouse = ImGui::GetMousePos();
    if (mouse.x >= plotMin.x && mouse.x <= plotMax.x && mouse.y >= plotMin.y && mouse.y <= plotMax.y) {
        float uMouse = (mouse.x - plotMin.x) / plotW;
        float hoverF = std::pow(10.0f, logFMin + uMouse * logFSpan);
        size_t bestIdx = 0;
        float bestDist = 1e30f;
        for (size_t i = 0; i < freqGhz.size(); ++i) {
            float d = std::abs(freqGhz[i] - hoverF);
            if (d < bestDist) { bestDist = d; bestIdx = i; }
        }
        ImVec2 snapPt = toScreen(freqGhz[bestIdx], magDb[bestIdx]);
        drawList->AddCircleFilled(snapPt, 4.0f, IM_COL32(255, 220, 80, 255));
        char tip[64];
        std::snprintf(tip, sizeof(tip), "%.2f GHz : %.2f dB", freqGhz[bestIdx], magDb[bestIdx]);
        drawList->AddText(ImVec2(plotMin.x + 6.0f, plotMin.y + 4.0f), IM_COL32(255, 235, 130, 255), tip);
    }
}

// ============================================================================
// 3D ISOMETRIC CFD CONJUGATE HEAT TRANSFER & STREAMLINE RENDERER (TAB 3)
// ============================================================================
static void renderCfdConjugateCoolingMap(
    ImDrawList* drawList,
    const ImVec2& canvasOrigin,
    const ImVec2& canvasSize,
    const CfdSimulationResult& cfdRes,
    const CfdCoolingConfig& cfdCfg,
    const std::vector<ThermalHeatSource>& heatSources,
    float yawDeg, float pitchDeg,
    bool showStreamlines)
{
    int nx = cfdCfg.nx;
    int ny = cfdCfg.ny;
    if (!drawList || nx < 2 || ny < 2 ||
        cfdRes.cooledDieTempK.size() < static_cast<size_t>(nx * ny)) return;

    double minK = cfdCfg.inletTempK;
    double maxK = std::max(cfdRes.peakDieTempCooledK, minK + 0.5);
    double spanK = maxK - minK;

    float yawRad   = yawDeg * static_cast<float>(M_PI) / 180.0f;
    float pitchRad = pitchDeg * static_cast<float>(M_PI) / 180.0f;
    float cosY = std::cos(yawRad), sinY = std::sin(yawRad);
    float sinP = std::sin(pitchRad), cosP = std::cos(pitchRad);

    float scale = std::min(canvasSize.x * 0.45f, canvasSize.y * 0.56f);
    ImVec2 center(canvasOrigin.x + canvasSize.x * 0.48f, canvasOrigin.y + canvasSize.y * 0.60f);

    auto project3D = [&](float u, float v, float z) -> ImVec2 {
        float rx = u * cosY - v * sinY;
        float ry = u * sinY + v * cosY;
        float sx = center.x + rx * scale * 1.42f;
        float sy = center.y + (ry * sinP - z * cosP) * scale;
        return ImVec2(sx, sy);
    };

    // 1. Package Substrate Base Skirts
    float subThick = 0.036f;
    ImVec2 b00 = project3D(-0.5f, -0.5f, 0.0f);
    ImVec2 b10 = project3D( 0.5f, -0.5f, 0.0f);
    ImVec2 b11 = project3D( 0.5f,  0.5f, 0.0f);
    ImVec2 b01 = project3D(-0.5f,  0.5f, 0.0f);

    ImVec2 d00 = project3D(-0.5f, -0.5f, -subThick);
    ImVec2 d10 = project3D( 0.5f, -0.5f, -subThick);
    ImVec2 d11 = project3D( 0.5f,  0.5f, -subThick);
    ImVec2 d01 = project3D(-0.5f,  0.5f, -subThick);

    drawList->AddQuadFilled(b01, b11, d11, d01, IM_COL32(60, 82, 102, 235));
    drawList->AddQuadFilled(b10, b11, d11, d10, IM_COL32(45, 65, 85, 235));
    drawList->AddQuadFilled(b00, b01, d01, d00, IM_COL32(50, 70, 90, 235));

    // 2. Cooled Silicon Die Conjugate Interface Surface T_die,CHT(u,v)
    for (int iy = 0; iy < ny - 1; ++iy) {
        float v0 = static_cast<float>(iy) / (ny - 1) - 0.5f;
        float v1 = static_cast<float>(iy + 1) / (ny - 1) - 0.5f;
        for (int ix = 0; ix < nx - 1; ++ix) {
            float u0 = static_cast<float>(ix) / (nx - 1) - 0.5f;
            float u1 = static_cast<float>(ix + 1) / (nx - 1) - 0.5f;

            double t00 = (cfdRes.cooledDieTempK[iy * nx + ix] - minK) / spanK;
            double t10 = (cfdRes.cooledDieTempK[iy * nx + (ix + 1)] - minK) / spanK;
            double t11 = (cfdRes.cooledDieTempK[(iy + 1) * nx + (ix + 1)] - minK) / spanK;
            double t01 = (cfdRes.cooledDieTempK[(iy + 1) * nx + ix] - minK) / spanK;
            double tAvg = 0.25 * (t00 + t10 + t11 + t01);

            ImVec2 p00 = project3D(u0, v0, static_cast<float>(t00) * 0.045f);
            ImVec2 p10 = project3D(u1, v0, static_cast<float>(t10) * 0.045f);
            ImVec2 p11 = project3D(u1, v1, static_cast<float>(t11) * 0.045f);
            ImVec2 p01 = project3D(u0, v1, static_cast<float>(t01) * 0.045f);

            drawList->AddQuadFilled(p00, p10, p11, p01, evaluateThermalJetColor(tAvg, 0.94f));
            drawList->AddQuad(p00, p10, p11, p01, IM_COL32(20, 28, 38, 40), 0.5f);
        }
    }

    // 3. Raised Chiplet Blocks on the Cooled Die
    for (const auto& src : heatSources) {
        if (src.powerWatts <= 1e-9) continue;
        float cu = static_cast<float>(src.normX) - 0.5f;
        float cv = static_cast<float>(src.normY) - 0.5f;
        float hw = 0.075f, hh = 0.055f;

        //ImVec2 c00 = project3D(cu - hw, cv - hh, 0.015f);
        //ImVec2 c10 = project3D(cu + hw, cv - hh, 0.015f);
        ImVec2 c11 = project3D(cu + hw, cv + hh, 0.015f);
        ImVec2 c01 = project3D(cu - hw, cv + hh, 0.015f);

        ImVec2 t00 = project3D(cu - hw, cv - hh, 0.048f);
        ImVec2 t10 = project3D(cu + hw, cv - hh, 0.048f);
        ImVec2 t11 = project3D(cu + hw, cv + hh, 0.048f);
        ImVec2 t01 = project3D(cu - hw, cv + hh, 0.048f);

        drawList->AddQuadFilled(c01, c11, t11, t01, IM_COL32(140, 160, 180, 180));
        drawList->AddQuadFilled(t00, t10, t11, t01, IM_COL32(185, 205, 225, 190));
        drawList->AddQuad(t00, t10, t11, t01, IM_COL32(30, 40, 55, 220), 1.2f);
    }

    // 4. Translucent Top Fluid Channel Enclosure Wireframe + Inlet/Outlet Arrows
    float chHeight = 0.14f;
    ImVec2 f00 = project3D(-0.5f, -0.5f, chHeight);
    ImVec2 f10 = project3D( 0.5f, -0.5f, chHeight);
    ImVec2 f11 = project3D( 0.5f,  0.5f, chHeight);
    ImVec2 f01 = project3D(-0.5f,  0.5f, chHeight);

    ImU32 ductCol = IM_COL32(110, 190, 255, 110);
    drawList->AddQuad(f00, f10, f11, f01, ductCol, 1.1f);
    drawList->AddLine(b00, f00, ductCol, 1.0f);
    drawList->AddLine(b10, f10, ductCol, 1.0f);
    drawList->AddLine(b11, f11, ductCol, 1.0f);
    drawList->AddLine(b01, f01, ductCol, 1.0f);

    ImVec2 inLbl = project3D(-0.56f, 0.0f, 0.08f);
    ImVec2 outLbl = project3D(0.54f, 0.0f, 0.08f);
    drawList->AddText(ImVec2(inLbl.x - 42.0f, inLbl.y - 6.0f), IM_COL32(90, 210, 255, 245), "INLET ->");
    drawList->AddText(ImVec2(outLbl.x + 6.0f, outLbl.y - 6.0f), IM_COL32(255, 145, 90, 245), "-> OUTLET");

    // 5. Elevated 3D Lagrangian Coolant Streamlines Colored by Fluid Temperature
    if (showStreamlines) {
        double maxFluidSpan = std::max(cfdRes.maxFluidTempK - minK, 0.25);
        for (const auto& line : cfdRes.streamlines) {
            if (line.size() < 2) continue;
            for (size_t i = 0; i + 1 < line.size(); ++i) {
                float uA = static_cast<float>(line[i].u) - 0.5f;
                float vA = static_cast<float>(line[i].v) - 0.5f;
                float uB = static_cast<float>(line[i + 1].u) - 0.5f;
                float vB = static_cast<float>(line[i + 1].v) - 0.5f;

                double tNorm = (line[i].tempK - minK) / maxFluidSpan;
                float zStream = 0.075f + static_cast<float>(tNorm) * 0.045f;

                ImVec2 pA = project3D(uA, vA, zStream);
                ImVec2 pB = project3D(uB, vB, zStream);
                ImU32 sCol = evaluateThermalJetColor(tNorm, 0.95f);
                drawList->AddLine(pA, pB, sCol, 2.4f);

                // Draw directional chevron arrowhead at midpoint of each streamline
                if (i == line.size() / 2) {
                    ImVec2 dir(pB.x - pA.x, pB.y - pA.y);
                    float len = std::hypot(dir.x, dir.y);
                    if (len > 1e-3f) {
                        dir.x /= len; dir.y /= len;
                        ImVec2 perp(-dir.y, dir.x);
                        ImVec2 tip(pB.x + dir.x * 4.0f, pB.y + dir.y * 4.0f);
                        ImVec2 w1(pB.x - dir.x * 5.0f + perp.x * 3.5f, pB.y - dir.y * 5.0f + perp.y * 3.5f);
                        ImVec2 w2(pB.x - dir.x * 5.0f - perp.x * 3.5f, pB.y - dir.y * 5.0f - perp.y * 3.5f);
                        drawList->AddTriangleFilled(tip, w1, w2, sCol);
                    }
                }
            }
        }
    }

    // 6. CFD Telemetry Readout Box (Bottom-Left)
    float boxX = canvasOrigin.x + 12.0f;
    float boxY = canvasOrigin.y + canvasSize.y - 142.0f;
    drawList->AddRectFilled(ImVec2(boxX, boxY), ImVec2(boxX + 258.0f, boxY + 132.0f), IM_COL32(22, 26, 34, 225), 4.0f);
    drawList->AddRect(ImVec2(boxX, boxY), ImVec2(boxX + 258.0f, boxY + 132.0f), IM_COL32(85, 110, 135, 220), 4.0f);

    char cfdInfo[256];
    std::snprintf(cfdInfo, sizeof(cfdInfo),
                  "Conv. Coeff h:  %.1f W/m2K\n"
                  "Cooled Peak T:  %.2f K\n"
                  "Outlet Fluid T: %.2f K\n"
                  "Pressure Drop:  %.1f Pa\n"
                  "Pump Power:     %.2f mW\n"
                  "Heat Removed:   %.2f mW\n"
                  "Cool-Down t95%%: %.2f s (tau=%.2fs)",
                  cfdRes.avgConvectiveCoeffWm2K,
                  cfdRes.peakDieTempCooledK,
                  cfdRes.outletAvgTempK,
                  cfdRes.pressureDropPa,
                  cfdRes.pumpingPowerMw,
                  cfdRes.totalHeatRemovedW * 1e3,
                  cfdRes.cooldownTime95Sec,
                  cfdRes.thermalTimeConstantSec);
    drawList->AddText(ImVec2(boxX + 8.0f, boxY + 7.0f), IM_COL32(235, 245, 255, 255), cfdInfo);

    // 7. Vertical Die Temperature Jet Colorbar (Right Edge)
    float barX = canvasOrigin.x + canvasSize.x - 92.0f;
    float barY = canvasOrigin.y + 28.0f;
    float barW = 14.0f;
    float barH = std::max(90.0f, canvasSize.y - 60.0f);
    int bands = 32;

    drawList->AddText(ImVec2(barX - 16.0f, barY - 20.0f), IM_COL32(240, 245, 255, 255), "Die Temp (K)");
    for (int i = 0; i < bands; ++i) {
        double tTop = 1.0 - static_cast<double>(i) / bands;
        double tBot = 1.0 - static_cast<double>(i + 1) / bands;
        float y0 = barY + (barH * i) / bands;
        float y1 = barY + (barH * (i + 1)) / bands;
        drawList->AddRectFilled(ImVec2(barX, y0), ImVec2(barX + barW, y1),
                                evaluateThermalJetColor(0.5 * (tTop + tBot), 1.0f));
    }
    drawList->AddRect(ImVec2(barX, barY), ImVec2(barX + barW, barY + barH), IM_COL32(220, 225, 235, 220));

    for (int tick = 0; tick <= 4; ++tick) {
        double frac = 1.0 - (0.25 * tick);
        double val = minK + frac * spanK;
        float ty = barY + (barH * tick) / 4.0f - 6.0f;
        char lbl[32];
        std::snprintf(lbl, sizeof(lbl), "%.2f", val);
        drawList->AddText(ImVec2(barX + barW + 6.0f, ty), IM_COL32(230, 235, 245, 255), lbl);
    }
}

static LayoutDesign buildLayoutDesignFromSchematic(
    const std::map<std::string, VisualComponent>& visualComponents)
{
    LayoutDesign design;
    design.designName = "FreyaLab_Schematic_PCB";
    if (visualComponents.empty()) return design;

    float minX = 1e30f, maxX = -1e30f, minY = 1e30f, maxY = -1e30f;
    for (const auto& kv : visualComponents) {
        minX = std::min(minX, kv.second.posX);
        maxX = std::max(maxX, kv.second.posX + 120.0f);
        minY = std::min(minY, kv.second.posY);
        maxY = std::max(maxY, kv.second.posY + 60.0f);
    }

    // Scale schematic pixels to physical mm (10 px = 1.0 mm) with 2 mm board margin
    constexpr double pxToMm = 0.1;
    design.boardMinXMm = 0.0;
    design.boardMinYMm = 0.0;
    design.boardMaxXMm = std::max(10.0, (maxX - minX) * pxToMm + 4.0);
    design.boardMaxYMm = std::max(8.0,  (maxY - minY) * pxToMm + 4.0);

    auto toMmX = [&](float wx) { return (wx - minX) * pxToMm + 2.0; };
    auto toMmY = [&](float wy) { return (wy - minY) * pxToMm + 2.0; };

    struct PinMm { double x, y; };
    std::map<std::string, std::vector<PinMm>> netPins;

    for (const auto& kv : visualComponents) {
        const auto& vc = kv.second;
        std::vector<PinWorldPos> worldPins = getComponentWorldPins(vc);
        std::vector<PinMm> pins;
        pins.reserve(worldPins.size());
        for (const auto& wp : worldPins) {
            pins.push_back({ toMmX(wp.x), toMmY(wp.y) });
        }

        // Add component SMD pads
        for (size_t i = 0; i < pins.size(); ++i) {
            std::string net = (i < vc.connectedNodes.size()) ? vc.connectedNodes[i] : "";
            LayoutPadOrPolygon pad;
            pad.netName = net;
            pad.componentRef = vc.name;
            pad.layerId = 0;
            pad.vertices = {
                { pins[i].x - 0.5, pins[i].y - 0.4 },
                { pins[i].x + 0.5, pins[i].y - 0.4 },
                { pins[i].x + 0.5, pins[i].y + 0.4 },
                { pins[i].x - 0.5, pins[i].y + 0.4 }
            };
            design.polygons.push_back(std::move(pad));

            std::string upperNet = net;
            std::transform(upperNet.begin(), upperNet.end(), upperNet.begin(),
                           [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
            if (!upperNet.empty() && upperNet != "0" && upperNet != "GND" && upperNet != "GROUND") {
                netPins[upperNet].push_back(pins[i]);
            }
        }
    }

    // Add Manhattan Z-routed copper traces
    for (const auto& kv : netPins) {
        auto pts = kv.second;
        if (pts.size() < 2) continue;
        std::sort(pts.begin(), pts.end(), [](const PinMm& a, const PinMm& b) {
            return (std::abs(a.x - b.x) > 1e-3) ? (a.x < b.x) : (a.y < b.y);
        });
        for (size_t i = 0; i + 1 < pts.size(); ++i) {
            double midX = 0.5 * (pts[i].x + pts[i + 1].x);
            design.traces.push_back({ kv.first, 0, 0.25, { pts[i].x, pts[i].y }, { midX, pts[i].y } });
            design.traces.push_back({ kv.first, 0, 0.25, { midX, pts[i].y },     { midX, pts[i + 1].y } });
            design.traces.push_back({ kv.first, 0, 0.25, { midX, pts[i + 1].y }, { pts[i + 1].x, pts[i + 1].y } });
        }
    }

    return design;
}

// ============================================================================
// TRUE 3D HARDWARE-ACCELERATED OPENGL FBO + BLINN-PHONG RENDERER
// ============================================================================
struct Vertex3DPhong {
    float px, py, pz;
    float nx, ny, nz;
    float r, g, b, a;
};

class Phong3DViewportRenderer {
public:
    GLuint fbo = 0;
    GLuint colorTex = 0;
    GLuint depthRbo = 0;
    GLuint vao = 0;
    GLuint vbo = 0;
    GLuint shader = 0;
    int width = 0;
    int height = 0;

    void ensureInitialized() {
        if (shader != 0) return;

        const char* vsSrc = R"(#version 330 core
            layout(location = 0) in vec3 aPos;
            layout(location = 1) in vec3 aNormal;
            layout(location = 2) in vec4 aColor;

            uniform mat4 uMVP;
            uniform mat4 uModel;

            out vec3 vFragPos;
            out vec3 vNormal;
            out vec4 vColor;

            void main() {
                vec4 worldPos = uModel * vec4(aPos, 1.0);
                vFragPos = worldPos.xyz;
                vNormal = mat3(uModel) * aNormal;
                vColor = aColor;
                gl_Position = uMVP * vec4(aPos, 1.0);
            }
        )";

        const char* fsSrc = R"(#version 330 core
            in vec3 vFragPos;
            in vec3 vNormal;
            in vec4 vColor;

            uniform vec3 uLightDir;
            uniform vec3 uViewPos;
            uniform float uShininess;

            out vec4 FragColor;

            void main() {
                vec3 N = normalize(vNormal);
                if (!gl_FrontFacing) N = -N;
                vec3 L = normalize(uLightDir);
                vec3 V = normalize(uViewPos - vFragPos);
                vec3 H = normalize(L + V);

                float ambient = 0.28;
                float diff = max(dot(N, L), 0.0) * 0.65;
                float spec = pow(max(dot(N, H), 0.0), uShininess) * 0.35;

                vec3 litColor = vColor.rgb * (ambient + diff) + vec3(spec);
                FragColor = vec4(litColor, vColor.a);
            }
        )";

        auto compile = [](GLenum type, const char* src) -> GLuint {
            GLuint id = glCreateShader(type);
            glShaderSource(id, 1, &src, nullptr);
            glCompileShader(id);
            return id;
        };

        GLuint vs = compile(GL_VERTEX_SHADER, vsSrc);
        GLuint fs = compile(GL_FRAGMENT_SHADER, fsSrc);
        shader = glCreateProgram();
        glAttachShader(shader, vs);
        glAttachShader(shader, fs);
        glLinkProgram(shader);
        glDeleteShader(vs);
        glDeleteShader(fs);

        glGenVertexArrays(1, &vao);
        glGenBuffers(1, &vbo);
        glBindVertexArray(vao);
        glBindBuffer(GL_ARRAY_BUFFER, vbo);
        glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, sizeof(Vertex3DPhong), (void*)offsetof(Vertex3DPhong, px));
        glEnableVertexAttribArray(0);
        glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, sizeof(Vertex3DPhong), (void*)offsetof(Vertex3DPhong, nx));
        glEnableVertexAttribArray(1);
        glVertexAttribPointer(2, 4, GL_FLOAT, GL_FALSE, sizeof(Vertex3DPhong), (void*)offsetof(Vertex3DPhong, r));
        glEnableVertexAttribArray(2);
        glBindVertexArray(0);
    }

    void resizeFbo(int reqW, int reqH) {
        int w = std::max(64, reqW);
        int h = std::max(64, reqH);
        if (w == width && h == height && fbo != 0) return;
        width = w;
        height = h;

        if (fbo == 0) glGenFramebuffers(1, &fbo);
        if (colorTex == 0) glGenTextures(1, &colorTex);
        if (depthRbo == 0) glGenRenderbuffers(1, &depthRbo);

        glBindTexture(GL_TEXTURE_2D, colorTex);
        glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA8, width, height, 0, GL_RGBA, GL_UNSIGNED_BYTE, nullptr);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);

        glBindRenderbuffer(GL_RENDERBUFFER, depthRbo);
        glRenderbufferStorage(GL_RENDERBUFFER, GL_DEPTH_COMPONENT24, width, height);

        glBindFramebuffer(GL_FRAMEBUFFER, fbo);
        glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, colorTex, 0);
        glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_DEPTH_ATTACHMENT, GL_RENDERBUFFER, depthRbo);
        glBindFramebuffer(GL_FRAMEBUFFER, 0);
    }

    void renderMesh(const std::vector<Vertex3DPhong>& tris,
                    float yawDeg, float pitchDeg, float distance,
                    float shininess = 32.0f) {
        if (tris.empty() || fbo == 0) return;

        glBindFramebuffer(GL_FRAMEBUFFER, fbo);
        glViewport(0, 0, width, height);
        glEnable(GL_DEPTH_TEST);
        glDepthFunc(GL_LESS);
        glClearColor(0.09f, 0.11f, 0.15f, 1.0f);
        glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

        float aspect = static_cast<float>(width) / static_cast<float>(std::max(1, height));
        float fovRad = 42.0f * static_cast<float>(M_PI) / 180.0f;
        float f = 1.0f / std::tan(fovRad * 0.5f);
        float zNear = 0.05f, zFar = 25.0f;

        float proj[16] = {
            f / aspect, 0, 0, 0,
            0, f, 0, 0,
            0, 0, (zFar + zNear) / (zNear - zFar), -1.0f,
            0, 0, (2.0f * zFar * zNear) / (zNear - zFar), 0
        };

        float yaw = yawDeg * static_cast<float>(M_PI) / 180.0f;
        float pitch = pitchDeg * static_cast<float>(M_PI) / 180.0f;
        float camX = distance * std::cos(pitch) * std::sin(yaw);
        float camY = -distance * std::cos(pitch) * std::cos(yaw);
        float camZ = distance * std::sin(pitch);

        // LookAt(eye=(camX,camY,camZ), center=(0,0,0.12), up=(0,0,1))
        float fx = -camX, fy = -camY, fz = 0.12f - camZ;
        float flen = std::sqrt(fx * fx + fy * fy + fz * fz);
        fx /= flen; fy /= flen; fz /= flen;

        // s = f x up(0,0,1) = (fy, -fx, 0)
        float sx = fy, sy = -fx, sz = 0.0f;
        float slen = std::hypot(sx, sy);
        if (slen > 1e-6f) { sx /= slen; sy /= slen; }

        // u = s x f
        float ux = sy * fz - sz * fy;
        float uy = sz * fx - sx * fz;
        float uz = sx * fy - sy * fx;

        float view[16] = {
            sx, ux, -fx, 0,
            sy, uy, -fy, 0,
            sz, uz, -fz, 0,
            -(sx * camX + sy * camY + sz * camZ),
            -(ux * camX + uy * camY + uz * camZ),
             (fx * camX + fy * camY + fz * camZ), 1.0f
        };

        float mvp[16] = {};
        for (int c = 0; c < 4; ++c) {
            for (int r = 0; r < 4; ++r) {
                for (int k = 0; k < 4; ++k) {
                    mvp[c * 4 + r] += proj[k * 4 + r] * view[c * 4 + k];
                }
            }
        }

        float model[16] = {
            1, 0, 0, 0,
            0, 1, 0, 0,
            0, 0, 1, 0,
            0, 0, 0, 1
        };

        glUseProgram(shader);
        glUniformMatrix4fv(glGetUniformLocation(shader, "uMVP"), 1, GL_FALSE, mvp);
        glUniformMatrix4fv(glGetUniformLocation(shader, "uModel"), 1, GL_FALSE, model);
        glUniform3f(glGetUniformLocation(shader, "uLightDir"), 0.45f, -0.55f, 0.75f);
        glUniform3f(glGetUniformLocation(shader, "uViewPos"), camX, camY, camZ);
        glUniform1f(glGetUniformLocation(shader, "uShininess"), shininess);

        glBindVertexArray(vao);
        glBindBuffer(GL_ARRAY_BUFFER, vbo);
        glBufferData(GL_ARRAY_BUFFER, tris.size() * sizeof(Vertex3DPhong), tris.data(), GL_DYNAMIC_DRAW);
        glDrawArrays(GL_TRIANGLES, 0, static_cast<GLsizei>(tris.size()));
        glBindVertexArray(0);
        

        glDisable(GL_DEPTH_TEST);
        glBindFramebuffer(GL_FRAMEBUFFER, 0);
    }

    void cleanup() {
        if (vbo) { glDeleteBuffers(1, &vbo); vbo = 0; }
        if (vao) { glDeleteVertexArrays(1, &vao); vao = 0; }
        if (shader) { glDeleteProgram(shader); shader = 0; }
        if (depthRbo) { glDeleteRenderbuffers(1, &depthRbo); depthRbo = 0; }
        if (colorTex) { glDeleteTextures(1, &colorTex); colorTex = 0; }
        if (fbo) { glDeleteFramebuffers(1, &fbo); fbo = 0; }
    }
};

static inline void jetRgbFloat(double tNorm, float& r, float& g, float& b) {
    ImU32 col = evaluateThermalJetColor(tNorm, 1.0f);
    r = ((col >> IM_COL32_R_SHIFT) & 0xFF) / 255.0f;
    g = ((col >> IM_COL32_G_SHIFT) & 0xFF) / 255.0f;
    b = ((col >> IM_COL32_B_SHIFT) & 0xFF) / 255.0f;
}

static void appendLitQuad(std::vector<Vertex3DPhong>& out,
                          const float p0[3], const float p1[3],
                          const float p2[3], const float p3[3],
                          float r, float g, float b, float a = 1.0f) {
    float ux = p1[0] - p0[0], uy = p1[1] - p0[1], uz = p1[2] - p0[2];
    float vx = p2[0] - p0[0], vy = p2[1] - p0[1], vz = p2[2] - p0[2];
    float nx = uy * vz - uz * vy;
    float ny = uz * vx - ux * vz;
    float nz = ux * vy - uy * vx;
    float len = std::sqrt(nx * nx + ny * ny + nz * nz);
    if (len > 1e-7f) { nx /= len; ny /= len; nz /= len; }

    Vertex3DPhong v0{ p0[0], p0[1], p0[2], nx, ny, nz, r, g, b, a };
    Vertex3DPhong v1{ p1[0], p1[1], p1[2], nx, ny, nz, r, g, b, a };
    Vertex3DPhong v2{ p2[0], p2[1], p2[2], nx, ny, nz, r, g, b, a };
    Vertex3DPhong v3{ p3[0], p3[1], p3[2], nx, ny, nz, r, g, b, a };
    out.push_back(v0); out.push_back(v1); out.push_back(v2);
    out.push_back(v0); out.push_back(v2); out.push_back(v3);
}

static void appendLitBox(std::vector<Vertex3DPhong>& out,
                         float x0, float y0, float z0,
                         float x1, float y1, float z1,
                         float r, float g, float b) {
    float p000[3] = {x0, y0, z0}, p100[3] = {x1, y0, z0};
    float p110[3] = {x1, y1, z0}, p010[3] = {x0, y1, z0};
    float p001[3] = {x0, y0, z1}, p101[3] = {x1, y0, z1};
    float p111[3] = {x1, y1, z1}, p011[3] = {x0, y1, z1};

    appendLitQuad(out, p001, p101, p111, p011, r, g, b); // +Z top

    appendLitQuad(out, p010, p110, p100, p000, r * 0.75f, g * 0.75f, b * 0.75f); // -Z bottom
    appendLitQuad(out, p000, p100, p101, p001, r * 0.88f, g * 0.88f, b * 0.88f); // -Y front
    appendLitQuad(out, p110, p010, p011, p111, r * 0.88f, g * 0.88f, b * 0.88f); // +Y back
    appendLitQuad(out, p100, p110, p111, p101, r * 0.82f, g * 0.82f, b * 0.82f); // +X right
    appendLitQuad(out, p010, p000, p001, p011, r * 0.82f, g * 0.82f, b * 0.82f); // -X left
}
// Newly added for multiphysics
static void renderScalar2DHeatmapPanel(
    ImDrawList* dl, const ImVec2& origin, const ImVec2& size,
    const std::vector<double>& grid, int nx, int ny,
    const char* title, const char* unitTitle,
    const std::vector<bool>* mask = nullptr,
    bool circularAperture = false)
{
    if (!dl) return;
    dl->AddRectFilled(origin, ImVec2(origin.x + size.x, origin.y + size.y), IM_COL32(22, 26, 34, 255), 4.0f);
    dl->AddRect(origin, ImVec2(origin.x + size.x, origin.y + size.y), IM_COL32(70, 85, 105, 255), 4.0f);
    dl->AddText(ImVec2(origin.x + 10.0f, origin.y + 6.0f), IM_COL32(130, 220, 255, 255), title);

    if (grid.size() < static_cast<size_t>(nx * ny) || nx < 2 || ny < 2) return;

    double minV = 1e99, maxV = -1e99;
    for (int i = 0; i < nx * ny; ++i) {
        if (mask && i < static_cast<int>(mask->size()) && !(*mask)[i]) continue;
        minV = std::min(minV, grid[i]);
        maxV = std::max(maxV, grid[i]);
    }
    if (minV > maxV) { minV = 0.0; maxV = 1.0; }
    double span = std::max(maxV - minV, 1e-12);

    float padL = 16.0f, padR = 96.0f, padT = 28.0f, padB = 14.0f;
    float plotW = std::max(30.0f, size.x - padL - padR);
    float plotH = std::max(30.0f, size.y - padT - padB);
    if (circularAperture) {
        float side = std::min(plotW, plotH);
        padL += 0.5f * (plotW - side);
        plotW = plotH = side;
    }

    float cellW = plotW / static_cast<float>(nx);
    float cellH = plotH / static_cast<float>(ny);
    for (int iy = 0; iy < ny; ++iy) {
        for (int ix = 0; ix < nx; ++ix) {
            int idx = iy * nx + ix;
            if (mask && idx < static_cast<int>(mask->size()) && !(*mask)[idx]) continue;
            double norm = (grid[idx] - minV) / span;
            float x0 = origin.x + padL + ix * cellW;
            float y0 = origin.y + padT + (ny - 1 - iy) * cellH;
            dl->AddRectFilled(ImVec2(x0, y0), ImVec2(x0 + cellW + 0.5f, y0 + cellH + 0.5f),
                              evaluateThermalJetColor(norm, 0.96f));
        }
    }
    if (circularAperture) {
        dl->AddCircle(ImVec2(origin.x + padL + 0.5f * plotW, origin.y + padT + 0.5f * plotH),
                      0.5f * plotW, IM_COL32(220, 230, 245, 210), 48, 1.5f);
    }

    float barX = origin.x + size.x - 82.0f;
    float barY = origin.y + 32.0f;
    float barW = 14.0f;
    float barH = std::max(60.0f, size.y - 48.0f);
    dl->AddText(ImVec2(barX - 10.0f, barY - 20.0f), IM_COL32(240, 245, 255, 255), unitTitle);
    for (int i = 0; i < 32; ++i) {
        double tMid = 1.0 - (static_cast<double>(i) + 0.5) / 32.0;
        dl->AddRectFilled(ImVec2(barX, barY + (barH * i) / 32.0f),
                          ImVec2(barX + barW, barY + (barH * (i + 1)) / 32.0f),
                          evaluateThermalJetColor(tMid, 1.0f));
    }
    dl->AddRect(ImVec2(barX, barY), ImVec2(barX + barW, barY + barH), IM_COL32(220, 225, 235, 220));
    for (int tick = 0; tick <= 4; ++tick) {
        double val = minV + (1.0 - 0.25 * tick) * (maxV - minV);
        char lbl[32];
        std::snprintf(lbl, sizeof(lbl), "%.2e", val);
        dl->AddText(ImVec2(barX + barW + 6.0f, barY + (barH * tick) / 4.0f - 6.0f), IM_COL32(230, 235, 245, 255), lbl);
    }
}

static void renderScalarLinePlotPanel(
    ImDrawList* dl, const ImVec2& origin, const ImVec2& size,
    const char* title, const char* xLabel,
    const std::vector<double>& xData,
    const std::vector<double>& yData1,
    const std::vector<double>* yData2 = nullptr,
    bool logY1 = false)
{
    if (!dl) return;
    dl->AddRectFilled(origin, ImVec2(origin.x + size.x, origin.y + size.y), IM_COL32(22, 26, 34, 255), 4.0f);
    dl->AddRect(origin, ImVec2(origin.x + size.x, origin.y + size.y), IM_COL32(70, 85, 105, 255), 4.0f);
    dl->AddText(ImVec2(origin.x + 10.0f, origin.y + 6.0f), IM_COL32(130, 220, 255, 255), title);

    if (xData.size() < 2 || yData1.size() != xData.size()) return;

    float padL = 46.0f, padR = 14.0f, padT = 26.0f, padB = 22.0f;
    ImVec2 pMin(origin.x + padL, origin.y + padT);
    ImVec2 pMax(origin.x + size.x - padR, origin.y + size.y - padB);
    float pw = std::max(10.0f, pMax.x - pMin.x);
    float ph = std::max(10.0f, pMax.y - pMin.y);

    std::vector<double> y1Proc(yData1.size());
    for (size_t i = 0; i < yData1.size(); ++i) {
        y1Proc[i] = logY1 ? std::log10(std::max(1e-6, yData1[i])) : yData1[i];
    }

    auto mmX = std::minmax_element(xData.begin(), xData.end());
    auto mmY = std::minmax_element(y1Proc.begin(), y1Proc.end());
    double minX = *mmX.first, maxX = *mmX.second;
    double minY = *mmY.first, maxY = *mmY.second;
    if (yData2 && yData2->size() == xData.size() && !logY1) {
        auto mmY2 = std::minmax_element(yData2->begin(), yData2->end());
        minY = std::min(minY, *mmY2.first);
        maxY = std::max(maxY, *mmY2.second);
    }
    double spanX = std::max(maxX - minX, 1e-12);
    double spanY = std::max(maxY - minY, 1e-12);

    for (int g = 0; g <= 3; ++g) {
        float frac = g / 3.0f;
        float y = pMax.y - frac * ph;
        dl->AddLine(ImVec2(pMin.x, y), ImVec2(pMax.x, y), IM_COL32(60, 70, 88, 120), 1.0f);
        char lbl[24];
        double val = minY + frac * spanY;
        std::snprintf(lbl, sizeof(lbl), logY1 ? "1e%.1f" : "%.2g", val);
        dl->AddText(ImVec2(origin.x + 4.0f, y - 6.0f), IM_COL32(180, 190, 205, 220), lbl);
    }

    auto toPt = [&](size_t idx, double yVal) -> ImVec2 {
        float u = static_cast<float>((xData[idx] - minX) / spanX);
        float v = static_cast<float>((yVal - minY) / spanY);
        return ImVec2(pMin.x + u * pw, pMax.y - v * ph);
    };

    for (size_t i = 0; i + 1 < xData.size(); ++i) {
        dl->AddLine(toPt(i, y1Proc[i]), toPt(i + 1, y1Proc[i + 1]), IM_COL32(55, 235, 165, 255), 2.0f);
        if (yData2 && yData2->size() == xData.size()) {
            dl->AddLine(toPt(i, (*yData2)[i]), toPt(i + 1, (*yData2)[i + 1]), IM_COL32(255, 175, 65, 235), 1.8f);
        }
    }
    dl->AddText(ImVec2(pMax.x - 75.0f, pMax.y + 4.0f), IM_COL32(180, 190, 205, 220), xLabel);
}

// ============================================================================
// MAIN GUI GRAPHICAL INTEGRATION WORKSPACE LOOP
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

    GLFWwindow* window = glfwCreateWindow(windowWidth, windowHeight, "FreyaLab Electro-Thermal CFD Electromagnetic Simulator", nullptr, nullptr);
    if (!window) { glfwTerminate(); return; }
    glfwMakeContextCurrent(window);
    glfwSwapInterval(1);
    gladLoadGLLoader((GLADloadproc)glfwGetProcAddress);

    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    ImGuiIO& io = ImGui::GetIO();
    io.ConfigFlags |= ImGuiConfigFlags_NavEnableKeyboard;

    ImGui::StyleColorsDark();
    ImGui_ImplGlfw_InitForOpenGL(window, true);
    ImGui_ImplOpenGL3_Init("#version 330 core");

    GLuint shaderProgram = compileShaders();
    GLint projLoc = glGetUniformLocation(shaderProgram, "projection");
    GLuint globalVAO, globalVBO;
    glGenVertexArrays(1, &globalVAO);
    glGenBuffers(1, &globalVBO);

    if (stimPulseWidth < 0.01f) stimPulseWidth = 10.0f;
    if (stimPulsePeriod < 0.02f) stimPulsePeriod = 20.0f;
    if (stimSinFreqHz < 1.0f) stimSinFreqHz = 50000.0f;
    if (stimCarrierHz < 10.0f) stimCarrierHz = 500000.0f;

    synchronizeVisualsFromNetlist();
    if (g_netlistParseSuccess) executeActiveSimulation();

    static char textBuffer[16384];
    std::memset(textBuffer, 0, sizeof(textBuffer));
    std::strncpy(textBuffer, rawNetlistBuffer.c_str(), std::min(sizeof(textBuffer) - 1, rawNetlistBuffer.length()));
    static SimulationWorkspace workspace;
    workspace.invalidateAllCaches();

    // Automatically detach the non-owning Netlist* when runInterfaceWorkspace() exits
    auto detachWorkspaceNetlist = [](SimulationWorkspace* ws) {
        if (ws) ws->setNetlist(nullptr);
    };
    std::unique_ptr<SimulationWorkspace, decltype(detachWorkspaceNetlist)> workspaceSessionGuard(
        &workspace, detachWorkspaceNetlist);

    static bool isDraggingComponent = false;

    static std::string activeDraggedCompKey = "";
    static float dragGrabOffsetWorldX = 0.0f, dragGrabOffsetWorldY = 0.0f;
    static bool isSimulationPaused = false;
    static Phong3DViewportRenderer phong3dRenderer;

    // Reset transient drag state cleanly at the start of every workspace session
    isDraggingComponent = false;
    activeDraggedCompKey.clear();

    auto syncEditorAndRun = [&]() {
        regenerateNetlistTextFromVisuals();
        std::memset(textBuffer, 0, sizeof(textBuffer));
        std::strncpy(textBuffer, rawNetlistBuffer.c_str(), std::min(sizeof(textBuffer) - 1, rawNetlistBuffer.length()));
        if (!isSimulationPaused) {
            executeActiveSimulation();
        } else {
            synchronizeVisualsFromNetlist();
        }
    };

    while (!glfwWindowShouldClose(window)) {
        glfwPollEvents();
        ImGui_ImplOpenGL3_NewFrame();
        ImGui_ImplGlfw_NewFrame();
        ImGui::NewFrame();
        glfwGetFramebufferSize(window, &windowWidth, &windowHeight);

        int schematicWidth = windowWidth - 420;
        int schematicHeight = static_cast<int>(windowHeight * 0.55f);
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
                    if (worldGridX >= vc.posX && worldGridX <= (vc.posX + blockW) &&
                        worldGridY >= vc.posY && worldGridY <= (vc.posY + blockH)) {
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
                    for (auto& pair : visualComponents) pair.second.isSelected = false;
                    activeDraggedCompKey = "";
                    isDraggingComponent = false;
                }
            }

            if (isDraggingComponent && ImGui::IsMouseDragging(ImGuiMouseButton_Left)) {
                if (!activeDraggedCompKey.empty() && visualComponents.find(activeDraggedCompKey) != visualComponents.end()) {
                    auto& vc = visualComponents[activeDraggedCompKey];
                    float targetWorldX = worldGridX - dragGrabOffsetWorldX;
                    float targetWorldY = worldGridY - dragGrabOffsetWorldY;

                    float minAllowedWorldX = (0.0f - scrollOffsetX) / zoomLevel;
                    float minAllowedWorldY = (0.0f - scrollOffsetY) / zoomLevel;
                    float maxAllowedWorldX = (static_cast<float>(schematicWidth) - scrollOffsetX) / zoomLevel;
                    float maxAllowedWorldY = (static_cast<float>(schematicHeight) - scrollOffsetY) / zoomLevel;

                    vc.posX = std::max(minAllowedWorldX, std::min(targetWorldX, maxAllowedWorldX - blockW));
                    vc.posY = std::max(minAllowedWorldY, std::min(targetWorldY, maxAllowedWorldY - blockH));
                }
            }
            if (isDraggingComponent && ImGui::IsMouseReleased(ImGuiMouseButton_Left)) {
                if (!activeDraggedCompKey.empty() && visualComponents.find(activeDraggedCompKey) != visualComponents.end()) {
                    auto& vc = visualComponents[activeDraggedCompKey];
                    vc.posX = std::round(vc.posX / 40.0f) * 40.0f;
                    vc.posY = std::round(vc.posY / 40.0f) * 40.0f;
                }
                isDraggingComponent = false;
                activeDraggedCompKey = "";
            }

        }

        if (!io.WantCaptureKeyboard && !ImGui::IsAnyItemHovered()) {
            if (localMouseX >= 0 && localMouseX <= (float)schematicWidth && localMouseY >= 0 && localMouseY <= (float)schematicHeight) {
                char componentKeyTriggered = '\0';
                std::string namePrefix = "", defaultClassType = "";
                double defaultScalarValue = 0.0;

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

                    syncEditorAndRun();
                }

                if (ImGui::IsKeyPressed(ImGuiKey_Tab)) {
                    std::string componentToRotate = "";
                    for (const auto& pair : visualComponents) {
                        if (pair.second.isSelected) { componentToRotate = pair.first; break; }
                    }
                    if (componentToRotate.empty() && !visualComponents.empty()) componentToRotate = selectedCompName;

                    if (!componentToRotate.empty() && visualComponents.find(componentToRotate) != visualComponents.end()) {
                        auto& vc = visualComponents[componentToRotate];
                        vc.rotationAngle = std::fmod(vc.rotationAngle + 90.0f, 360.0f);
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

        // --- PANEL 1: NETLIST TEXT WORKSPACE EDITOR ---
        ImGui::SetNextWindowPos(ImVec2(0.0f, 0.0f), ImGuiCond_Always);
        ImGui::SetNextWindowSize(ImVec2(420.0f, static_cast<float>(windowHeight)), ImGuiCond_Always);
        ImGui::Begin("FreyaLab Simulation Blueprint Layer", nullptr, ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoResize);

        int totalEqs = netlistPtr ? netlistPtr->getTotalSystemSize() : 0;
        ImGui::Text("MNA Matrix Size: %d equations", totalEqs);
        ImGui::TextColored(ImVec4(0.2f, 0.85f, 0.65f, 1.0f), "Linear Solver: %s", getActiveSolverBackendName());
        ImGui::Separator();

        ImGui::SeparatorText("Live Text Compiler");
        if (ImGui::InputTextMultiline("##editor", textBuffer, sizeof(textBuffer), ImVec2(-1.0f, 320.0f), ImGuiInputTextFlags_AllowTabInput)) {
            rawNetlistBuffer = textBuffer;
            if (!isSimulationPaused) {
                executeActiveSimulation();
            } else {
                synchronizeVisualsFromNetlist();
            }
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
                    workspace.invalidateAllCaches();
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
            workspace.invalidateAllCaches();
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

        ImGui::Spacing();
        ImGui::SeparatorText("Simulation Options Configuration");

        int lastAnalysisType = g_etAnalysisTypeActive;
        ImGui::RadioButton("Pure DC Operating Point", &g_etAnalysisTypeActive, 0);
        ImGui::RadioButton("TR-BDF2 Transient Time-Sweep", &g_etAnalysisTypeActive, 1);
        ImGui::RadioButton("Small-Signal AC Frequency Bode", &g_etAnalysisTypeActive, 2);

        if (g_etAnalysisTypeActive != lastAnalysisType) {
            if (g_etAnalysisTypeActive == 0) {
                activeStimulus = StimulusType::DC_SINGLE;
            } else if (g_etAnalysisTypeActive == 1 && activeStimulus == StimulusType::DC_SINGLE) {
                activeStimulus = StimulusType::PULSE_SQUARE;
            } else if (g_etAnalysisTypeActive == 2 && activeStimulus != StimulusType::AC_SINUSOID) {
                activeStimulus = StimulusType::AC_SINUSOID;
            }
            regenerateNetlistTextFromVisuals();
            std::memset(textBuffer, 0, sizeof(textBuffer));
            std::strncpy(textBuffer, rawNetlistBuffer.c_str(), std::min(sizeof(textBuffer) - 1, rawNetlistBuffer.length()));
            synchronizeVisualsFromNetlist(true);
            executeActiveSimulation();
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
                    activeStimulus = static_cast<StimulusType>(n);
                    if (activeStimulus == StimulusType::DC_SINGLE) {
                        g_etAnalysisTypeActive = 0;
                    } else if (activeStimulus == StimulusType::AC_SINUSOID) {
                        g_etAnalysisTypeActive = 2;
                        if (stimAcMag <= 0.0f) stimAcMag = 1.0f;
                    } else {
                        g_etAnalysisTypeActive = 1;
                    }
                    regenerateNetlistTextFromVisuals();
                    std::memset(textBuffer, 0, sizeof(textBuffer));
                    std::strncpy(textBuffer, rawNetlistBuffer.c_str(), std::min(sizeof(textBuffer) - 1, rawNetlistBuffer.length()));
                    workspace.invalidateAllCaches();
                    if (!isSimulationPaused && g_netlistParseSuccess) {
                        executeActiveSimulation();
                    } else {
                        synchronizeVisualsFromNetlist();
                    }
                }
                if (isSelected) ImGui::SetItemDefaultFocus();
            }
            ImGui::EndCombo();
        }

        bool paramChanged = false;
        bool sliderReleased = false;

        if (activeStimulus == StimulusType::DC_SINGLE) {
            if (ImGui::DragFloat("DC Voltage (V)", &stimDcVolt, 0.1f, -100.0f, 100.0f, "%.2f V")) paramChanged = true;
            sliderReleased |= ImGui::IsItemDeactivatedAfterEdit();
        } else if (activeStimulus == StimulusType::AC_SINUSOID) {
            if (ImGui::DragFloat("AC Magnitude", &stimAcMag, 0.1f, 0.0f, 100.0f, "%.2f V")) paramChanged = true;
            sliderReleased |= ImGui::IsItemDeactivatedAfterEdit();
            if (ImGui::DragFloat("AC Phase (Deg)", &stimAcPhase, 1.0f, -360.0f, 360.0f, "%.1f deg")) paramChanged = true;
            sliderReleased |= ImGui::IsItemDeactivatedAfterEdit();
        } else if (activeStimulus == StimulusType::PULSE_SQUARE) {
            if (ImGui::DragFloat("V_Low (V)", &stimPulseLow, 0.1f, -100.0f, 100.0f, "%.2f V")) paramChanged = true;
            sliderReleased |= ImGui::IsItemDeactivatedAfterEdit();
            if (ImGui::DragFloat("V_High (V)", &stimPulseHigh, 0.1f, -100.0f, 100.0f, "%.2f V")) paramChanged = true;
            sliderReleased |= ImGui::IsItemDeactivatedAfterEdit();

            float maxAllowedWidth = std::max(0.001f, stimPulsePeriod - 0.001f);
            if (ImGui::DragFloat("Pulse Width (us)", &stimPulseWidth, 0.1f, 0.001f, maxAllowedWidth, "%.3f us")) paramChanged = true;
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
            regenerateNetlistTextFromVisuals();
            std::memset(textBuffer, 0, sizeof(textBuffer));
            std::strncpy(textBuffer, rawNetlistBuffer.c_str(), std::min(sizeof(textBuffer) - 1, rawNetlistBuffer.length()));

            double now = glfwGetTime();
            if (sliderReleased || (now - lastSimTriggerTime) > 0.12) {
                lastSimTriggerTime = now;
                workspace.invalidateAllCaches();
                if (!isSimulationPaused) {
                    executeActiveSimulation();
                } else {
                    synchronizeVisualsFromNetlist();
                }
            }
        }

        ImGui::End();

        // --- PANEL 4: TRANSPARENT GRAPHICAL TEXT HUD LAYER ---
        schematicWidth  = std::max(1, windowWidth - 420);
        schematicHeight = std::max(1, static_cast<int>(windowHeight * 0.55f));

        ImGui::SetNextWindowPos(ImVec2(420.0f, 0.0f), ImGuiCond_Always);
        ImGui::SetNextWindowSize(ImVec2(static_cast<float>(schematicWidth), static_cast<float>(schematicHeight)), ImGuiCond_Always);
        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0.0f, 0.0f));
        ImGui::Begin("OverlayCanvasLabelHUD", nullptr, ImGuiWindowFlags_NoBackground | ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoInputs);

        for (const auto& pair : visualComponents) {
            const auto& vc = pair.second;
            float canvasX = (vc.posX * zoomLevel) + scrollOffsetX;
            float canvasY = (vc.posY * zoomLevel) + scrollOffsetY;

            ImGui::SetCursorPos(ImVec2(canvasX + 45.0f * zoomLevel, canvasY - 16.0f * zoomLevel));
            ImGui::TextColored(ImVec4(1.0f, 1.0f, 1.0f, 1.0f), "%s", vc.name.c_str());

            ImGui::SetCursorPos(ImVec2(canvasX + 32.0f * zoomLevel, canvasY + blockH * zoomLevel + 4.0f));
            ImGui::TextColored(ImVec4(0.7f, 0.7f, 0.7f, 1.0f), "%.2e", vc.scalarValue);
        }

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
        float dpadWidth = 108.0f, dpadHeight = 144.0f;
        ImGui::SetNextWindowPos(ImVec2(static_cast<float>(windowWidth) - dpadWidth - 15.0f, 15.0f), ImGuiCond_Always);
        ImGui::SetNextWindowSize(ImVec2(dpadWidth, dpadHeight), ImGuiCond_Always);
        ImGui::SetNextWindowBgAlpha(0.65f);
        ImGui::Begin("##SchematicPanDpad", nullptr,
                     ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoResize |
                     ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoScrollbar |
                     ImGuiWindowFlags_NoSavedSettings);

        float panSpeed = 25.0f, btnSize = 28.0f;
        ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(4.0f, 4.0f));
        ImGui::PushButtonRepeat(true);

        ImGui::SetCursorPosX((dpadWidth - btnSize) * 0.5f);
        if (ImGui::ArrowButton("##pan_up", ImGuiDir_Up)) scrollOffsetY += panSpeed;

        ImGui::SetCursorPosX((dpadWidth - (btnSize * 3.0f + 8.0f)) * 0.5f);
        if (ImGui::ArrowButton("##pan_left", ImGuiDir_Left)) scrollOffsetX += panSpeed;
        ImGui::SameLine();
        if (ImGui::Button("R", ImVec2(btnSize, btnSize))) {
            scrollOffsetX = 0.0f; scrollOffsetY = 0.0f; zoomLevel = 1.0f;
        }
        if (ImGui::IsItemHovered()) ImGui::SetTooltip("Reset View & Zoom");
        ImGui::SameLine();
        if (ImGui::ArrowButton("##pan_right", ImGuiDir_Right)) scrollOffsetX -= panSpeed;

        ImGui::SetCursorPosX((dpadWidth - btnSize) * 0.5f);
        if (ImGui::ArrowButton("##pan_down", ImGuiDir_Down)) scrollOffsetY -= panSpeed;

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

        float zoomBtnWidth = (btnSize * 3.0f + 4.0f) * 0.5f;
        ImGui::SetCursorPosX((dpadWidth - (zoomBtnWidth * 2.0f + 4.0f)) * 0.5f);
        if (ImGui::Button("-", ImVec2(zoomBtnWidth, btnSize))) applyViewportCenteredZoom(-0.08f);
        if (ImGui::IsItemHovered()) ImGui::SetTooltip("Zoom Out (%.0f%%)", zoomLevel * 100.0f);
        ImGui::SameLine();
        if (ImGui::Button("+", ImVec2(zoomBtnWidth, btnSize))) applyViewportCenteredZoom(+0.08f);
        if (ImGui::IsItemHovered()) ImGui::SetTooltip("Zoom In (%.0f%%)", zoomLevel * 100.0f);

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
                activeComp.scalarValue = valTemp;
                if (activeComp.typeStr == "V_Source" &&
                    activeComp.name == resolveTargetStimulusSource(visualComponents, selectedCompName) &&
                    activeStimulus == StimulusType::DC_SINGLE) {
                    stimDcVolt = valTemp;
                }
                syncEditorAndRun();
            }
            ImGui::Spacing();
            if (ImGui::Button("Delete Selected Primitive Component", ImVec2(-1.0f, 30.0f))) {
                visualComponents.erase(selectedCompName);
                syncEditorAndRun();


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

        // --- PANEL 2: DASHBOARD METRICS ANALYSIS TABS ---
        ImGui::SetNextWindowPos(ImVec2(420.0f, static_cast<float>(windowHeight) * 0.55f), ImGuiCond_Always);
        ImGui::SetNextWindowSize(ImVec2(static_cast<float>(windowWidth) - 420.0f, static_cast<float>(windowHeight) * 0.45f), ImGuiCond_Always);
        ImGui::Begin("Analysis Output Metrics Dashboard", nullptr, ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoResize);
	// Shared Layer-0 Silicon Die temperature state published by Tab 1 and consumed by Tab 2

        // Keep workspace synchronized with the active GUI Netlist pointer
        if (workspace.getNetlist().get() != netlistPtr) {
            workspace.setNetlist(std::shared_ptr<Netlist>(netlistPtr, [](Netlist*) {}));
        }

        // Helper to extract lightweight floorplan hints from visualComponents
        auto buildLayoutHints = [&]() -> std::map<std::string, ComponentLayoutHint> {
            std::map<std::string, ComponentLayoutHint> hints;
            for (const auto& kv : visualComponents) {
                hints[kv.first] = {
                    kv.second.typeStr,
                    kv.second.posX,
                    kv.second.posY,
                    kv.second.rotationAngle,
                    kv.second.connectedNodes
                };
            }
            return hints;
        };

        // Default Tabs 7 & 8 to Method 2 (System-Level SPICE + EM Circuit Coupling) on startup
        static bool initializedMechCoupling = false;
        if (!initializedMechCoupling) {
            workspace.electroMechSettings.couplingModeIdx = 1;
            initializedMechCoupling = true;
        }

        // Place right before ImGui::BeginTabBar("MetricDashboardTabs", ...)
	auto SmartSameLine = [](float nextItemEstimatedWidth) {
	    float windowVisibleX2 = ImGui::GetWindowPos().x + ImGui::GetWindowContentRegionMax().x;
	    float lastButtonX2 = ImGui::GetItemRectMax().x;
	    float nextButtonX2 = lastButtonX2 + ImGui::GetStyle().ItemSpacing.x + nextItemEstimatedWidth;
	    if (nextButtonX2 < windowVisibleX2) {
		ImGui::SameLine();
	    }
	};

	ImGuiTabBarFlags tabBarFlags = ImGuiTabBarFlags_FittingPolicyScroll |
		                       ImGuiTabBarFlags_Reorderable |
		                       ImGuiTabBarFlags_TabListPopupButton;

	if (ImGui::BeginTabBar("MetricDashboardTabs", tabBarFlags)) {

            // ================================================================
            // TAB 1: ELECTRO-THERMAL & IR-DROP 3D FVM HEAT MAP

            // ================================================================
            if (ImGui::BeginTabItem("Electro-Thermal 3D Heat Map")) {
                static float viewYawDeg = -34.0f;
                static float viewPitchDeg = 28.0f;
                static float reliefHeight = 0.06f;

                float availW = ImGui::GetContentRegionAvail().x;
                float gridComboW  = std::min(220.0f, availW * 0.45f);
                float layerComboW = std::min(265.0f, availW * 0.50f);

                const char* gridPresets[] = {
                    "Fast 12x8x6 (576 cells - KLU)",
                    "Standard 48x32x6 (9216 cells - KLU)",
                    "Fine 64x48x6 (18.4k - BiCGSTAB)",
                    "Ultra 128x96x6 (73.7k - OMP BiCGSTAB)"
                };
                ImGui::SetNextItemWidth(gridComboW);
                if (ImGui::Combo("Grid", &workspace.thermalSettings.gridPresetIdx, gridPresets, 4)) {
                    ThermalGridConfig newCfg = workspace.thermalSolver.getConfig();
                    if (workspace.thermalSettings.gridPresetIdx == 0) { newCfg.nx = 12; newCfg.ny = 8; }
                    else if (workspace.thermalSettings.gridPresetIdx == 1) { newCfg.nx = 48; newCfg.ny = 32; }
                    else if (workspace.thermalSettings.gridPresetIdx == 2) { newCfg.nx = 64; newCfg.ny = 48; }
                    else { newCfg.nx = 128; newCfg.ny = 96; }
                    if (newCfg.stackup.empty()) newCfg.stackup = ThermalGridConfig::createDefault3DIcStackup();
                    workspace.thermalSolver.setConfig(newCfg);
                    workspace.invalidateAllCaches();
                }

                const auto& activeStackup = workspace.thermalSolver.getConfig().stackup;
                std::vector<std::string> dynamicLayerLabels;
                std::vector<const char*> layerPtrs;

                if (!activeStackup.empty()) {
                    dynamicLayerLabels.reserve(activeStackup.size());
                    layerPtrs.reserve(activeStackup.size());
                    for (size_t idx = 0; idx < activeStackup.size(); ++idx) {
                        dynamicLayerLabels.push_back(
                            "L" + std::to_string(idx) + ": " + activeStackup[idx].name
                        );
                    }
                    for (const auto& lbl : dynamicLayerLabels) {
                        layerPtrs.push_back(lbl.c_str());
                    }
                } else {
                    layerPtrs = {
                        "Layer 0: Silicon Active Die",
                        "Layer 1: BEOL Metallization",
                        "Layer 2: Micro-Bumps + Underfill",
                        "Layer 3: Thermal Interface (TIM)",
                        "Layer 4: Copper Lid / Spreader",
                        "Layer 5: Heatsink Base + Fins"
                    };
                }

                int numStackupSlices = std::max(1, static_cast<int>(layerPtrs.size()));
                if (workspace.thermalSettings.selectedLayerZ >= numStackupSlices) {
                    workspace.thermalSettings.selectedLayerZ = 0;
                }
                SmartSameLine(layerComboW + 45.0f);
                ImGui::SetNextItemWidth(layerComboW);
                ImGui::Combo("Layer", &workspace.thermalSettings.selectedLayerZ, layerPtrs.data(), numStackupSlices);

                SmartSameLine(135.0f);
                ImGui::SetNextItemWidth(95.0f);
                ImGui::SliderFloat("Gain", &workspace.thermalSettings.powerScaleMultiplier, 1.0f, 200.0f, "%.1fx");

                SmartSameLine(115.0f);
                ImGui::SetNextItemWidth(80.0f);
                ImGui::SliderFloat("Yaw", &viewYawDeg, -85.0f, 85.0f, "%.0f deg");

                SmartSameLine(120.0f);
                ImGui::SetNextItemWidth(80.0f);
                ImGui::SliderFloat("Pitch", &viewPitchDeg, 12.0f, 65.0f, "%.0f deg");

                SmartSameLine(65.0f);
                ImGui::Checkbox("Live", &workspace.thermalSettings.autoSolve);

                SmartSameLine(90.0f);
                if (ImGui::Checkbox("MP Heat", &workspace.coupleMultiPhysicsHeat)) {
                    workspace.invalidateAllCaches();
                }
                if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) {
                    ImGui::SetTooltip("Couple Li-Ion DFN, Reacting CFD, and Plasma RF heat into 3D Die Map");
                }

                const char* pkgModeItems[] = {
                    "Standard 3D-IC (Micro-Bump)",
                    "BSPDN + CoWoS + SoIC",
                    "System-on-Wafer (3x3 SoW)"
                };
                SmartSameLine(235.0f);
                ImGui::SetNextItemWidth(195.0f);
                if (ImGui::Combo("Pkg", &workspace.thermalSettings.packagingModeIdx, pkgModeItems, 3)) {
                    workspace.thermalSettings.useBspdnSoicStackup = (workspace.thermalSettings.packagingModeIdx >= 1);
                    workspace.invalidateAllCaches();
                }

                SmartSameLine(150.0f);

                if (workspace.cfdCoolingActive && workspace.sharedCfdAvgH > 0.0) {
                    ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0.10f, 0.48f, 0.68f, 0.90f));
                    ImGui::PushStyleColor(ImGuiCol_ButtonHovered, ImVec4(0.14f, 0.58f, 0.80f, 1.0f));
                    std::string badgeText = "CFD Active: " + workspace.sharedCfdMediumLabel +
                                            " (h=" + std::to_string(static_cast<int>(std::round(workspace.sharedCfdAvgH))) + ")";
                    if (ImGui::SmallButton(badgeText.c_str())) {
                        workspace.cfdCoolingActive = false;
                        workspace.cfdSettings.coolTab2Em = false;
                        workspace.invalidateAllCaches();
                    }
                    ImGui::PopStyleColor(2);
                } else {
                    ImGui::TextDisabled("[%d-Layer Stackup]", numStackupSlices);
                }

                bool isAcStim = (g_etAnalysisTypeActive != 0 && activeStimulus != StimulusType::DC_SINGLE);
                double stimV = isAcStim ? g_etEffectiveStimVrms : static_cast<double>(stimDcVolt);

                workspace.updateElectroThermal(buildLayoutHints(), stimV, isAcStim);

                const auto& cfg = workspace.thermalSolver.getConfig();
                float footerReserveH = ImGui::GetTextLineHeightWithSpacing() + 4.0f;
                ImVec2 avail = ImGui::GetContentRegionAvail();
                ImVec2 canvasSize(avail.x, std::max(140.0f, avail.y - footerReserveH));
                ImVec2 canvasPos = ImGui::GetCursorScreenPos();

                ImDrawList* drawList = ImGui::GetWindowDrawList();
                drawList->AddRectFilled(canvasPos, ImVec2(canvasPos.x + canvasSize.x, canvasPos.y + canvasSize.y),
                                        IM_COL32(28, 32, 42, 255), 4.0f);
                drawList->AddRect(canvasPos, ImVec2(canvasPos.x + canvasSize.x, canvasPos.y + canvasSize.y),
                                  IM_COL32(70, 80, 100, 255), 4.0f);

                std::vector<double> sliceK = workspace.thermalSolver.getLayerSliceK(workspace.thermalSettings.selectedLayerZ);
                double layerMinK = cfg.ambientTempK, layerMaxK = cfg.ambientTempK;
                if (!sliceK.empty()) {
                    layerMinK = *std::min_element(sliceK.begin(), sliceK.end());
                    layerMaxK = *std::max_element(sliceK.begin(), sliceK.end());
                }

                drawList->PushClipRect(canvasPos, ImVec2(canvasPos.x + canvasSize.x, canvasPos.y + canvasSize.y), true);
                renderIsometricThermalDieMap(
                    drawList, canvasPos, canvasSize,
                    sliceK, cfg.nx, cfg.ny,
                    workspace.thermalSolver.getMinTempK(), workspace.thermalSolver.getMaxTempK(),
                    viewYawDeg, viewPitchDeg, reliefHeight,
                    workspace.activeHeatSources
                );

                if (workspace.cfdCoolingActive && workspace.sharedCfdAvgH > 0.0) {
                    std::string overlayBanner = "TAB 3 CFD OVERRIDE: " + workspace.sharedCfdMediumLabel +
                                                " | h = " + std::to_string(static_cast<int>(std::round(workspace.sharedCfdAvgH))) + " W/m2K";
                    ImVec2 txtSize = ImGui::CalcTextSize(overlayBanner.c_str());
                    float pillW = txtSize.x + 18.0f, pillH = txtSize.y + 10.0f;
                    float pillX = std::max(canvasPos.x + 12.0f, canvasPos.x + canvasSize.x - pillW - 12.0f);
                    ImVec2 pillMin(pillX, canvasPos.y + 10.0f);
                    ImVec2 pillMax(pillMin.x + pillW, pillMin.y + pillH);
                    drawList->AddRectFilled(pillMin, pillMax, IM_COL32(18, 78, 112, 230), 4.0f);
                    drawList->AddRect(pillMin, pillMax, IM_COL32(85, 200, 255, 240), 4.0f);
                    drawList->AddText(ImVec2(pillMin.x + 9.0f, pillMin.y + 5.0f),
                                      IM_COL32(225, 248, 255, 255), overlayBanner.c_str());
                }
                drawList->PopClipRect();
                ImGui::Dummy(canvasSize);

                int nzEff = std::max(1, workspace.thermalSolver.getTotalSlicesZ());
                int totalVoxels = cfg.nx * cfg.ny * nzEff;
                const char* thermalBackend = (totalVoxels >= 1500) ? "OMP ILU(0)-BiCGSTAB"
                                           : (totalVoxels >= 300)  ? "BTF+AMD KLU"
                                                                   : "Left-Looking CSR LU";
                ImGui::TextWrapped("3D FVM: %dx%dx%d [%s] | Power: %.2f mW | Layer %d Peak: %.2f K (Min: %.2f K) | Die Max: %.2f K (+%.2f K)",
                                   cfg.nx, cfg.ny, nzEff, thermalBackend,
                                   workspace.totalDiePowerW * 1e3,
                                   workspace.thermalSettings.selectedLayerZ, layerMaxK, layerMinK,
                                   workspace.thermalSolver.getMaxTempK(),
                                   workspace.thermalSolver.getMaxTempK() - cfg.ambientTempK);

                ImGui::EndTabItem();
            }
            // ================================================================
            // TAB 2: 3D HIGH-FREQUENCY EM SIMULATOR (SPICE CO-SIMULATED)
            // ================================================================
            if (ImGui::BeginTabItem("HFSS 3D EM Simulator")) {
                static float emYawDeg = -38.0f;
                static float emPitchDeg = 26.0f;
                static bool showLobes = true;
                static bool showSurfaceE = true;
                static bool animateEmWave = false;
                static float emWavePhaseDeg = 0.0f;

                static std::array<char, 256> layoutFilePath = { "board_layout.kicad_pcb" };
                static std::string layoutStatusMsg = "Ready";

                float availW = ImGui::GetContentRegionAvail().x;
                float structComboW = std::min(205.0f, availW * 0.45f);
                float meshComboW   = std::min(195.0f, availW * 0.45f);

                const char* presets[] = {
                    "Active Schematic PCB (Live)",
                    "Imported Layout (.kicad_pcb/.gbr/.gds)",
                    "2x4 Patch Array (62 GHz)",
                    "5-Way Radial Divider",
                    "4x6 Phased Array Grid"
                };
                ImGui::SetNextItemWidth(structComboW);
                if (ImGui::Combo("Structure", &workspace.emSettings.structureIdx, presets, 5)) {
                    workspace.invalidateAllCaches();
                }

                const char* emMeshPresets[] = {
                    "Mesh: Fast 20x15x6 (5.2k DOFs)",
                    "Mesh: Standard 40x30x12 (47k DOFs)",
                    "Mesh: Fine 64x48x28 (267k DOFs)"
                };
                SmartSameLine(meshComboW);
                ImGui::SetNextItemWidth(meshComboW);
                if (ImGui::Combo("##EmMesh", &workspace.emSettings.meshPresetIdx, emMeshPresets, 3)) {
                    workspace.invalidateAllCaches();
                }

                SmartSameLine(125.0f);
                ImGui::SetNextItemWidth(85.0f);
                ImGui::SliderFloat("Freq", &workspace.emSettings.freqGHz, 1.0f, 100.0f, "%.1f GHz");
                if (ImGui::IsItemDeactivatedAfterEdit()) {
                    workspace.invalidateAllCaches();
                }

                SmartSameLine(120.0f);
                ImGui::SetNextItemWidth(75.0f);
                if (ImGui::SliderFloat("Steer", &workspace.emSettings.steerThetaDeg, -45.0f, 45.0f, "%.0f deg")) {
                    workspace.applyInstantBeamSteer(static_cast<double>(workspace.emSettings.steerThetaDeg));
                }

                SmartSameLine(100.0f);
                ImGui::SetNextItemWidth(65.0f);
                ImGui::SliderFloat("Yaw", &emYawDeg, -85.0f, 85.0f, "%.0f");

                SmartSameLine(105.0f);
                ImGui::SetNextItemWidth(65.0f);
                ImGui::SliderFloat("Pitch", &emPitchDeg, 12.0f, 65.0f, "%.0f");

                SmartSameLine(85.0f);
                ImGui::Checkbox("3D Lobes", &showLobes);

                SmartSameLine(80.0f);
                ImGui::Checkbox("|E| Field", &showSurfaceE);

                SmartSameLine(110.0f);
                ImGui::Checkbox("Animate Wave", &animateEmWave);
                if (animateEmWave) {
                    emWavePhaseDeg = std::fmod(emWavePhaseDeg + ImGui::GetIO().DeltaTime * 240.0f, 360.0f);
                }

                SmartSameLine(80.0f);
                if (ImGui::Checkbox("S11->AC", &workspace.emSettings.backAnnotateToAc)) {
                    workspace.invalidateAllCaches();
                    if (!workspace.emSettings.backAnnotateToAc && netlistPtr) {
                        netlistPtr->setEmBackAnnotation(NetNode{0}, NetNode{0}, nullptr, false);
                        workspace.acBodeFreqGhz.clear();
                        workspace.acBodeMagDb.clear();
                    }
                }
                if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) {
                    ImGui::SetTooltip("Back-annotate EM port admittance Y_EM(jw) into SPICE AC solver");
                }

                if (netlistPtr && netlistPtr->getNumNodes() >= 1) {
                    int numNodes = netlistPtr->getNumNodes();
                    if (workspace.emSettings.portPosNodeId < 1 || workspace.emSettings.portPosNodeId > numNodes) {
                        int bestRfNode = numNodes;
                        netlistPtr->inspectComponents([&](const Component& comp, MnaIndex) {
                            ComponentType t = comp.getType();
                            if ((t == ComponentType::MOSFET || t == ComponentType::FINFET ||
                                 t == ComponentType::RIBBONFET || t == ComponentType::GAA_FET ||
                                 t == ComponentType::BJT) && !comp.getNodes().empty() && !comp.getNodes()[0].isGround()) {
                                bestRfNode = comp.getNodes()[0].id;
                            }
                        });
                        workspace.emSettings.portPosNodeId = bestRfNode;
                    }

                    if (workspace.emSettings.portNegNodeId < 0 || workspace.emSettings.portNegNodeId > numNodes ||
                        workspace.emSettings.portNegNodeId == workspace.emSettings.portPosNodeId) {
                        workspace.emSettings.portNegNodeId = 0;
                    }

                    auto formatNodeShort = [&](int nodeId) -> std::string {
                        if (nodeId == 0) return "GND";
                        std::string lbl = netlistPtr->getNodeName(NetNode{nodeId});
                        if (lbl.rfind("Node_", 0) == 0) return "N:" + lbl.substr(5);
                        return lbl;
                    };

                    SmartSameLine(115.0f);
                    ImGui::SetNextItemWidth(72.0f);
                    if (ImGui::BeginCombo("Port+", formatNodeShort(workspace.emSettings.portPosNodeId).c_str())) {
                        for (int n = 1; n <= numNodes; ++n) {
                            std::string itemLabel = formatNodeShort(n) + " (idx " + std::to_string(n) + ")";
                            if (ImGui::Selectable(itemLabel.c_str(), workspace.emSettings.portPosNodeId == n)) {
                                workspace.emSettings.portPosNodeId = n;
                                if (workspace.emSettings.portNegNodeId == n) workspace.emSettings.portNegNodeId = 0;
                                workspace.invalidateAllCaches();
                            }
                        }
                        ImGui::EndCombo();
                    }

                    SmartSameLine(115.0f);
                    ImGui::SetNextItemWidth(72.0f);
                    if (ImGui::BeginCombo("Port-", formatNodeShort(workspace.emSettings.portNegNodeId).c_str())) {
                        for (int n = 0; n <= numNodes; ++n) {
                            if (n == workspace.emSettings.portPosNodeId) continue;
                            std::string itemLabel = (n == 0) ? "GND (0)" : (formatNodeShort(n) + " (idx " + std::to_string(n) + ")");
                            if (ImGui::Selectable(itemLabel.c_str(), workspace.emSettings.portNegNodeId == n)) {
                                workspace.emSettings.portNegNodeId = n;
                                workspace.invalidateAllCaches();
                            }
                        }
                        ImGui::EndCombo();
                    }
                }

                SmartSameLine(90.0f);
                if (ImGui::Button("Export .s1p")) {
                    workspace.emSolver.exportTouchstoneS1p("freyalab_em_port1.s1p");
                }

                // CAD Layout Import / Export Bar
                float pathBoxW = std::min(210.0f, ImGui::GetContentRegionAvail().x * 0.45f);
                ImGui::SetNextItemWidth(pathBoxW);
                ImGui::InputTextWithHint("##LayoutPath", "Enter .kicad_pcb / .gbr / .gds path...",
                                         layoutFilePath.data(), layoutFilePath.size());

                SmartSameLine(105.0f);
                if (ImGui::Button("Import Layout")) {
                    workspace.importCadLayout(layoutFilePath.data(), layoutStatusMsg);
                }

                SmartSameLine(125.0f);
                if (ImGui::Button("Export .kicad_pcb")) {
                    LayoutDesign exp = (workspace.emSettings.structureIdx == 1 && !workspace.importedCopperMask.empty())
                                       ? workspace.activeLayoutDesign
                                       : buildLayoutDesignFromSchematic(visualComponents);
                    layoutStatusMsg = LayoutGeometryEngine::exportKiCadPcb("freyalab_export.kicad_pcb", exp)
                                      ? "Exported freyalab_export.kicad_pcb" : "Export failed";
                }

                SmartSameLine(95.0f);
                if (ImGui::Button("Export .gbr")) {
                    LayoutDesign exp = (workspace.emSettings.structureIdx == 1 && !workspace.importedCopperMask.empty())
                                       ? workspace.activeLayoutDesign
                                       : buildLayoutDesignFromSchematic(visualComponents);
                    layoutStatusMsg = LayoutGeometryEngine::exportGerberRs274x("freyalab_export_F_Cu.gbr", exp, 0)
                                      ? "Exported freyalab_export_F_Cu.gbr" : "Export failed";
                }

                SmartSameLine(95.0f);
                if (ImGui::Button("Export .gds")) {
                    LayoutDesign exp = (workspace.emSettings.structureIdx == 1 && !workspace.importedCopperMask.empty())
                                       ? workspace.activeLayoutDesign
                                       : buildLayoutDesignFromSchematic(visualComponents);
                    layoutStatusMsg = LayoutGeometryEngine::exportGdsii("freyalab_export.gds", exp)
                                      ? "Exported freyalab_export.gds" : "Export failed";
                }

                SmartSameLine(180.0f);
                ImGui::TextDisabled("| %s", layoutStatusMsg.c_str());

                bool isAcStim = (g_etAnalysisTypeActive != 0 && activeStimulus != StimulusType::DC_SINGLE);
                double stimV = isAcStim ? g_etEffectiveStimVrms : static_cast<double>(stimDcVolt);
                workspace.updateElectromagnetics(buildLayoutHints(), stimV, isAcStim);

                ImVec2 avail = ImGui::GetContentRegionAvail();
                float totalH = std::max(140.0f, avail.y - (ImGui::GetTextLineHeightWithSpacing() + 4.0f));
                ImVec2 originPos = ImGui::GetCursorScreenPos();
                ImDrawList* drawList = ImGui::GetWindowDrawList();

                // Side-by-side when wide (>= 520px), stacked vertically when narrow
                bool sideBySideBode = workspace.emSettings.backAnnotateToAc && (avail.x >= 520.0f);
                bool stackedBode    = workspace.emSettings.backAnnotateToAc && !sideBySideBode;

                float emCanvasW = sideBySideBode ? (avail.x * 0.62f - 4.0f) : avail.x;
                float emCanvasH = stackedBode    ? (totalH * 0.58f - 4.0f)  : totalH;
                ImVec2 emCanvasSize(emCanvasW, emCanvasH);

                drawList->AddRectFilled(originPos, ImVec2(originPos.x + emCanvasSize.x, originPos.y + emCanvasSize.y),
                                        IM_COL32(34, 38, 48, 255), 4.0f);
                drawList->PushClipRect(originPos, ImVec2(originPos.x + emCanvasSize.x, originPos.y + emCanvasSize.y), true);
                float wavePhaseRad = emWavePhaseDeg * static_cast<float>(M_PI) / 180.0f;
                renderHfss3dRadiationAndFieldMap(
                    drawList, originPos, emCanvasSize,
                    workspace.latestEmResult, workspace.emSolver.getConfig(),
                    emYawDeg, emPitchDeg, showLobes, showSurfaceE,
                    animateEmWave, wavePhaseRad
                );
                drawList->PopClipRect();

                if (workspace.emSettings.backAnnotateToAc) {
                    ImVec2 bodeOrigin = sideBySideBode
                        ? ImVec2(originPos.x + emCanvasW + 8.0f, originPos.y)
                        : ImVec2(originPos.x, originPos.y + emCanvasH + 8.0f);
                    ImVec2 bodeSize = sideBySideBode
                        ? ImVec2(avail.x - emCanvasW - 8.0f, totalH)
                        : ImVec2(avail.x, totalH - emCanvasH - 8.0f);

                    drawList->PushClipRect(bodeOrigin, ImVec2(bodeOrigin.x + bodeSize.x, bodeOrigin.y + bodeSize.y), true);
                    renderInlineAcBodePreview(drawList, bodeOrigin, bodeSize,
                                              workspace.acBodeFreqGhz, workspace.acBodeMagDb,
                                              workspace.emSettings.freqGHz);
                    drawList->PopClipRect();
                }

                ImGui::Dummy(ImVec2(avail.x, totalH));
                ImGui::TextWrapped("3D Maxwell Edge-FEM (%d DOFs) [%s] | Z_load: %.1f Ohm | S11: %.2f dB | Gain: %.2f dBi | Max |E|: %.2e V/m",
                                   workspace.latestEmResult.activeUnknowns,
                                   workspace.emSettings.backAnnotateToAc ? "S11->AC Active" : "Open-Loop",
                                   workspace.coupledZLoadOhms,
                                   workspace.latestEmResult.s11Db,
                                   workspace.latestEmResult.realizedGainDb,
                                   workspace.latestEmResult.maxEFieldVm);

                ImGui::EndTabItem();
            }               
            // ================================================================
            // TAB 3: 3D NAVIER-STOKES CFD CONJUGATE HEAT TRANSFER
            // ================================================================
            if (ImGui::BeginTabItem("CFD Conjugate Cooling")) {
                static float cfdYawDeg = -34.0f;
                static float cfdPitchDeg = 28.0f;
                static bool showStreams = true;

                float availW = ImGui::GetContentRegionAvail().x;
                float coolantW = std::min(195.0f, availW * 0.45f);
                float meshW    = std::min(175.0f, availW * 0.45f);

                const char* mediaNames[] = {
                    "Forced Air Heatsink (k=0.026)",
                    "Water Microchannel (k=0.606)",
                    "Dielectric FC-72 Immersion"
                };
                ImGui::SetNextItemWidth(coolantW);
                if (ImGui::Combo("Coolant", &workspace.cfdSettings.mediumIdx, mediaNames, 3)) {
                    workspace.invalidateAllCaches();
                }

                const char* cfdMeshPresets[] = {
                    "Mesh: 28x20x5 (2.8k - KLU)",
                    "Mesh: 80x60x52 (250k - OMP BiCGSTAB)"
                };
                SmartSameLine(meshW);
                ImGui::SetNextItemWidth(meshW);
                if (ImGui::Combo("##CfdMesh", &workspace.cfdSettings.meshPresetIdx, cfdMeshPresets, 2)) {
                    workspace.invalidateAllCaches();
                }

                const char* flowPresets[] = { "Weak (0.5 m/s)", "Medium (3.0 m/s)", "Strong (12.0 m/s)", "Custom" };
                SmartSameLine(190.0f);
                ImGui::SetNextItemWidth(130.0f);
                if (ImGui::Combo("Fan/Pump", &workspace.cfdSettings.flowStrengthIdx, flowPresets, 4)) {
                    if (workspace.cfdSettings.flowStrengthIdx == 0) workspace.cfdSettings.inletVelocityMs = 0.5f;
                    else if (workspace.cfdSettings.flowStrengthIdx == 1) workspace.cfdSettings.inletVelocityMs = 3.0f;
                    else if (workspace.cfdSettings.flowStrengthIdx == 2) workspace.cfdSettings.inletVelocityMs = 12.0f;
                    workspace.invalidateAllCaches();
                }

                SmartSameLine(125.0f);
                ImGui::SetNextItemWidth(85.0f);
                if (ImGui::SliderFloat("Flow", &workspace.cfdSettings.inletVelocityMs, 0.1f, 15.0f, "%.1f m/s")) {
                    workspace.cfdSettings.flowStrengthIdx = 3;
                    workspace.invalidateAllCaches();
                }

                SmartSameLine(125.0f);
                ImGui::SetNextItemWidth(85.0f);
                if (ImGui::SliderFloat("T_in", &workspace.cfdSettings.inletTempC, 5.0f, 65.0f, "%.1f C")) {
                    workspace.invalidateAllCaches();
                }

                SmartSameLine(105.0f);
                ImGui::SetNextItemWidth(70.0f);
                ImGui::SliderFloat("Yaw", &cfdYawDeg, -85.0f, 85.0f, "%.0f");

                SmartSameLine(95.0f);
                ImGui::Checkbox("Streamlines", &showStreams);

                SmartSameLine(115.0f);
                if (ImGui::Checkbox("Cool Tab 2 EM", &workspace.cfdSettings.coolTab2Em)) {
                    workspace.invalidateAllCaches();
                }
                if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) {
                    ImGui::SetTooltip("Apply convective h_avg cooling from CFD to Tab 2 EM solver");
                }

                auto hints = buildLayoutHints();
                bool isAcStim = (g_etAnalysisTypeActive != 0 && activeStimulus != StimulusType::DC_SINGLE);
                double stimV = isAcStim ? g_etEffectiveStimVrms : static_cast<double>(stimDcVolt);

                workspace.updateElectroThermal(hints, stimV, isAcStim);
                workspace.updateFluidThermalCfd(hints);

                // Transient Cool-Down Playback Controls (Red/Orange Uncooled -> Blue Cooled over t = 0 .. t_95%)
                static bool cooldownPlaying = true;
                static float cooldownSimTimeSec = 0.0f;
                static double lastCooldownFrameWall = 0.0;

                double nowWall = glfwGetTime();
                double dtWall = (lastCooldownFrameWall > 0.0) ? std::min(0.1, nowWall - lastCooldownFrameWall) : 0.0;
                lastCooldownFrameWall = nowWall;

                float maxCooldownTime = std::max(0.5f, static_cast<float>(workspace.latestCfdResult.cooldownTime95Sec));
                if (cooldownPlaying) {
                    cooldownSimTimeSec += static_cast<float>(dtWall * 3.0);
                    if (cooldownSimTimeSec > maxCooldownTime) {
                        cooldownSimTimeSec = maxCooldownTime;
                        cooldownPlaying = false;
                    }
                }

                if (ImGui::SmallButton("Replay Cool-Down")) {
                    cooldownSimTimeSec = 0.0f;
                    cooldownPlaying = true;
                }

                SmartSameLine(65.0f);
                if (ImGui::SmallButton(cooldownPlaying ? "Pause" : "Resume")) {
                    cooldownPlaying = !cooldownPlaying;
                }

                float coolSliderW = std::min(160.0f, ImGui::GetContentRegionAvail().x * 0.45f);
                SmartSameLine(coolSliderW + 70.0f);
                ImGui::SetNextItemWidth(coolSliderW);
                ImGui::SliderFloat("Cool Time", &cooldownSimTimeSec, 0.0f, maxCooldownTime, "%.2f s");

                SmartSameLine(110.0f);
                ImGui::TextDisabled("/ t95%% = %.2f s", maxCooldownTime);

                // Build time-interpolated die temperature field T(x,y,t) = T_cooled + (T_hot - T_cooled) * exp(-t / tau)
                CfdSimulationResult animatedCfdRes = workspace.latestCfdResult;
                const auto& cfdCfg = workspace.cfdSolver.getConfig();
                const auto& thCfg  = workspace.thermalSolver.getConfig();
                std::vector<double> hotSlice = workspace.thermalSolver.getLayerSliceK(0);

                double tau = std::max(1e-3, workspace.latestCfdResult.thermalTimeConstantSec);
                double decay = std::exp(-static_cast<double>(cooldownSimTimeSec) / tau);

                if (!hotSlice.empty() && thCfg.nx >= 2 && thCfg.ny >= 2 &&
                    animatedCfdRes.cooledDieTempK.size() == static_cast<size_t>(cfdCfg.nx * cfdCfg.ny)) {
                    double transientPeakK = cfdCfg.inletTempK;
                    for (int iy = 0; iy < cfdCfg.ny; ++iy) {
                        double vNorm = static_cast<double>(iy) / std::max(1, cfdCfg.ny - 1);
                        int ty = std::max(0, std::min(thCfg.ny - 1, static_cast<int>(std::round(vNorm * (thCfg.ny - 1)))));
                        for (int ix = 0; ix < cfdCfg.nx; ++ix) {
                            double uNorm = static_cast<double>(ix) / std::max(1, cfdCfg.nx - 1);
                            int tx = std::max(0, std::min(thCfg.nx - 1, static_cast<int>(std::round(uNorm * (thCfg.nx - 1)))));

                            double tHot  = hotSlice[ty * thCfg.nx + tx];
                            double tCool = workspace.latestCfdResult.cooledDieTempK[iy * cfdCfg.nx + ix];
                            double tNow  = tCool + (tHot - tCool) * decay;
                            animatedCfdRes.cooledDieTempK[iy * cfdCfg.nx + ix] = tNow;
                            transientPeakK = std::max(transientPeakK, tNow);
                        }
                    }
                    animatedCfdRes.peakDieTempCooledK = std::max(transientPeakK, workspace.thermalSolver.getMaxTempK());
                }

                float footerReserveH = ImGui::GetTextLineHeightWithSpacing() + 4.0f;
                ImVec2 avail = ImGui::GetContentRegionAvail();
                ImVec2 canvasSize(avail.x, std::max(140.0f, avail.y - footerReserveH));
                ImVec2 canvasPos = ImGui::GetCursorScreenPos();

                ImDrawList* drawList = ImGui::GetWindowDrawList();
                drawList->AddRectFilled(canvasPos, ImVec2(canvasPos.x + canvasSize.x, canvasPos.y + canvasSize.y),
                                        IM_COL32(26, 32, 42, 255), 4.0f);
                drawList->PushClipRect(canvasPos, ImVec2(canvasPos.x + canvasSize.x, canvasPos.y + canvasSize.y), true);
                renderCfdConjugateCoolingMap(
                    drawList, canvasPos, canvasSize,
                    animatedCfdRes, cfdCfg,
                    workspace.activeHeatSources,
                    cfdYawDeg, cfdPitchDeg, showStreams
                );
                drawList->PopClipRect();
                ImGui::Dummy(canvasSize);

                ImGui::TextWrapped("3D Navier-Stokes CHT (%d cells, %d SIMPLE iters, res=%.1e) | h_avg: %.1f W/m2K | Cooled Peak T: %.2f K | dP: %.1f Pa | Pump: %.2f mW",
                                   workspace.latestCfdResult.activeCells,
                                   workspace.latestCfdResult.simpleIterations,
                                   workspace.latestCfdResult.continuityResidual,
                                   workspace.latestCfdResult.avgConvectiveCoeffWm2K,
                                   workspace.latestCfdResult.peakDieTempCooledK,
                                   workspace.latestCfdResult.pressureDropPa,
                                   workspace.latestCfdResult.pumpingPowerMw);

                ImGui::EndTabItem();
            }
            // ================================================================
            // TAB 4: TRUE 3D OPENGL FBO — 6-LAYER IC STACKUP + 3D CFD PLUMES
            // ================================================================
            if (ImGui::BeginTabItem("3D Thermal & CFD Studio")) {
                static int viewModeIdx = 0;
                static float explodeGap = 0.085f;
                static float camYaw3D = -36.0f, camPitch3D = 26.0f, camDist3D = 1.85f;
                static bool showHeatsinkFins = true;

                float availW = ImGui::GetContentRegionAvail().x;
                float sceneComboW = std::min(245.0f, availW * 0.50f);

                const char* modes[] = {
                    "Coupled: 6-Layer 3D IC + CFD Plumes",
                    "6-Layer 3D IC Stackup (Exploded)",
                    "3D CFD Channel Plumes & Streamlines"
                };
                ImGui::SetNextItemWidth(sceneComboW);
                ImGui::Combo("Scene", &viewModeIdx, modes, 3);

                SmartSameLine(155.0f);
                ImGui::SetNextItemWidth(105.0f);
                ImGui::SliderFloat("Explode", &explodeGap, 0.01f, 0.20f, "%.2f");

                SmartSameLine(105.0f);
                ImGui::Checkbox("Heatsink Fins", &showHeatsinkFins);

                SmartSameLine(80.0f);
                if (ImGui::SmallButton("Reset Cam")) {
                    camYaw3D = -36.0f; camPitch3D = 26.0f; camDist3D = 1.85f;
                }

                auto hints = buildLayoutHints();
                bool isAcStim = (g_etAnalysisTypeActive != 0 && activeStimulus != StimulusType::DC_SINGLE);
                double stimV = isAcStim ? g_etEffectiveStimVrms : static_cast<double>(stimDcVolt);

                workspace.updateElectroThermal(hints, stimV, isAcStim);
                if (!workspace.hasCfdResult) workspace.updateFluidThermalCfd(hints);

                // Transient 3D Stackup Cool-Down Controls (Red/Orange Uncooled -> Blue Cooled)
                static bool tab4CooldownPlaying = false;
                static float tab4CoolTimeSec = 0.0f;
                static double tab4LastWallTime = 0.0;

                double nowWall4 = glfwGetTime();
                double dtWall4 = (tab4LastWallTime > 0.0) ? std::min(0.1, nowWall4 - tab4LastWallTime) : 0.0;
                tab4LastWallTime = nowWall4;

                float maxCoolSec4 = std::max(0.5f, static_cast<float>(workspace.latestCfdResult.cooldownTime95Sec));
                if (tab4CooldownPlaying) {
                    tab4CoolTimeSec += static_cast<float>(dtWall4 * 3.0);
                    if (tab4CoolTimeSec > maxCoolSec4) {
                        tab4CoolTimeSec = maxCoolSec4;
                        tab4CooldownPlaying = false;
                    }
                }

                SmartSameLine(120.0f);
                if (ImGui::SmallButton("Replay Cool-Down")) {
                    tab4CoolTimeSec = 0.0f;
                    tab4CooldownPlaying = true;
                }

                SmartSameLine(65.0f);
                if (ImGui::SmallButton(tab4CooldownPlaying ? "Pause" : "Resume")) {
                    tab4CooldownPlaying = !tab4CooldownPlaying;
                }

                float coolSlider4W = std::min(130.0f, ImGui::GetContentRegionAvail().x * 0.40f);
                SmartSameLine(coolSlider4W);
                ImGui::SetNextItemWidth(coolSlider4W);
                ImGui::SliderFloat("##Tab4CoolTime", &tab4CoolTimeSec, 0.0f, maxCoolSec4, "t=%.2fs");

                std::vector<Vertex3DPhong> sceneTris;
                const auto& tCfg = workspace.thermalSolver.getConfig();
                const auto& cCfg = workspace.cfdSolver.getConfig();
                int nx = tCfg.nx, ny = tCfg.ny;
                int numSlices = workspace.thermalSolver.getTotalSlicesZ();
                double minT = workspace.thermalSolver.getMinTempK();
                double spanT = std::max(workspace.thermalSolver.getMaxTempK() - minT, 0.25);

                double tau4 = std::max(1e-3, workspace.latestCfdResult.thermalTimeConstantSec);
                double decay4 = std::exp(-static_cast<double>(tab4CoolTimeSec) / tau4);
                std::vector<double> dieHot0 = workspace.thermalSolver.getLayerSliceK(0);
                double live3DPeakK = minT;

                auto evalCooledSliceCell = [&](const std::vector<double>& slice, int iz, int ix, int iy) -> double {
                    double tHotCell = slice[iy * nx + ix];
                    if (!workspace.hasCfdResult || dieHot0.empty() || cCfg.nx < 2 || cCfg.ny < 2 ||
                        workspace.latestCfdResult.cooledDieTempK.size() != static_cast<size_t>(cCfg.nx * cCfg.ny)) {
                        return tHotCell;
                    }
                    double uNorm = static_cast<double>(ix) / std::max(1, nx - 1);
                    double vNorm = static_cast<double>(iy) / std::max(1, ny - 1);
                    int cx = std::max(0, std::min(cCfg.nx - 1, static_cast<int>(std::round(uNorm * (cCfg.nx - 1)))));
                    int cy = std::max(0, std::min(cCfg.ny - 1, static_cast<int>(std::round(vNorm * (cCfg.ny - 1)))));

                    double tHot0  = dieHot0[iy * nx + ix];
                    double tCool0 = workspace.latestCfdResult.cooledDieTempK[cy * cCfg.nx + cx];
                    double hotRise0  = std::max(tHot0 - tCfg.ambientTempK, 1e-3);
                    double coolRatio = std::max(0.0, std::min(1.0, (tCool0 - cCfg.inletTempK) / hotRise0));

                    double tCoolCell = (iz == 0)
                        ? tCool0
                        : (cCfg.inletTempK + (tHotCell - tCfg.ambientTempK) * coolRatio);

                    return tCoolCell + (tHotCell - tCoolCell) * decay4;
                };

                if (viewModeIdx == 0 || viewModeIdx == 1) {
                    for (int iz = 0; iz < numSlices; ++iz) {
                        std::vector<double> slice = workspace.thermalSolver.getLayerSliceK(iz);
                        float zBase = -0.22f + iz * explodeGap;
                        for (int iy = 0; iy < ny - 1; ++iy) {
                            float y0 = -0.55f + 1.10f * (static_cast<float>(iy) / (ny - 1));
                            float y1 = -0.55f + 1.10f * (static_cast<float>(iy + 1) / (ny - 1));
                            for (int ix = 0; ix < nx - 1; ++ix) {
                                float x0 = -0.75f + 1.50f * (static_cast<float>(ix) / (nx - 1));
                                float x1 = -0.75f + 1.50f * (static_cast<float>(ix + 1) / (nx - 1));

                                double k00 = evalCooledSliceCell(slice, iz, ix, iy);
                                double k10 = evalCooledSliceCell(slice, iz, ix + 1, iy);
                                double k11 = evalCooledSliceCell(slice, iz, ix + 1, iy + 1);
                                double k01 = evalCooledSliceCell(slice, iz, ix, iy + 1);
                                live3DPeakK = std::max({ live3DPeakK, k00, k10, k11, k01 });

                                double t00 = (k00 - minT) / spanT;
                                double t10 = (k10 - minT) / spanT;
                                double t11 = (k11 - minT) / spanT;
                                double t01 = (k01 - minT) / spanT;
                                float relief = (iz == 0) ? 0.045f : 0.018f;
                                std::array<float, 3> p0 = { x0, y0, zBase + static_cast<float>(t00) * relief };
                                std::array<float, 3> p1 = { x1, y0, zBase + static_cast<float>(t10) * relief };
                                std::array<float, 3> p2 = { x1, y1, zBase + static_cast<float>(t11) * relief };
                                std::array<float, 3> p3 = { x0, y1, zBase + static_cast<float>(t01) * relief };
                                float r, g, b;
                                jetRgbFloat(0.25 * (t00 + t10 + t11 + t01), r, g, b);
                                appendLitQuad(sceneTris, p0.data(), p1.data(), p2.data(), p3.data(), r, g, b, 1.0f);
                            }
                        }
                    }

                    if (showHeatsinkFins) {
                        float zFinBase = -0.22f + (numSlices - 1) * explodeGap + 0.015f;
                        int numFins = 9;
                        for (int f = 0; f < numFins; ++f) {
                            float fy = -0.48f + (0.96f * f) / (numFins - 1);
                            appendLitBox(sceneTris, -0.72f, fy - 0.016f, zFinBase,
                                         0.72f, fy + 0.016f, zFinBase + 0.095f,
                                         0.62f, 0.72f, 0.84f);
                        }
                    }
                }

                if ((viewModeIdx == 0 || viewModeIdx == 2) && workspace.hasCfdResult) {
                    float zStreamBase = (viewModeIdx == 0) ? (-0.22f + (numSlices - 1) * explodeGap + 0.03f) : -0.10f;
                    float zStreamSpan = (viewModeIdx == 0) ? 0.22f : 0.42f;
                    double fMin = 300.15;
                    double fSpan = std::max(workspace.latestCfdResult.maxFluidTempK - fMin, 0.25);
                    for (const auto& line : workspace.latestCfdResult.streamlines) {
                        for (size_t i = 0; i + 1 < line.size(); ++i) {
                            float xA = -0.75f + 1.50f * static_cast<float>(line[i].u);
                            float yA = -0.55f + 1.10f * static_cast<float>(line[i].v);
                            float zA = zStreamBase + zStreamSpan * static_cast<float>(line[i].w);
                            float xB = -0.75f + 1.50f * static_cast<float>(line[i + 1].u);
                            float yB = -0.55f + 1.10f * static_cast<float>(line[i + 1].v);
                            float zB = zStreamBase + zStreamSpan * static_cast<float>(line[i + 1].w);
                            float r, g, b;
                            jetRgbFloat((line[i].tempK - fMin) / fSpan, r, g, b);
                            float hw = 0.014f;
                            std::array<float, 3> q0 = { xA, yA - hw, zA };
                            std::array<float, 3> q1 = { xB, yB - hw, zB };
                            std::array<float, 3> q2 = { xB, yB + hw, zB };
                            std::array<float, 3> q3 = { xA, yA + hw, zA };
                            appendLitQuad(sceneTris, q0.data(), q1.data(), q2.data(), q3.data(), r, g, b, 1.0f);
                        }
                    }
                }

                float footerReserveH = ImGui::GetTextLineHeightWithSpacing() + 4.0f;
                ImVec2 avail = ImGui::GetContentRegionAvail();
                ImVec2 viewSize(std::max(1.0f, avail.x), std::max(140.0f, avail.y - footerReserveH));

                // Render FBO at native HiDPI / Retina pixel resolution while displaying at logical viewSize
                ImVec2 fbScale = ImGui::GetIO().DisplayFramebufferScale;
                int fboW = std::max(1, static_cast<int>(viewSize.x * fbScale.x));
                int fboH = std::max(1, static_cast<int>(viewSize.y * fbScale.y));

                phong3dRenderer.ensureInitialized();
                phong3dRenderer.resizeFbo(fboW, fboH);
                phong3dRenderer.renderMesh(sceneTris, camYaw3D, camPitch3D, camDist3D, 36.0f);

                ImVec2 imgPos = ImGui::GetCursorScreenPos();
                ImGui::Image((ImTextureID)(intptr_t)phong3dRenderer.colorTex, viewSize, ImVec2(0, 1), ImVec2(1, 0));
                ImGui::SetCursorScreenPos(imgPos);
                ImGui::InvisibleButton("##3dThermalOrbitZone", viewSize);
                if (ImGui::IsItemActive() && ImGui::IsMouseDragging(ImGuiMouseButton_Left)) {
                    camYaw3D   -= ImGui::GetIO().MouseDelta.x * 0.55f;
                    camPitch3D  = std::max(-80.0f, std::min(85.0f, camPitch3D + ImGui::GetIO().MouseDelta.y * 0.45f));
                }
                if (ImGui::IsItemHovered()) {
                    // ImGui v1.93: capture mouse wheel exclusively so zooming the 3D scene doesn't scroll parent panels
                    ImGui::SetItemKeyOwner(ImGuiKey_MouseWheelY);
                    camDist3D = std::max(0.75f, std::min(5.0f, camDist3D - ImGui::GetIO().MouseWheel * 0.15f));
                }

                ImGui::TextWrapped("3D OpenGL FBO (%d tris) | Uncooled Peak: %.2f K | Live Peak T(t): %.2f K | Steady Cooled: %.2f K | Drag: Orbit, Wheel: Zoom",
                                   static_cast<int>(sceneTris.size() / 3),
                                   workspace.thermalSolver.getMaxTempK(),
                                   live3DPeakK,
                                   workspace.latestCfdResult.peakDieTempCooledK);

                ImGui::EndTabItem();
            }

            // ================================================================
            // TAB 5: TRUE 3D OPENGL FBO — HFSS 3D RADIATION LOBES & PCB SUBSTRATE
            // ================================================================
            if (ImGui::BeginTabItem("3D HFSS Radiation Studio")) {
                static float emCamYaw = -40.0f, emCamPitch = 28.0f, emCamDist = 1.95f;
                static float lobeScale = 0.65f;
                static bool showSubstrate3D = true;
                static bool animate3dWave = false;
                static float wave3dPhaseDeg = 0.0f;

                ImGui::SetNextItemWidth(90.0f);
                ImGui::SliderFloat("Freq##3dEm", &workspace.emSettings.freqGHz, 1.0f, 100.0f, "%.1f GHz");
                if (ImGui::IsItemDeactivatedAfterEdit()) {
                    workspace.invalidateAllCaches();
                }

                SmartSameLine(125.0f);
                ImGui::SetNextItemWidth(80.0f);
                if (ImGui::SliderFloat("Steer##3dEm", &workspace.emSettings.steerThetaDeg, -45.0f, 45.0f, "%.0f deg")) {
                    workspace.applyInstantBeamSteer(static_cast<double>(workspace.emSettings.steerThetaDeg));
                }

                SmartSameLine(155.0f);
                ImGui::SetNextItemWidth(95.0f);
                ImGui::SliderFloat("Lobe Scale", &lobeScale, 0.25f, 1.15f, "%.2f");

                SmartSameLine(75.0f);
                ImGui::Checkbox("3D PCB", &showSubstrate3D);

                SmartSameLine(80.0f);
                ImGui::Checkbox("Animate", &animate3dWave);
                if (animate3dWave) {
                    wave3dPhaseDeg = std::fmod(wave3dPhaseDeg + ImGui::GetIO().DeltaTime * 240.0f, 360.0f);
                }

                SmartSameLine(95.0f);
                if (ImGui::SmallButton("Reset 3D View")) {
                    emCamYaw = -40.0f; emCamPitch = 28.0f; emCamDist = 1.95f;
                }

                bool isAcStim = (g_etAnalysisTypeActive != 0 && activeStimulus != StimulusType::DC_SINGLE);
                double stimV = isAcStim ? g_etEffectiveStimVrms : static_cast<double>(stimDcVolt);

                workspace.updateElectromagnetics(buildLayoutHints(), stimV, isAcStim);

                std::vector<Vertex3DPhong> emTris;
                const auto& emRes = workspace.latestEmResult;

                double phaseRad3D = static_cast<double>(wave3dPhaseDeg) * M_PI / 180.0;

                if (showSubstrate3D) {
                    appendLitBox(emTris, -0.72f, -0.56f, -0.06f, 0.72f, 0.56f, 0.0f, 0.14f, 0.34f, 0.24f);
                    int nx = workspace.emSolver.getConfig().nx;
                    int ny = workspace.emSolver.getConfig().ny;
                    double maxE = std::max(emRes.maxEFieldVm, 1e-6);

                    if (emRes.conductorMask.size() == static_cast<size_t>(nx * ny)) {
                        for (int j = 0; j < ny; ++j) {
                            for (int i = 0; i < nx; ++i) {
                                int idx = j * nx + i;
                                if (emRes.conductorMask[idx] > 0.5) {
                                    float x0 = -0.72f + (1.44f * i) / nx, x1 = -0.72f + (1.44f * (i + 1)) / nx;
                                    float y0 = -0.56f + (1.12f * j) / ny, y1 = -0.56f + (1.12f * (j + 1)) / ny;
                                    if (animate3dWave && idx < static_cast<int>(emRes.surfaceEFieldVm.size())) {
                                        double uFrac = static_cast<double>(i) / std::max(1, nx - 1);
                                        double vFrac = static_cast<double>(j) / std::max(1, ny - 1);
                                        double kWave = (0.45 + 0.08 * workspace.emSettings.freqGHz) * 2.0 * M_PI;
                                        double ripple = 0.5 + 0.5 * std::cos(phaseRad3D - kWave * (uFrac + 0.25 * vFrac));
                                        double eNorm = (emRes.surfaceEFieldVm[idx] / maxE) * (0.20 + 0.80 * ripple);
                                        float tr, tg, tb;
                                        jetRgbFloat(eNorm, tr, tg, tb);
                                        appendLitBox(emTris, x0, y0, 0.0f, x1, y1, 0.015f, tr, tg, tb);
                                    } else {
                                        appendLitBox(emTris, x0, y0, 0.0f, x1, y1, 0.015f, 0.88f, 0.56f, 0.22f);
                                    }
                                }
                            }
                        }
                    }
                }

                int nT = emRes.nTheta, nP = emRes.nPhi;
                if (emRes.farFieldGrid.size() == static_cast<size_t>(nT * nP) && nT >= 2 && nP >= 3) {
                    auto lobePoint = [&](int it, int ip, std::array<float, 3>& outP, float& gainNorm) {
                        int ipWrap = ip % nP;
                        const auto& s = emRes.farFieldGrid[it * nP + ipWrap];
                        double th = s.thetaDeg * M_PI / 180.0;
                        double ph = s.phiDeg * M_PI / 180.0;
                        gainNorm = static_cast<float>(std::max(0.03, s.gainLinear));
                        double pulse = animate3dWave
                            ? (0.90 + 0.10 * std::cos(phaseRad3D - 4.5 * gainNorm))
                            : 1.0;
                        float r = lobeScale * (0.12f + 0.88f * gainNorm * static_cast<float>(pulse));
                        outP.at(0) = r * static_cast<float>(std::sin(th) * std::cos(ph));
                        outP.at(1) = r * static_cast<float>(std::sin(th) * std::sin(ph));
                        outP.at(2) = 0.02f + r * static_cast<float>(std::cos(th));
                    };
                    for (int it = 0; it < nT - 1; ++it) {
                        for (int ip = 0; ip < nP; ++ip) {
                            std::array<float, 3> p0, p1, p2, p3;
                            float g0, g1, g2, g3;
                            lobePoint(it, ip, p0, g0);
                            lobePoint(it + 1, ip, p1, g1);
                            lobePoint(it + 1, ip + 1, p2, g2);
                            lobePoint(it, ip + 1, p3, g3);
                            float r, g, b;
                            double avgG = 0.25 * (g0 + g1 + g2 + g3);
                            if (animate3dWave) {
                                avgG *= (0.78 + 0.22 * std::cos(phaseRad3D - 4.0 * avgG));
                            }
                            jetRgbFloat(avgG, r, g, b);
                            appendLitQuad(emTris, p0.data(), p1.data(), p2.data(), p3.data(), r, g, b, 1.0f);
                        }
                    }
                }

                float footerReserveH = ImGui::GetTextLineHeightWithSpacing() + 4.0f;
                ImVec2 avail = ImGui::GetContentRegionAvail();
                ImVec2 viewSize(std::max(1.0f, avail.x), std::max(140.0f, avail.y - footerReserveH));

                // Render FBO at native HiDPI / Retina pixel resolution while displaying at logical viewSize
                ImVec2 fbScale = ImGui::GetIO().DisplayFramebufferScale;
                int fboW = std::max(1, static_cast<int>(viewSize.x * fbScale.x));
                int fboH = std::max(1, static_cast<int>(viewSize.y * fbScale.y));

                phong3dRenderer.ensureInitialized();
                phong3dRenderer.resizeFbo(fboW, fboH);
                phong3dRenderer.renderMesh(emTris, emCamYaw, emCamPitch, emCamDist, 48.0f);

                ImVec2 imgPos = ImGui::GetCursorScreenPos();
                ImGui::Image((ImTextureID)(intptr_t)phong3dRenderer.colorTex, viewSize, ImVec2(0, 1), ImVec2(1, 0));
                ImGui::SetCursorScreenPos(imgPos);
                ImGui::InvisibleButton("##3dHfssOrbitZone", viewSize);
                if (ImGui::IsItemActive() && ImGui::IsMouseDragging(ImGuiMouseButton_Left)) {
                    emCamYaw   -= ImGui::GetIO().MouseDelta.x * 0.55f;
                    emCamPitch  = std::max(-80.0f, std::min(85.0f, emCamPitch + ImGui::GetIO().MouseDelta.y * 0.45f));
                }
                if (ImGui::IsItemHovered()) {
                    ImGui::SetItemKeyOwner(ImGuiKey_MouseWheelY);
                    emCamDist = std::max(0.75f, std::min(5.0f, emCamDist - ImGui::GetIO().MouseWheel * 0.15f));
                }

                // Overlay 1: Quantitative RF Antenna Engineering HUD (Top-Left)
                ImDrawList* dl5 = ImGui::GetWindowDrawList();
                dl5->PushClipRect(imgPos, ImVec2(imgPos.x + viewSize.x, imgPos.y + viewSize.y), true);

                float hudX = imgPos.x + 12.0f;
                float hudY = imgPos.y + 10.0f;
                float hudW = 255.0f, hudH = 138.0f;
                if (viewSize.x >= 280.0f && viewSize.y >= 155.0f) {
                    dl5->AddRectFilled(ImVec2(hudX, hudY), ImVec2(hudX + hudW, hudY + hudH), IM_COL32(18, 22, 30, 225), 5.0f);
                    dl5->AddRect(ImVec2(hudX, hudY), ImVec2(hudX + hudW, hudY + hudH), IM_COL32(80, 110, 145, 220), 5.0f);

                    double gammaMag = std::pow(10.0, emRes.s11Db / 20.0);
                    double vswr = (1.0 + std::min(0.99, gammaMag)) / std::max(0.01, 1.0 - std::min(0.99, gammaMag));
                    double mismatchEffPct = (1.0 - gammaMag * gammaMag) * 100.0;
                    double hpbwDeg = std::clamp(68.0 / std::max(1.0, std::pow(10.0, emRes.realizedGainDb / 20.0)), 8.0, 120.0);

                    char rfHud[320];
                    std::snprintf(rfHud, sizeof(rfHud),
                                  "HFSS 3D Full-Wave Antenna Metrics\n"
                                  "Freq / Steer: %.1f GHz | %+.0f deg\n"
                                  "Realized Gain: %.2f dBi\n"
                                  "Return S11:    %.2f dB (VSWR %.2f)\n"
                                  "Mismatch Eff:  %.1f%%\n"
                                  "3dB Beamwidth: %.1f deg (HPBW)\n"
                                  "Thermal Loss:  %.2f dB (Cu @ %.0fK)",
                                  workspace.emSettings.freqGHz,
                                  workspace.emSettings.steerThetaDeg,
                                  emRes.realizedGainDb,
                                  emRes.s11Db, vswr,
                                  mismatchEffPct,
                                  hpbwDeg,
                                  emRes.thermalOhmicLossDb,
                                  workspace.sharedAmbientK);
                    dl5->AddText(ImVec2(hudX + 8.0f, hudY + 7.0f), IM_COL32(232, 244, 255, 255), rfHud);
                }

                // Overlay 2: Live E-Plane (Phi=0) & H-Plane (Phi=90) Pattern Cut Plot (Top-Right, only when canvas is >= 530px wide)
                float cutW = 235.0f, cutH = 138.0f;
                if (viewSize.x >= (hudW + cutW + 40.0f) && viewSize.y >= 155.0f &&
                    emRes.farFieldGrid.size() == static_cast<size_t>(nT * nP) && nT >= 2 && nP >= 4) {
                    float cutX = imgPos.x + viewSize.x - cutW - 12.0f;
                    float cutY = imgPos.y + 10.0f;
                    dl5->AddRectFilled(ImVec2(cutX, cutY), ImVec2(cutX + cutW, cutY + cutH), IM_COL32(18, 22, 30, 225), 5.0f);
                    dl5->AddRect(ImVec2(cutX, cutY), ImVec2(cutX + cutW, cutY + cutH), IM_COL32(80, 110, 145, 220), 5.0f);
                    dl5->AddText(ImVec2(cutX + 8.0f, cutY + 5.0f), IM_COL32(120, 220, 255, 255), "E-Plane (Cyan) & H-Plane (Amber)");

                    float pX0 = cutX + 28.0f, pX1 = cutX + cutW - 10.0f;
                    float pY0 = cutY + 24.0f, pY1 = cutY + cutH - 18.0f;
                    float y3db = pY0 + (3.0f / 30.0f) * (pY1 - pY0);
                    dl5->AddLine(ImVec2(pX0, y3db), ImVec2(pX1, y3db), IM_COL32(255, 90, 90, 150), 1.0f);
                    dl5->AddText(ImVec2(cutX + 4.0f, y3db - 6.0f), IM_COL32(255, 120, 120, 220), "-3dB");

                    int ipH = nP / 4; // Phi = 90 deg
                    for (int it = 0; it + 1 < nT; ++it) {
                        float u0 = static_cast<float>(it) / (nT - 1);
                        float u1 = static_cast<float>(it + 1) / (nT - 1);

                        double dbE0 = std::clamp(10.0 * std::log10(std::max(1e-3, emRes.farFieldGrid[it * nP].gainLinear)), -30.0, 0.0);
                        double dbE1 = std::clamp(10.0 * std::log10(std::max(1e-3, emRes.farFieldGrid[(it + 1) * nP].gainLinear)), -30.0, 0.0);
                        dl5->AddLine(ImVec2(pX0 + u0 * (pX1 - pX0), pY0 + static_cast<float>(-dbE0 / 30.0) * (pY1 - pY0)),
                                     ImVec2(pX0 + u1 * (pX1 - pX0), pY0 + static_cast<float>(-dbE1 / 30.0) * (pY1 - pY0)),
                                     IM_COL32(65, 230, 255, 255), 2.0f);

                        double dbH0 = std::clamp(10.0 * std::log10(std::max(1e-3, emRes.farFieldGrid[it * nP + ipH].gainLinear)), -30.0, 0.0);
                        double dbH1 = std::clamp(10.0 * std::log10(std::max(1e-3, emRes.farFieldGrid[(it + 1) * nP + ipH].gainLinear)), -30.0, 0.0);
                        dl5->AddLine(ImVec2(pX0 + u0 * (pX1 - pX0), pY0 + static_cast<float>(-dbH0 / 30.0) * (pY1 - pY0)),
                                     ImVec2(pX0 + u1 * (pX1 - pX0), pY0 + static_cast<float>(-dbH1 / 30.0) * (pY1 - pY0)),
                                     IM_COL32(255, 195, 65, 235), 1.8f);
                    }
                    dl5->AddText(ImVec2(pX0, pY1 + 2.0f), IM_COL32(180, 190, 205, 220), "0 deg          Theta          180 deg");
                }
                dl5->PopClipRect();

                ImGui::TextWrapped("3D Huygens OpenGL FBO (%d tris) | Peak Gain: %.2f dBi | S11: %.2f dB | S21: %.2f dB | Drag: Orbit, Wheel: Zoom",
                                   static_cast<int>(emTris.size() / 3), emRes.realizedGainDb, emRes.s11Db, emRes.s21Db);

                ImGui::EndTabItem();
            }
            // ================================================================
            // TAB 6: .MEASURE WAVEFORM METRICS & MONTE CARLO (.MC) STUDIO
            // ================================================================
            if (ImGui::BeginTabItem("Measure & Monte Carlo (.MC)")) {
                static int mcTrialsInput = 50;
                static int mcSeedInput = 20261123;
                static int selectedMetricIdx = 0;
                static std::array<char, 256> mcDeckPath = { "freyalab_live_workspace.cir" };
                static std::string statStatusMsg = "Ready";

                float deckW = std::min(175.0f, ImGui::GetContentRegionAvail().x * 0.45f);
                ImGui::SetNextItemWidth(deckW);
                ImGui::InputTextWithHint("##McDeckPath", "Netlist deck (.cir)...", mcDeckPath.data(), mcDeckPath.size());

                SmartSameLine(130.0f);
                ImGui::SetNextItemWidth(85.0f);
                ImGui::InputInt("Trials", &mcTrialsInput, 10, 50);
                mcTrialsInput = std::max(2, std::min(5000, mcTrialsInput));

                SmartSameLine(135.0f);
                ImGui::SetNextItemWidth(95.0f);
                ImGui::InputInt("Seed", &mcSeedInput, 0, 0);

                auto flushEditorIfLiveDeck = [&]() {
                    if (std::string(mcDeckPath.data()) == "freyalab_live_workspace.cir") {
                        std::ofstream out("freyalab_live_workspace.cir");
                        if (out.is_open()) out << rawNetlistBuffer;
                    }
                };

                SmartSameLine(105.0f);
                if (ImGui::Button("Run .MC Sweep")) {
                    try {
                        flushEditorIfLiveDeck();
                        workspace.runMonteCarloSweep(mcDeckPath.data(), mcTrialsInput, static_cast<uint64_t>(std::max(1, mcSeedInput)));
                        selectedMetricIdx = 0;
                        statStatusMsg = "Completed " + std::to_string(workspace.latestStatReport.totalRuns) + " MC trials";
                    } catch (const std::exception& e) {
                        statStatusMsg = std::string("MC Error: ") + e.what();
                    }
                }

                SmartSameLine(90.0f);
                if (ImGui::Button("Run .ALTER")) {
                    try {
                        flushEditorIfLiveDeck();
                        workspace.runAlterCornerSweep(mcDeckPath.data(), static_cast<uint64_t>(std::max(1, mcSeedInput)));
                        selectedMetricIdx = 0;
                        statStatusMsg = "Completed " + std::to_string(workspace.latestStatReport.totalRuns) + " .ALTER corners";
                    } catch (const std::exception& e) {
                        statStatusMsg = std::string("ALTER Error: ") + e.what();
                    }
                }

                if (workspace.hasStatReport) {
                    SmartSameLine(90.0f);
                    if (ImGui::Button("Export CSV")) {
                        statStatusMsg = StatisticalSweepRunner::exportReportCsv("freyalab_mc_summary.csv", workspace.latestStatReport)
                                        ? "Exported freyalab_mc_summary.csv" : "CSV export failed";
                    }
                }

                SmartSameLine(180.0f);
                ImGui::TextDisabled("| %s", statStatusMsg.c_str());

                // Responsive Split: Side-by-side on wide panels (>= 680px), stacked vertically on narrow panels
                ImVec2 avail = ImGui::GetContentRegionAvail();
                bool sideBySideMc = (avail.x >= 680.0f);
                ImVec2 leftPaneSize  = sideBySideMc ? ImVec2(avail.x * 0.36f, avail.y) : ImVec2(avail.x, std::max(110.0f, avail.y * 0.36f));
                ImVec2 rightPaneSize = sideBySideMc ? ImVec2(0.0f, avail.y)          : ImVec2(avail.x, 0.0f);

                ImGui::BeginChild("##ActiveMeasurePane", leftPaneSize, ImGuiChildFlags_Borders);
                ImGui::TextColored(ImVec4(0.45f, 0.85f, 1.0f, 1.0f), "Active Run .MEASURE Results");
                ImGui::Separator();

                if (netlistPtr && !netlistPtr->getMeasureResults().empty()) {
                    ImGuiTableFlags measFlags = ImGuiTableFlags_Borders | ImGuiTableFlags_RowBg |
                                                ImGuiTableFlags_SizingStretchProp | ImGuiTableFlags_ScrollX;
                    if (ImGui::BeginTable("##MeasTable", 3, measFlags)) {
                        ImGui::TableSetupColumn("Metric");
                        ImGui::TableSetupColumn("Value");
                        ImGui::TableSetupColumn("Status");
                        ImGui::TableHeadersRow();
                        for (const auto& m : netlistPtr->getMeasureResults()) {
                            ImGui::TableNextRow();
                            ImGui::TableSetColumnIndex(0); ImGui::TextUnformatted(m.measureName.c_str());
                            ImGui::TableSetColumnIndex(1);
                            if (m.passed) ImGui::Text("%.4g %s", m.value, m.unit.c_str());
                            else ImGui::TextDisabled("--");
                            ImGui::TableSetColumnIndex(2);
                            if (m.passed) ImGui::TextColored(ImVec4(0.30f, 0.90f, 0.45f, 1.0f), "PASS");
                            else ImGui::TextColored(ImVec4(0.95f, 0.35f, 0.35f, 1.0f), "FAIL");
                        }
                        ImGui::EndTable();
                    }
                } else {
                    ImGui::TextWrapped("No .MEASURE results recorded on the active netlist yet.");
                }
                ImGui::EndChild();

                if (sideBySideMc) {
                    ImGui::SameLine();
                }

                ImGui::BeginChild("##McSummaryPane", rightPaneSize, ImGuiChildFlags_Borders);
                ImGui::TextColored(ImVec4(0.95f, 0.78f, 0.35f, 1.0f), "Statistical Corner & Yield Summary (Mean, Sigma, +/-3 Sigma)");
                ImGui::Separator();

                if (workspace.hasStatReport && !workspace.latestStatReport.summaries.empty()) {
                    ImGuiTableFlags mcFlags = ImGuiTableFlags_Borders | ImGuiTableFlags_RowBg |
                                              ImGuiTableFlags_SizingStretchProp | ImGuiTableFlags_Resizable | ImGuiTableFlags_ScrollX;
                    if (ImGui::BeginTable("##McStatsTable", 6, mcFlags)) {
                        ImGui::TableSetupColumn("Measure");
                        ImGui::TableSetupColumn("Valid");
                        ImGui::TableSetupColumn("Mean (mu)");
                        ImGui::TableSetupColumn("StdDev (sigma)");
                        ImGui::TableSetupColumn("-3 Sigma");
                        ImGui::TableSetupColumn("+3 Sigma");
                        ImGui::TableHeadersRow();
                        for (int idx = 0; idx < static_cast<int>(workspace.latestStatReport.summaries.size()); ++idx) {
                            const auto& s = workspace.latestStatReport.summaries[idx];
                            ImGui::TableNextRow();
                            ImGui::TableSetColumnIndex(0);
                            if (ImGui::Selectable(s.measureName.c_str(), selectedMetricIdx == idx, ImGuiSelectableFlags_SpanAllColumns)) {
                                selectedMetricIdx = idx;
                            }
                            ImGui::TableSetColumnIndex(1); ImGui::Text("%d/%d", s.validTrials, workspace.latestStatReport.totalRuns);
                            ImGui::TableSetColumnIndex(2); ImGui::Text("%.4g %s", s.mean, s.unit.c_str());
                            ImGui::TableSetColumnIndex(3); ImGui::Text("%.4g", s.stdDev);
                            ImGui::TableSetColumnIndex(4); ImGui::Text("%.4g", s.minus3Sigma);
                            ImGui::TableSetColumnIndex(5); ImGui::Text("%.4g", s.plus3Sigma);
                        }
                        ImGui::EndTable();
                    }

                    selectedMetricIdx = std::max(0, std::min(selectedMetricIdx, static_cast<int>(workspace.latestStatReport.summaries.size()) - 1));
                    const auto& selMetric = workspace.latestStatReport.summaries[selectedMetricIdx];
                    if (selMetric.samples.size() >= 2) {
                        constexpr int numBins = 16;
                        std::array<float, numBins> bins{};
                        double span = std::max(1e-30, selMetric.maxVal - selMetric.minVal);
                        for (double v : selMetric.samples) {
                            int b = static_cast<int>(((v - selMetric.minVal) / span) * (numBins - 1));
                            b = std::max(0, std::min(numBins - 1, b));
                            bins[b] += 1.0f;
                        }
                        ImGui::Spacing();
                        // Render header above the plot so PlotHistogram uses 100% of the pane width
                        ImGui::TextDisabled("Distribution: %s [Min=%.4g, Max=%.4g %s]",
                                            selMetric.measureName.c_str(), selMetric.minVal, selMetric.maxVal, selMetric.unit.c_str());
                        ImGui::PlotHistogram("##McHist", bins.data(), numBins, 0, nullptr, 0.0f, FLT_MAX,
                                             ImVec2(ImGui::GetContentRegionAvail().x, std::max(60.0f, ImGui::GetContentRegionAvail().y - 6.0f)));
                    }
                } else {
                    ImGui::TextWrapped("Enter a SPICE deck path with .PARAM GAUSS(...) or .ALTER blocks, then click 'Run .MC Sweep' or 'Run .ALTER'.");
                }
                ImGui::EndChild();

                ImGui::EndTabItem();
            }
            // ================================================================
            // TAB 7: 2.5D ELECTRO-MECHANICAL STRESS, JOULE HEATING & WARPAGE
            // ================================================================
            if (ImGui::BeginTabItem("Electro-Mechanical 2.5D")) {
                static float emechYawDeg = -34.0f;
                static float emechPitchDeg = 28.0f;

                float availW = ImGui::GetContentRegionAvail().x;
                float methodW = std::min(285.0f, availW * 0.52f);
                float partW   = std::min(175.0f, availW * 0.42f);
                float fieldW  = std::min(165.0f, availW * 0.42f);

                const char* methodItems[] = {
                    "Method 1: Direct Electric Conduction (V/I -> Joule -> Stress)",
                    "Method 2: System-Level Circuit Coupling (SPICE + EM -> Stress)"
                };
                ImGui::SetNextItemWidth(methodW);
                ImGui::Combo("Method", &workspace.electroMechSettings.couplingModeIdx, methodItems, 2);

                const char* structItems[] = {
                    "Active Schematic PCB/Traces",
                    "High-Current Copper Busbar",
                    "BGA Silicon-FR4 Package"
                };
                SmartSameLine(partW + 40.0f);
                ImGui::SetNextItemWidth(partW);
                ImGui::Combo("Part", &workspace.electroMechSettings.structurePresetIdx, structItems, 3);

                const char* fieldItems[] = {
                    "von Mises Stress (MPa)",
                    "Temperature (K)",
                    "Current Density |J| (A/m2)",
                    "Displacement |u| (mm)"
                };
                SmartSameLine(fieldW + 45.0f);
                ImGui::SetNextItemWidth(fieldW);
                ImGui::Combo("Field", &workspace.electroMechSettings.scalarFieldIdx, fieldItems, 4);

                int maxLayer = std::max(0, workspace.electroMechSolver.getConfig().nz - 1);
                workspace.electroMechSettings.selectedLayerZ = std::max(0, std::min(workspace.electroMechSettings.selectedLayerZ, maxLayer));
                SmartSameLine(125.0f);
                ImGui::SetNextItemWidth(70.0f);
                ImGui::SliderInt("Z-Slice", &workspace.electroMechSettings.selectedLayerZ, 0, maxLayer);

                if (workspace.electroMechSettings.couplingModeIdx == 0) {
                    ImGui::Checkbox("Current BC", &workspace.electroMechSettings.useCurrentBc);
                    SmartSameLine(150.0f);
                    ImGui::SetNextItemWidth(105.0f);
                    if (workspace.electroMechSettings.useCurrentBc) {
                        ImGui::SliderFloat("I_app", &workspace.electroMechSettings.appliedCurrentA, 0.0f, 250.0f, "%.1f A");
                    } else {
                        ImGui::SliderFloat("V_app", &workspace.electroMechSettings.appliedVoltageV, 0.0f, 2.5f, "%.3f V");
                    }
                } else {
                    ImGui::TextColored(ImVec4(0.35f, 0.90f, 1.0f, 1.0f), "[SPICE Coupled]");
                }

                SmartSameLine(165.0f);
                ImGui::SetNextItemWidth(105.0f);
                ImGui::SliderFloat("Pressure", &workspace.electroMechSettings.appliedPressureMpa, 0.0f, 50.0f, "%.1f MPa");

                SmartSameLine(130.0f);
                ImGui::SetNextItemWidth(85.0f);
                ImGui::SliderFloat("B_ext", &workspace.electroMechSettings.externalBFieldT, 0.0f, 2.0f, "%.2f T");

                SmartSameLine(110.0f);
                ImGui::SetNextItemWidth(75.0f);
                ImGui::SliderFloat("Yaw", &emechYawDeg, -85.0f, 85.0f, "%.0f");

                SmartSameLine(115.0f);
                ImGui::SetNextItemWidth(75.0f);
                ImGui::SliderFloat("Pitch", &emechPitchDeg, 12.0f, 65.0f, "%.0f");

                workspace.updateElectroMechanical(buildLayoutHints());
                const auto& emechRes = workspace.latestElectroMechResult;
                const auto& emechCfg = workspace.electroMechSolver.getConfig();

                const std::vector<double>* activeField3D = &emechRes.vonMisesStressMpa;
                if (workspace.electroMechSettings.scalarFieldIdx == 1) activeField3D = &emechRes.temperatureK;
                else if (workspace.electroMechSettings.scalarFieldIdx == 2) activeField3D = &emechRes.currentDensityAm2;
                else if (workspace.electroMechSettings.scalarFieldIdx == 3) activeField3D = &emechRes.totalDispMm;

                std::vector<double> slice25D = workspace.electroMechSolver.extractLayerSlice(
                    *activeField3D, workspace.electroMechSettings.selectedLayerZ);
                double fMin = 0.0, fMax = 1.0;
                if (!slice25D.empty()) {
                    fMin = *std::min_element(slice25D.begin(), slice25D.end());
                    fMax = *std::max_element(slice25D.begin(), slice25D.end());
                }

                float footerReserveH = ImGui::GetTextLineHeightWithSpacing() + 4.0f;
                ImVec2 avail = ImGui::GetContentRegionAvail();
                ImVec2 canvasSize(avail.x, std::max(130.0f, avail.y - footerReserveH));
                ImVec2 canvasPos = ImGui::GetCursorScreenPos();
                ImDrawList* drawList = ImGui::GetWindowDrawList();

                drawList->AddRectFilled(canvasPos, ImVec2(canvasPos.x + canvasSize.x, canvasPos.y + canvasSize.y),
                                        IM_COL32(25, 30, 40, 255), 4.0f);
                drawList->PushClipRect(canvasPos, ImVec2(canvasPos.x + canvasSize.x, canvasPos.y + canvasSize.y), true);
                renderIsometricThermalDieMap(
                    drawList, canvasPos, canvasSize,
                    slice25D, emechCfg.nx, emechCfg.ny,
                    fMin, std::max(fMax, fMin + 1e-6),
                    emechYawDeg, emechPitchDeg, 0.065f,
                    {}
                );
                drawList->PopClipRect();
                ImGui::Dummy(canvasSize);

                ImGui::TextWrapped("2.5D Electro-Mech | I_bus: %.2f A | Joule P: %.2f W | Peak T: %.2f K (+%.2f K) | Max Stress: %.2f MPa (SF: %.2f) | Max Disp: %.4f mm | f1: %.1f Hz",
                                   emechRes.totalCurrentA, emechRes.totalJoulePowerW,
                                   emechRes.peakTempK, emechRes.maxTempRiseK,
                                   emechRes.maxVonMisesMpa, emechRes.safetyFactor,
                                   emechRes.maxDisplacementMm, emechRes.firstVibrationModeHz);

                ImGui::EndTabItem();
            }
            // ================================================================
            // TAB 8: FULL 3D VOLUMETRIC HEX-MESH & STRUCTURAL DEFORMATION STUDIO
            // ================================================================
            if (ImGui::BeginTabItem("3D Mechanical Mesh Studio")) {
                static float mechCamYaw = -36.0f, mechCamPitch = 26.0f, mechCamDist = 1.90f;

                float availW = ImGui::GetContentRegionAvail().x;
                float meshW   = std::min(195.0f, availW * 0.45f);
                float colorW  = std::min(145.0f, availW * 0.40f);
                float methodW = std::min(265.0f, availW * 0.55f);

                // Row 1: Mesh Resolution, Scalar Coloring & Camera Controls
                const char* meshPresets[] = {
                    "Hex Mesh: 24x16x4 (1,536 nodes)",
                    "Hex Mesh: 40x28x6 (6,720 nodes)"
                };
                ImGui::SetNextItemWidth(meshW);
                ImGui::Combo("##MechMesh", &workspace.electroMechSettings.meshPresetIdx, meshPresets, 2);

                const char* fieldItems3D[] = {
                    "von Mises Stress",
                    "Thermal Field (K)",
                    "Current Density |J|",
                    "Displacement |u|"
                };
                SmartSameLine(colorW + 45.0f);
                ImGui::SetNextItemWidth(colorW);
                ImGui::Combo("Color", &workspace.electroMechSettings.scalarFieldIdx, fieldItems3D, 4);

                SmartSameLine(180.0f);
                ImGui::SetNextItemWidth(110.0f);
                ImGui::SliderFloat("Warp Scale", &workspace.electroMechSettings.warpExaggeration, 0.0f, 200.0f, "%.0fx");

                SmartSameLine(115.0f);
                ImGui::Checkbox("Hex Wireframe", &workspace.electroMechSettings.showMeshWireframe);

                SmartSameLine(75.0f);
                if (ImGui::SmallButton("Reset 3D")) {
                    mechCamYaw = -36.0f; mechCamPitch = 26.0f; mechCamDist = 1.90f;
                }

                // Row 2: Instant Direct Conduction (V/I) & Mechanical Pressure Boundary Conditions
                const char* methodItems3D[] = {
                    "Method 1: Direct Conduction (V/I -> Joule -> Stress)",
                    "Method 2: System Circuit Coupling (SPICE -> Stress)"
                };
                ImGui::SetNextItemWidth(methodW);
                ImGui::Combo("Method##3D", &workspace.electroMechSettings.couplingModeIdx, methodItems3D, 2);

                if (workspace.electroMechSettings.couplingModeIdx == 0) {
                    SmartSameLine(95.0f);
                    ImGui::Checkbox("Current BC##3D", &workspace.electroMechSettings.useCurrentBc);

                    SmartSameLine(155.0f);
                    ImGui::SetNextItemWidth(105.0f);
                    if (workspace.electroMechSettings.useCurrentBc) {
                        ImGui::SliderFloat("I_app##3D", &workspace.electroMechSettings.appliedCurrentA, 0.0f, 250.0f, "%.1f A");
                    } else {
                        ImGui::SliderFloat("V_app##3D", &workspace.electroMechSettings.appliedVoltageV, 0.0f, 2.5f, "%.3f V");
                    }
                } else {
                    SmartSameLine(150.0f);
                    ImGui::TextColored(ImVec4(0.35f, 0.90f, 1.0f, 1.0f), "[SPICE Netlist Coupled]");
                }

                SmartSameLine(170.0f);
                ImGui::SetNextItemWidth(110.0f);
                ImGui::SliderFloat("Pressure##3D", &workspace.electroMechSettings.appliedPressureMpa, 0.0f, 50.0f, "%.1f MPa");

                SmartSameLine(130.0f);
                ImGui::SetNextItemWidth(85.0f);
                ImGui::SliderFloat("B_ext##3D", &workspace.electroMechSettings.externalBFieldT, 0.0f, 2.0f, "%.2f T");

                workspace.updateElectroMechanical(buildLayoutHints());

                const auto& mRes = workspace.latestElectroMechResult;

                const std::vector<double>* scalar3D = &mRes.vonMisesStressMpa;
                if (workspace.electroMechSettings.scalarFieldIdx == 1) scalar3D = &mRes.temperatureK;
                else if (workspace.electroMechSettings.scalarFieldIdx == 2) scalar3D = &mRes.currentDensityAm2;
                else if (workspace.electroMechSettings.scalarFieldIdx == 3) scalar3D = &mRes.totalDispMm;

                double sMin = 0.0, sMax = 1.0;
                if (!scalar3D->empty()) {
                    sMin = *std::min_element(scalar3D->begin(), scalar3D->end());
                    sMax = *std::max_element(scalar3D->begin(), scalar3D->end());
                }
                double sSpan = std::max(sMax - sMin, 1e-9);

                std::vector<Vertex3DPhong> mechTris;
                int nx = mRes.nx, ny = mRes.ny, nz = mRes.nz;
                float warp = workspace.electroMechSettings.warpExaggeration * 0.015f;

                auto nodePos3D = [&](int ix, int iy, int iz) -> std::array<float, 3> {
                    int id = (iz * ny + iy) * nx + ix;
                    float x0 = -0.75f + 1.50f * (static_cast<float>(ix) / std::max(1, nx - 1));
                    float y0 = -0.50f + 1.00f * (static_cast<float>(iy) / std::max(1, ny - 1));
                    float z0 = -0.14f + 0.28f * (static_cast<float>(iz) / std::max(1, nz - 1));
                    return {
                        x0 + warp * static_cast<float>(mRes.dispXMm[id]),
                        y0 + warp * static_cast<float>(mRes.dispYMm[id]),
                        z0 + warp * static_cast<float>(mRes.dispZMm[id])
                    };
                };

                // Render deformed 3D hexahedral elements (conductor busbars + exterior structural shell)
                for (int iz = 0; iz < nz - 1; ++iz) {
                    for (int iy = 0; iy < ny - 1; ++iy) {
                        for (int ix = 0; ix < nx - 1; ++ix) {
                            int id0 = (iz * ny + iy) * nx + ix;
                            bool isCond = (mRes.isConductorCell[id0] != 0);
                            bool isBoundary = (iz == 0 || iz == nz - 2 || iy == 0 || iy == ny - 2 || ix == 0 || ix == nx - 2);
                            if (!isCond && !isBoundary) continue;

                            auto p000 = nodePos3D(ix,     iy,     iz);
                            auto p100 = nodePos3D(ix + 1, iy,     iz);
                            auto p110 = nodePos3D(ix + 1, iy + 1, iz);
                            auto p010 = nodePos3D(ix,     iy + 1, iz);
                            auto p001 = nodePos3D(ix,     iy,     iz + 1);
                            auto p101 = nodePos3D(ix + 1, iy,     iz + 1);
                            auto p111 = nodePos3D(ix + 1, iy + 1, iz + 1);
                            auto p011 = nodePos3D(ix,     iy + 1, iz + 1);

                            double normVal = ((*scalar3D)[id0] - sMin) / sSpan;
                            float r, g, b;
                            jetRgbFloat(normVal, r, g, b);
                            if (!isCond) { r *= 0.68f; g *= 0.72f; b *= 0.80f; }

                            appendLitQuad(mechTris, p001.data(), p101.data(), p111.data(), p011.data(), r, g, b, 1.0f);
                            appendLitQuad(mechTris, p010.data(), p110.data(), p100.data(), p000.data(), r * 0.75f, g * 0.75f, b * 0.75f, 1.0f);
                            appendLitQuad(mechTris, p000.data(), p100.data(), p101.data(), p001.data(), r * 0.88f, g * 0.88f, b * 0.88f, 1.0f);
                            appendLitQuad(mechTris, p110.data(), p010.data(), p011.data(), p111.data(), r * 0.88f, g * 0.88f, b * 0.88f, 1.0f);
                            appendLitQuad(mechTris, p100.data(), p110.data(), p111.data(), p101.data(), r * 0.82f, g * 0.82f, b * 0.82f, 1.0f);
                            appendLitQuad(mechTris, p010.data(), p000.data(), p001.data(), p011.data(), r * 0.82f, g * 0.82f, b * 0.82f, 1.0f);

                            // Render dark structural mesh ribs along element edges when Hex Wireframe is active
                            if (workspace.electroMechSettings.showMeshWireframe && (isCond || iz == nz - 2)) {
                                float rib = 0.0022f;
                                appendLitBox(mechTris, p001.at(0), p001.at(1) - rib, p001.at(2),
                                             p101.at(0), p101.at(1) + rib, p101.at(2) + rib, 0.12f, 0.15f, 0.20f);
                                appendLitBox(mechTris, p001.at(0) - rib, p001.at(1), p001.at(2),
                                             p011.at(0) + rib, p011.at(1), p011.at(2) + rib, 0.12f, 0.15f, 0.20f);
                            }
                        }
                    }
                }

                float footerReserveH = ImGui::GetTextLineHeightWithSpacing() + 4.0f;
                ImVec2 avail = ImGui::GetContentRegionAvail();
                ImVec2 viewSize(std::max(1.0f, avail.x), std::max(140.0f, avail.y - footerReserveH));

                // Native HiDPI / Retina FBO scaling
                ImVec2 fbScale = ImGui::GetIO().DisplayFramebufferScale;
                phong3dRenderer.ensureInitialized();
                phong3dRenderer.resizeFbo(std::max(1, static_cast<int>(viewSize.x * fbScale.x)),
                                          std::max(1, static_cast<int>(viewSize.y * fbScale.y)));
                phong3dRenderer.renderMesh(mechTris, mechCamYaw, mechCamPitch, mechCamDist, 42.0f);

                ImVec2 imgPos = ImGui::GetCursorScreenPos();
                ImGui::Image((ImTextureID)(intptr_t)phong3dRenderer.colorTex, viewSize, ImVec2(0, 1), ImVec2(1, 0));
                ImGui::SetCursorScreenPos(imgPos);
                ImGui::InvisibleButton("##3dMechOrbitZone", viewSize);
                if (ImGui::IsItemActive() && ImGui::IsMouseDragging(ImGuiMouseButton_Left)) {
                    mechCamYaw   -= ImGui::GetIO().MouseDelta.x * 0.55f;
                    mechCamPitch  = std::max(-80.0f, std::min(85.0f, mechCamPitch + ImGui::GetIO().MouseDelta.y * 0.45f));
                }
                if (ImGui::IsItemHovered()) {
                    ImGui::SetItemKeyOwner(ImGuiKey_MouseWheelY);
                    mechCamDist = std::max(0.75f, std::min(5.0f, mechCamDist - ImGui::GetIO().MouseWheel * 0.15f));
                }

                ImGui::TextWrapped("Full 3D Hex-Mesh (%d elems, %d tris) | Mode: %s | Peak Stress: %.2f MPa | Max Warpage: %.4f mm | Lorentz F_max: %.1f N/m3 | Mode-1 f1: %.1f Hz",
                                   mRes.totalElements,
                                   static_cast<int>(mechTris.size() / 3),
                                   (workspace.electroMechSettings.couplingModeIdx == 0) ? "Method 1 (Direct Conduction)" : "Method 2 (Circuit Coupled)",
                                   mRes.maxVonMisesMpa, mRes.maxDisplacementMm,
                                   mRes.maxLorentzForceNm3, mRes.firstVibrationModeHz);

                ImGui::EndTabItem();
            }
            // ================================================================
            // TAB 9: ELECTRONICS RELIABILITY PREDICTION (PHYSICS-OF-FAILURE)
            // ================================================================
            if (ImGui::BeginTabItem("Electronics Reliability (PoF)")) {
                static std::array<char, 256> relCadPath = { "board_design.odb" };
                static std::string relCadStatus = "Live Schematic PCB";

                float envComboW = std::min(255.0f, ImGui::GetContentRegionAvail().x * 0.50f);

                const char* envProfiles[] = {
                    "Consumer Indoor (20..55 C, 1.2 Grms)",
                    "Automotive Under-Hood (-40..125 C, 8.5 Grms)",
                    "Aerospace Avionics (-55..105 C, 12.0 Grms)",
                    "Data Center Server (22..85 C, 2.2 Grms)"
                };
                ImGui::SetNextItemWidth(envComboW);
                if (ImGui::Combo("Environment", &workspace.reliabilitySettings.envProfileIdx, envProfiles, 4)) {
                    ReliabilityConfig preset = ElectronicsReliabilityPredictor::createPresetConfig(
                        static_cast<OperatingEnvironmentProfile>(workspace.reliabilitySettings.envProfileIdx));
                    workspace.reliabilitySettings.targetYears   = static_cast<float>(preset.targetServiceYears);
                    workspace.reliabilitySettings.ambientMinC   = static_cast<float>(preset.ambientMinTempC);
                    workspace.reliabilitySettings.cyclesPerDay  = static_cast<float>(preset.thermalCyclesPerDay);
                    workspace.reliabilitySettings.randomVibGrms = static_cast<float>(preset.randomVibGrms);
                    workspace.reliabilitySettings.dropShockG    = static_cast<float>(preset.dropShockG);
                    workspace.reliabilitySettings.humidityPct   = static_cast<float>(preset.relativeHumidityPct);
                }

                float cadFileW = std::min(165.0f, ImGui::GetContentRegionAvail().x * 0.40f);
                SmartSameLine(cadFileW);
                ImGui::SetNextItemWidth(cadFileW);
                ImGui::InputText("##RelCadFile", relCadPath.data(), relCadPath.size());

                SmartSameLine(155.0f);
                if (ImGui::Button("Import ODB++/IPC-2581")) {
                    double parsedSpacing = 0.15;
                    if (ElectronicsReliabilityPredictor::importOdbOrIpc2581Layout(
                            relCadPath.data(), workspace.activeLayoutDesign, parsedSpacing, relCadStatus)) {
                        workspace.reliabilitySettings.traceSpacingMm = static_cast<float>(parsedSpacing);
                    }
                }

                SmartSameLine(160.0f);
                ImGui::TextDisabled("| %s", relCadStatus.c_str());

                // Row 2: Instant Operating Environment & PCB Geometry Sliders (Responsive Wrapping)
                ImGui::SetNextItemWidth(95.0f);
                ImGui::SliderFloat("Goal", &workspace.reliabilitySettings.targetYears, 1.0f, 30.0f, "%.0f yr");

                SmartSameLine(155.0f);
                ImGui::SetNextItemWidth(95.0f);
                ImGui::SliderFloat("Cycles/d", &workspace.reliabilitySettings.cyclesPerDay, 0.2f, 24.0f, "%.1f/d");

                SmartSameLine(130.0f);
                ImGui::SetNextItemWidth(95.0f);
                ImGui::SliderFloat("Vib", &workspace.reliabilitySettings.randomVibGrms, 0.1f, 20.0f, "%.1f G");

                SmartSameLine(135.0f);
                ImGui::SetNextItemWidth(95.0f);
                ImGui::SliderFloat("Drop", &workspace.reliabilitySettings.dropShockG, 50.0f, 1500.0f, "%.0f G");

                SmartSameLine(115.0f);
                ImGui::SetNextItemWidth(85.0f);
                ImGui::SliderFloat("RH", &workspace.reliabilitySettings.humidityPct, 10.0f, 98.0f, "%.0f%%");

                SmartSameLine(140.0f);
                ImGui::SetNextItemWidth(95.0f);
                ImGui::SliderFloat("Space", &workspace.reliabilitySettings.traceSpacingMm, 0.04f, 1.0f, "%.2f mm");

                // Evaluates instantaneously every frame from live SPICE state + Mechanical FEA
                workspace.updateReliabilityPrediction(buildLayoutHints());
                const auto& relRep = workspace.latestReliabilityReport;

                float footerReserveH = ImGui::GetTextLineHeightWithSpacing() + 4.0f;
                ImVec2 avail = ImGui::GetContentRegionAvail();
                float bodyH = std::max(140.0f, avail.y - footerReserveH);

                // Side-by-side on wide windows (>= 720px), stacked vertically on narrow windows
                bool sideBySideRel = (avail.x >= 720.0f);
                ImVec2 leftRelSize  = sideBySideRel ? ImVec2(avail.x * 0.44f, bodyH) : ImVec2(avail.x, std::max(140.0f, bodyH * 0.48f));
                ImVec2 rightRelSize = sideBySideRel ? ImVec2(0.0f, bodyH)          : ImVec2(avail.x, std::max(140.0f, bodyH * 0.52f - 4.0f));

                // Left Pane: 5-Mechanism Time-to-Failure Bars + Weibull Survival Curve
                ImGui::BeginChild("##RelLeftCharts", leftRelSize, ImGuiChildFlags_Borders);
                ImGui::TextColored(ImVec4(0.35f, 0.92f, 0.70f, 1.0f),
                                   "Time-to-Failure by Physics Mechanism (Target: %.0f yr)",
                                   workspace.reliabilitySettings.targetYears);
                ImGui::Separator();

                auto drawMechBar = [&](const char* label, double yrs) {
                    float frac = static_cast<float>(std::clamp(yrs / std::max(1.0f, workspace.reliabilitySettings.targetYears * 1.5f), 0.0, 1.0));
                    ImVec4 col = (yrs < workspace.reliabilitySettings.targetYears * 0.75) ? ImVec4(0.95f, 0.30f, 0.30f, 1.0f)
                               : (yrs < workspace.reliabilitySettings.targetYears)        ? ImVec4(0.95f, 0.75f, 0.25f, 1.0f)
                                                                                          : ImVec4(0.25f, 0.88f, 0.50f, 1.0f);
                    ImGui::PushStyleColor(ImGuiCol_PlotHistogram, col);
                    char overlay[48];
                    std::snprintf(overlay, sizeof(overlay), "%.2f yrs", yrs);
                    ImGui::ProgressBar(frac, ImVec2(-1.0f, 16.0f), overlay);
                    ImGui::PopStyleColor();
                    ImGui::TextDisabled("%s", label);
                };

                drawMechBar("1. Solder Joint Thermal Fatigue (Coffin-Manson)", relRep.minSolderFatigueYears);
                drawMechBar("2. Vibration & Drop Shock (Steinberg/Basquin)",   relRep.minVibrationShockYears);
                drawMechBar("3. PTH Via & Trace Cracking (IPC-TR-579)",        relRep.minPthTraceYears);
                drawMechBar("4. Semiconductor Wearout & Derating (Arrhenius)", relRep.minSemiWearoutYears);
                drawMechBar("5. Conductive Anodic Filament / CAF (IPC-9691)",  relRep.minCafMigrationYears);

                ImGui::Spacing();
                ImGui::Separator();
                ImGui::Text("Weibull Board Survival R(t) | At %.0f yrs: %.1f%%",
                            workspace.reliabilitySettings.targetYears, relRep.boardReliabilityAtTargetPct);

                if (!relRep.survivalProbPct.empty()) {
                    std::vector<float> survF(relRep.survivalProbPct.begin(), relRep.survivalProbPct.end());
                    ImGui::PlotLines("##WeibullCurve", survF.data(), static_cast<int>(survF.size()),
                                     0, "R(t) % (0 -> 2x Target Life)", 0.0f, 100.0f,
                                     ImVec2(-1.0f, std::max(45.0f, ImGui::GetContentRegionAvail().y - 4.0f)));
                }
                ImGui::EndChild();

                if (sideBySideRel) {
                    ImGui::SameLine();
                }

                // Right Pane: Per-Component Physics-of-Failure Risk & Derating Table
                ImGui::BeginChild("##RelCompTablePane", rightRelSize, ImGuiChildFlags_Borders);
                ImGui::TextColored(ImVec4(0.95f, 0.80f, 0.35f, 1.0f),
                                   "Component-Level Failure Prediction (Ranked Earliest-to-Latest)");
                ImGui::Separator();

                ImGuiTableFlags relTableFlags = ImGuiTableFlags_Borders | ImGuiTableFlags_RowBg |
                                                ImGuiTableFlags_ScrollY | ImGuiTableFlags_ScrollX |
                                                ImGuiTableFlags_Resizable | ImGuiTableFlags_SizingStretchProp;

                if (ImGui::BeginTable("##RelTable", 7, relTableFlags)) {
                    ImGui::TableSetupScrollFreeze(1, 1); // Freeze 'Part' column and header row while scrolling
                    ImGui::TableSetupColumn("Part");
                    ImGui::TableSetupColumn("T_j (C)");
                    ImGui::TableSetupColumn("Solder (yr)");
                    ImGui::TableSetupColumn("Vib/Drop");
                    ImGui::TableSetupColumn("Derate");
                    ImGui::TableSetupColumn("Governing Mode");
                    ImGui::TableSetupColumn("Life (yr)");
                    ImGui::TableHeadersRow();

                    for (const auto& c : relRep.components) {
                        ImGui::TableNextRow();
                        ImGui::TableSetColumnIndex(0); ImGui::TextUnformatted(c.componentName.c_str());
                        ImGui::TableSetColumnIndex(1); ImGui::Text("%.1f", c.junctionTempC);
                        ImGui::TableSetColumnIndex(2); ImGui::Text("%.1f", c.solderLifeYears);
                        ImGui::TableSetColumnIndex(3); ImGui::Text("%.1f yr", c.vibLifeYears);
                        ImGui::TableSetColumnIndex(4);
                        if (c.electricalDeratingRatio > 0.90)
                            ImGui::TextColored(ImVec4(0.95f, 0.30f, 0.30f, 1.0f), "%.0f%%", c.electricalDeratingRatio * 100.0);
                        else
                            ImGui::Text("%.0f%%", c.electricalDeratingRatio * 100.0);
                        ImGui::TableSetColumnIndex(5); ImGui::TextUnformatted(c.dominantFailureMode.c_str());
                        ImGui::TableSetColumnIndex(6);
                        ImVec4 lifeCol = (c.governingLifeYears < workspace.reliabilitySettings.targetYears)
                            ? ImVec4(0.95f, 0.35f, 0.35f, 1.0f)
                            : ImVec4(0.30f, 0.92f, 0.50f, 1.0f);
                        ImGui::TextColored(lifeCol, "%.2f", c.governingLifeYears);
                    }
                    ImGui::EndTable();
                }
                ImGui::EndChild();

                ImGui::TextWrapped("PoF Reliability | Earliest Failure: %s (%.2f yrs via %s) | Board Survival @ %.0f yrs: %.1f%% | PCB Warpage: %.4f mm",
                                   relRep.weakestComponent.c_str(),
                                   relRep.overallBoardLifeYears,
                                   relRep.governingFailureMechanism.c_str(),
                                   workspace.reliabilitySettings.targetYears,
                                   relRep.boardReliabilityAtTargetPct,
                                   workspace.latestElectroMechResult.maxDisplacementMm);
                ImGui::EndTabItem();
            }

            // ================================================================
            // TAB 10 (OPTION A-1): PIEZO / MEMS & 3D SMART MATERIALS (MOD 9 & 14)
            // ================================================================
            if (ImGui::BeginTabItem("Piezo & Smart Mat.")) {
                static int subMode = 0;
                static float yawDeg = -32.0f, pitchDeg = 28.0f;

                const char* modes[] = {
                    "Module 9: 2D Piezo / MEMS Transducer",
                    "Module 14: 3D Piezo & Magnetostriction"
                };
                ImGui::SetNextItemWidth(250.0f);
                ImGui::Combo("Solver##Mp1", &subMode, modes, 2);

                if (subMode == 0) {
                    const char* memsPresets[] = { "RF MEMS Switch Beam", "AlN FBAR Membrane", "Comb-Drive Resonator" };
                    int pIdx = static_cast<int>(workspace.piezoMemsSettings.preset);
                    SmartSameLine(185.0f);
                    ImGui::SetNextItemWidth(175.0f);
                    if (ImGui::Combo("Preset##Mems", &pIdx, memsPresets, 3)) {
                        workspace.piezoMemsSettings.preset = static_cast<freyalab::MemsDevicePreset>(pIdx);
                    }
                    float biasV = static_cast<float>(workspace.piezoMemsSettings.appliedDcBiasV);
                    SmartSameLine(145.0f);
                    ImGui::SetNextItemWidth(100.0f);
                    if (ImGui::SliderFloat("Bias V", &biasV, 0.0f, 35.0f, "%.1f V")) {
                        workspace.piezoMemsSettings.appliedDcBiasV = biasV;
                    }
                    float qFac = static_cast<float>(workspace.piezoMemsSettings.qualityFactor);
                    SmartSameLine(130.0f);
                    ImGui::SetNextItemWidth(90.0f);
                    if (ImGui::SliderFloat("Q##Mems", &qFac, 10.0f, 2000.0f, "%.0f")) {
                        workspace.piezoMemsSettings.qualityFactor = qFac;
                    }
                    SmartSameLine(110.0f);
                    ImGui::SetNextItemWidth(75.0f);
                    ImGui::SliderFloat("Yaw##Mems", &yawDeg, -85.0f, 85.0f, "%.0f");

                    workspace.updatePiezoelectricMems();
                    const auto& r = workspace.latestPiezoMemsResult;

                    float footerH = ImGui::GetTextLineHeightWithSpacing() + 4.0f;
                    ImVec2 avail = ImGui::GetContentRegionAvail();
                    float h = std::max(120.0f, avail.y - footerH);
                    float leftW = avail.x * 0.58f;
                    float rightW = avail.x - leftW - 6.0f;

                    ImVec2 p0 = ImGui::GetCursorScreenPos();
                    ImDrawList* dl = ImGui::GetWindowDrawList();
                    double minD = 0.0, maxD = std::max(1e-6, r.maxDeflectionUm);
                    dl->AddRectFilled(p0, ImVec2(p0.x + leftW, p0.y + h), IM_COL32(24, 28, 38, 255), 4.0f);
                    dl->PushClipRect(p0, ImVec2(p0.x + leftW, p0.y + h), true);
                    renderIsometricThermalDieMap(dl, p0, ImVec2(leftW, h),
                                                 r.deflectionGridUm, r.nx, r.ny,
                                                 minD, maxD, yawDeg, pitchDeg, 0.085f, {});
                    dl->PopClipRect();

                    ImVec2 p1(p0.x + leftW + 6.0f, p0.y);
                    renderScalarLinePlotPanel(dl, p1, ImVec2(rightW, h),
                                              "BVD RF Impedance |Z(f)| (Ohm)", "Freq (Hz)",
                                              r.sweepFreqHz, r.impedanceMagOhm, nullptr, true);
                    ImGui::Dummy(ImVec2(avail.x, h));

                    ImGui::TextWrapped("MEMS/Piezo: V_PI=%.2f V (%s) | fs=%.3f kHz | fp=%.3f kHz | Peak Defl=%.4f um | Rm=%.2f Ohm",
                                       r.pullInVoltageV, r.pulledIn ? "PULLED-IN" : "STABLE",
                                       r.resonanceFreqHz * 1e-3, r.antiResonanceFreqHz * 1e-3,
                                       r.maxDeflectionUm, r.motionalResistanceOhm);
                } else {
                    const char* matNames[] = { "PZT-5H Piezo", "AlN Thin-Film", "Terfenol-D Magneto", "Galfenol Magneto" };
                    int mIdx = static_cast<int>(workspace.smartMaterialsSettings.material);
                    SmartSameLine(175.0f);
                    ImGui::SetNextItemWidth(165.0f);
                    if (ImGui::Combo("Material", &mIdx, matNames, 4)) {
                        workspace.smartMaterialsSettings.material = static_cast<freyalab::SmartMaterialType>(mIdx);
                    }
                    float vApp = static_cast<float>(workspace.smartMaterialsSettings.appliedVoltageV);
                    SmartSameLine(145.0f);
                    ImGui::SetNextItemWidth(95.0f);
                    if (ImGui::SliderFloat("Volt", &vApp, -100.0f, 100.0f, "%.1f V")) {
                        workspace.smartMaterialsSettings.appliedVoltageV = vApp;
                    }
                    float bApp = static_cast<float>(workspace.smartMaterialsSettings.appliedBFieldT);
                    SmartSameLine(145.0f);
                    ImGui::SetNextItemWidth(95.0f);
                    if (ImGui::SliderFloat("B-Field", &bApp, 0.0f, 1.5f, "%.2f T")) {
                        workspace.smartMaterialsSettings.appliedBFieldT = bApp;
                    }

                    workspace.updateSmartMaterials();
                    const auto& r = workspace.latestSmartMaterialsResult;

                    std::vector<double> topSliceUm(r.nx * r.ny, 0.0);
                    int topZ = std::max(0, r.nz - 1);
                    double minU = 1e99, maxU = -1e99;
                    for (int iy = 0; iy < r.ny; ++iy) {
                        for (int ix = 0; ix < r.nx; ++ix) {
                            size_t nid = static_cast<size_t>((topZ * r.ny + iy) * r.nx + ix);
                            double uz = (3 * nid + 2 < r.displacementMeters.size())
                                ? (r.displacementMeters[3 * nid + 2] * 1e6) : 0.0;
                            topSliceUm[iy * r.nx + ix] = uz;
                            minU = std::min(minU, uz);
                            maxU = std::max(maxU, uz);
                        }
                    }

                    float footerH = ImGui::GetTextLineHeightWithSpacing() + 4.0f;
                    ImVec2 avail = ImGui::GetContentRegionAvail();
                    float h = std::max(120.0f, avail.y - footerH);
                    ImVec2 p0 = ImGui::GetCursorScreenPos();
                    ImDrawList* dl = ImGui::GetWindowDrawList();
                    dl->AddRectFilled(p0, ImVec2(p0.x + avail.x, p0.y + h), IM_COL32(24, 28, 38, 255), 4.0f);
                    dl->PushClipRect(p0, ImVec2(p0.x + avail.x, p0.y + h), true);
                    renderIsometricThermalDieMap(dl, p0, ImVec2(avail.x, h),
                                                 topSliceUm, r.nx, r.ny,
                                                 minU, std::max(maxU, minU + 1e-6),
                                                 yawDeg, pitchDeg, 0.08f, {});
                    dl->PopClipRect();
                    ImGui::Dummy(ImVec2(avail.x, h));

                    ImGui::TextWrapped("3D SmartMat (%dx%dx%d): Max Disp=%.4f um | Magnetostr=%.1f ppm | Peak Stress=%.2f MPa | Sense=%.3f V",
                                       r.nx, r.ny, r.nz, r.maxDisplacementUm, r.magnetostrictivePpm,
                                       r.peakVonMisesStressMpa, r.harvestedSenseVolt);
                }
                ImGui::EndTabItem();
            }

            // ================================================================
            // TAB 11 (OPTION A-2): SILICON PHOTONICS & STOP OPTICS (MOD 11 & 12)
            // ================================================================
            if (ImGui::BeginTabItem("Photonics & STOP")) {
                static int subMode = 0;
                const char* modes[] = {
                    "Module 11: Silicon Photonics Waveguide",
                    "Module 12: STOP Optics (OPD & MTF)"
                };
                ImGui::SetNextItemWidth(255.0f);
                ImGui::Combo("Solver##Opt", &subMode, modes, 2);

                if (subMode == 0) {
                    const char* wgPresets[] = { "SOI Strip (450x220 nm)", "SOI Rib (500x220 nm)", "Si3N4 Low-Loss (800x400)" };
                    int wIdx = static_cast<int>(workspace.opticsSettings.preset);
                    SmartSameLine(195.0f);
                    ImGui::SetNextItemWidth(185.0f);
                    if (ImGui::Combo("Waveguide", &wIdx, wgPresets, 3)) {
                        workspace.opticsSettings.preset = static_cast<freyalab::WaveguideGeometryPreset>(wIdx);
                    }
                    float lenMm = static_cast<float>(workspace.opticsSettings.waveguideLengthMm);
                    SmartSameLine(145.0f);
                    ImGui::SetNextItemWidth(95.0f);
                    if (ImGui::SliderFloat("Length", &lenMm, 0.1f, 10.0f, "%.2f mm")) {
                        workspace.opticsSettings.waveguideLengthMm = lenMm;
                    }

                    workspace.updateOpticsPhotonics();
                    const auto& r = workspace.latestOpticsResult;

                    float footerH = ImGui::GetTextLineHeightWithSpacing() + 4.0f;
                    ImVec2 avail = ImGui::GetContentRegionAvail();
                    float h = std::max(120.0f, avail.y - footerH);
                    ImVec2 p0 = ImGui::GetCursorScreenPos();
                    renderScalar2DHeatmapPanel(ImGui::GetWindowDrawList(), p0, ImVec2(avail.x, h),
                                               r.modeIntensityGrid, r.nx, r.ny,
                                               "2D Guided Optical Eigenmode Intensity |E(x,y)|^2 (Thermo-Optic Coupled)", "|E|^2");
                    ImGui::Dummy(ImVec2(avail.x, h));

                    ImGui::TextWrapped("SOI Helmholtz Mode: n_eff=%.4f | n_g=%.4f | Gamma=%.1f%% | Thermal dPhi=%.3f rad | Loss=%.2f dB",
                                       r.effectiveIndexNeff, r.groupIndexNg, r.coreConfinementGamma * 100.0,
                                       r.thermoOpticPhaseRad, r.totalLossDb);
                } else {
                    const char* elemTypes[] = { "Reflective Si Mirror", "Fused Silica Lens", "Transmissive IR Si Optic" };
                    int eIdx = static_cast<int>(workspace.stopOpticsSettings.elementType);
                    SmartSameLine(185.0f);
                    ImGui::SetNextItemWidth(175.0f);
                    if (ImGui::Combo("Optic", &eIdx, elemTypes, 3)) {
                        workspace.stopOpticsSettings.elementType = static_cast<freyalab::OpticalElementType>(eIdx);
                    }
                    SmartSameLine(140.0f);
                    ImGui::Checkbox("Remove Tilt/Piston", &workspace.stopOpticsSettings.removePistonTilt);

                    workspace.updateStopOptics();
                    const auto& r = workspace.latestStopOpticsResult;

                    float footerH = ImGui::GetTextLineHeightWithSpacing() + 4.0f;
                    ImVec2 avail = ImGui::GetContentRegionAvail();
                    float h = std::max(120.0f, avail.y - footerH);
                    float leftW = avail.x * 0.48f;
                    float rightW = avail.x - leftW - 6.0f;

                    ImVec2 p0 = ImGui::GetCursorScreenPos();
                    renderScalar2DHeatmapPanel(ImGui::GetWindowDrawList(), p0, ImVec2(leftW, h),
                                               r.opdPupilWaves, r.pupilGridSize, r.pupilGridSize,
                                               "STOP Pupil Wavefront OPD (waves)", "OPD (wv)",
                                               &r.pupilMask, true);

                    ImVec2 p1(p0.x + leftW + 6.0f, p0.y);
                    renderScalarLinePlotPanel(ImGui::GetWindowDrawList(), p1, ImVec2(rightW, h),
                                              "MTF: Aberrated (Green) vs Diffraction Limit (Amber)", "lp/mm",
                                              r.spatialFreqLpMm, r.mtfAberrated, &r.mtfDiffractionLimit, false);
                    ImGui::Dummy(ImVec2(avail.x, h));

                    ImGui::TextWrapped("STOP Optics: PV=%.4f waves | RMS WFE=%.4f waves | Strehl=%.3f | Focal Shift=%.2f um",
                                       r.pvWavefrontWaves, r.rmsWavefrontWaves, r.strehlRatio, r.thermalFocalShiftUm);
                }
                ImGui::EndTabItem();
            }

            // ================================================================
            // TAB 12 (OPTION A-3): ELECTROCHEMISTRY & PLASMA REACTOR (MOD 10 & 13)
            // ================================================================
            if (ImGui::BeginTabItem("Electrochem & Plasma")) {
                static int subMode = 0;
                const char* modes[] = {
                    "Module 10A: Li-Ion DFN Battery",
                    "Module 10B: ECM Dendrite Migration",
                    "Module 10C: Reacting Arrhenius CFD",
                    "Module 13: CCP/ICP Plasma Reactor"
                };
                ImGui::SetNextItemWidth(240.0f);
                ImGui::Combo("Solver##EcPl", &subMode, modes, 4);

                if (subMode <= 2) {
                    if (subMode == 0) {
                        float cRate = static_cast<float>(workspace.liIonSettings.cRate);
                        SmartSameLine(145.0f);
                        ImGui::SetNextItemWidth(95.0f);
                        if (ImGui::SliderFloat("C-Rate", &cRate, 0.2f, 5.0f, "%.1f C")) {
                            workspace.liIonSettings.cRate = cRate;
                        }
                    } else if (subMode == 1) {
                        float bias = static_cast<float>(workspace.ecmSettings.traceBiasV);
                        SmartSameLine(145.0f);
                        ImGui::SetNextItemWidth(95.0f);
                        if (ImGui::SliderFloat("Bias V##Ecm", &bias, 1.0f, 48.0f, "%.1f V")) {
                            workspace.ecmSettings.traceBiasV = bias;
                        }
                    } else {
                        float fuel = static_cast<float>(workspace.reactingCfdSettings.inletFuelMassFrac);
                        SmartSameLine(155.0f);
                        ImGui::SetNextItemWidth(95.0f);
                        if (ImGui::SliderFloat("Fuel Y0", &fuel, 0.01f, 0.25f, "%.3f")) {
                            workspace.reactingCfdSettings.inletFuelMassFrac = fuel;
                        }
                    }

                    workspace.updateElectroChemistry();
                    float footerH = ImGui::GetTextLineHeightWithSpacing() + 4.0f;
                    ImVec2 avail = ImGui::GetContentRegionAvail();
                    float h = std::max(120.0f, avail.y - footerH);
                    ImVec2 p0 = ImGui::GetCursorScreenPos();

                    if (subMode == 0) {
                        const auto& r = workspace.latestLiIonResult;
                        renderScalarLinePlotPanel(ImGui::GetWindowDrawList(), p0, ImVec2(avail.x, h),
                                                  "P2D Doyle-Fuller-Newman Li-Ion Discharge Terminal Voltage V_cell(t)", "Time (s)",
                                                  r.timeSec, r.terminalVoltageV, nullptr, false);
                        ImGui::Dummy(ImVec2(avail.x, h));
                        ImGui::TextWrapped("DFN Battery: V_final=%.3f V | SOC=%.1f%% | Heat Gen=%.2f W | Max Overpot=%.1f mV",
                                           r.finalTerminalVoltageV, r.finalSoc * 100.0, r.totalHeatGeneratedW, r.maxOverpotentialV * 1e3);
                    } else if (subMode == 1) {
                        const auto& r = workspace.latestEcmResult;
                        renderScalar2DHeatmapPanel(ImGui::GetWindowDrawList(), p0, ImVec2(avail.x, h),
                                                   r.ionConcentrationField, r.nx, r.ny,
                                                   "Nernst-Planck Cu2+/Ag+ Dendritic Ion Plume C(x,y)", "Norm Conc");
                        ImGui::Dummy(ImVec2(avail.x, h));
                        ImGui::TextWrapped("ECM Migration: Growth=%.3f um/hr | MTTF Short=%.1f hrs | Status=%s",
                                           r.dendriteGrowthRateUmPerHr, r.meanTimeToShortHours,
                                           r.shortCircuitPredicted ? "DENDRITE SHORT RISK" : "SAFE");
                    } else {
                        const auto& r = workspace.latestReactingCfdResult;
                        renderScalar2DHeatmapPanel(ImGui::GetWindowDrawList(), p0, ImVec2(avail.x, h),
                                                   r.temperatureFieldK, r.nx, r.ny,
                                                   "Reacting Flow Temperature Field T(x,y) [K]", "Temp (K)");
                        ImGui::Dummy(ImVec2(avail.x, h));
                        ImGui::TextWrapped("Reacting CFD: Conversion=%.1f%% | Peak Flame T=%.1f K | Chem Heat=%.2f W",
                                           r.outletConversionPct, r.peakFlameTempK, r.totalChemicalHeatW);
                    }
                } else {
                    const char* gases[] = { "Argon (Ar)", "CF4 Etch", "O2 Ashing" };
                    int gIdx = static_cast<int>(workspace.plasmaSettings.gasSpecies);
                    SmartSameLine(145.0f);
                    ImGui::SetNextItemWidth(135.0f);
                    if (ImGui::Combo("Gas", &gIdx, gases, 3)) {
                        workspace.plasmaSettings.gasSpecies = static_cast<freyalab::PlasmaGasSpecies>(gIdx);
                    }
                    float pRf = static_cast<float>(workspace.plasmaSettings.rfPowerWatts);
                    SmartSameLine(145.0f);
                    ImGui::SetNextItemWidth(95.0f);
                    if (ImGui::SliderFloat("RF Power", &pRf, 50.0f, 2000.0f, "%.0f W")) {
                        workspace.plasmaSettings.rfPowerWatts = pRf;
                    }

                    workspace.updatePlasmaPhysics();
                    const auto& r = workspace.latestPlasmaResult;

                    float footerH = ImGui::GetTextLineHeightWithSpacing() + 4.0f;
                    ImVec2 avail = ImGui::GetContentRegionAvail();
                    float h = std::max(120.0f, avail.y - footerH);
                    ImVec2 p0 = ImGui::GetCursorScreenPos();
                    renderScalar2DHeatmapPanel(ImGui::GetWindowDrawList(), p0, ImVec2(avail.x, h),
                                               r.electronDensityFieldM3, r.nx, r.ny,
                                               "2D Chamber Electron Density n_e(r,z) [m^-3]", "ne (m^-3)");
                    ImGui::Dummy(ImVec2(avail.x, h));

                    ImGui::TextWrapped("Plasma Reactor: Peak n_e=%.2e m^-3 | T_e=%.2f eV | Sheath=%.2f mm | Etch=%.1f nm/min (Unif %.1f%%)",
                                       r.peakElectronDensityM3, r.avgElectronTempEv, r.sheathThicknessMm,
                                       r.meanEtchRateNmMin, r.waferUniformityPct);
                }
                ImGui::EndTabItem();
            }

            // ================================================================
            // TAB 13 (OPTION A-4): RIGID & FLEXIBLE MULTIBODY DYNAMICS (MODULE 15)
            // ================================================================
            if (ImGui::BeginTabItem("Multibody Dynamics")) {
                static float scrubFrac = 1.0f;
                float t1Deg = static_cast<float>(workspace.multibodySettings.targetAngle1Deg);
                ImGui::SetNextItemWidth(115.0f);
                if (ImGui::SliderFloat("Target J1", &t1Deg, -90.0f, 90.0f, "%.0f deg")) {
                    workspace.multibodySettings.targetAngle1Deg = t1Deg;
                }
                float t2Deg = static_cast<float>(workspace.multibodySettings.targetAngle2Deg);
                SmartSameLine(155.0f);
                ImGui::SetNextItemWidth(115.0f);
                if (ImGui::SliderFloat("Target J2", &t2Deg, -120.0f, 120.0f, "%.0f deg")) {
                    workspace.multibodySettings.targetAngle2Deg = t2Deg;
                }
                float eiVal = static_cast<float>(workspace.multibodySettings.flexuralRigidityEI);
                SmartSameLine(155.0f);
                ImGui::SetNextItemWidth(110.0f);
                if (ImGui::SliderFloat("Stiff EI", &eiVal, 2.0f, 80.0f, "%.1f Nm2")) {
                    workspace.multibodySettings.flexuralRigidityEI = eiVal;
                }
                SmartSameLine(155.0f);
                ImGui::SetNextItemWidth(110.0f);
                ImGui::SliderFloat("Playback", &scrubFrac, 0.0f, 1.0f, "%.0f%%");

                workspace.updateMultibodyDynamics();
                const auto& r = workspace.latestMultibodyResult;

                float footerH = ImGui::GetTextLineHeightWithSpacing() + 4.0f;
                ImVec2 avail = ImGui::GetContentRegionAvail();
                float h = std::max(120.0f, avail.y - footerH);
                float leftW = avail.x * 0.45f;
                float rightW = avail.x - leftW - 6.0f;

                ImVec2 p0 = ImGui::GetCursorScreenPos();
                ImDrawList* dl = ImGui::GetWindowDrawList();
                dl->AddRectFilled(p0, ImVec2(p0.x + leftW, p0.y + h), IM_COL32(22, 26, 34, 255), 4.0f);
                dl->AddRect(p0, ImVec2(p0.x + leftW, p0.y + h), IM_COL32(70, 85, 105, 255), 4.0f);
                dl->AddText(ImVec2(p0.x + 10.0f, p0.y + 6.0f), IM_COL32(130, 220, 255, 255),
                            "2-DOF Articulated Rigid + Flexible Arm Pose");

                if (!r.timeSec.empty()) {
                    size_t idx = std::min(r.timeSec.size() - 1,
                                          static_cast<size_t>(scrubFrac * static_cast<float>(r.timeSec.size() - 1)));
                    float baseX = p0.x + leftW * 0.35f;
                    float baseY = p0.y + h * 0.58f;
                    float pxPerM = std::min(leftW, h) * 0.65f;

                    for (size_t k = 1; k <= idx; k += 2) {
                        ImVec2 a(baseX + static_cast<float>(r.tipTrajectoryXM[k - 1]) * pxPerM,
                                 baseY - static_cast<float>(r.tipTrajectoryYM[k - 1]) * pxPerM);
                        ImVec2 b(baseX + static_cast<float>(r.tipTrajectoryXM[k]) * pxPerM,
                                 baseY - static_cast<float>(r.tipTrajectoryYM[k]) * pxPerM);
                        dl->AddLine(a, b, IM_COL32(90, 175, 255, 130), 1.4f);
                    }

                    double th1 = r.joint1AngleDeg[idx] * (M_PI / 180.0);
                    double L1 = workspace.multibodySettings.link1LengthM;
                    ImVec2 j1(baseX, baseY);
                    ImVec2 j2(baseX + static_cast<float>(L1 * std::cos(th1)) * pxPerM,
                              baseY - static_cast<float>(L1 * std::sin(th1)) * pxPerM);
                    ImVec2 tip(baseX + static_cast<float>(r.tipTrajectoryXM[idx]) * pxPerM,
                               baseY - static_cast<float>(r.tipTrajectoryYM[idx]) * pxPerM);

                    dl->AddLine(j1, j2, IM_COL32(255, 195, 65, 255), 5.0f);
                    dl->AddLine(j2, tip, IM_COL32(55, 235, 165, 255), 3.2f);
                    dl->AddCircleFilled(j1, 6.0f, IM_COL32(220, 230, 245, 255));
                    dl->AddCircleFilled(j2, 5.0f, IM_COL32(255, 130, 75, 255));
                    dl->AddCircleFilled(tip, 4.5f, IM_COL32(80, 255, 180, 255));
                }

                ImVec2 p1(p0.x + leftW + 6.0f, p0.y);
                renderScalarLinePlotPanel(dl, p1, ImVec2(rightW, h),
                                          "Tip Deflection (mm, Green) & Torque (Nm, Amber)", "Time (s)",
                                          r.timeSec, r.tipElasticDeflectionMm, &r.motorTorqueNm, false);
                ImGui::Dummy(ImVec2(avail.x, h));

                ImGui::TextWrapped("Multibody RK4: J1=%.1f deg | J2=%.1f deg | Flex Mode f1=%.2f Hz | Peak Vib=%.2f mm | Peak Torque=%.2f Nm",
                                   r.finalJoint1Deg, r.finalJoint2Deg, r.firstFlexFreqHz, r.peakTipVibrationMm, r.peakMotorTorqueNm);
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
    }

    // ============================================================================
    // APPLICATION TERMINATION RECOVERY AND RESOURCE CLEANUP PROTOCOLS
    // ============================================================================
    glfwMakeContextCurrent(window);
    phong3dRenderer.cleanup();
    visualComponents.clear();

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

    ImGui_ImplOpenGL3_Shutdown();
    ImGui_ImplGlfw_Shutdown();

    ImGui::DestroyContext();
    ImGui::SetCurrentContext(nullptr);

    glfwDestroyWindow(window);
    window = nullptr;
    glfwTerminate();

    std::remove("tmp_gui_netlist.ckt");
    std::remove("freyalab_live_workspace.cir");
}

