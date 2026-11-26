#pragma once

#include <string>
#include <vector>
#include <cstdint>

enum class LayoutFormat {
    KICAD_PCB,   // .kicad_pcb (S-expression PCB layout)
    GERBER_RS274X, // .gbr (RS-274X manufacturing layer)
    GDSII_STREAM // .gds (Binary VLSI IC layout)
};

struct LayoutPoint2D {
    double xMm = 0.0;
    double yMm = 0.0;
};

struct LayoutTrace {
    std::string netName;
    int layerId = 0;           // 0 = F.Cu / Metal1, 1 = B.Cu / Metal2, etc.
    double widthMm = 0.2;
    LayoutPoint2D start;
    LayoutPoint2D end;
};

struct LayoutPadOrPolygon {
    std::string netName;
    std::string componentRef;  // e.g., "U1", "R3", "ANT1"
    int layerId = 0;
    bool isVia = false;
    double drillDiameterMm = 0.0;
    std::vector<LayoutPoint2D> vertices; // Closed polygon boundary (mm)
};

struct LayoutDesign {
    std::string designName = "FreyaLab_Layout";
    double boardMinXMm = 0.0, boardMinYMm = 0.0;
    double boardMaxXMm = 20.0, boardMaxYMm = 16.0;
    double substrateThicknessMm = 0.254;
    double substrateEr = 2.2;

    std::vector<LayoutTrace> traces;
    std::vector<LayoutPadOrPolygon> polygons;

    double getWidthMm() const  { return std::max(0.1, boardMaxXMm - boardMinXMm); }
    double getHeightMm() const { return std::max(0.1, boardMaxYMm - boardMinYMm); }
};

class LayoutGeometryEngine {
public:
    // --- Importers ---
    static bool importKiCadPcb(const std::string& filepath, LayoutDesign& outDesign);
    static bool importGerberRs274x(const std::string& filepath, int layerId, LayoutDesign& outDesign);
    static bool importGdsii(const std::string& filepath, LayoutDesign& outDesign);

    // --- Exporters (Export schematic or imported layout to real EDA/Fab files) ---
    static bool exportKiCadPcb(const std::string& filepath, const LayoutDesign& design);
    static bool exportGerberRs274x(const std::string& filepath, const LayoutDesign& design, int layerId = 0);
    static bool exportGdsii(const std::string& filepath, const LayoutDesign& design);

    // --- Physics Grid Rasterizer (Feeds Tab 1 Thermal, Tab 2 EM, and Tab 3 CFD) ---
    // Generates an nx * ny conductor mask (1.0 = copper/metal, 0.0 = dielectric) from physical mm coordinates
    static std::vector<double> rasterizeCopperMask(const LayoutDesign& design, int nx, int ny, int layerId = 0);
};

