// LayoutGeometry.cpp
#include "freyalab/LayoutGeometry.h"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>

namespace {

// ============================================================================
// INTERNAL GEOMETRY & S-EXPRESSION / BINARY HELPERS
// ============================================================================

struct SExprNode {
    std::string atom;
    std::vector<SExprNode> children;
    bool isAtom() const { return children.empty() && !atom.empty(); }
};

class SExprParser {
public:
    explicit SExprParser(const std::string& src) : text(src), pos(0) {}

    SExprNode parseRoot() {
        skipWhitespace();
        if (pos < text.size() && text[pos] == '(') {
            return parseList();
        }
        return SExprNode{};
    }

private:
    const std::string& text;
    size_t pos;

    void skipWhitespace() {
        while (pos < text.size() && std::isspace(static_cast<unsigned char>(text[pos]))) {
            ++pos;
        }
    }

    SExprNode parseList() {
        SExprNode node;
        if (pos < text.size() && text[pos] == '(') ++pos; // consume '('
        while (pos < text.size()) {
            skipWhitespace();
            if (pos >= text.size()) break;
            if (text[pos] == ')') {
                ++pos; // consume ')'
                break;
            }
            if (text[pos] == '(') {
                node.children.push_back(parseList());
            } else {
                node.children.push_back(parseAtom());
            }
        }
        return node;
    }

    SExprNode parseAtom() {
        SExprNode node;
        skipWhitespace();
        if (pos < text.size() && text[pos] == '"') {
            ++pos; // consume opening quote
            while (pos < text.size() && text[pos] != '"') {
                if (text[pos] == '\\' && pos + 1 < text.size()) {
                    ++pos;
                }
                node.atom.push_back(text[pos++]);
            }
            if (pos < text.size() && text[pos] == '"') ++pos;
        } else {
            while (pos < text.size() &&
                   !std::isspace(static_cast<unsigned char>(text[pos])) &&
                   text[pos] != '(' && text[pos] != ')') {
                node.atom.push_back(text[pos++]);
            }
        }
        return node;
    }
};

const SExprNode* findChild(const SExprNode& parent, const std::string& tag) {
    for (const auto& ch : parent.children) {
        if (!ch.children.empty() && ch.children[0].atom == tag) {
            return &ch;
        }
    }
    return nullptr;
}

double parseDoubleSafe(const std::string& s, double fallback = 0.0) {
    try {
        return std::stod(s);
    } catch (...) {
        return fallback;
    }
}

int mapLayerNameToId(const std::string& layerName) {
    if (layerName == "F.Cu" || layerName == "Top" || layerName == "M1") return 0;
    if (layerName == "B.Cu" || layerName == "Bottom" || layerName == "M2") return 1;
    if (layerName.find("In1") != std::string::npos) return 2;
    if (layerName.find("In2") != std::string::npos) return 3;
    return 0;
}

void updateDesignBounds(LayoutDesign& design, double x, double y, bool& firstPoint) {
    if (firstPoint) {
        design.boardMinXMm = design.boardMaxXMm = x;
        design.boardMinYMm = design.boardMaxYMm = y;
        firstPoint = false;
    } else {
        design.boardMinXMm = std::min(design.boardMinXMm, x);
        design.boardMaxXMm = std::max(design.boardMaxXMm, x);
        design.boardMinYMm = std::min(design.boardMinYMm, y);
        design.boardMaxYMm = std::max(design.boardMaxYMm, y);
    }
}

double pointToSegmentDistMm(double px, double py, double x1, double y1, double x2, double y2) {
    double dx = x2 - x1;
    double dy = y2 - y1;
    double lenSq = dx * dx + dy * dy;
    if (lenSq < 1e-12) return std::hypot(px - x1, py - y1);
    double t = ((px - x1) * dx + (py - y1) * dy) / lenSq;
    t = std::max(0.0, std::min(1.0, t));
    return std::hypot(px - (x1 + t * dx), py - (y1 + t * dy));
}

bool pointInPolygon(double px, double py, const std::vector<LayoutPoint2D>& poly) {
    if (poly.size() < 3) return false;
    bool inside = false;
    size_t j = poly.size() - 1;
    for (size_t i = 0; i < poly.size(); j = i++) {
        double xi = poly[i].xMm, yi = poly[i].yMm;
        double xj = poly[j].xMm, yj = poly[j].yMm;
        bool intersect = ((yi > py) != (yj > py)) &&
                         (px < (xj - xi) * (py - yi) / ((yj - yi) + 1e-18) + xi);
        if (intersect) inside = !inside;
    }
    return inside;
}

// Big-endian binary writers/readers for GDSII Stream format
void writeBe16(std::ofstream& out, uint16_t val) {
    uint8_t b[2] = { static_cast<uint8_t>((val >> 8) & 0xFF), static_cast<uint8_t>(val & 0xFF) };
    out.write(reinterpret_cast<const char*>(b), 2);
}

void writeBe32(std::ofstream& out, int32_t val) {
    uint32_t u = static_cast<uint32_t>(val);
    uint8_t b[4] = {
        static_cast<uint8_t>((u >> 24) & 0xFF),
        static_cast<uint8_t>((u >> 16) & 0xFF),
        static_cast<uint8_t>((u >> 8) & 0xFF),
        static_cast<uint8_t>(u & 0xFF)
    };
    out.write(reinterpret_cast<const char*>(b), 4);
}

uint16_t readBe16(const uint8_t* p) {
    return (static_cast<uint16_t>(p[0]) << 8) | static_cast<uint16_t>(p[1]);
}

int32_t readBe32(const uint8_t* p) {
    uint32_t u = (static_cast<uint32_t>(p[0]) << 24) |
                 (static_cast<uint32_t>(p[1]) << 16) |
                 (static_cast<uint32_t>(p[2]) << 8)  |
                 static_cast<uint32_t>(p[3]);
    return static_cast<int32_t>(u);
}

} // namespace

// ============================================================================
// 1. KICAD PCB (.kicad_pcb) IMPORTER & EXPORTER
// ============================================================================

bool LayoutGeometryEngine::importKiCadPcb(const std::string& filepath, LayoutDesign& outDesign) {
    std::ifstream in(filepath);
    if (!in.is_open()) return false;

    std::stringstream buffer;
    buffer << in.rdbuf();
    SExprParser parser(buffer.str());
    SExprNode root = parser.parseRoot();
    if (root.children.empty() || root.children[0].atom != "kicad_pcb") return false;

    outDesign = LayoutDesign{};
    outDesign.designName = filepath;
    bool firstBound = true;
    bool hasEdgeCuts = false;

    std::map<int, std::string> netIdToName;

    for (const auto& item : root.children) {
        if (item.children.empty()) continue;
        const std::string& tag = item.children[0].atom;

        // Parse net table: (net 1 "GND")
        if (tag == "net" && item.children.size() >= 3) {
            int nid = static_cast<int>(parseDoubleSafe(item.children[1].atom));
            netIdToName[nid] = item.children[2].atom;
        }
        // Parse copper track segments: (segment (start x y) (end x y) (width w) (layer "F.Cu") (net 1))
        else if (tag == "segment") {
            LayoutTrace tr;
            if (const auto* st = findChild(item, "start"); st && st->children.size() >= 3) {
                tr.start.xMm = parseDoubleSafe(st->children[1].atom);
                tr.start.yMm = parseDoubleSafe(st->children[2].atom);
            }
            if (const auto* en = findChild(item, "end"); en && en->children.size() >= 3) {
                tr.end.xMm = parseDoubleSafe(en->children[1].atom);
                tr.end.yMm = parseDoubleSafe(en->children[2].atom);
            }
            if (const auto* wd = findChild(item, "width"); wd && wd->children.size() >= 2) {
                tr.widthMm = parseDoubleSafe(wd->children[1].atom, 0.2);
            }
            if (const auto* ly = findChild(item, "layer"); ly && ly->children.size() >= 2) {
                tr.layerId = mapLayerNameToId(ly->children[1].atom);
            }
            if (const auto* nt = findChild(item, "net"); nt && nt->children.size() >= 2) {
                int nid = static_cast<int>(parseDoubleSafe(nt->children[1].atom));
                tr.netName = netIdToName.count(nid) ? netIdToName[nid] : ("Net_" + std::to_string(nid));
            }
            if (!hasEdgeCuts) {
                updateDesignBounds(outDesign, tr.start.xMm, tr.start.yMm, firstBound);
                updateDesignBounds(outDesign, tr.end.xMm, tr.end.yMm, firstBound);
            }
            outDesign.traces.push_back(std::move(tr));
        }
        // Parse vias: (via (at x y) (size d) (drill dr) (net 1))
        else if (tag == "via") {
            double vx = 0.0, vy = 0.0, size = 0.6, drill = 0.3;
            if (const auto* at = findChild(item, "at"); at && at->children.size() >= 3) {
                vx = parseDoubleSafe(at->children[1].atom);
                vy = parseDoubleSafe(at->children[2].atom);
            }
            if (const auto* sz = findChild(item, "size"); sz && sz->children.size() >= 2) {
                size = parseDoubleSafe(sz->children[1].atom, 0.6);
            }
            if (const auto* dr = findChild(item, "drill"); dr && dr->children.size() >= 2) {
                drill = parseDoubleSafe(dr->children[1].atom, 0.3);
            }
            LayoutPadOrPolygon viaPoly;
            viaPoly.isVia = true;
            viaPoly.drillDiameterMm = drill;
            viaPoly.layerId = 0;
            double r = 0.5 * size;
            for (int k = 0; k < 12; ++k) {
                double ang = (2.0 * 3.14159265358979323846 * k) / 12.0;
                viaPoly.vertices.push_back({ vx + r * std::cos(ang), vy + r * std::sin(ang) });
            }
            outDesign.polygons.push_back(std::move(viaPoly));
        }
        // Parse board outline lines on Edge.Cuts: (gr_line (start x1 y1) (end x2 y2) (layer "Edge.Cuts"))
        else if (tag == "gr_line" || tag == "gr_rect") {
            const auto* ly = findChild(item, "layer");
            if (ly && ly->children.size() >= 2 && ly->children[1].atom == "Edge.Cuts") {
                if (!hasEdgeCuts) {
                    hasEdgeCuts = true;
                    firstBound = true;
                }
                if (const auto* st = findChild(item, "start"); st && st->children.size() >= 3) {
                    updateDesignBounds(outDesign, parseDoubleSafe(st->children[1].atom),
                                       parseDoubleSafe(st->children[2].atom), firstBound);
                }
                if (const auto* en = findChild(item, "end"); en && en->children.size() >= 3) {
                    updateDesignBounds(outDesign, parseDoubleSafe(en->children[1].atom),
                                       parseDoubleSafe(en->children[2].atom), firstBound);
                }
            }
        }
        // Parse footprints & SMD/THT pads: (footprint "..." (at fx fy [rot]) (pad ...))
        else if (tag == "footprint" || tag == "module") {
            double fx = 0.0, fy = 0.0, frot = 0.0;
            if (const auto* at = findChild(item, "at"); at && at->children.size() >= 3) {
                fx = parseDoubleSafe(at->children[1].atom);
                fy = parseDoubleSafe(at->children[2].atom);
                if (at->children.size() >= 4) frot = parseDoubleSafe(at->children[3].atom);
            }
            double rad = frot * 3.14159265358979323846 / 180.0;
            double cosR = std::cos(rad), sinR = std::sin(rad);

            for (const auto& sub : item.children) {
                if (!sub.children.empty() && sub.children[0].atom == "pad") {
                    double px = 0.0, py = 0.0, sx = 0.8, sy = 0.8;
                    if (const auto* pat = findChild(sub, "at"); pat && pat->children.size() >= 3) {
                        px = parseDoubleSafe(pat->children[1].atom);
                        py = parseDoubleSafe(pat->children[2].atom);
                    }
                    if (const auto* psz = findChild(sub, "size"); psz && psz->children.size() >= 3) {
                        sx = parseDoubleSafe(psz->children[1].atom, 0.8);
                        sy = parseDoubleSafe(psz->children[2].atom, 0.8);
                    }
                    double wx = fx + px * cosR - py * sinR;
                    double wy = fy + px * sinR + py * cosR;
                    double hw = 0.5 * sx, hh = 0.5 * sy;

                    LayoutPadOrPolygon padPoly;
                    if (const auto* pnet = findChild(sub, "net"); pnet && pnet->children.size() >= 3) {
                        padPoly.netName = pnet->children[2].atom;
                    }
                    padPoly.vertices = {
                        { wx - hw, wy - hh },
                        { wx + hw, wy - hh },
                        { wx + hw, wy + hh },
                        { wx - hw, wy + hh }
                    };
                    if (!hasEdgeCuts) {
                        updateDesignBounds(outDesign, wx - hw, wy - hh, firstBound);
                        updateDesignBounds(outDesign, wx + hw, wy + hh, firstBound);
                    }
                    outDesign.polygons.push_back(std::move(padPoly));
                }
            }
        }
    }

    if (!hasEdgeCuts && !firstBound) {
        outDesign.boardMinXMm -= 1.0;
        outDesign.boardMinYMm -= 1.0;
        outDesign.boardMaxXMm += 1.0;
        outDesign.boardMaxYMm += 1.0;
    }
    return true;
}

bool LayoutGeometryEngine::exportKiCadPcb(const std::string& filepath, const LayoutDesign& design) {
    std::ofstream out(filepath);
    if (!out.is_open()) return false;

    out << std::fixed << std::setprecision(4);
    out << "(kicad_pcb (version 20221018) (generator freyalab_eda)\n";
    out << "  (general (thickness " << design.substrateThicknessMm << "))\n";
    out << "  (layers\n"
        << "    (0 \"F.Cu\" signal)\n"
        << "    (31 \"B.Cu\" signal)\n"
        << "    (44 \"Edge.Cuts\" user)\n"
        << "  )\n";

    std::map<std::string, int> netMap;
    netMap[""] = 0;
    int nextNetId = 1;
    for (const auto& tr : design.traces) {
        if (!tr.netName.empty() && !netMap.count(tr.netName)) netMap[tr.netName] = nextNetId++;
    }
    for (const auto& poly : design.polygons) {
        if (!poly.netName.empty() && !netMap.count(poly.netName)) netMap[poly.netName] = nextNetId++;
    }

    out << "  (net 0 \"\")\n";
    for (const auto& kv : netMap) {
        if (kv.second > 0) out << "  (net " << kv.second << " \"" << kv.first << "\")\n";
    }

    out << "  (gr_rect (start " << design.boardMinXMm << " " << design.boardMinYMm << ") "
        << "(end " << design.boardMaxXMm << " " << design.boardMaxYMm << ") "
        << "(layer \"Edge.Cuts\") (width 0.15))\n";

    for (const auto& tr : design.traces) {
        int nid = netMap.count(tr.netName) ? netMap[tr.netName] : 0;
        const char* layerStr = (tr.layerId == 1) ? "B.Cu" : "F.Cu";
        out << "  (segment (start " << tr.start.xMm << " " << tr.start.yMm << ") "
            << "(end " << tr.end.xMm << " " << tr.end.yMm << ") "
            << "(width " << tr.widthMm << ") (layer \"" << layerStr << "\") (net " << nid << "))\n";
    }

    for (const auto& poly : design.polygons) {
        if (poly.vertices.size() < 3) continue;
        int nid = netMap.count(poly.netName) ? netMap[poly.netName] : 0;
        const char* layerStr = (poly.layerId == 1) ? "B.Cu" : "F.Cu";
        out << "  (gr_poly (pts";
        for (const auto& pt : poly.vertices) {
            out << " (xy " << pt.xMm << " " << pt.yMm << ")";
        }
        out << ") (layer \"" << layerStr << "\") (width 0.05) (fill solid))\n";
        (void)nid;
    }

    out << ")\n";
    return true;
}

// ============================================================================
// 2. RS-274X GERBER (.gbr) IMPORTER & EXPORTER
// ============================================================================

bool LayoutGeometryEngine::importGerberRs274x(const std::string& filepath, int layerId, LayoutDesign& outDesign) {
    std::ifstream in(filepath);
    if (!in.is_open()) return false;

    outDesign.designName = filepath;
    int intDigits = 2, decDigits = 4;
    double unitScaleToMm = 1.0; // Default MM (%MOMM*%)
    std::map<int, double> apertureDiameterMm;
    int activeAperture = 10;
    apertureDiameterMm[10] = 0.2;

    double curX = 0.0, curY = 0.0;
    bool firstBound = (outDesign.traces.empty() && outDesign.polygons.empty());

    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        if (line.find("%MOIN*%") != std::string::npos) {
            unitScaleToMm = 25.4;
        } else if (line.find("%MOMM*%") != std::string::npos) {
            unitScaleToMm = 1.0;
        } else if (line.rfind("%FSLA", 0) == 0 && line.size() >= 11) {
            // Format specification e.g. %FSLAX24Y24*%
            intDigits = line[6] - '0';
            decDigits = line[7] - '0';
            (void)intDigits;
        } else if (line.rfind("%ADD", 0) == 0) {
            // Aperture definition e.g. %ADD10C,0.2500*%
            size_t pos = 4;
            int dCode = 0;
            while (pos < line.size() && std::isdigit(static_cast<unsigned char>(line[pos]))) {
                dCode = dCode * 10 + (line[pos++] - '0');
            }
            size_t comma = line.find(',', pos);
            if (comma != std::string::npos) {
                double dim = parseDoubleSafe(line.substr(comma + 1), 0.2) * unitScaleToMm;
                apertureDiameterMm[dCode] = std::max(0.05, dim);
            }
        } else if (line[0] == 'D' && line.size() >= 4 && line.find('*') != std::string::npos) {
            int dCode = static_cast<int>(parseDoubleSafe(line.substr(1), 10));
            if (dCode >= 10) activeAperture = dCode;
        } else if (line[0] == 'X' || line[0] == 'Y') {
            double divisor = std::pow(10.0, decDigits);
            double nextX = curX, nextY = curY;
            int dOp = 2; // Default D02 (move)

            size_t xPos = line.find('X');
            size_t yPos = line.find('Y');
            size_t dPos = line.find('D');

            if (xPos != std::string::npos) {
                size_t endX = (yPos != std::string::npos) ? yPos : ((dPos != std::string::npos) ? dPos : line.size());
                nextX = (parseDoubleSafe(line.substr(xPos + 1, endX - xPos - 1)) / divisor) * unitScaleToMm;
            }
            if (yPos != std::string::npos) {
                size_t endY = (dPos != std::string::npos) ? dPos : line.size();
                nextY = (parseDoubleSafe(line.substr(yPos + 1, endY - yPos - 1)) / divisor) * unitScaleToMm;
            }
            if (dPos != std::string::npos) {
                dOp = static_cast<int>(parseDoubleSafe(line.substr(dPos + 1), 2));
            }

            double apWidth = apertureDiameterMm.count(activeAperture) ? apertureDiameterMm[activeAperture] : 0.2;

            if (dOp == 1) {
                LayoutTrace tr;
                tr.layerId = layerId;
                tr.widthMm = apWidth;
                tr.start = { curX, curY };
                tr.end = { nextX, nextY };
                outDesign.traces.push_back(tr);
                updateDesignBounds(outDesign, curX, curY, firstBound);
                updateDesignBounds(outDesign, nextX, nextY, firstBound);
            } else if (dOp == 3) {
                double hw = 0.5 * apWidth;
                LayoutPadOrPolygon pad;
                pad.layerId = layerId;
                pad.vertices = {
                    { nextX - hw, nextY - hw },
                    { nextX + hw, nextY - hw },
                    { nextX + hw, nextY + hw },
                    { nextX - hw, nextY + hw }
                };
                outDesign.polygons.push_back(std::move(pad));
                updateDesignBounds(outDesign, nextX - hw, nextY - hw, firstBound);
                updateDesignBounds(outDesign, nextX + hw, nextY + hw, firstBound);
            }

            curX = nextX;
            curY = nextY;
        }
    }
    return true;
}

bool LayoutGeometryEngine::exportGerberRs274x(const std::string& filepath, const LayoutDesign& design, int layerId) {
    std::ofstream out(filepath);
    if (!out.is_open()) return false;

    out << "G04 FreyaLab RS-274X Gerber Export*\n";
    out << "%FSLAX34Y34*%\n";
    out << "%MOMM*%\n";
    out << "%ADD10C,0.2000*%\n";
    out << "%ADD11R,1.0000X0.8000*%\n";
    out << "%LPD*%\n";
    out << "D10*\n";

    auto toCoord = [](double mm) -> long long {
        return static_cast<long long>(std::llround(mm * 10000.0));
    };

    for (const auto& tr : design.traces) {
        if (tr.layerId != layerId) continue;
        out << "X" << toCoord(tr.start.xMm) << "Y" << toCoord(tr.start.yMm) << "D02*\n";
        out << "X" << toCoord(tr.end.xMm)   << "Y" << toCoord(tr.end.yMm)   << "D01*\n";
    }

    out << "D11*\n";
    for (const auto& poly : design.polygons) {
        if (poly.layerId != layerId || poly.vertices.empty()) continue;
        double cx = 0.0, cy = 0.0;
        for (const auto& pt : poly.vertices) { cx += pt.xMm; cy += pt.yMm; }
        cx /= poly.vertices.size();
        cy /= poly.vertices.size();
        out << "X" << toCoord(cx) << "Y" << toCoord(cy) << "D03*\n";
    }

    out << "M02*\n";
    return true;
}

// ============================================================================
// 3. GDSII STREAM (.gds) BINARY IMPORTER & EXPORTER
// ============================================================================

bool LayoutGeometryEngine::importGdsii(const std::string& filepath, LayoutDesign& outDesign) {
    std::ifstream in(filepath, std::ios::binary);
    if (!in.is_open()) return false;

    std::vector<uint8_t> bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    if (bytes.size() < 8) return false;

    outDesign = LayoutDesign{};
    outDesign.designName = filepath;
    bool firstBound = true;
    double dbUnitToMm = 1e-6; // Standard 1 nm database unit = 1e-6 mm

    size_t offset = 0;
    bool inBoundary = false;
    bool inPath = false;
    int currentLayer = 0;
    double currentWidthMm = 0.002;
    std::vector<LayoutPoint2D> currentPts;

    while (offset + 4 <= bytes.size()) {
        uint16_t recLen = readBe16(&bytes[offset]);
        uint16_t recType = readBe16(&bytes[offset + 2]);
        if (recLen < 4 || offset + recLen > bytes.size()) break;

        const uint8_t* payload = &bytes[offset + 4];
        size_t payloadLen = recLen - 4;

        switch (recType) {
            case 0x0800: // BOUNDARY
                inBoundary = true;
                inPath = false;
                currentPts.clear();
                break;
            case 0x0900: // PATH
                inPath = true;
                inBoundary = false;
                currentPts.clear();
                break;
            case 0x0D02: // LAYER (int16)
                if (payloadLen >= 2) currentLayer = readBe16(payload);
                break;
            case 0x0F03: // WIDTH (int32)
                if (payloadLen >= 4) currentWidthMm = std::abs(readBe32(payload)) * dbUnitToMm;
                break;
            case 0x1003: // XY coordinates (pairs of int32)
                for (size_t i = 0; i + 8 <= payloadLen; i += 8) {
                    double xMm = readBe32(payload + i) * dbUnitToMm;
                    double yMm = readBe32(payload + i + 4) * dbUnitToMm;
                    currentPts.push_back({ xMm, yMm });
                    updateDesignBounds(outDesign, xMm, yMm, firstBound);
                }
                break;
            case 0x1100: // ENDEL
                if (inBoundary && currentPts.size() >= 3) {
                    LayoutPadOrPolygon poly;
                    poly.layerId = currentLayer;
                    poly.vertices = currentPts;
                    outDesign.polygons.push_back(std::move(poly));
                } else if (inPath && currentPts.size() >= 2) {
                    for (size_t i = 0; i + 1 < currentPts.size(); ++i) {
                        LayoutTrace tr;
                        tr.layerId = currentLayer;
                        tr.widthMm = std::max(0.0005, currentWidthMm);
                        tr.start = currentPts[i];
                        tr.end = currentPts[i + 1];
                        outDesign.traces.push_back(tr);
                    }
                }
                inBoundary = inPath = false;
                currentPts.clear();
                break;
            default:
                break;
        }
        offset += recLen;
    }
    return true;
}

bool LayoutGeometryEngine::exportGdsii(const std::string& filepath, const LayoutDesign& design) {
    std::ofstream out(filepath, std::ios::binary);
    if (!out.is_open()) return false;

    double mmToDbUnit = 1e6; // 1 mm = 1,000,000 nm database units

    writeBe16(out, 6); writeBe16(out, 0x0002); writeBe16(out, 600);
    writeBe16(out, 28); writeBe16(out, 0x0102);
    for (int i = 0; i < 12; ++i) writeBe16(out, 2026);

    std::string libName = "FREYALAB_LIB";
    writeBe16(out, static_cast<uint16_t>(4 + libName.size()));
    writeBe16(out, 0x0206);
    out.write(libName.data(), libName.size());

    writeBe16(out, 20); writeBe16(out, 0x0305);
    const uint8_t unitsPayload[16] = {
        0x3E, 0x41, 0x89, 0x37, 0x4B, 0xC6, 0xA7, 0xF0,
        0x39, 0x44, 0xB8, 0x2F, 0xA0, 0x9B, 0x5A, 0x54
    };
    out.write(reinterpret_cast<const char*>(unitsPayload), 16);

    writeBe16(out, 28); writeBe16(out, 0x0502);
    for (int i = 0; i < 12; ++i) writeBe16(out, 2026);

    std::string strName = "TOP_CELL";
    writeBe16(out, static_cast<uint16_t>(4 + strName.size()));
    writeBe16(out, 0x0606);
    out.write(strName.data(), strName.size());

    for (const auto& poly : design.polygons) {
        if (poly.vertices.size() < 3) continue;
        writeBe16(out, 4); writeBe16(out, 0x0800); // BOUNDARY
        writeBe16(out, 6); writeBe16(out, 0x0D02); writeBe16(out, static_cast<uint16_t>(poly.layerId));
        writeBe16(out, 6); writeBe16(out, 0x0E02); writeBe16(out, 0);

        size_t nPts = poly.vertices.size() + 1;
        writeBe16(out, static_cast<uint16_t>(4 + nPts * 8));
        writeBe16(out, 0x1003); // XY
        for (const auto& pt : poly.vertices) {
            writeBe32(out, static_cast<int32_t>(std::llround(pt.xMm * mmToDbUnit)));
            writeBe32(out, static_cast<int32_t>(std::llround(pt.yMm * mmToDbUnit)));
        }
        writeBe32(out, static_cast<int32_t>(std::llround(poly.vertices[0].xMm * mmToDbUnit)));
        writeBe32(out, static_cast<int32_t>(std::llround(poly.vertices[0].yMm * mmToDbUnit)));

        writeBe16(out, 4); writeBe16(out, 0x1100); // ENDEL
    }

    for (const auto& tr : design.traces) {
        writeBe16(out, 4); writeBe16(out, 0x0900); // PATH
        writeBe16(out, 6); writeBe16(out, 0x0D02); writeBe16(out, static_cast<uint16_t>(tr.layerId));
        writeBe16(out, 6); writeBe16(out, 0x0E02); writeBe16(out, 0);
        writeBe16(out, 8); writeBe16(out, 0x0F03);
        writeBe32(out, static_cast<int32_t>(std::llround(tr.widthMm * mmToDbUnit)));

        writeBe16(out, 20); writeBe16(out, 0x1003); // XY (2 points)
        writeBe32(out, static_cast<int32_t>(std::llround(tr.start.xMm * mmToDbUnit)));
        writeBe32(out, static_cast<int32_t>(std::llround(tr.start.yMm * mmToDbUnit)));
        writeBe32(out, static_cast<int32_t>(std::llround(tr.end.xMm * mmToDbUnit)));
        writeBe32(out, static_cast<int32_t>(std::llround(tr.end.yMm * mmToDbUnit)));

        writeBe16(out, 4); writeBe16(out, 0x1100); // ENDEL
    }

    writeBe16(out, 4); writeBe16(out, 0x0700); // ENDSTR
    writeBe16(out, 4); writeBe16(out, 0x0400); // ENDLIB
    return true;
}

// ============================================================================
// 4. PHYSICS GRID COPPER/METAL RASTERIZER
// ============================================================================

std::vector<double> LayoutGeometryEngine::rasterizeCopperMask(
    const LayoutDesign& design, int nx, int ny, int layerId)
{
    std::vector<double> mask(nx * ny, 0.0);
    if (nx < 2 || ny < 2) return mask;

    double minX = design.boardMinXMm;
    double minY = design.boardMinYMm;
    double spanX = design.getWidthMm();
    double spanY = design.getHeightMm();

    for (int iy = 0; iy < ny; ++iy) {
        double yMm = minY + (static_cast<double>(iy) / (ny - 1)) * spanY;
        for (int ix = 0; ix < nx; ++ix) {
            double xMm = minX + (static_cast<double>(ix) / (nx - 1)) * spanX;
            int idx = iy * nx + ix;

            for (const auto& tr : design.traces) {
                if (tr.layerId != layerId) continue;
                double halfW = std::max(0.5 * tr.widthMm, 0.5 * (spanX / nx));
                if (pointToSegmentDistMm(xMm, yMm, tr.start.xMm, tr.start.yMm, tr.end.xMm, tr.end.yMm) <= halfW) {
                    mask[idx] = 1.0;
                    break;
                }
            }

            if (mask[idx] < 0.5) {
                for (const auto& poly : design.polygons) {
                    if (poly.layerId != layerId && !poly.isVia) continue;
                    if (pointInPolygon(xMm, yMm, poly.vertices)) {
                        mask[idx] = poly.isVia ? 2.0 : 1.0;
                        break;
                    }
                }
            }
        }
    }

    return mask;
}
