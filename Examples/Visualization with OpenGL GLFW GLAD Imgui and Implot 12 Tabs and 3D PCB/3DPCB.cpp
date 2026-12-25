#include <freyalab/glad/glad.h>
#include "freyalab/3DPCB.h"
#include <array>
#include <vector>
#include <cmath>
#include <algorithm>
#include <cctype>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

namespace freyalab {

namespace {

struct Vertex3D {
    float x, y, z;
    float nx, ny, nz;
    float r, g, b;
    float emissive; // 0.0 = standard diffuse/specular, >0.0 = self-illuminated LED glow
};

struct Pcb3DState {
    GLFWwindow* window = nullptr;
    GLuint shaderProgram = 0;
    GLuint vao = 0;
    GLuint vbo = 0;
    GLsizei vertexCount = 0;

    // Camera orbit, pan target & zoom
    float yawDeg = -35.0f;
    float pitchDeg = 38.0f;
    float distance = 11.5f;
    float targetX = 0.0f;
    float targetZ = 0.0f;

    bool isOrbitDragging = false;
    bool isPanDragging = false;
    bool autoRotate = false;
    bool spaceWasPressed = false;
    double lastMouseX = 0.0;
    double lastMouseY = 0.0;
    double lastFrameTime = 0.0;

    bool needsMeshRebuild = true;
    std::vector<double> cachedVoltages;
};


Pcb3DState g_state;

const char* kVertexShader = R"(
    #version 330 core
    layout (location = 0) in vec3 aPos;
    layout (location = 1) in vec3 aNormal;
    layout (location = 2) in vec3 aColor;
    layout (location = 3) in float aEmissive;
    out vec3 vNormal;
    out vec3 vFragPos;
    out vec3 vColor;
    out float vEmissive;
    uniform mat4 uMVP;
    void main() {
        gl_Position = uMVP * vec4(aPos, 1.0);
        vFragPos = aPos;
        vNormal = aNormal;
        vColor = aColor;
        vEmissive = aEmissive;
    }
)";

const char* kFragmentShader = R"(
    #version 330 core
    in vec3 vNormal;
    in vec3 vFragPos;
    in vec3 vColor;
    in float vEmissive;

    out vec4 FragColor;
    void main() {
        vec3 norm = normalize(vNormal);
        vec3 lightDir1 = normalize(vec3(0.45, 0.85, 0.55));
        vec3 lightDir2 = normalize(vec3(-0.60, 0.40, -0.50));
        float diff1 = max(dot(norm, lightDir1), 0.0);
        float diff2 = max(dot(norm, lightDir2), 0.0) * 0.35;

        vec3 viewDir = normalize(vec3(0.0, 8.0, 8.0) - vFragPos);
        vec3 halfDir = normalize(lightDir1 + viewDir);
        float spec = pow(max(dot(norm, halfDir), 0.0), 24.0) * 0.28;

        vec3 baseLit = vColor * (0.28 + diff1 * 0.72 + diff2) + vec3(spec);
        vec3 glowLit = vColor * (1.25 * vEmissive) + vec3(0.18 * vEmissive);
        FragColor = vec4(baseLit + glowLit, 1.0);
    }
)";


struct PinPos2D { float x, y; };

std::vector<PinPos2D> computePinPositions(const VisualComponent& vc, float blockW = 120.0f, float blockH = 60.0f) {
    float cx = vc.posX + blockW * 0.5f;
    float cy = vc.posY + blockH * 0.5f;
    float rad = vc.rotationAngle * static_cast<float>(M_PI) / 180.0f;
    float cosA = std::cos(rad), sinA = std::sin(rad);

    auto toWorld = [&](float lx, float ly) -> PinPos2D {
        return { cx + (lx * cosA - ly * sinA), cy + (lx * sinA + ly * cosA) };
    };

    if (vc.typeStr == "AND" || vc.typeStr == "NAND" || vc.typeStr == "OR" ||
        vc.typeStr == "NOR" || vc.typeStr == "XOR" || vc.typeStr == "XNOR") {
        // SPICE order: Pin 0 = Out Y (60, 0), Pin 1 = In A (-60, -12), Pin 2 = In B (-60, 12)
        return { toWorld(60.0f, 0.0f), toWorld(-60.0f, -12.0f), toWorld(-60.0f, 12.0f) };
    }
    if (vc.typeStr == "NOT") {
        // SPICE order: Pin 0 = Out Y (60, 0), Pin 1 = In A (-60, 0)
        return { toWorld(60.0f, 0.0f), toWorld(-60.0f, 0.0f) };
    }
    if (vc.typeStr == "MOSFET" || vc.typeStr == "FinFET" ||
        vc.typeStr == "GAAFET" || vc.typeStr == "RibbonFET" ||
        vc.typeStr == "MoS2"   || vc.typeStr == "CNTFET" ||
        vc.typeStr == "NCFET"  || vc.typeStr == "FeFET" || vc.typeStr == "BJT") {
        return { toWorld(25.0f, -24.0f), toWorld(-60.0f, 0.0f), toWorld(25.0f, 24.0f) };
    }
    if (vc.typeStr == "TransmissionLine" || vc.typeStr == "Switch" ||
        vc.typeStr == "Transformer"      || vc.typeStr == "Touchstone" ||
        vc.typeStr == "EOM") {
        return { toWorld(-60.0f, -12.0f), toWorld(-60.0f, 12.0f), toWorld(60.0f, -12.0f), toWorld(60.0f, 12.0f) };
    }
    if (vc.typeStr == "Photodiode") {
        return { toWorld(25.0f, -24.0f), toWorld(25.0f, 24.0f), toWorld(-60.0f, 0.0f) };
    }
    return { toWorld(-60.0f, 0.0f), toWorld(60.0f, 0.0f) };
}

void appendBox3D(std::vector<Vertex3D>& out,
                 float cx, float cy, float cz,
                 float sx, float sy, float sz,
                 float r, float g, float b,
                 float rotYRad = 0.0f,
                 float emissive = 0.0f) // <-- Added parameter
{
    float hx = sx * 0.5f, hy = sy * 0.5f, hz = sz * 0.5f;
    float c = std::cos(rotYRad), s = std::sin(rotYRad);

    auto xf = [&](float lx, float ly, float lz) -> std::array<float, 3> {
        return { cx + (lx * c + lz * s), cy + ly, cz + (-lx * s + lz * c) };
    };
    auto xfn = [&](float nx, float ny, float nz) -> std::array<float, 3> {
        return { nx * c + nz * s, ny, -nx * s + nz * c };
    };

    struct Face { float n[3]; float p[4][3]; };
    Face faces[6] = {
        { { 0,  1,  0}, { {-hx, hy,-hz}, {-hx, hy, hz}, { hx, hy, hz}, { hx, hy,-hz} } },
        { { 0, -1,  0}, { {-hx,-hy, hz}, {-hx,-hy,-hz}, { hx,-hy,-hz}, { hx,-hy, hz} } },
        { { 0,  0,  1}, { {-hx,-hy, hz}, { hx,-hy, hz}, { hx, hy, hz}, {-hx, hy, hz} } },
        { { 0,  0, -1}, { { hx,-hy,-hz}, {-hx,-hy,-hz}, {-hx, hy,-hz}, { hx, hy,-hz} } },
        { { 1,  0,  0}, { { hx,-hy, hz}, { hx,-hy,-hz}, { hx, hy,-hz}, { hx, hy, hz} } },
        { {-1,  0,  0}, { {-hx,-hy,-hz}, {-hx,-hy, hz}, {-hx, hy, hz}, {-hx, hy,-hz} } }
    };

    const int idx[6] = { 0, 1, 2, 0, 2, 3 };
    for (const auto& f : faces) {
        auto wn = xfn(f.n[0], f.n[1], f.n[2]);
        for (int k : idx) {
            auto wp = xf(f.p[k][0], f.p[k][1], f.p[k][2]);
            out.push_back({ wp[0], wp[1], wp[2], wn[0], wn[1], wn[2], r, g, b, emissive }); // <-- Added emissive
        }
    }
}

void appendCylinder3D(std::vector<Vertex3D>& out,
                      float cx, float cy, float cz,
                      float radius, float height,
                      float r, float g, float b,
                      int segs = 20, bool horizontalX = false, float rotYRad = 0.0f,
                      float emissive = 0.0f) // <-- Added parameter
{
    float hh = height * 0.5f;
    float c = std::cos(rotYRad), s = std::sin(rotYRad);

    auto xf = [&](float lx, float ly, float lz) -> std::array<float, 3> {
        if (horizontalX) { float tx = ly, ty = lx; lx = tx; ly = ty; }
        return { cx + (lx * c + lz * s), cy + ly, cz + (-lx * s + lz * c) };
    };
    auto xfn = [&](float nx, float ny, float nz) -> std::array<float, 3> {
        if (horizontalX) { float tx = ny, ty = nx; nx = tx; ny = ty; }
        return { nx * c + nz * s, ny, -nx * s + nz * c };
    };

    for (int i = 0; i < segs; ++i) {
        float a1 = (2.0f * static_cast<float>(M_PI) * i) / segs;
        float a2 = (2.0f * static_cast<float>(M_PI) * (i + 1)) / segs;
        float x1 = radius * std::cos(a1), z1 = radius * std::sin(a1);
        float x2 = radius * std::cos(a2), z2 = radius * std::sin(a2);

        auto p1b = xf(x1, -hh, z1), p2b = xf(x2, -hh, z2);
        auto p2t = xf(x2,  hh, z2), p1t = xf(x1,  hh, z1);
        auto n1  = xfn(std::cos(a1), 0.0f, std::sin(a1));
        auto n2  = xfn(std::cos(a2), 0.0f, std::sin(a2));

        out.push_back({ p1b[0], p1b[1], p1b[2], n1[0], n1[1], n1[2], r, g, b, emissive }); // <-- Added emissive
        out.push_back({ p2b[0], p2b[1], p2b[2], n2[0], n2[1], n2[2], r, g, b, emissive });
        out.push_back({ p2t[0], p2t[1], p2t[2], n2[0], n2[1], n2[2], r, g, b, emissive });
        out.push_back({ p1b[0], p1b[1], p1b[2], n1[0], n1[1], n1[2], r, g, b, emissive });
        out.push_back({ p2t[0], p2t[1], p2t[2], n2[0], n2[1], n2[2], r, g, b, emissive });
        out.push_back({ p1t[0], p1t[1], p1t[2], n1[0], n1[1], n1[2], r, g, b, emissive });

        auto cTop = xf(0.0f, hh, 0.0f), nTop = xfn(0.0f, 1.0f, 0.0f);
        out.push_back({ cTop[0], cTop[1], cTop[2], nTop[0], nTop[1], nTop[2], r, g, b, emissive });
        out.push_back({ p1t[0],  p1t[1],  p1t[2],  nTop[0], nTop[1], nTop[2], r, g, b, emissive });
        out.push_back({ p2t[0],  p2t[1],  p2t[2],  nTop[0], nTop[1], nTop[2], r, g, b, emissive });

    }
}

void appendDomeLed3D(std::vector<Vertex3D>& out,
                    float cx, float cz,
                    float baseR, float baseG, float baseB,
                    float intensity01)
{
    float radius = 0.14f;
    float cylHeight = 0.18f;
    float glow = std::max(0.0f, std::min(1.0f, intensity01));
    float r = baseR * (0.28f + 0.72f * glow);
    float g = baseG * (0.28f + 0.72f * glow);
    float b = baseB * (0.28f + 0.72f * glow);

    // Metallic rim base ring
    appendCylinder3D(out, cx, 0.015f, cz, radius * 1.15f, 0.03f, 0.78f, 0.80f, 0.84f, 18, false, 0.0f, 0.0f);
    // Tinted epoxy cylinder body
    appendCylinder3D(out, cx, 0.03f + cylHeight * 0.5f, cz, radius, cylHeight, r, g, b, 18, false, 0.0f, glow);

    // Smooth-shaded hemisphere dome top
    const int rings = 6;
    const int segs = 18;
    float domeBaseY = 0.03f + cylHeight;
    for (int ring = 0; ring < rings; ++ring) {
        float phi1 = (0.5f * static_cast<float>(M_PI) * ring) / rings;
        float phi2 = (0.5f * static_cast<float>(M_PI) * (ring + 1)) / rings;
        float y1 = domeBaseY + radius * std::sin(phi1);
        float y2 = domeBaseY + radius * std::sin(phi2);
        float r1 = radius * std::cos(phi1);
        float r2 = radius * std::cos(phi2);

        for (int s = 0; s < segs; ++s) {
            float t1 = (2.0f * static_cast<float>(M_PI) * s) / segs;
            float t2 = (2.0f * static_cast<float>(M_PI) * (s + 1)) / segs;

            float x11 = cx + r1 * std::cos(t1), z11 = cz + r1 * std::sin(t1);
            float x12 = cx + r1 * std::cos(t2), z12 = cz + r1 * std::sin(t2);
            float x22 = cx + r2 * std::cos(t2), z22 = cz + r2 * std::sin(t2);
            float x21 = cx + r2 * std::cos(t1), z21 = cz + r2 * std::sin(t1);

            float nx11 = std::cos(phi1) * std::cos(t1), ny11 = std::sin(phi1), nz11 = std::cos(phi1) * std::sin(t1);
            float nx12 = std::cos(phi1) * std::cos(t2), ny12 = std::sin(phi1), nz12 = std::cos(phi1) * std::sin(t2);
            float nx22 = std::cos(phi2) * std::cos(t2), ny22 = std::sin(phi2), nz22 = std::cos(phi2) * std::sin(t2);
            float nx21 = std::cos(phi2) * std::cos(t1), ny21 = std::sin(phi2), nz21 = std::cos(phi2) * std::sin(t1);

            out.push_back({ x11, y1, z11, nx11, ny11, nz11, r, g, b, glow });
            out.push_back({ x12, y1, z12, nx12, ny12, nz12, r, g, b, glow });
            out.push_back({ x22, y2, z22, nx22, ny22, nz22, r, g, b, glow });
            out.push_back({ x11, y1, z11, nx11, ny11, nz11, r, g, b, glow });
            out.push_back({ x22, y2, z22, nx22, ny22, nz22, r, g, b, glow });
            out.push_back({ x21, y2, z21, nx21, ny21, nz21, r, g, b, glow });
        }
    }
}

void appendSilkscreenSegment3D(std::vector<Vertex3D>& out,
                                float x1, float z1, float x2, float z2,
                                float strokeWidth, float yHeight,
                                float r, float g, float b)
{
    float dx = x2 - x1;
    float dz = z2 - z1;
    float len = std::sqrt(dx * dx + dz * dz);
    if (len < 1e-5f) return;

    float cx = (x1 + x2) * 0.5f;
    float cz = (z1 + z2) * 0.5f;
    float angleY = -std::atan2(dz, dx);
    appendBox3D(out, cx, yHeight, cz, len + strokeWidth * 0.4f, 0.005f, strokeWidth, r, g, b, angleY, 0.0f);
}

void appendSilkscreenText3D(std::vector<Vertex3D>& out,
                             const std::string& text,
                             float startX, float startZ,
                             float charHeight = 0.14f,
                             float rotYRad = 0.0f,
                             float r = 0.94f, float g = 0.96f, float b = 0.95f)
{
    if (text.empty()) return;

    const float charW = charHeight * 0.58f;
    const float spacing = charHeight * 0.24f;
    const float strokeW = std::max(0.014f, charHeight * 0.13f);
    const float yPos = 0.0045f;

    float c = std::cos(rotYRad);
    float s = std::sin(rotYRad);

    struct Seg { float x1, z1, x2, z2; };
    auto getGlyph = [](char ch) -> std::vector<Seg> {
        switch (std::toupper(static_cast<unsigned char>(ch))) {
            case '0': return { {0,0,1,0}, {1,0,1,1}, {1,1,0,1}, {0,1,0,0}, {0,1,1,0} };
            case '1': return { {0.2f,0.2f,0.5f,0}, {0.5f,0,0.5f,1}, {0.2f,1,0.8f,1} };
            case '2': return { {0,0,1,0}, {1,0,1,0.5f}, {1,0.5f,0,0.5f}, {0,0.5f,0,1}, {0,1,1,1} };
            case '3': return { {0,0,1,0}, {1,0,1,1}, {0.2f,0.5f,1,0.5f}, {0,1,1,1} };
            case '4': return { {0,0,0,0.5f}, {0,0.5f,1,0.5f}, {1,0,1,1} };
            case '5': return { {1,0,0,0}, {0,0,0,0.5f}, {0,0.5f,1,0.5f}, {1,0.5f,1,1}, {1,1,0,1} };
            case '6': return { {1,0,0,0}, {0,0,0,1}, {0,1,1,1}, {1,1,1,0.5f}, {1,0.5f,0,0.5f} };
            case '7': return { {0,0,1,0}, {1,0,0.4f,1} };
            case '8': return { {0,0,1,0}, {1,0,1,1}, {1,1,0,1}, {0,1,0,0}, {0,0.5f,1,0.5f} };
            case '9': return { {1,0.5f,0,0.5f}, {0,0.5f,0,0}, {0,0,1,0}, {1,0,1,1}, {1,1,0,1} };
            case 'A': return { {0,1,0.5f,0}, {0.5f,0,1,1}, {0.2f,0.6f,0.8f,0.6f} };
            case 'B': return { {0,0,0,1}, {0,0,0.8f,0}, {0.8f,0,0.8f,0.5f}, {0,0.5f,0.9f,0.5f}, {0.9f,0.5f,0.9f,1}, {0.9f,1,0,1} };
            case 'C': return { {1,0,0,0}, {0,0,0,1}, {0,1,1,1} };
            case 'D': return { {0,0,0,1}, {0,0,0.7f,0}, {0.7f,0,1,0.3f}, {1,0.3f,1,0.7f}, {1,0.7f,0.7f,1}, {0.7f,1,0,1} };
            case 'E': return { {1,0,0,0}, {0,0,0,1}, {0,1,1,1}, {0,0.5f,0.8f,0.5f} };
            case 'F': return { {1,0,0,0}, {0,0,0,1}, {0,0.5f,0.8f,0.5f} };
            case 'G': return { {1,0,0,0}, {0,0,0,1}, {0,1,1,1}, {1,1,1,0.5f}, {1,0.5f,0.5f,0.5f} };
            case 'H': return { {0,0,0,1}, {1,0,1,1}, {0,0.5f,1,0.5f} };
            case 'I': return { {0.2f,0,0.8f,0}, {0.5f,0,0.5f,1}, {0.2f,1,0.8f,1} };
            case 'J': return { {0.8f,0,0.8f,1}, {0.8f,1,0.2f,1}, {0.2f,1,0,0.7f} };
            case 'K': return { {0,0,0,1}, {1,0,0,0.5f}, {0,0.5f,1,1} };
            case 'L': return { {0,0,0,1}, {0,1,1,1} };
            case 'M': return { {0,1,0,0}, {0,0,0.5f,0.5f}, {0.5f,0.5f,1,0}, {1,0,1,1} };
            case 'N': return { {0,1,0,0}, {0,0,1,1}, {1,1,1,0} };
            case 'O': return { {0,0,1,0}, {1,0,1,1}, {1,1,0,1}, {0,1,0,0} };
            case 'P': return { {0,1,0,0}, {0,0,1,0}, {1,0,1,0.5f}, {1,0.5f,0,0.5f} };
            case 'Q': return { {0,0,1,0}, {1,0,1,0.85f}, {1,0.85f,0.85f,1}, {0.85f,1,0,1}, {0,1,0,0}, {0.6f,0.6f,1,1} };
            case 'R': return { {0,1,0,0}, {0,0,1,0}, {1,0,1,0.5f}, {1,0.5f,0,0.5f}, {0.4f,0.5f,1,1} };
            case 'S': return { {1,0,0,0}, {0,0,0,0.5f}, {0,0.5f,1,0.5f}, {1,0.5f,1,1}, {1,1,0,1} };
            case 'T': return { {0,0,1,0}, {0.5f,0,0.5f,1} };
            case 'U': return { {0,0,0,1}, {0,1,1,1}, {1,1,1,0} };
            case 'V': return { {0,0,0.5f,1}, {0.5f,1,1,0} };
            case 'W': return { {0,0,0.25f,1}, {0.25f,1,0.5f,0.5f}, {0.5f,0.5f,0.75f,1}, {0.75f,1,1,0} };
            case 'X': return { {0,0,1,1}, {1,0,0,1} };
            case 'Y': return { {0,0,0.5f,0.5f}, {1,0,0.5f,0.5f}, {0.5f,0.5f,0.5f,1} };
            case 'Z': return { {0,0,1,0}, {1,0,0,1}, {0,1,1,1} };
            case '+': return { {0.1f,0.5f,0.9f,0.5f}, {0.5f,0.1f,0.5f,0.9f} };
            case '-': return { {0.1f,0.5f,0.9f,0.5f} };
            case '_': return { {0,1,1,1} };
            case ':': return { {0.45f,0.25f,0.55f,0.25f}, {0.45f,0.75f,0.55f,0.75f} };
            default:  return {};
        }
    };

    float cursorX = 0.0f;
    for (char ch : text) {
        auto segs = getGlyph(ch);
        for (const auto& seg : segs) {
            float lx1 = cursorX + seg.x1 * charW;
            float lz1 = seg.z1 * charHeight;
            float lx2 = cursorX + seg.x2 * charW;
            float lz2 = seg.z2 * charHeight;

            float wx1 = startX + (lx1 * c + lz1 * s);
            float wz1 = startZ + (-lx1 * s + lz1 * c);
            float wx2 = startX + (lx2 * c + lz2 * s);
            float wz2 = startZ + (-lx2 * s + lz2 * c);

            appendSilkscreenSegment3D(out, wx1, wz1, wx2, wz2, strokeW, yPos, r, g, b);
        }
        cursorX += charW + spacing;
    }
}

void rebuildMesh(const std::map<std::string, VisualComponent>& visualComponents,
                 const std::vector<double>& dcNodeVoltages)
{
    std::vector<Vertex3D> verts;
    const float scale = 0.012f;
    const float blockW = 120.0f, blockH = 60.0f;

    float minX = -100.0f, maxX = 500.0f, minZ = -80.0f, maxZ = 340.0f;
    if (!visualComponents.empty()) {
        minX = 1e9f; maxX = -1e9f; minZ = 1e9f; maxZ = -1e9f;
        for (const auto& kv : visualComponents) {
            minX = std::min(minX, kv.second.posX - 60.0f);
            maxX = std::max(maxX, kv.second.posX + blockW + 60.0f);
            minZ = std::min(minZ, kv.second.posY - 80.0f);
            maxZ = std::max(maxZ, kv.second.posY + blockH + 55.0f);
        }
    }

    float centerX = (minX + maxX) * 0.5f;
    float centerZ = (minZ + maxZ) * 0.5f;
    float boardW = std::max(5.2f, (maxX - minX) * scale);
    float boardD = std::max(4.0f, (maxZ - minZ) * scale);
    float boardThick = 0.16f;

    // 1. FR-4 Green Solder Mask Substrate & Gold Corner Mounting Pads
    appendBox3D(verts, 0.0f, -boardThick * 0.5f, 0.0f, boardW, boardThick, boardD, 0.11f, 0.36f, 0.18f);

    float padOffX = boardW * 0.5f - 0.32f;
    float padOffZ = boardD * 0.5f - 0.32f;
    for (int sx : {-1, 1}) {
        for (int sz : {-1, 1}) {
            appendCylinder3D(verts, sx * padOffX, 0.008f, sz * padOffZ, 0.20f, 0.02f, 0.88f, 0.72f, 0.22f, 20);
            appendCylinder3D(verts, sx * padOffX, 0.012f, sz * padOffZ, 0.09f, 0.025f, 0.14f, 0.15f, 0.18f, 16);
        }
    }

    // 1B. Live Voltage-Driven 3D Status LEDs + Silkscreen Labels along top edge
    float ledRowZ = -boardD * 0.5f + 0.42f;
    float ledStartX = -boardW * 0.5f + 0.95f;
    bool hasPower = !visualComponents.empty();
    appendDomeLed3D(verts, ledStartX, ledRowZ, 0.15f, 0.95f, 0.30f, hasPower ? 0.95f : 0.0f);
    appendSilkscreenText3D(verts, "PWR", ledStartX - 0.14f, ledRowZ + 0.22f, 0.11f, 0.0f);

    size_t maxNodeLeds = std::min<size_t>(dcNodeVoltages.size(), 8);
    for (size_t i = 0; i < maxNodeLeds; ++i) {
        float lx = ledStartX + (i + 1) * 0.48f;
        if (lx > boardW * 0.5f - 1.95f) break;
        double vAbs = std::abs(dcNodeVoltages[i]);
        float intensity = static_cast<float>(std::min(1.0, vAbs / 3.3));
        appendDomeLed3D(verts, lx, ledRowZ, 0.96f, 0.14f, 0.14f, intensity);
        appendSilkscreenText3D(verts, "N" + std::to_string(i + 1), lx - 0.10f, ledRowZ + 0.22f, 0.11f, 0.0f);
    }

    // Board Silkscreen Title Banner
    appendSilkscreenText3D(verts, "FREYALAB PCB", boardW * 0.5f - 1.85f, -boardD * 0.5f + 0.36f, 0.13f, 0.0f);

    // 2. 3D Component Packages + Silkscreen Reference Designators (R1, C1, Q1, etc.)
    for (const auto& kv : visualComponents) {
        const auto& vc = kv.second;
        float wx = ((vc.posX + blockW * 0.5f) - centerX) * scale;
        float wz = ((vc.posY + blockH * 0.5f) - centerZ) * scale;
        float rotRad = -vc.rotationAngle * static_cast<float>(M_PI) / 180.0f;
        float c = std::cos(rotRad), s = std::sin(rotRad);

        float labelLocalZ = (vc.typeStr == "MOSFET"     || vc.typeStr == "FinFET" ||
                             vc.typeStr == "GAAFET"     || vc.typeStr == "RibbonFET" ||
                             vc.typeStr == "MoS2"       || vc.typeStr == "CNTFET" ||
                             vc.typeStr == "NCFET"      || vc.typeStr == "FeFET" ||
                             vc.typeStr == "BJT"        || vc.typeStr == "Capacitor" ||
                             vc.typeStr == "Photodiode" || vc.typeStr == "Transformer")
                            ? 0.36f : 0.27f;

        float labelWorldX = wx - 0.18f * c + labelLocalZ * s;
        float labelWorldZ = wz + 0.18f * s + labelLocalZ * c;
        appendSilkscreenText3D(verts, vc.name, labelWorldX, labelWorldZ, 0.14f, rotRad);

        for (const auto& p : computePinPositions(vc, blockW, blockH)) {
            appendCylinder3D(verts, (p.x - centerX) * scale, 0.008f, (p.y - centerZ) * scale,
                             0.075f, 0.02f, 0.88f, 0.72f, 0.22f, 14);
        }

        if (vc.typeStr == "Resistor") {
            appendCylinder3D(verts, wx, 0.16f, wz, 0.03f, 1.35f, 0.78f, 0.80f, 0.83f, 10, true, rotRad);
            appendCylinder3D(verts, wx, 0.18f, wz, 0.11f, 0.58f, 0.82f, 0.71f, 0.52f, 16, true, rotRad);
            appendCylinder3D(verts, wx, 0.183f, wz, 0.114f, 0.07f, 0.75f, 0.15f, 0.15f, 16, true, rotRad);
        } else if (vc.typeStr == "Capacitor") {
            appendCylinder3D(verts, wx, 0.34f, wz, 0.24f, 0.66f, 0.14f, 0.42f, 0.86f, 22, false, rotRad);
            appendCylinder3D(verts, wx, 0.675f, wz, 0.21f, 0.02f, 0.82f, 0.84f, 0.88f, 22, false, rotRad);

            // Silkscreen '+' (left/pin 0) and '-' (right/pin 1) polarity markers
            appendSilkscreenText3D(verts, "+", wx + (-0.42f * c - 0.16f * s), wz + (0.42f * s - 0.16f * c), 0.11f, rotRad);
            appendSilkscreenText3D(verts, "-", wx + ( 0.36f * c - 0.16f * s), wz + (-0.36f * s - 0.16f * c), 0.11f, rotRad);
        } else if (vc.typeStr == "Inductor") {
            appendCylinder3D(verts, wx, 0.22f, wz, 0.20f, 0.42f, 0.22f, 0.24f, 0.27f, 20, false, rotRad);
            appendCylinder3D(verts, wx, 0.22f, wz, 0.215f, 0.24f, 0.80f, 0.45f, 0.18f, 20, false, rotRad);
        } else if (vc.typeStr == "Diode") {
            appendCylinder3D(verts, wx, 0.15f, wz, 0.03f, 1.30f, 0.78f, 0.80f, 0.83f, 10, true, rotRad);
            appendCylinder3D(verts, wx, 0.17f, wz, 0.10f, 0.52f, 0.15f, 0.15f, 0.17f, 16, true, rotRad);
            appendBox3D(verts, wx + 0.14f * c, 0.17f, wz - 0.14f * s,
                        0.08f, 0.21f, 0.21f, 0.85f, 0.85f, 0.88f, rotRad);

            // Silkscreen '+' (Anode) and '-' / 'K' (Cathode bar side)
            appendSilkscreenText3D(verts, "+", wx + (-0.44f * c - 0.16f * s), wz + (0.44f * s - 0.16f * c), 0.11f, rotRad);
            appendSilkscreenText3D(verts, "K", wx + ( 0.36f * c - 0.16f * s), wz + (-0.36f * s - 0.16f * c), 0.11f, rotRad);
        } else if (vc.typeStr == "MOSFET" || vc.typeStr == "FinFET" ||
                   vc.typeStr == "GAAFET" || vc.typeStr == "RibbonFET" || vc.typeStr == "BJT") {
            appendBox3D(verts, wx, 0.34f, wz, 0.46f, 0.56f, 0.18f, 0.14f, 0.15f, 0.17f, rotRad);
            appendBox3D(verts, wx - 0.04f * s, 0.68f, wz - 0.04f * c,
                        0.46f, 0.32f, 0.06f, 0.82f, 0.85f, 0.88f, rotRad);
            for (float lx : {-0.14f, 0.0f, 0.14f}) {
                appendBox3D(verts, wx + lx * c, 0.06f, wz - lx * s,
                            0.035f, 0.14f, 0.035f, 0.85f, 0.75f, 0.30f, rotRad);
            }

            // Silkscreen terminal labels matching schematic pins: Gate/Base (-X), Drain/Collector (+X,-Z), Source/Emitter (+X,+Z)
            const char* termG = (vc.typeStr == "BJT") ? "B" : "G";
            const char* termD = (vc.typeStr == "BJT") ? "C" : "D";
            const char* termS = (vc.typeStr == "BJT") ? "E" : "S";
            appendSilkscreenText3D(verts, termG, wx + (-0.54f * c - 0.14f * s), wz + (0.54f * s - 0.14f * c), 0.10f, rotRad);
            appendSilkscreenText3D(verts, termD, wx + ( 0.34f * c - 0.34f * s), wz + (-0.34f * s - 0.34f * c), 0.10f, rotRad);
            appendSilkscreenText3D(verts, termS, wx + ( 0.34f * c + 0.16f * s), wz + (-0.34f * s + 0.16f * c), 0.10f, rotRad);
        } else if (vc.typeStr == "MoS2") {
            // 2D MoS2 Monolayer FET: Dark sapphire substrate + glowing cyan-gold 2D sheet & gate bridge
            appendBox3D(verts, wx, 0.08f, wz, 0.62f, 0.14f, 0.46f, 0.12f, 0.18f, 0.26f, rotRad);
            appendBox3D(verts, wx, 0.165f, wz, 0.56f, 0.025f, 0.34f, 0.15f, 0.85f, 0.78f, rotRad, 0.28f);
            appendBox3D(verts, wx, 0.205f, wz, 0.14f, 0.055f, 0.42f, 0.92f, 0.74f, 0.22f, rotRad);
            appendBox3D(verts, wx + 0.30f * c - (-0.28f) * s, 0.05f, wz - 0.30f * s + (-0.28f) * c, 0.12f, 0.10f, 0.06f, 0.82f, 0.84f, 0.88f, rotRad);
            appendBox3D(verts, wx + (-0.72f) * c, 0.05f, wz - (-0.72f) * s, 0.14f, 0.10f, 0.06f, 0.82f, 0.84f, 0.88f, rotRad);
            appendBox3D(verts, wx + 0.30f * c - 0.28f * s, 0.05f, wz - 0.30f * s + 0.28f * c, 0.12f, 0.10f, 0.06f, 0.82f, 0.84f, 0.88f, rotRad);
            appendSilkscreenText3D(verts, "G", wx + (-0.54f * c - 0.14f * s), wz + (0.54f * s - 0.14f * c), 0.10f, rotRad);
            appendSilkscreenText3D(verts, "D", wx + ( 0.34f * c - 0.34f * s), wz + (-0.34f * s - 0.34f * c), 0.10f, rotRad);
            appendSilkscreenText3D(verts, "S", wx + ( 0.34f * c + 0.16f * s), wz + (-0.34f * s + 0.16f * c), 0.10f, rotRad);
        } else if (vc.typeStr == "CNTFET") {
            // 1D Carbon Nanotube FET: Source/Drain gold blocks bridged by 3 parallel carbon nanotubes + high-k gate
            appendBox3D(verts, wx, 0.06f, wz, 0.64f, 0.10f, 0.48f, 0.16f, 0.17f, 0.20f, rotRad);
            appendBox3D(verts, wx - 0.24f * c, 0.16f, wz + 0.24f * s, 0.14f, 0.12f, 0.42f, 0.90f, 0.72f, 0.22f, rotRad);
            appendBox3D(verts, wx + 0.24f * c, 0.16f, wz - 0.24f * s, 0.14f, 0.12f, 0.42f, 0.90f, 0.72f, 0.22f, rotRad);
            for (float zOff : { -0.13f, 0.0f, 0.13f }) {
                appendCylinder3D(verts, wx + zOff * s, 0.17f, wz + zOff * c,
                                 0.028f, 0.44f, 0.22f, 0.26f, 0.32f, 14, true, rotRad);
            }
            appendBox3D(verts, wx, 0.21f, wz, 0.16f, 0.12f, 0.46f, 0.25f, 0.65f, 0.95f, rotRad, 0.18f);
            appendSilkscreenText3D(verts, "G", wx + (-0.54f * c - 0.14f * s), wz + (0.54f * s - 0.14f * c), 0.10f, rotRad);
            appendSilkscreenText3D(verts, "D", wx + ( 0.34f * c - 0.34f * s), wz + (-0.34f * s - 0.34f * c), 0.10f, rotRad);
            appendSilkscreenText3D(verts, "S", wx + ( 0.34f * c + 0.16f * s), wz + (-0.34f * s + 0.16f * c), 0.10f, rotRad);
        } else if (vc.typeStr == "NCFET") {
            // Steep-Slope Negative-Capacitance FET: Baseline FET + violet HZO negative-capacitance stack
            appendBox3D(verts, wx, 0.09f, wz, 0.60f, 0.16f, 0.46f, 0.18f, 0.19f, 0.23f, rotRad);
            appendBox3D(verts, wx, 0.21f, wz, 0.36f, 0.08f, 0.32f, 0.62f, 0.28f, 0.95f, rotRad, 0.35f);
            appendBox3D(verts, wx, 0.265f, wz, 0.30f, 0.035f, 0.26f, 0.88f, 0.72f, 0.24f, rotRad);
            appendSilkscreenText3D(verts, "G", wx + (-0.54f * c - 0.14f * s), wz + (0.54f * s - 0.14f * c), 0.10f, rotRad);
            appendSilkscreenText3D(verts, "D", wx + ( 0.34f * c - 0.34f * s), wz + (-0.34f * s - 0.34f * c), 0.10f, rotRad);
            appendSilkscreenText3D(verts, "S", wx + ( 0.34f * c + 0.16f * s), wz + (-0.34f * s + 0.16f * c), 0.10f, rotRad);
        } else if (vc.typeStr == "FeFET") {
            // Non-Volatile Ferroelectric FET: Package + glowing magenta HZO memory layer + gold dipole bar
            appendBox3D(verts, wx, 0.09f, wz, 0.62f, 0.16f, 0.48f, 0.17f, 0.18f, 0.22f, rotRad);
            appendBox3D(verts, wx, 0.21f, wz, 0.40f, 0.09f, 0.34f, 0.94f, 0.22f, 0.62f, rotRad, 0.42f);
            appendBox3D(verts, wx, 0.27f, wz, 0.22f, 0.04f, 0.22f, 0.95f, 0.78f, 0.25f, rotRad);
            appendSilkscreenText3D(verts, "G", wx + (-0.54f * c - 0.14f * s), wz + (0.54f * s - 0.14f * c), 0.10f, rotRad);
            appendSilkscreenText3D(verts, "D", wx + ( 0.34f * c - 0.34f * s), wz + (-0.34f * s - 0.34f * c), 0.10f, rotRad);
            appendSilkscreenText3D(verts, "S", wx + ( 0.34f * c + 0.16f * s), wz + (-0.34f * s + 0.16f * c), 0.10f, rotRad);
        } else if (vc.typeStr == "Memristor") {
            // HP TiO2 Memristor SMD Crossbar Package: Silver end-caps + stepped gold/TiO2 memristive core
            appendBox3D(verts, wx - 0.56f * c, 0.12f, wz + 0.56f * s, 0.24f, 0.22f, 0.32f, 0.84f, 0.86f, 0.90f, rotRad);
            appendBox3D(verts, wx + 0.56f * c, 0.12f, wz - 0.56f * s, 0.24f, 0.22f, 0.32f, 0.84f, 0.86f, 0.90f, rotRad);
            appendBox3D(verts, wx, 0.11f, wz, 0.90f, 0.20f, 0.30f, 0.20f, 0.22f, 0.28f, rotRad);
            appendBox3D(verts, wx - 0.36f * c, 0.215f, wz + 0.36f * s, 0.08f, 0.02f, 0.30f, 0.95f, 0.72f, 0.18f, rotRad);
            appendBox3D(verts, wx + 0.04f * c, 0.218f, wz - 0.04f * s, 0.62f, 0.025f, 0.12f, 0.98f, 0.62f, 0.12f, rotRad, 0.40f);
            appendSilkscreenText3D(verts, "+", wx + (-0.42f * c - 0.16f * s), wz + (0.42f * s - 0.16f * c), 0.11f, rotRad);
            appendSilkscreenText3D(verts, "-", wx + ( 0.36f * c - 0.16f * s), wz + (-0.36f * s - 0.16f * c), 0.11f, rotRad);
        } else if (vc.typeStr == "ReRAM") {
            // Oxide Filamentary ReRAM Cell: Metal end-caps + HfOx switching body + glowing copper filament
            appendBox3D(verts, wx - 0.56f * c, 0.12f, wz + 0.56f * s, 0.24f, 0.22f, 0.32f, 0.84f, 0.86f, 0.90f, rotRad);
            appendBox3D(verts, wx + 0.56f * c, 0.12f, wz - 0.56f * s, 0.24f, 0.22f, 0.32f, 0.84f, 0.86f, 0.90f, rotRad);
            appendBox3D(verts, wx, 0.11f, wz, 0.90f, 0.20f, 0.30f, 0.16f, 0.24f, 0.32f, rotRad);
            appendCylinder3D(verts, wx - 0.12f * c, 0.225f, wz + 0.12f * s, 0.045f, 0.52f, 0.96f, 0.42f, 0.18f, 16, true, rotRad, 0.55f);
            appendCylinder3D(verts, wx + 0.28f * c, 0.225f, wz - 0.28f * s, 0.045f, 0.18f, 0.85f, 0.55f, 0.25f, 16, true, rotRad, 0.20f);
            appendSilkscreenText3D(verts, "+", wx + (-0.42f * c - 0.16f * s), wz + (0.42f * s - 0.16f * c), 0.11f, rotRad);
            appendSilkscreenText3D(verts, "-", wx + ( 0.36f * c - 0.16f * s), wz + (-0.36f * s - 0.16f * c), 0.11f, rotRad);
        } else if (vc.typeStr == "MRAM") {
            // STT-MRAM Magnetic Tunnel Junction (MTJ): Horizontal leads + central vertical ferromagnetic pillar
            appendCylinder3D(verts, wx, 0.10f, wz, 0.028f, 1.38f, 0.82f, 0.84f, 0.88f, 12, true, rotRad);
            appendCylinder3D(verts, wx, 0.06f, wz, 0.22f, 0.08f, 0.86f, 0.52f, 0.24f, 22, false, rotRad);
            appendCylinder3D(verts, wx, 0.13f, wz, 0.18f, 0.06f, 0.24f, 0.46f, 0.88f, 22, false, rotRad);
            appendCylinder3D(verts, wx, 0.175f, wz, 0.185f, 0.028f, 0.30f, 0.95f, 0.88f, 22, false, rotRad, 0.48f);
            appendCylinder3D(verts, wx, 0.225f, wz, 0.18f, 0.065f, 0.92f, 0.26f, 0.34f, 22, false, rotRad, 0.25f);
            appendCylinder3D(verts, wx, 0.27f, wz, 0.15f, 0.03f, 0.92f, 0.74f, 0.22f, 22, false, rotRad);
            appendSilkscreenText3D(verts, "+", wx + (-0.42f * c - 0.16f * s), wz + (0.42f * s - 0.16f * c), 0.11f, rotRad);
            appendSilkscreenText3D(verts, "-", wx + ( 0.36f * c - 0.16f * s), wz + (-0.36f * s - 0.16f * c), 0.11f, rotRad);
        } else if (vc.typeStr == "V_Source") {
            appendBox3D(verts, wx, 0.20f, wz, 0.55f, 0.38f, 0.34f, 0.14f, 0.14f, 0.16f, rotRad);
            appendBox3D(verts, wx - 0.12f * c, 0.32f, wz + 0.12f * s,
                        0.05f, 0.42f, 0.05f, 0.90f, 0.74f, 0.22f, rotRad);
            appendBox3D(verts, wx + 0.12f * c, 0.32f, wz - 0.12f * s,
                        0.05f, 0.42f, 0.05f, 0.90f, 0.74f, 0.22f, rotRad);

            // Silkscreen '+' and '-' markers beside the 2-pin power header
            appendSilkscreenText3D(verts, "+", wx + (-0.44f * c - 0.16f * s), wz + (0.44f * s - 0.16f * c), 0.11f, rotRad);
            appendSilkscreenText3D(verts, "-", wx + ( 0.36f * c - 0.16f * s), wz + (-0.36f * s - 0.16f * c), 0.11f, rotRad);        
        } else if (vc.typeStr == "TransmissionLine") {
            appendBox3D(verts, wx, 0.18f, wz, 0.52f, 0.34f, 0.38f, 0.85f, 0.70f, 0.24f, rotRad);
            appendCylinder3D(verts, wx, 0.20f, wz, 0.14f, 0.85f, 0.88f, 0.73f, 0.26f, 18, true, rotRad);
        } else if (vc.typeStr == "I_Source") {
            // 2-Pin Current Source Shrouded Header (Blue-Teal Housing + Gold Pins + Current Direction Bar)
            appendBox3D(verts, wx, 0.20f, wz, 0.55f, 0.38f, 0.34f, 0.12f, 0.32f, 0.44f, rotRad);
            appendBox3D(verts, wx - 0.12f * c, 0.32f, wz + 0.12f * s,
                        0.05f, 0.42f, 0.05f, 0.90f, 0.74f, 0.22f, rotRad);
            appendBox3D(verts, wx + 0.12f * c, 0.32f, wz - 0.12f * s,
                        0.05f, 0.42f, 0.05f, 0.90f, 0.74f, 0.22f, rotRad);
            appendBox3D(verts, wx, 0.40f, wz, 0.34f, 0.03f, 0.08f, 0.25f, 0.90f, 1.0f, rotRad, 0.25f);
            appendSilkscreenText3D(verts, "I+", wx + (-0.46f * c - 0.16f * s), wz + (0.46f * s - 0.16f * c), 0.11f, rotRad);
            appendSilkscreenText3D(verts, "-",  wx + ( 0.36f * c - 0.16f * s), wz + (-0.36f * s - 0.16f * c), 0.11f, rotRad);
        } else if (vc.typeStr == "Switch") {
            // 4-Terminal Solid-State Relay / Analog Switch SOIC-4 Package + Copper Contact Bridge
            appendBox3D(verts, wx, 0.13f, wz, 0.72f, 0.22f, 0.44f, 0.16f, 0.17f, 0.20f, rotRad);
            for (float lx : { -0.44f, 0.44f }) {
                for (float lz : { -0.144f, 0.144f }) {
                    appendBox3D(verts, wx + (lx * c + lz * s), 0.05f, wz + (-lx * s + lz * c),
                                0.18f, 0.08f, 0.05f, 0.84f, 0.86f, 0.90f, rotRad);
                }
            }
            appendBox3D(verts, wx, 0.245f, wz - 0.09f * c, 0.46f, 0.02f, 0.07f, 1.0f, 0.65f, 0.20f, rotRad, 0.25f);
            appendBox3D(verts, wx, 0.245f, wz + 0.09f * c, 0.46f, 0.02f, 0.05f, 0.30f, 0.85f, 1.0f, rotRad);
        } else if (vc.typeStr == "Transformer") {
            // Toroidal / E-Core Magnetic Power Transformer (Ferrite Bobbin + Dual Copper Windings + 4 Pins)
            appendBox3D(verts, wx, 0.05f, wz, 0.82f, 0.08f, 0.52f, 0.15f, 0.16f, 0.18f, rotRad);
            appendBox3D(verts, wx, 0.26f, wz, 0.56f, 0.34f, 0.36f, 0.22f, 0.24f, 0.27f, rotRad);
            appendCylinder3D(verts, wx - 0.15f * c, 0.26f, wz + 0.15f * s, 0.16f, 0.26f, 0.86f, 0.48f, 0.18f, 20, false, rotRad);
            appendCylinder3D(verts, wx + 0.15f * c, 0.26f, wz - 0.15f * s, 0.16f, 0.26f, 0.94f, 0.64f, 0.22f, 20, false, rotRad);
            for (float lx : { -0.46f, 0.46f }) {
                for (float lz : { -0.144f, 0.144f }) {
                    appendBox3D(verts, wx + (lx * c + lz * s), 0.05f, wz + (-lx * s + lz * c),
                                0.20f, 0.06f, 0.05f, 0.88f, 0.72f, 0.22f, rotRad);
                }
            }
            appendSilkscreenText3D(verts, "P", wx + (-0.54f * c - 0.22f * s), wz + (0.54f * s - 0.22f * c), 0.10f, rotRad);
            appendSilkscreenText3D(verts, "S", wx + ( 0.46f * c - 0.22f * s), wz + (-0.46f * s - 0.22f * c), 0.10f, rotRad);
        } else if (vc.typeStr == "Crystal") {
            // HC-49S / SMD Quartz Crystal & FBAR Piezoelectric Resonator Can
            appendCylinder3D(verts, wx, 0.08f, wz, 0.028f, 1.38f, 0.82f, 0.84f, 0.88f, 12, true, rotRad);
            appendBox3D(verts, wx, 0.04f, wz, 0.74f, 0.05f, 0.34f, 0.72f, 0.75f, 0.80f, rotRad);
            appendBox3D(verts, wx, 0.19f, wz, 0.64f, 0.26f, 0.26f, 0.84f, 0.87f, 0.92f, rotRad);
            appendBox3D(verts, wx, 0.325f, wz, 0.44f, 0.015f, 0.10f, 0.30f, 0.90f, 0.95f, rotRad, 0.22f);
        } else if (vc.typeStr == "EOM") {
            // Silicon Photonics Mach-Zehnder Electro-Optic Modulator (SiPh Chip + Optical Fibers + RF Electrodes)
            appendBox3D(verts, wx, 0.08f, wz, 0.76f, 0.14f, 0.46f, 0.14f, 0.16f, 0.22f, rotRad);
            appendBox3D(verts, wx, 0.16f, wz + 0.08f * c, 0.68f, 0.025f, 0.04f, 0.20f, 0.95f, 1.0f, rotRad, 0.55f);
            appendBox3D(verts, wx, 0.16f, wz + 0.18f * c, 0.68f, 0.025f, 0.04f, 0.20f, 0.95f, 1.0f, rotRad, 0.55f);
            appendBox3D(verts, wx, 0.17f, wz - 0.12f * c, 0.58f, 0.04f, 0.10f, 0.92f, 0.74f, 0.22f, rotRad);
            appendCylinder3D(verts, wx - 0.52f * c + 0.144f * s, 0.12f, wz + 0.52f * s + 0.144f * c,
                             0.032f, 0.36f, 0.25f, 0.92f, 1.0f, 14, true, rotRad, 0.35f);
            appendCylinder3D(verts, wx + 0.52f * c + 0.144f * s, 0.12f, wz - 0.52f * s + 0.144f * c,
                             0.032f, 0.36f, 0.25f, 0.92f, 1.0f, 14, true, rotRad, 0.35f);
        } else if (vc.typeStr == "Photodiode") {
            // TO-Can High-Speed Photodiode with Optical Window Lens + 3 Leads
            appendCylinder3D(verts, wx, 0.14f, wz, 0.24f, 0.26f, 0.78f, 0.80f, 0.85f, 22, false, rotRad);
            appendCylinder3D(verts, wx, 0.285f, wz, 0.15f, 0.04f, 0.20f, 0.95f, 0.85f, 22, false, rotRad, 0.65f);
            appendCylinder3D(verts, wx - 0.46f * c, 0.14f, wz + 0.46f * s,
                             0.032f, 0.48f, 0.25f, 0.92f, 1.0f, 14, true, rotRad, 0.35f);
            appendBox3D(verts, wx + (0.30f * c - 0.288f * s), 0.06f, wz + (-0.30f * s - 0.288f * c),
                        0.05f, 0.12f, 0.05f, 0.90f, 0.74f, 0.22f, rotRad);
            appendBox3D(verts, wx + (0.30f * c + 0.288f * s), 0.06f, wz + (-0.30f * s + 0.288f * c),
                        0.05f, 0.12f, 0.05f, 0.90f, 0.74f, 0.22f, rotRad);
        } else if (vc.typeStr == "PlasmaSheath") {
            // Miniaturized RF Micro-Plasma Chamber / Discharge Cell (Electrodes + Violet Ionized Core)
            appendCylinder3D(verts, wx, 0.08f, wz, 0.03f, 1.38f, 0.82f, 0.84f, 0.88f, 12, true, rotRad);
            appendCylinder3D(verts, wx - 0.26f * c, 0.22f, wz + 0.26f * s, 0.24f, 0.08f, 0.76f, 0.78f, 0.84f, 20, true, rotRad);
            appendCylinder3D(verts, wx + 0.26f * c, 0.22f, wz - 0.26f * s, 0.24f, 0.08f, 0.76f, 0.78f, 0.84f, 20, true, rotRad);
            appendCylinder3D(verts, wx, 0.22f, wz, 0.19f, 0.42f, 0.85f, 0.28f, 1.0f, 20, true, rotRad, 0.75f);
        } else {
            appendBox3D(verts, wx, 0.12f, wz, 0.62f, 0.20f, 0.62f, 0.15f, 0.16f, 0.18f, rotRad);
            for (int p = -2; p <= 2; ++p) {
                float lx = p * 0.11f, lz = 0.35f;
                appendBox3D(verts, wx + (lx * c + lz * s), 0.05f, wz + (-lx * s + lz * c),
                            0.04f, 0.08f, 0.12f, 0.82f, 0.84f, 0.88f, rotRad);
                appendBox3D(verts, wx + (lx * c - lz * s), 0.05f, wz + (-lx * s - lz * c),
                            0.04f, 0.08f, 0.12f, 0.82f, 0.84f, 0.88f, rotRad);
            }
        }
    }

    // 3. Copper Manhattan Traces on Top Layer
    std::map<std::string, std::vector<PinPos2D>> netPinsMap;
    for (const auto& kv : visualComponents) {
        auto pins = computePinPositions(kv.second, blockW, blockH);
        for (size_t i = 0; i < kv.second.connectedNodes.size() && i < pins.size(); ++i) {
            const std::string& net = kv.second.connectedNodes[i];
            if (net == "0" || net == "GND" || net == "gnd") continue;
            netPinsMap[net].push_back(pins[i]);
        }
    }
    for (const auto& np : netPinsMap) {
        const auto& pts = np.second;
        for (size_t i = 0; i + 1 < pts.size(); ++i) {
            float x1 = (pts[i].x - centerX) * scale, z1 = (pts[i].y - centerZ) * scale;
            float x2 = (pts[i + 1].x - centerX) * scale, z2 = (pts[i + 1].y - centerZ) * scale;
            float mx = (x1 + x2) * 0.5f;
            appendBox3D(verts, (x1 + mx) * 0.5f, 0.006f, z1, std::abs(mx - x1) + 0.04f, 0.012f, 0.045f, 0.25f, 0.68f, 0.35f);
            appendBox3D(verts, mx, 0.006f, (z1 + z2) * 0.5f, 0.045f, 0.012f, std::abs(z2 - z1) + 0.04f, 0.25f, 0.68f, 0.35f);
            appendBox3D(verts, (mx + x2) * 0.5f, 0.006f, z2, std::abs(x2 - mx) + 0.04f, 0.012f, 0.045f, 0.25f, 0.68f, 0.35f);
        }
    }

    g_state.vertexCount = static_cast<GLsizei>(verts.size());
    glBindVertexArray(g_state.vao);
    glBindBuffer(GL_ARRAY_BUFFER, g_state.vbo);
    glBufferData(GL_ARRAY_BUFFER, verts.size() * sizeof(Vertex3D), verts.data(), GL_DYNAMIC_DRAW);
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, sizeof(Vertex3D), (void*)0);
    glEnableVertexAttribArray(0);
    glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, sizeof(Vertex3D), (void*)(3 * sizeof(float)));
    glEnableVertexAttribArray(1);
    glVertexAttribPointer(2, 3, GL_FLOAT, GL_FALSE, sizeof(Vertex3D), (void*)(6 * sizeof(float)));
    glEnableVertexAttribArray(2);
    glVertexAttribPointer(3, 1, GL_FLOAT, GL_FALSE, sizeof(Vertex3D), (void*)(9 * sizeof(float)));
    glEnableVertexAttribArray(3);
    glBindVertexArray(0);
}

void destroyGlResources() {
    if (g_state.vbo != 0) { glDeleteBuffers(1, &g_state.vbo); g_state.vbo = 0; }
    if (g_state.vao != 0) { glDeleteVertexArrays(1, &g_state.vao); g_state.vao = 0; }
    if (g_state.shaderProgram != 0) { glDeleteProgram(g_state.shaderProgram); g_state.shaderProgram = 0; }
}

} // namespace

void Pcb3DViewer::markDirty() {
    g_state.needsMeshRebuild = true;
}

void Pcb3DViewer::openOrFocus(const std::map<std::string, VisualComponent>& visualComponents,
                              const std::vector<double>& dcNodeVoltages) {
    if (g_state.window != nullptr) {
        glfwFocusWindow(g_state.window);
        g_state.needsMeshRebuild = true;
        return;
    }

    GLFWwindow* prevCtx = glfwGetCurrentContext();
    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);
    glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
    g_state.window = glfwCreateWindow(
        1024, 768,
        "FreyaLab 3D PCB Viewer | [1] Iso [2] Top [3] Front [4] Side | [WASD] Pan | [R] Reset | [Space] Spin",
        nullptr, nullptr);
    if (!g_state.window) return;

    glfwSetScrollCallback(g_state.window, [](GLFWwindow*, double, double yoffset) {
        g_state.distance = std::max(2.5f, std::min(35.0f, g_state.distance - static_cast<float>(yoffset) * 0.8f));
    });

    glfwSetKeyCallback(g_state.window, [](GLFWwindow*, int key, int, int action, int) {
        if (action != GLFW_PRESS) return;
        if (key == GLFW_KEY_1) { g_state.yawDeg = -35.0f; g_state.pitchDeg = 38.0f; g_state.distance = 11.5f; }
        if (key == GLFW_KEY_2) { g_state.yawDeg =   0.0f; g_state.pitchDeg = 89.0f; g_state.distance = 11.0f; }
        if (key == GLFW_KEY_3) { g_state.yawDeg =   0.0f; g_state.pitchDeg = 10.0f; g_state.distance = 10.5f; }
        if (key == GLFW_KEY_4) { g_state.yawDeg =  90.0f; g_state.pitchDeg = 15.0f; g_state.distance = 10.5f; }
        if (key == GLFW_KEY_R) {
            g_state.yawDeg = -35.0f; g_state.pitchDeg = 38.0f; g_state.distance = 11.5f;
            g_state.targetX = 0.0f; g_state.targetZ = 0.0f;
        }
        if (key == GLFW_KEY_SPACE) { g_state.autoRotate = !g_state.autoRotate; }
    });

    glfwMakeContextCurrent(g_state.window);
    GLuint vs = glCreateShader(GL_VERTEX_SHADER);
    glShaderSource(vs, 1, &kVertexShader, nullptr);
    glCompileShader(vs);
    GLuint fs = glCreateShader(GL_FRAGMENT_SHADER);
    glShaderSource(fs, 1, &kFragmentShader, nullptr);
    glCompileShader(fs);
    g_state.shaderProgram = glCreateProgram();
    glAttachShader(g_state.shaderProgram, vs);
    glAttachShader(g_state.shaderProgram, fs);
    glLinkProgram(g_state.shaderProgram);
    glDeleteShader(vs);
    glDeleteShader(fs);

    glGenVertexArrays(1, &g_state.vao);
    glGenBuffers(1, &g_state.vbo);
    g_state.cachedVoltages = dcNodeVoltages;
    g_state.lastFrameTime = glfwGetTime();
    rebuildMesh(visualComponents, dcNodeVoltages);
    g_state.needsMeshRebuild = false;

    if (prevCtx) glfwMakeContextCurrent(prevCtx);
}

void Pcb3DViewer::updateAndRender(GLFWwindow* mainWindow,
                                  const std::map<std::string, VisualComponent>& visualComponents,
                                  const std::vector<double>& dcNodeVoltages) {
    if (!g_state.window) return;

    if (glfwWindowShouldClose(g_state.window)) {
        shutdown(mainWindow);
        return;
    }

    glfwMakeContextCurrent(g_state.window);

    double now = glfwGetTime();
    float dt = static_cast<float>(std::min(0.1, now - g_state.lastFrameTime));
    g_state.lastFrameTime = now;

    double mx = 0.0, my = 0.0;
    glfwGetCursorPos(g_state.window, &mx, &my);
    float dx = static_cast<float>(mx - g_state.lastMouseX);
    float dy = static_cast<float>(my - g_state.lastMouseY);

    if (glfwGetMouseButton(g_state.window, GLFW_MOUSE_BUTTON_LEFT) == GLFW_PRESS) {
        if (g_state.isOrbitDragging) {
            g_state.yawDeg   += dx * 0.45f;
            g_state.pitchDeg  = std::max(5.0f, std::min(89.0f, g_state.pitchDeg + dy * 0.45f));
        }
        g_state.isOrbitDragging = true;
    } else {
        g_state.isOrbitDragging = false;
    }

    float yawRad = g_state.yawDeg * static_cast<float>(M_PI) / 180.0f;
    float rightX = std::cos(yawRad), rightZ = -std::sin(yawRad);
    float fwdX   = -std::sin(yawRad), fwdZ  = -std::cos(yawRad);

    if (glfwGetMouseButton(g_state.window, GLFW_MOUSE_BUTTON_RIGHT) == GLFW_PRESS) {
        if (g_state.isPanDragging) {
            float panScale = 0.0018f * g_state.distance;
            g_state.targetX -= (rightX * dx - fwdX * dy) * panScale;
            g_state.targetZ -= (rightZ * dx - fwdZ * dy) * panScale;
        }
        g_state.isPanDragging = true;
    } else {
        g_state.isPanDragging = false;
    }
    g_state.lastMouseX = mx;
    g_state.lastMouseY = my;

    float panSpeed = 5.5f * dt * (g_state.distance / 11.5f);
    if (glfwGetKey(g_state.window, GLFW_KEY_W) == GLFW_PRESS || glfwGetKey(g_state.window, GLFW_KEY_UP) == GLFW_PRESS) {
        g_state.targetX += fwdX * panSpeed; g_state.targetZ += fwdZ * panSpeed;
    }
    if (glfwGetKey(g_state.window, GLFW_KEY_S) == GLFW_PRESS || glfwGetKey(g_state.window, GLFW_KEY_DOWN) == GLFW_PRESS) {
        g_state.targetX -= fwdX * panSpeed; g_state.targetZ -= fwdZ * panSpeed;
    }
    if (glfwGetKey(g_state.window, GLFW_KEY_A) == GLFW_PRESS || glfwGetKey(g_state.window, GLFW_KEY_LEFT) == GLFW_PRESS) {
        g_state.targetX -= rightX * panSpeed; g_state.targetZ -= rightZ * panSpeed;
    }
    if (glfwGetKey(g_state.window, GLFW_KEY_D) == GLFW_PRESS || glfwGetKey(g_state.window, GLFW_KEY_RIGHT) == GLFW_PRESS) {
        g_state.targetX += rightX * panSpeed; g_state.targetZ += rightZ * panSpeed;
    }

    if (g_state.autoRotate && !g_state.isOrbitDragging) {
        g_state.yawDeg = std::fmod(g_state.yawDeg + 18.0f * dt, 360.0f);
    }

    if (g_state.needsMeshRebuild || g_state.cachedVoltages != dcNodeVoltages) {
        g_state.cachedVoltages = dcNodeVoltages;
        rebuildMesh(visualComponents, dcNodeVoltages);
        g_state.needsMeshRebuild = false;
    }

    int w = 1024, h = 768;
    glfwGetFramebufferSize(g_state.window, &w, &h);
    glViewport(0, 0, w, h);
    glEnable(GL_DEPTH_TEST);
    glClearColor(0.73f, 0.75f, 0.82f, 1.0f);
    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

    float aspect = (h > 0) ? static_cast<float>(w) / static_cast<float>(h) : 1.33f;
    float fovRad = 45.0f * static_cast<float>(M_PI) / 180.0f;
    float f = 1.0f / std::tan(fovRad * 0.5f);
    float zNear = 0.1f, zFar = 100.0f;

    float yaw = g_state.yawDeg * static_cast<float>(M_PI) / 180.0f;
    float pitch = g_state.pitchDeg * static_cast<float>(M_PI) / 180.0f;
    float offX = g_state.distance * std::cos(pitch) * std::sin(yaw);
    float offY = g_state.distance * std::sin(pitch);
    float offZ = g_state.distance * std::cos(pitch) * std::cos(yaw);

    float eyeX = g_state.targetX + offX;
    float eyeY = offY;
    float eyeZ = g_state.targetZ + offZ;

    float fx = -offX, fy = -offY, fz = -offZ;
    float flen = std::sqrt(fx*fx + fy*fy + fz*fz);
    fx /= flen; fy /= flen; fz /= flen;
    float rx = -fz, ry = 0.0f, rz = fx;
    float rlen = std::sqrt(rx*rx + rz*rz);
    rx /= rlen; rz /= rlen;
    float ux = ry*fz - rz*fy, uy = rz*fx - rx*fz, uz = rx*fy - ry*fx;

    float view[16] = {
        rx, ux, -fx, 0.0f,
        ry, uy, -fy, 0.0f,
        rz, uz, -fz, 0.0f,
        -(rx*eyeX + ry*eyeY + rz*eyeZ),
        -(ux*eyeX + uy*eyeY + uz*eyeZ),
         (fx*eyeX + fy*eyeY + fz*eyeZ), 1.0f
    };

    float proj[16] = {
        f / aspect, 0.0f, 0.0f, 0.0f,
        0.0f, f, 0.0f, 0.0f,
        0.0f, 0.0f, (zFar + zNear) / (zNear - zFar), -1.0f,
        0.0f, 0.0f, (2.0f * zFar * zNear) / (zNear - zFar), 0.0f
    };

    float mvp[16] = {0};
    for (int col = 0; col < 4; ++col) {
        for (int row = 0; row < 4; ++row) {
            for (int k = 0; k < 4; ++k) {
                mvp[col * 4 + row] += proj[k * 4 + row] * view[col * 4 + k];
            }
        }
    }

    glUseProgram(g_state.shaderProgram);
    glUniformMatrix4fv(glGetUniformLocation(g_state.shaderProgram, "uMVP"), 1, GL_FALSE, mvp);
    glBindVertexArray(g_state.vao);
    glDrawArrays(GL_TRIANGLES, 0, g_state.vertexCount);
    glBindVertexArray(0);

    glfwSwapBuffers(g_state.window);
    if (mainWindow) glfwMakeContextCurrent(mainWindow);
}

void Pcb3DViewer::shutdown(GLFWwindow* mainWindow) {
    if (!g_state.window) return;
    glfwMakeContextCurrent(g_state.window);
    destroyGlResources();
    glfwDestroyWindow(g_state.window);
    g_state = Pcb3DState{};
    if (mainWindow) glfwMakeContextCurrent(mainWindow);
}

} // namespace freyalab

