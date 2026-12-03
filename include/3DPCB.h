#pragma once

#include <map>
#include <string>
#include <vector>
#include <GLFW/glfw3.h>
#include "VisualizationPointer.h" // Defines VisualComponent

namespace freyalab {

class Pcb3DViewer {
public:
    static void openOrFocus(const std::map<std::string, VisualComponent>& visualComponents,
                            const std::vector<double>& dcNodeVoltages = {});
    static void markDirty();
    static void updateAndRender(GLFWwindow* mainWindow,
                                const std::map<std::string, VisualComponent>& visualComponents,
                                const std::vector<double>& dcNodeVoltages = {});
    static void shutdown(GLFWwindow* mainWindow);
};

} // namespace freyalab

