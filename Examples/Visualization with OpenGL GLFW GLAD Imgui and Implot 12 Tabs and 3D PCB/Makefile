# ============================================================================
# COMPILER AND DIRECTORY CONFIGURATION
# ============================================================================
CXX      := g++
CC       := gcc
CXXFLAGS := -std=c++17 -O3 -Wall -Wextra
CFLAGS   := -O3
LDFLAGS  :=

ifeq ($(SANITIZE), 1)
    CXXFLAGS += -g -fsanitize=address -fno-omit-frame-pointer
    CFLAGS   += -g -fsanitize=address -fno-omit-frame-pointer
    LDFLAGS  += -fsanitize=address
endif

TARGET   := freyalab_dashboard

# Build artifact output directories
OBJ_DIR  := obj

# Paths to external dependency source folders
GLAD_DIR     := ./glad
FREYALAB_DIR := ./freyalab

# Include path directives
INCLUDES := -I. \
            -I$(FREYALAB_DIR) \
            -I$(GLAD_DIR)

# ============================================================================
# OS SPECIFIC LINKER FLAGS DETECTION (Linux & macOS)
# ============================================================================
UNAME_S := $(shell uname -s)

ifeq ($(UNAME_S), Linux)
    GTK3_CFLAGS := $(shell pkg-config --cflags gtk+-3.0)
    GTK3_LIBS   := $(shell pkg-config --libs gtk+-3.0)
    INCLUDES    += $(GTK3_CFLAGS)
    LIBS        := -lfreyalab -limgui -limplot -lglfw $(GTK3_LIBS) -lGL -ldl -lpthread
endif
ifeq ($(UNAME_S), Darwin) # macOS
    LIBS := -lfreyalab -limgui -limplot -lglfw -framework OpenGL -framework Cocoa -framework IOKit -framework CoreVideo
    CXXFLAGS += -D__APPLE__
endif

# ============================================================================
# SOURCE FILES SEGREGATION
# ============================================================================
# Project Main Source Files
APP_SOURCES := main.cpp Visualization.cpp 3DPCB.cpp

# External Dependency Source Files
GLAD_SOURCES := $(GLAD_DIR)/glad.c

# ============================================================================
# OBJECT FILE GENERATION MAPPING
# ============================================================================
OBJECTS := $(patsubst %.cpp, $(OBJ_DIR)/%.o, $(APP_SOURCES)) \
           $(OBJ_DIR)/glad/glad.o

# ============================================================================
# COMPILATION RULES AND TARGET PIELINES
# ============================================================================
all: $(TARGET)

# Main Executable Linkage Stage
$(TARGET): $(OBJECTS)
	@echo "Linking system objects into target binary: $(TARGET)..."
	$(CXX) $(LDFLAGS) $(OBJECTS) -o $(TARGET) $(LIBS)
	@echo "Build fully operational and complete."

# Rule: Compile Application Sources
$(OBJ_DIR)/%.o: %.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) $(INCLUDES) -c $< -o $@

# Rule: Compile C-based GLAD Loader Functionality
$(OBJ_DIR)/glad/glad.o: $(GLAD_SOURCES)
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

# Housekeeping Cleanup Pipelines
clean:
	@echo "Cleaning workspace object buffers..."
	rm -rf $(OBJ_DIR) $(TARGET)

.PHONY: all clean
