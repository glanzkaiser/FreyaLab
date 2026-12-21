CXX = g++

FREYALAB_DIR = ../src
INC_DIR      = /usr/include
LIB = libfreyalab.so 
SOURCES = CircuitComponents.cpp BSIM.cpp
SOURCES += ACCircuit.cpp DCCircuit.cpp FileParser.cpp KLU.cpp math.cpp PulseCircuit.cpp 
SOURCES += BehavioralSource.cpp ElectroMechanical.cpp ElectronicsReliability.cpp ElectromagneticSimulation.cpp ElectroThermal.cpp FluidThermalCFD.cpp 
SOURCES += LayoutGeometry.cpp NoiseCircuit.cpp LogicGates.cpp Netlist.cpp 
SOURCES += IterativeLinearSolvers.cpp MeasureEvaluator.cpp SimulationWorkspace.cpp StatisticalSweep.cpp 
SOURCES += MachineLearning.cpp ReinforcementLearning.cpp
SOURCES += EmergingDevices.cpp HarmonicBalance.cpp PeriodicAnalysis.cpp TransmissionLine.cpp
OBJS = $(addsuffix .o, $(basename $(notdir $(SOURCES))))
UNAME_S := $(shell uname -s)

CXXFLAGS = -std=c++17 -O3 -fPIC -fopenmp -I$(INC_DIR)
CXXFLAGS += -Wall -Wformat

LDFLAGS = -shared -fopenmp

ifeq ($(SANITIZE), 1)
	CXXFLAGS += -g -fsanitize=address -fno-omit-frame-pointer
	LDFLAGS  += -fsanitize=address
endif

##---------------------------------------------------------------------
## BUILD FLAGS PER PLATFORM
##---------------------------------------------------------------------

ifeq ($(UNAME_S), Linux) #LINUX
	ECHO_MESSAGE = "FreyaLab from GFreya OS"
	CFLAGS = $(CXXFLAGS)
endif

##---------------------------------------------------------------------
## BUILD RULES
##---------------------------------------------------------------------

%.o:$(FREYALAB_DIR)/%.cpp
	$(CXX) $(CXXFLAGS) -c -o $@ $<

all: $(LIB)
	@echo Build complete for $(ECHO_MESSAGE)

$(LIB): $(OBJS)
	$(CXX) $(LDFLAGS) -o $@ $^ $(CXXFLAGS) 

clean:
	rm -f $(OBJS) $(LIB)
