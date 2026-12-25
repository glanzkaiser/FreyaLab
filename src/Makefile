CXX = g++

FREYALAB_DIR = ../src
INC_DIR      = /usr/include
LIB          = libfreyalab.so

SOURCES = CircuitComponents.cpp BSIM.cpp \
          ACCircuit.cpp DCCircuit.cpp FileParser.cpp KLU.cpp math.cpp PulseCircuit.cpp \
          BehavioralSource.cpp ElectroMechanical.cpp ElectronicsReliability.cpp ElectromagneticSimulation.cpp ElectroThermal.cpp FluidThermalCFD.cpp \
          LayoutGeometry.cpp NoiseCircuit.cpp LogicGates.cpp Netlist.cpp \
          IterativeLinearSolvers.cpp MeasureEvaluator.cpp SimulationWorkspace.cpp StatisticalSweep.cpp \
          MachineLearning.cpp ReinforcementLearning.cpp \
          EmergingDevices.cpp HarmonicBalance.cpp PeriodicAnalysis.cpp TransmissionLine.cpp \
          ElectroChemicalSolver.cpp MultibodyDynamics.cpp OpticsPhotonics.cpp PiezoelectricMems.cpp \
          PlasmaPhysicsSolver.cpp SmartMaterialsCoupling.cpp StopOpticsSolver.cpp TouchstoneNetwork.cpp

OBJS = $(addsuffix .o, $(basename $(notdir $(SOURCES))))
DEPS = $(OBJS:.o=.d)
UNAME_S := $(shell uname -s)

CXXFLAGS = -std=c++17 -O3 -fPIC -I$(INC_DIR) -Wall -Wformat -MMD -MP
LDFLAGS  = -shared
LDLIBS   = -lm

ifeq ($(UNAME_S), Linux)
	ECHO_MESSAGE = "FreyaLab v3.7 from GFreya OS / Linux"
	CXXFLAGS += -fopenmp
	LDFLAGS  += -fopenmp
	LDLIBS   += -ldl
endif

ifeq ($(UNAME_S), Darwin)
	ECHO_MESSAGE = "FreyaLab v3.7 for macOS"
	LIB      = libfreyalab.dylib
	LDFLAGS  = -dynamiclib
	# Use Homebrew g++ (e.g. CXX=g++-14) or libomp for OpenMP on macOS
	ifneq (,$(findstring g++,$(CXX)))
		CXXFLAGS += -fopenmp
		LDFLAGS  += -fopenmp
	endif
endif

ifeq ($(SANITIZE), 1)
	CXXFLAGS += -g -fsanitize=address -fno-omit-frame-pointer
	LDFLAGS  += -fsanitize=address
endif

##---------------------------------------------------------------------
## BUILD RULES
##---------------------------------------------------------------------

.PHONY: all clean

all: $(LIB)
	@echo Build complete for $(ECHO_MESSAGE)

%.o: $(FREYALAB_DIR)/%.cpp
	$(CXX) $(CXXFLAGS) -c -o $@ $<

$(LIB): $(OBJS)
	$(CXX) $(LDFLAGS) -o $@ $^ $(LDLIBS)

-include $(DEPS)

clean:
	rm -f $(OBJS) $(DEPS) $(LIB)
