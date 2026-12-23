CXX      = g++
CXXFLAGS = -std=c++17 -O3 -march=native -fopenmp -Wall -Wextra
DEFINES  = -DNDEBUG
INCLUDES = -Iinclude
LIBS     = -L. -Wl,-rpath,. -lfreyalab
MAIN     = main.o

all: main

main.o: main.cpp
	$(CXX) -c $(CXXFLAGS) $(DEFINES) $(INCLUDES) $< -o $@

main: $(MAIN)
	$(CXX) -o $@ $(CXXFLAGS) $(MAIN) $(LIBS)

run: main
	./main

clean:
	rm -f $(MAIN) main
