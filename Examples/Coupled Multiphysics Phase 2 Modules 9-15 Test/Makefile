CFLAGS   = -std=c++17 -O3 -march=native -fopenmp -Wall -Wextra
DEFINES  = -DNDEBUG
INCLUDES = -Iinclude
LIBS     = -L. -Wl,-rpath,. -lstdc++ -lfreyalab
MAIN     = main.o
CC       = g++

all: main

main.o: main.cpp
	$(CC) -c $(CFLAGS) $(DEFINES) $(INCLUDES) $< -o $@

main: $(MAIN)
	$(CC) -o $@ $(CFLAGS) $(MAIN) $(LIBS)

run: main
	./main

test: test_phase1_phase2.cpp
	$(CC) $(CFLAGS) $(DEFINES) $(INCLUDES) $< -o test_phase1_phase2 $(LIBS)
	./test_phase1_phase2

clean:
	rm -f $(MAIN) main test_phase1_phase2 ieee_eda_benchmark_matrix.csv bench_ieee_ro14.cir bench_ieee_hb_bjt.cir
