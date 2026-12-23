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

clean:
	rm -f $(MAIN) main rfic_pss_waveform.csv rfic_pnoise_spectrum.csv rfic_hb_spectrum.csv temp_rfic_pss.cir
