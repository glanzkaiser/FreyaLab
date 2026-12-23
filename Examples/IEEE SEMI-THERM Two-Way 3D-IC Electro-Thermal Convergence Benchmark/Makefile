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
	rm -f $(MAIN) main semitherm_3dic_packaging.csv
