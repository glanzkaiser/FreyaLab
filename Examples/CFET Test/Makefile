CFLAGS   = -std=c++17 -ggdb -fopenmp -Wall -Wextra
DEFINES  = -DDEBUGGA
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
	rm -f $(MAIN) main cfet_sub2nm.gds
