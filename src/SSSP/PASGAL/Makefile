ifdef GCC
CC = g++
else
CC = clang++
endif

CPPFLAGS = -std=c++20 -Wall -Wextra -Werror

INCLUDE_PATH = -I../../../external/parlaylib/include/ -I../..

ifdef CILKPLUS
CC = clang++
CPPFLAGS += -DPARLAY_CILKPLUS -DCILK -fcilkplus
else ifdef OPENCILK
CPPFLAGS += -DPARLAY_OPENCILK -DCILK -fopencilk
else ifdef SERIAL
CPPFLAGS += -DPARLAY_SEQUENTIAL
else
CPPFLAGS += -pthread
endif

ifdef DEBUG
CPPFLAGS += -DDEBUG -Og -g
else ifdef PERF
CC = g++
CPPFLAGS += -Og -mcx16 -march=native -g
else ifdef MEMCHECK
CPPFLAGS += -Og -mcx16 -DPARLAY_SEQUENTIAL -g
else
CPPFLAGS += -O3 -mcx16 -march=native
endif

ifdef STDALLOC
CPPFLAGS += -DPARLAY_USE_STD_ALLOC
endif

# Use the original hashbag instead of chunkbag for frontiers
ifdef HASHBAG
CPPFLAGS += -DUSE_HASHBAG
endif

ifdef FLOAT
CPPFLAGS += -DFLOAT
endif

all: sssp dijkstra

sssp:	sssp.cpp sssp.h dijkstra.h
	$(CC) $(CPPFLAGS) $(INCLUDE_PATH) sssp.cpp -o sssp

dijkstra:	dijkstra.cpp dijkstra.h
	$(CC) $(CPPFLAGS) $(INCLUDE_PATH) dijkstra.cpp -o dijkstra

clean:
	rm sssp dijkstra
