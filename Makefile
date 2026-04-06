# HPSC Assignment 1 — 3D DEM (C++17, OpenMP). On Windows use WSL or the cluster.
CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -march=native
# Required on many Linux installs for std::filesystem (e.g. RHEL/CentOS GCC 8).
LDFLAGS ?= -lstdc++fs
OPENMP ?= -fopenmp

SRC = src/main.cpp src/dem.cpp src/dem_grid.cpp

.PHONY: all clean

all: dem_sim

dem_sim: $(SRC)
	$(CXX) $(CXXFLAGS) $(OPENMP) -o $@ $(SRC) $(LDFLAGS)

# Serial-only build (no OpenMP) for debugging
dem_sim_serial: $(SRC)
	$(CXX) $(CXXFLAGS) -o $@ $(SRC) $(LDFLAGS)

clean:
	rm -f dem_sim dem_sim_serial
