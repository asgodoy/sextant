# Sextant command-line kernels.  `make` builds the CUDA server (needs nvcc from the CUDA toolkit; no root needed).
# `make host` builds the same kernels for CPU threads (no GPU; for testing and as a fallback).
NVCC ?= nvcc
CXX  ?= g++
all: sextant-cuda
sextant-cuda: sextant_kern.cu
	$(NVCC) -O3 -std=c++14 -o $@ $<
host: sextant-host
sextant-host: sextant_kern.cu
	$(CXX) -O3 -march=native -fopenmp -std=c++14 -x c++ -DSX_HOST -o $@ $<
clean:
	rm -f sextant-cuda sextant-host
.PHONY: all host clean
