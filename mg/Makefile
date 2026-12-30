CXX ?= c++
CXXFLAGS ?= -O3
FLAGS = -std=c++17 -Wall -Wextra -Wpedantic -fno-fast-math -ffp-contract=off -pthread
OUT ?= build
PYTHON ?= python3

$(OUT)/dapars2: dapars2.cpp fit.hpp wig.hpp scratch.hpp
	mkdir -p "$(OUT)"
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(FLAGS) $< $(LDFLAGS) -o "$@"

