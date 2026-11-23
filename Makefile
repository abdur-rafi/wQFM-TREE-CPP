# Prototype build; CMake replaces this in Phase 1.
# Needs a C++20 compiler with <barrier> (Apple clang 16, GCC >= 11, clang >= 14), a JDK and Python 3.

CXXFLAGS ?= -std=c++20 -O3 -ffp-contract=off -Wall -Wextra -pthread
ifeq ($(shell uname -m),arm64)
  NATIVE ?= -mcpu=native
else
  NATIVE ?= -march=native
endif
WQFM_TREE_DIR ?= ..

LIB_SRC := src/newick.cpp src/forest.cpp src/scorer.cpp src/consensus.cpp src/trace.cpp src/wqfm.cpp src/thread_pool.cpp src/greedy.cpp src/qscore.cpp src/wscorer.cpp src/qfm.cpp src/exact.cpp src/gdl_prep.cpp src/gdl_scorer.cpp src/wgdl.cpp
HEADERS := $(wildcard src/*.hpp)

all: build/wqfm-tree build/qscore build/brute_check build/bench_scorer build/gainsweep build/gdl_prep_check build/gdl_brute_check build/gdl_java_check build/wgdl_brute_check

build/wqfm-tree: $(LIB_SRC) src/main.cpp $(HEADERS)
	@mkdir -p build
	$(CXX) $(CXXFLAGS) $(NATIVE) -Isrc -o $@ $(LIB_SRC) src/main.cpp

build/qscore: $(LIB_SRC) src/qscore_main.cpp $(HEADERS)
	@mkdir -p build
	$(CXX) $(CXXFLAGS) $(NATIVE) -Isrc -o $@ $(LIB_SRC) src/qscore_main.cpp

build/brute_check: $(LIB_SRC) tests/brute_check.cpp $(HEADERS)
	@mkdir -p build
	$(CXX) $(CXXFLAGS) $(NATIVE) -Isrc -o $@ $(LIB_SRC) tests/brute_check.cpp

build/bench_scorer: $(LIB_SRC) tests/bench_scorer.cpp $(HEADERS)
	@mkdir -p build
	$(CXX) $(CXXFLAGS) $(NATIVE) -Isrc -o $@ $(LIB_SRC) tests/bench_scorer.cpp

build/gdl_prep_check: $(LIB_SRC) tests/gdl_prep_check.cpp $(HEADERS)
	@mkdir -p build
	$(CXX) $(CXXFLAGS) $(NATIVE) -Isrc -o $@ $(LIB_SRC) tests/gdl_prep_check.cpp

build/gdl_brute_check: $(LIB_SRC) tests/gdl_brute_check.cpp $(HEADERS)
	@mkdir -p build
	$(CXX) $(CXXFLAGS) $(NATIVE) -Isrc -o $@ $(LIB_SRC) tests/gdl_brute_check.cpp

build/wgdl_brute_check: $(LIB_SRC) tests/wgdl_brute_check.cpp $(HEADERS)
	@mkdir -p build
	$(CXX) $(CXXFLAGS) $(NATIVE) -Isrc -o $@ $(LIB_SRC) tests/wgdl_brute_check.cpp

build/gdl_java_check: $(LIB_SRC) tests/gdl_java_check.cpp $(HEADERS)
	@mkdir -p build
	$(CXX) $(CXXFLAGS) $(NATIVE) -Isrc -o $@ $(LIB_SRC) tests/gdl_java_check.cpp

build/gainsweep: prototype/gainsweep.cpp
	@mkdir -p build
	$(CXX) $(CXXFLAGS) $(NATIVE) -o $@ $<

java:
	tools/build_java.sh $(WQFM_TREE_DIR)

gdl-java:
	tools/gdl/build_java_gdl.sh

check: all java gdl-java
	tools/check.sh

clean:
	rm -rf build

.PHONY: all java gdl-java check clean
