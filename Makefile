# Build the programs of the computer-assisted proof (requires capdDDEs with CAPD; see README.md).
# DDES_CONFIG should point to the ddes-config script of capdDDEs (or use capd-config + -lcapdDDEs).
DDES_CONFIG ?= ddes-config
CXX ?= g++
CXXFLAGS = $(shell $(DDES_CONFIG) --cflags) -Isrc
LDLIBS   = $(shell $(DDES_CONFIG) --libs)

RIG  := bin/prepare_coords bin/phat_image bin/disjoint bin/close_pairs bin/human_check bin/human_check_matrix bin/check_positivity
PREP := bin/prep_shoot_loops bin/prep_jacobians bin/prep_jacobians_opt

all: $(RIG)
prep: $(PREP)

bin/%: src/%.cpp src/mgh.h src/fastmul.h | bin
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDLIBS)
bin/prep_%: src/prep/%.cpp src/mgh.h | bin
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDLIBS)
bin:
	mkdir -p bin

clean:
	rm -rf bin
.PHONY: all prep clean
