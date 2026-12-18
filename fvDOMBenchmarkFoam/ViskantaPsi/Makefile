CXX ?= g++
CXXFLAGS ?= -O3 -std=c++11 -Wall -Wextra -pedantic

BIN := build

all: $(BIN)/test_self_convergence \
     $(BIN)/replicate_viskanta_crosbie_1967 $(BIN)/replicate_table_13_2

$(BIN):
	mkdir -p $(BIN)

$(BIN)/test_self_convergence: tests/test_self_convergence.cpp ViskantaPsi.H | $(BIN)
	$(CXX) $(CXXFLAGS) -I. $< -o $@

$(BIN)/replicate_viskanta_crosbie_1967: tests/replicate_viskanta_crosbie_1967.cpp ViskantaPsi.H | $(BIN)
	$(CXX) $(CXXFLAGS) -I. $< -o $@

$(BIN)/replicate_table_13_2: tests/replicate_table_13_2.cpp ViskantaPsi.H | $(BIN)
	$(CXX) $(CXXFLAGS) -I. $< -o $@

replicate: all
	./scripts/replicate_all.sh

clean:
	rm -rf $(BIN) results

.PHONY: all test test-high replicate clean
