# -ffp-contract=off: no fused multiply-add, so the float arithmetic follows the original
CXXFLAGS = -O2 -std=c++17 -ffp-contract=off -Wall -Wextra

all: crosscheck_jfex

# no ROOT needed
crosscheck_jfex: crosscheck_jfex.cxx JFexPuReplica.h
	$(CXX) $(CXXFLAGS) $< -o $@

# needs ROOT (root-config in the PATH)
closure_jfex: closure_jfex.cxx JFexPuReplica.h
	$(CXX) $(CXXFLAGS) $< -o $@ $(shell root-config --cflags --libs)

fit_thresholds_hw: fit_thresholds_hw.cxx JFexPuReplica.h
	$(CXX) $(CXXFLAGS) $< -o $@ $(shell root-config --cflags --libs)

closure_fw: closure_fw.cxx JFexPuReplica.h
	$(CXX) $(CXXFLAGS) $< -o $@ $(shell root-config --cflags --libs)

closure_tob: closure_tob.cxx JFexPuReplica.h
	$(CXX) $(CXXFLAGS) $< -o $@ $(shell root-config --cflags --libs)

check: crosscheck_jfex
	python3 cross_check.py ./crosscheck_jfex

clean:
	rm -f crosscheck_jfex closure_jfex closure_fw fit_thresholds_hw cross_events.txt cross_weights.txt