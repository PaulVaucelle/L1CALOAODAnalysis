# # -ffp-contract=off: no fused multiply-add, so the float arithmetic follows the original
# CXXFLAGS = -O2 -std=c++17 -ffp-contract=off -Wall -Wextra

# all: crosscheck_jfex

# # no ROOT needed
# crosscheck_jfex: crosscheck_jfex.cxx JFexPuReplica.h
# 	$(CXX) $(CXXFLAGS) $< -o $@

# # needs ROOT (root-config in the PATH)
# closure_jfex: closure_jfex.cxx JFexPuReplica.h
# 	$(CXX) $(CXXFLAGS) $< -o $@ $(shell root-config --cflags --libs)

# fit_thresholds_hw: fit_thresholds_hw.cxx JFexPuReplica.h
# 	$(CXX) $(CXXFLAGS) $< -o $@ $(shell root-config --cflags --libs)

# closure_fw: closure_fw.cxx JFexPuReplica.h
# 	$(CXX) $(CXXFLAGS) $< -o $@ $(shell root-config --cflags --libs)

# closure_tob: closure_tob.cxx JFexPuReplica.h
# 	$(CXX) $(CXXFLAGS) $< -o $@ $(shell root-config --cflags --libs)

# check: crosscheck_jfex
# 	python3 cross_check.py ./crosscheck_jfex

# clean:
# 	rm -f crosscheck_jfex closure_jfex closure_fw fit_thresholds_hw cross_events.txt cross_weights.txt



# -ffp-contract=off: no fused multiply-add, so the float arithmetic follows the original
CXXFLAGS = -O2 -std=c++17 -ffp-contract=off -Wall -Wextra 

all: scan_demo

# no ROOT needed: unit checks + scan on toy data
scan_demo: scan_demo.cxx JFexScan.h JFexPuReplica.h
	$(CXX) $(CXXFLAGS) $< -o $@

# needs ROOT (root-config in the PATH)
scan_jfex: scan_jfex.cxx JFexScan.h JFexPuReplica.h
	$(CXX) $(CXXFLAGS) $< -o $@ $(shell root-config --cflags --libs)

check: scan_demo
	./scan_demo

clean:
	rm -f scan_demo scan_jfex met_response toy_in.coolinit toy_out.coolinit

# needs ROOT: MET response and resolution versus pT(Z), no correction / reference / candidate, at equal ZB rate
met_response: met_response.cxx JFexScan.h JFexPuReplica.h
	$(CXX) $(CXXFLAGS) $< -o $@ $(shell root-config --cflags --libs)