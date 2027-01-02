# -ffp-contract=off: no fused multiply-add, so the float arithmetic follows the original
CXXFLAGS = -O2 -std=c++17 -ffp-contract=off -Wall -Wextra -I../include

all: test_fw test_met

# no ROOT needed: toy tests of the replica
test_fw: test_fw.cxx ../include/JFexPuReplica.h
	$(CXX) $(CXXFLAGS) $< -o $@

test_met: test_met.cxx ../include/JFexPuReplica.h
	$(CXX) $(CXXFLAGS) $< -o $@

# needs ROOT (root-config in the PATH)
fit_thresholds_hw: fit_thresholds_hw.cxx ../include/JFexPuReplica.h
	$(CXX) $(CXXFLAGS) $< -o $@ $(shell root-config --cflags --libs)

closure_fw: closure_fw.cxx ../include/JFexPuReplica.h
	$(CXX) $(CXXFLAGS) $< -o $@ $(shell root-config --cflags --libs)

closure_tob: closure_tob.cxx ../include/JFexPuReplica.h
	$(CXX) $(CXXFLAGS) $< -o $@ $(shell root-config --cflags --libs)



check: test_fw test_met
	./test_fw
	./test_met

clean:
	rm -f test_fw test_met closure_fw closure_tob toy_weights.txt toy_w.txt
