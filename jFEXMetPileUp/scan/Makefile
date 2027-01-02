# -ffp-contract=off: no fused multiply-add, so the float arithmetic follows the original
CXXFLAGS = -O2 -std=c++17 -ffp-contract=off -Wall -Wextra -I../include

all: scan_demo

# no ROOT needed: unit checks + scan on toy data
scan_demo: scan_demo.cxx JFexScan.h ../include/JFexPuReplica.h
	$(CXX) $(CXXFLAGS) $< -o $@

# needs ROOT (root-config in the PATH)
scan_jfex: scan_jfex.cxx JFexScan.h ../include/JFexPuReplica.h
	$(CXX) $(CXXFLAGS) $< -o $@ $(shell root-config --cflags --libs)

check: scan_demo
	./scan_demo

clean:
	rm -f scan_demo scan_jfex met_response toy_in.coolinit toy_out.coolinit

# needs ROOT: MET response and resolution versus pT(Z), no correction / reference / candidate, at equal ZB rate
met_response: met_response.cxx JFexScan.h ../include/JFexPuReplica.h
	$(CXX) $(CXXFLAGS) $< -o $@ $(shell root-config --cflags --libs)
