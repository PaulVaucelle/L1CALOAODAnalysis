// crosscheck_jfex.cxx
//
// No ROOT needed. Reads towers from a text file and prints the replica MET for
// several parameter sets, so that the C++ and the python replica can be compared
// on exactly the same events (see cross_check.py).
//
// events file : first line = number of events, then for each event the number of
//               towers followed by one line per tower: et eta phi source id
// weights file: lines "id_source weight" (same format as simID_weights.txt)
//
// Build: g++ -O2 -std=c++17 -ffp-contract=off crosscheck_jfex.cxx -o crosscheck_jfex
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "JFexPuReplica.h"

int main(int argc, char** argv) {
  if (argc < 3) {
    std::cerr << "usage: crosscheck_jfex events.txt weights.txt\n";
    return 1;
  }
  jfexpu::Weights weights;
  if (!weights.load(argv[2])) {
    std::cerr << "cannot read weights " << argv[2] << "\n";
    return 1;
  }
  std::ifstream in(argv[1]);
  if (!in) {
    std::cerr << "cannot read events " << argv[1] << "\n";
    return 1;
  }
  int nEvents = 0;
  in >> nEvents;
  jfexpu::TowerSet ts;
  for (int ev = 0; ev < nEvents; ++ev) {
    int nTowers = 0;
    in >> nTowers;
    for (int k = 0; k < nTowers; ++k) {
      int et, src, id;
      float eta, phi;
      in >> et >> eta >> phi >> src >> id;
      ts.addTower(et, eta, phi, src, id, weights);
    }
    ts.endEvent();
  }
  std::cerr << "duplicates removed: " << ts.nDuplicates() << "\n";
  std::cerr << "towers without weight: " << ts.nMissingWeights() << "\n";

  using jfexpu::EtaMode;
  using jfexpu::Params;
  const Params repoDefaults = jfexpu::defaultParamsMeV();
  const Params dbMev = jfexpu::dbCountsToMeV(jfexpu::dbCounts());
  const Params wide{{50, 0, 50, 50}, {3000, 2500, 3000, 3000}, 200};

  std::vector<std::vector<double>> cols;
  cols.push_back(ts.metGeV(nullptr, EtaMode::Fixed));
  for (const Params* p : {&repoDefaults, &dbMev, &wide}) {
    cols.push_back(ts.metGeV(p, EtaMode::Buggy));
    cols.push_back(ts.metGeV(p, EtaMode::Fixed));
  }
  for (std::size_t i = 0; i < ts.nEvents(); ++i) {
    for (std::size_t c = 0; c < cols.size(); ++c) {
      std::printf("%s%.9f", c ? " " : "", cols[c][i]);
    }
    std::printf("\n");
  }
  return 0;
}
