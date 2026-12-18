// closure_jfex.cxx
//
// Closure test of the replica (JFexPuReplica.h) against the jFEX_MET branch
// (sum of the L1_jFexMETRoI TOBs) of the MetTree written by jFEXMet.cxx.
//
//   prefix "jTower"       -> towers of L1_jFexEmulatedTowers (use this in MC)
//   prefix "jTower_data"  -> towers of L1_jFexDataTowers     (real data only)
//
// Build (needs ROOT):
//   g++ -O2 -std=c++17 -ffp-contract=off closure_jfex.cxx -o closure_jfex $(root-config --cflags --libs)
// Run:
//   ./closure_jfex FILE.root --tree MetTree --prefix jTower --weights simID_weights.txt --max-events 2000
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "TFile.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderArray.h"

#include "JFexPuReplica.h"

namespace {

void compare(const std::string& name, const std::vector<double>& met, const std::vector<float>& ref) {
  std::vector<double> ratios;
  double sumAbs = 0, sumMet = 0, sumRef = 0, sumMetRef = 0, sumMet2 = 0, sumRef2 = 0;
  std::size_t n = 0, nClose = 0;
  for (std::size_t i = 0; i < met.size(); ++i) {
    if (!(std::isfinite(ref[i]) && ref[i] > 0)) continue;
    const double d = met[i] - ref[i];
    ratios.push_back(met[i] / ref[i]);
    sumAbs += std::fabs(d);
    if (std::fabs(d) < 0.5) ++nClose;
    sumMet += met[i];
    sumRef += ref[i];
    sumMetRef += met[i] * ref[i];
    sumMet2 += met[i] * met[i];
    sumRef2 += static_cast<double>(ref[i]) * ref[i];
    ++n;
  }
  if (n < 3) {
    std::printf("%-40s not enough events with jFEX_MET > 0\n", name.c_str());
    return;
  }
  std::sort(ratios.begin(), ratios.end());
  const double median = ratios[ratios.size() / 2];
  const double cov = sumMetRef / n - (sumMet / n) * (sumRef / n);
  const double varMet = sumMet2 / n - (sumMet / n) * (sumMet / n);
  const double varRef = sumRef2 / n - (sumRef / n) * (sumRef / n);
  const double corr = cov / std::sqrt(varMet * varRef);
  std::printf("%-40s median(ratio)=%.3f  mean|diff|=%.2f GeV  frac|diff|<0.5 GeV=%.3f  corr=%.3f\n",
              name.c_str(), median, sumAbs / n, static_cast<double>(nClose) / n, corr);
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) {
    std::cerr << "usage: closure_jfex FILE.root [--tree T] [--prefix P] --weights W [--max-events N]\n";
    return 1;
  }
  const std::string file = argv[1];
  std::string treeName = "MetTree";
  std::string prefix = "jTower";
  std::string weightsPath;
  long maxEvents = 2000;
  for (int i = 2; i + 1 < argc; i += 2) {
    const std::string key = argv[i];
    const std::string val = argv[i + 1];
    if (key == "--tree") treeName = val;
    else if (key == "--prefix") prefix = val;
    else if (key == "--weights") weightsPath = val;
    else if (key == "--max-events") maxEvents = std::atol(val.c_str());
    else {
      std::cerr << "unknown option " << key << "\n";
      return 1;
    }
  }
  if (weightsPath.empty()) {
    std::cerr << "--weights is required\n";
    return 1;
  }

  jfexpu::Weights weights;
  if (!weights.load(weightsPath)) {
    std::cerr << "cannot read weights " << weightsPath << "\n";
    return 1;
  }

  TFile* f = TFile::Open(file.c_str());
  if (!f || f->IsZombie()) {
    std::cerr << "cannot open " << file << "\n";
    return 1;
  }
  TTree* tree = dynamic_cast<TTree*>(f->Get(treeName.c_str()));
  if (!tree) {
    std::cerr << "no tree " << treeName << " in " << file << "\n";
    return 1;
  }

  TTreeReader reader(tree);
  TTreeReaderArray<float> etMeV(reader, (prefix + "_et_MeV").c_str());
  TTreeReaderArray<float> eta(reader, (prefix + "_eta").c_str());
  TTreeReaderArray<float> phi(reader, (prefix + "_phi").c_str());
  TTreeReaderArray<int> src(reader, (prefix + "_calosource").c_str());
  TTreeReaderArray<int> simId(reader, (prefix + "_SimID").c_str());
  TTreeReaderArray<float> jfexMet(reader, "jFEX_MET");
  if (maxEvents > 0) reader.SetEntriesRange(0, maxEvents);

  jfexpu::TowerSet ts;
  std::vector<float> ref;
  std::size_t nSkippedEmpty = 0;
  while (reader.Next()) {
    // with the data towers (prescaled) most events have no tower at all: skip them,
    // otherwise they would be compared with MET = 0
    if (etMeV.GetSize() == 0) {
      ++nSkippedEmpty;
      continue;
    }
    for (std::size_t k = 0; k < etMeV.GetSize(); ++k) {
      // the Et branch holds an integer number of MeV stored as a float
      ts.addTower(static_cast<int>(etMeV[k]), eta[k], phi[k], src[k], simId[k], weights);
    }
    ts.endEvent();
    ref.push_back(jfexMet.GetSize() > 0 ? jfexMet[0] : NAN);
  }

  std::printf("events: %zu, towers: %zu (%zu events without tower skipped)\n", ts.nEvents(), ts.nTowers(),
              nSkippedEmpty);
  if (ts.nTowers() == 0) {
    std::cerr << "No tower in branch " << prefix << "_et_MeV. In MC the data tower container does not "
              << "exist: use --prefix jTower (emulated towers).\n";
    return 1;
  }
  if (ts.nDuplicates()) std::printf("warning: %zu duplicated towers removed\n", ts.nDuplicates());
  if (ts.nMissingWeights())
    std::printf("warning: %zu towers without weight in the weight file (weight 0 used)\n", ts.nMissingWeights());
  std::printf("reference = jFEX_MET branch (sum of the L1_jFexMETRoI TOBs), in GeV\n");

  using jfexpu::EtaMode;
  compare("no correction", ts.metGeV(nullptr, EtaMode::Fixed), ref);
  const jfexpu::Params repoDefaults = jfexpu::defaultParamsMeV();
  const jfexpu::Params dbMev = jfexpu::dbCountsToMeV(jfexpu::dbCounts());
  compare("repo defaults (100-1000 MeV), eta buggy", ts.metGeV(&repoDefaults, EtaMode::Buggy), ref);
  compare("repo defaults (100-1000 MeV), eta fixed", ts.metGeV(&repoDefaults, EtaMode::Fixed), ref);
  compare("db counts x 25/500 MeV, eta buggy", ts.metGeV(&dbMev, EtaMode::Buggy), ref);
  compare("db counts x 25/500 MeV, eta fixed", ts.metGeV(&dbMev, EtaMode::Fixed), ref);
  // second possible defect of the original: float absEta = abs(tower->eta()) may be the int abs
  using jfexpu::RegionMode;
  compare("db counts, eta buggy, int abs region", ts.metGeV(&dbMev, EtaMode::Buggy, RegionMode::IntAbs), ref);
  compare("db counts, eta fixed, int abs region", ts.metGeV(&dbMev, EtaMode::Fixed, RegionMode::IntAbs), ref);
  // thresholds printed by the job that produced the sample: EM 20/80 (not 16/80 as in the test coolinit)
  // and a separate HadHec pair 16/36, whose use by the original code is unknown (see HecMode)
  using jfexpu::HecMode;
  const jfexpu::Params runMev = jfexpu::dbCountsToMeV(jfexpu::runCounts());
  const char* hecName[3] = {"hec like HadLar", "hec overlap 1.5-1.6 uses HadHec", "all hec uses HadHec"};
  const HecMode hecModes[3] = {HecMode::None, HecMode::Overlap, HecMode::All};
  for (int k = 0; k < 3; ++k) {
    compare(std::string("run counts, ") + hecName[k] + ", eta buggy", ts.metGeV(&runMev, EtaMode::Buggy, RegionMode::Float, hecModes[k]), ref);
    compare(std::string("run counts, ") + hecName[k] + ", eta fixed", ts.metGeV(&runMev, EtaMode::Fixed, RegionMode::Float, hecModes[k]), ref);
  }
  f->Close(); 
  delete f;  
  return 0;
}