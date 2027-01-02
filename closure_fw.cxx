// closure_fw.cxx
//
// Closure test of the replica (JFexPuReplica.h) against the jFEX_MET branch
// (sum of the L1_jFexMETRoI TOBs) of the MetTree written by jFEXMet.cxx.
//
//   prefix "jTower"       -> towers of L1_jFexEmulatedTowers (use this in MC)
//   prefix "jTower_data"  -> towers of L1_jFexDataTowers     (real data only)
//
// Build (needs ROOT):
//   g++ -O2 -std=c++17 -ffp-contract=off closure_fw.cxx -o closure_fw $(root-config --cflags --libs)
// Run:
//   ./closure_fw FILE.root --tree MetTree --prefix jTower --weights simID_weights.txt --max-events 2000
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "TFile.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderArray.h"

#include "JFexPuReplica.h"

namespace {

// robust statistics of diff = replica - reference (GeV)
void compare(const std::string& name, const std::vector<double>& met, const std::vector<float>& ref) {
  std::vector<double> diffs;
  double sumAbs = 0;
  std::size_t n = 0, nClose = 0, nTwo = 0;
  for (std::size_t i = 0; i < met.size(); ++i) {
    if (!(std::isfinite(ref[i]) && ref[i] > 0)) continue;
    const double d = met[i] - ref[i];
    diffs.push_back(d);
    sumAbs += std::fabs(d);
    if (std::fabs(d) < 0.5) ++nClose;
    if (std::fabs(d) < 2.0) ++nTwo;
    ++n;
  }
  if (n < 3) {
    std::printf("%-46s not enough events with jFEX_MET > 0\n", name.c_str());
    return;
  }
  std::sort(diffs.begin(), diffs.end());
  const double median = diffs[n / 2];
  const double s68 = 0.5 * (diffs[static_cast<std::size_t>(0.84 * (n - 1))] - diffs[static_cast<std::size_t>(0.16 * (n - 1))]);
  std::printf("%-46s median=%+.3f  sigma68=%.3f  mean|diff|=%.3f  f<0.5=%.3f  f<2=%.3f GeV\n", name.c_str(), median, s68,
              sumAbs / n, static_cast<double>(nClose) / n, static_cast<double>(nTwo) / n);
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) {
    std::cerr << "usage: closure_fw FILE.root [--tree T] [--prefix P] --weights W [--max-events N] [--counts lowEm,lowTrex,lowHadLar,lowFcal,highEm,highTrex,highHadLar,highFcal]\n";
    return 1;
  }
  const std::string file = argv[1];
  std::string treeName = "MetTree";
  std::string prefix = "jTower";
  std::string weightsPath;
  long maxEvents = 2000;
  std::string countsStr;  // thresholds of the job that produced the file, default = the job log of 2026-12-16
  for (int i = 2; i + 1 < argc; i += 2) {
    const std::string key = argv[i];
    const std::string val = argv[i + 1];
    if (key == "--tree") treeName = val;
    else if (key == "--prefix") prefix = val;
    else if (key == "--weights") weightsPath = val;
    else if (key == "--max-events") maxEvents = std::atol(val.c_str());
    else if (key == "--counts") countsStr = val;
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
  using jfexpu::HecMode;
  using jfexpu::RegionMode;
  // thresholds of the job log, in counts (runCounts) for the firmware arithmetic and in MeV for the float one
  jfexpu::Params runC = jfexpu::runCounts();
  if (!countsStr.empty()) {
    int v[8], n = 0;
    std::stringstream ss(countsStr);
    std::string item;
    while (std::getline(ss, item, ',') && n < 8) v[n++] = std::atoi(item.c_str());
    if (n != 8) {
      std::cerr << "--counts needs 8 integers: lowEm,lowTrex,lowHadLar,lowFcal,highEm,highTrex,highHadLar,highFcal\n";
      return 1;
    }
    for (int g = 0; g < 4; ++g) {
      runC.low[g] = v[g];
      runC.high[g] = v[4 + g];
    }
    std::printf("thresholds of the job (--counts): low %d %d %d %d, high %d %d %d %d\n", v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7]);
  }
  const jfexpu::Params runMev = jfexpu::dbCountsToMeV(runC);
  const jfexpu::Params dbC = jfexpu::dbCounts();
  compare("no correction", ts.metGeV(nullptr, EtaMode::Fixed), ref);
  compare("float (repo tool), run counts, eta buggy", ts.metGeV(&runMev, EtaMode::Buggy), ref);
  compare("float (repo tool), run counts, eta fixed", ts.metGeV(&runMev, EtaMode::Fixed), ref);
  compare("float, run counts, hec overlap, eta buggy", ts.metGeV(&runMev, EtaMode::Buggy, RegionMode::Float, HecMode::Overlap), ref);
  compare("firmware int, run counts, eta buggy", ts.metGeVFw(&runC, EtaMode::Buggy), ref);
  compare("firmware int, run counts, eta fixed", ts.metGeVFw(&runC, EtaMode::Fixed), ref);
  compare("firmware int, test coolinit counts, eta fixed", ts.metGeVFw(&dbC, EtaMode::Fixed), ref);

  // MET stage of the firmware (jFEXmetAlgo: integer cos/sin x 512, >> 9 per TOB; jFEXFormTOBs: floor(X / resolution);
  // jFexMETRoI::Ex = -h * tobEx * scale), thresholds of the job log, eta fixed
  const int none = -1;
  jfexpu::FwMetOpts trig;
  trig.intTrig = true;
  compare("fw + int trig (cos*512, >>9)", ts.metGeVFw(&runC, EtaMode::Fixed, RegionMode::Float, none, trig), ref);
  const int resList[5] = {200, 100, 50, 25, 1};
  for (int i = 0; i < 5; ++i) {
    jfexpu::FwMetOpts q;
    q.intTrig = true;
    q.tobQuant = true;
    q.resMeV = resList[i];
    char name[96];
    std::snprintf(name, sizeof(name), "fw + int trig + TOB floor res=%d MeV", resList[i]);
    compare(name, ts.metGeVFw(&runC, EtaMode::Fixed, RegionMode::Float, none, q), ref);
    q.hemiFlip = true;
    std::snprintf(name, sizeof(name), "   same, hemisphere signs exchanged");
    compare(name, ts.metGeVFw(&runC, EtaMode::Fixed, RegionMode::Float, none, q), ref);
  }
  return 0;
}
