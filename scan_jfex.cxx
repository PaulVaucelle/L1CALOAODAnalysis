// scan_jfex.cxx
//
// Rate-matched scan of the jFEX pile-up thresholds on the MetTree written by
// jFEXMet.cxx. Two samples are needed:
//   - ZeroBias / minbias at the same pile-up (gives the rate),
//   - Z->mumu (gives the efficiency vs the dimuon pT).
// See JFexScan.h for the method.
//
// Build (needs ROOT):
//   g++ -O2 -std=c++17 -ffp-contract=off scan_jfex.cxx -o scan_jfex $(root-config --cflags --libs)
// Example:
//   ./scan_jfex --zb-file 'zb/*.root' --z-file 'zmumu/*.root' --weights simID_weights.txt
//               --prefix jTower --ref db --ref-threshold 40,50,60 --coolinit-in JfexSystemSettings_test.coolinit
//
// Comma separated lists of files / patterns are accepted for --zb-file and --z-file.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "TChain.h"
#include "TTreeReader.h"
#include "TTreeReaderArray.h"
#include "TTreeReaderValue.h"

#include "JFexScan.h"

namespace {

std::vector<std::string> split(const std::string& s, char sep) {
  std::vector<std::string> out;
  std::stringstream ss(s);
  std::string item;
  while (std::getline(ss, item, sep))
    if (!item.empty()) out.push_back(item);
  return out;
}

struct Options {
  std::string zbFile, zbTree = "MetTree", zFile, zTree = "MetTree";
  std::string prefix = "jTower", weights;
  std::string dimuonBranch = "DiMuonPt";  // double, MeV (m_diMuonPt in jFEXMet.cxx)
  std::string zbPassBranch;               // optional, vector<bool> branch, first element used (e.g. PassZB)
  std::string ref = "db";
  std::string refThresholds = "50";
  std::string eta = "fixed";
  std::string arith = "fw";  // fw: firmware integer arithmetic (validated), float: repo tool
  std::string start;  // "a,b,c,d,e,f,g,h", default = counts of the job log
  std::string coolinitIn, coolinitOut = "JfexSystemSettings_scan.coolinit";
  std::string outCsv;  // prefix of the csv files
  long maxEvents = 0;  // per sample, 0 = all
  int maxIter = 30, step = 4, maxCount = 255, larMev = 25, tileMev = 500;
  double ptLo = 30.0, ptHi = 100.0;
  // window on ActualMu (first element), applied to the ZeroBias and to the Z sample separately;
  // hi <= lo means no cut. Use it to compare samples at the same pile-up.
  double zbMuLo = 0.0, zbMuHi = 0.0, zMuLo = 0.0, zMuHi = 0.0;
};

bool parse(int argc, char** argv, Options& o) {
  for (int i = 1; i + 1 < argc; i += 2) {
    const std::string k = argv[i];
    const std::string v = argv[i + 1];
    if (k == "--zb-file") o.zbFile = v;
    else if (k == "--zb-tree") o.zbTree = v;
    else if (k == "--z-file") o.zFile = v;
    else if (k == "--z-tree") o.zTree = v;
    else if (k == "--prefix") o.prefix = v;
    else if (k == "--weights") o.weights = v;
    else if (k == "--dimuon-branch") o.dimuonBranch = v;
    else if (k == "--zb-pass-branch") o.zbPassBranch = v;
    else if (k == "--ref") o.ref = v;
    else if (k == "--ref-threshold") o.refThresholds = v;
    else if (k == "--eta-mode") o.eta = v;
    else if (k == "--arith") o.arith = v;
    else if (k == "--start") o.start = v;
    else if (k == "--coolinit-in") o.coolinitIn = v;
    else if (k == "--coolinit-out") o.coolinitOut = v;
    else if (k == "--out-csv") o.outCsv = v;
    else if (k == "--max-events") o.maxEvents = std::atol(v.c_str());
    else if (k == "--max-iter") o.maxIter = std::atoi(v.c_str());
    else if (k == "--step") o.step = std::atoi(v.c_str());
    else if (k == "--max-count") o.maxCount = std::atoi(v.c_str());
    else if (k == "--lar-mev") o.larMev = std::atoi(v.c_str());
    else if (k == "--tile-mev") o.tileMev = std::atoi(v.c_str());
    else if (k == "--pt-lo") o.ptLo = std::atof(v.c_str());
    else if (k == "--pt-hi") o.ptHi = std::atof(v.c_str());
    else if (k == "--zb-mu-lo") o.zbMuLo = std::atof(v.c_str());
    else if (k == "--zb-mu-hi") o.zbMuHi = std::atof(v.c_str());
    else if (k == "--z-mu-lo") o.zMuLo = std::atof(v.c_str());
    else if (k == "--z-mu-hi") o.zMuHi = std::atof(v.c_str());
    else {
      std::cerr << "unknown option " << k << "\n";
      return false;
    }
  }
  if (o.zbFile.empty() || o.zFile.empty() || o.weights.empty()) {
    std::cerr << "--zb-file, --z-file and --weights are required\n";
    return false;
  }
  return true;
}

// Reads the towers of one sample. If dimuonBranch is non empty, events with
// DiMuonPt <= 0 (no selected Z) are skipped. If passBranch is non empty, events
// with that flag false are skipped.
bool load(const std::string& files, const std::string& treeName, const std::string& prefix,
          const std::string& dimuonBranch, const std::string& passBranch, long maxEvents,
          double muLo, double muHi, const jfexpu::Weights& weights, jfexpu::Sample& out) {
  TChain chain(treeName.c_str());
  for (const auto& f : split(files, ',')) chain.Add(f.c_str());
  if (chain.GetEntries() <= 0) {
    std::cerr << "no entry found for '" << files << "' (tree " << treeName << ")\n";
    return false;
  }
  TTreeReader reader(&chain);
  TTreeReaderArray<float> etMeV(reader, (prefix + "_et_MeV").c_str());
  TTreeReaderArray<float> eta(reader, (prefix + "_eta").c_str());
  TTreeReaderArray<float> phi(reader, (prefix + "_phi").c_str());
  TTreeReaderArray<int> src(reader, (prefix + "_calosource").c_str());
  TTreeReaderArray<int> simId(reader, (prefix + "_SimID").c_str());
  TTreeReaderValue<double>* pt = nullptr;
  if (!dimuonBranch.empty()) pt = new TTreeReaderValue<double>(reader, dimuonBranch.c_str());
  TTreeReaderValue<std::vector<bool>>* pass = nullptr;  // PassZB is a vector<bool> in jFEXMet.cxx
  if (!passBranch.empty()) pass = new TTreeReaderValue<std::vector<bool>>(reader, passBranch.c_str());
  const bool useMu = (muHi > muLo);
  TTreeReaderArray<float>* mu = nullptr;  // ActualMu is a vector<float>, first element used
  if (useMu) mu = new TTreeReaderArray<float>(reader, "ActualMu");
  if (maxEvents > 0) reader.SetEntriesRange(0, maxEvents);

  long nRead = 0, nKept = 0;
  while (reader.Next()) {
    if (reader.GetEntryStatus() != TTreeReader::kEntryValid) {
      std::cerr << "problem reading entry " << nRead << " (branch name or type mismatch?)\n";
      delete pt;
      delete pass;
      delete mu;
      return false;
    }
    ++nRead;
    if (etMeV.GetSize() == 0) continue;  // e.g. prescaled data towers: no tower in this event
    if (pass && (**pass).empty()) continue;
    if (pass && !(**pass)[0]) continue;
    if (useMu) {
      if (mu->GetSize() == 0) continue;
      const double m = (*mu)[0];
      if (m < muLo || m >= muHi) continue;
    }
    double ptGeV = -1.0;
    if (pt) {
      ptGeV = **pt / 1000.0;
      if (ptGeV <= 0.0) continue;
    }
    for (std::size_t k = 0; k < etMeV.GetSize(); ++k)
      out.ts.addTower(static_cast<int>(etMeV[k]), eta[k], phi[k], src[k], simId[k], weights);
    out.ts.endEvent();
    out.ptGeV.push_back(ptGeV);
    ++nKept;
  }
  delete pt;
  delete pass;
  delete mu;
  std::printf("  %-40s read %ld entries, kept %ld events, %zu towers (~%.0f MB)\n", files.c_str(),
              nRead, nKept, out.ts.nTowers(),
              static_cast<double>(out.ts.nTowers()) * sizeof(jfexpu::Tower) / 1.0e6);
  return nKept > 0;
}

}  // namespace

int main(int argc, char** argv) {
  Options o;
  if (!parse(argc, argv, o)) return 1;

  jfexpu::Weights weights;
  if (!weights.load(o.weights)) {
    std::cerr << "cannot read weights " << o.weights << "\n";
    return 1;
  }

  jfexpu::ScanSetup setup;
  setup.etaMode = (o.eta == "buggy") ? jfexpu::EtaMode::Buggy : jfexpu::EtaMode::Fixed;
  setup.fw = (o.arith != "float");
  setup.larMev = o.larMev;
  setup.tileMev = o.tileMev;
  setup.ptLo = o.ptLo;
  setup.ptHi = o.ptHi;
  setup.maxCount = o.maxCount;

  jfexpu::RefKind ref = jfexpu::RefKind::Db;
  if (o.ref == "none") ref = jfexpu::RefKind::None;
  else if (o.ref == "defaults") ref = jfexpu::RefKind::Defaults;
  else if (o.ref != "db") {
    std::cerr << "--ref must be none, defaults or db\n";
    return 1;
  }

  jfexpu::Counts start = jfexpu::countsFromParams(jfexpu::runCounts());
  if (!o.start.empty()) {
    const auto v = split(o.start, ',');
    if (v.size() != 8) {
      std::cerr << "--start needs 8 integers: lowEm,lowTrex,lowHadLar,lowFcal,highEm,highTrex,highHadLar,highFcal\n";
      return 1;
    }
    for (int i = 0; i < 8; ++i) start[i] = std::atoi(v[i].c_str());
  }
  if (!jfexpu::valid(start, setup)) {
    std::cerr << "invalid start point (need 0 <= low < high <= " << o.maxCount << ")\n";
        std::cerr << "  got, in the order lowEm,lowTrex,lowHadLar,lowFcal,highEm,highTrex,highHadLar,highFcal:";
    for (int i = 0; i < 8; ++i) std::cerr << " " << start[i];
    std::cerr << "\n";
    return 1;
  }

  std::printf("Loading samples\n");
  jfexpu::Sample zb, z;
  if (!load(o.zbFile, o.zbTree, o.prefix, "", o.zbPassBranch, o.maxEvents, o.zbMuLo, o.zbMuHi, weights, zb)) return 1;
  if (!load(o.zFile, o.zTree, o.prefix, o.dimuonBranch, "", o.maxEvents, o.zMuLo, o.zMuHi, weights, z)) return 1;
  if (zb.ts.nDuplicates() + z.ts.nDuplicates())
    std::printf("warning: %zu duplicated towers dropped\n", zb.ts.nDuplicates() + z.ts.nDuplicates());
  if (zb.ts.nMissingWeights() + z.ts.nMissingWeights())
    std::printf("warning: %zu towers without weight (weight 0 used)\n",
                zb.ts.nMissingWeights() + z.ts.nMissingWeights());
  if (zb.ts.nEvents() < 200 || z.ts.nEvents() < 200)
    std::printf("warning: very few events, the train/validation split will be noisy\n");

  std::printf("\nReference algorithm: %s\nStart point of the scan: %s\n", jfexpu::refName(ref),
              jfexpu::countsToString(start).c_str());
  std::printf("Counts to MeV: LAr %d MeV/count, Tile %d MeV/count\n",
              o.larMev, o.tileMev);

  int rc = 0;
  for (const auto& thrStr : split(o.refThresholds, ',')) {
    const double tRef = std::atof(thrStr.c_str());
    std::printf("\n=========== T_ref = %.1f GeV ===========\n", tRef);
    const std::vector<double> metRefTrain = jfexpu::refMet(zb, ref, setup, jfexpu::Split::Train);
    const double target = jfexpu::fractionAbove(metRefTrain, tRef);
    std::printf("  target fraction on train ZB = %.5f\n", target);
    if (target <= 0.0 || target >= 1.0) {
      std::printf("  trivial target (0 or 1), skipping this threshold\n");
      rc = 2;
      continue;
    }
    jfexpu::ScanOutput res =
        jfexpu::coordinateDescent(start, zb, z, target, setup, o.maxIter, o.step, true);
    std::printf("  evaluations: %zu\n  best: %s\n", res.nEval,
                jfexpu::countsToString(res.best).c_str());

    std::FILE* csv = nullptr;
    if (!o.outCsv.empty()) {
      char name[1024];
      std::snprintf(name, sizeof(name), "%s_Tref%.0f.csv", o.outCsv.c_str(), tRef);
      csv = std::fopen(name, "w");
    }
    jfexpu::validate(res.best, ref, tRef, zb, z, setup, target, true, csv);
    if (csv) std::fclose(csv);

    if (!o.coolinitIn.empty()) {
      char name[1024];
      std::snprintf(name, sizeof(name), "%s_Tref%.0f", o.coolinitOut.c_str(), tRef);
      const int n = jfexpu::rewriteCoolinit(o.coolinitIn, name, res.best);
      std::printf("  coolinit written: %s (%d keys replaced, 8 expected)\n", name, n);
    }
  }
  return rc;
}