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
#include <algorithm>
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
  // 1 or 2 folds: 2 = the fit is done twice, train on even / validate on odd and the reverse, and the
  // validation results (disjoint halves) are combined: every event is validated by a fit that did not see it.
  int folds = 2;
  // reweight ZB and Z in ActualMu so that both have the same mu distribution (instead of / on top of the windows)
  bool muReweight = false;
  double muBin = 5.0;
  std::string fix;      // "name=value,..." coordinates frozen at a value (names as in --start)
  bool scanAlpha = false;  // also scan the 9 factors on PileUpWeight per region (JFexPuReplica.h, kNAlpha)
  std::string alphaStart;  // "a0,...,a8" starting factors (floats, 1 = file weights)
  bool evalOnly = false;  // evaluate the --start (and --fix) set on all events without any fit
  bool muDiag = true;  // table of ActualMu (and of the pass flag) of every sample
  // > 0: no ZeroBias file; the events of the Z file with pT(Z) < this (GeV) are the pseudo ZeroBias used for the rate,
  // the others are the signal sample (efficiency). The Z mu window applies to both. Use it on MC (no ZB MC).
  double pseudoZbPt = 0.0;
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
    else if (k == "--folds") o.folds = std::atoi(v.c_str());
    else if (k == "--mu-reweight") o.muReweight = (std::atoi(v.c_str()) != 0);
    else if (k == "--mu-bin") o.muBin = std::atof(v.c_str());
    else if (k == "--fix") o.fix = v;
    else if (k == "--scan-alpha") o.scanAlpha = (std::atoi(v.c_str()) != 0);
    else if (k == "--alpha") o.alphaStart = v;
    else if (k == "--eval-only") o.evalOnly = (std::atoi(v.c_str()) != 0);
    else if (k == "--pseudo-zb-pt") o.pseudoZbPt = std::atof(v.c_str());
    else if (k == "--mu-diag") o.muDiag = (std::atoi(v.c_str()) != 0);
    else {
      std::cerr << "unknown option " << k << "\n";
      return false;
    }
  }
  if (o.folds < 1 || o.folds > 2 || o.muBin <= 0.0) {
    std::cerr << "--folds must be 1 or 2 and --mu-bin > 0\n";
    return false;
  }
  if ((o.zbFile.empty() && o.pseudoZbPt <= 0.0) || o.zFile.empty() || o.weights.empty()) {
    std::cerr << "--zb-file (not needed with --pseudo-zb-pt), --z-file and --weights are required\n";
    return false;
  }
  return true;
}

// Reads the towers of one sample. If dimuonBranch is non empty, events with
// DiMuonPt <= 0 (no selected Z) are skipped. If passBranch is non empty, events
// with that flag false are skipped.
bool load(const std::string& files, const std::string& treeName, const std::string& prefix,
          const std::string& dimuonBranch, const std::string& passBranch, long maxEvents,
          double muLo, double muHi, bool readMu, double ptMin, double ptMax, const jfexpu::Weights& weights,
          jfexpu::Sample& out) {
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
  if (useMu || readMu) mu = new TTreeReaderArray<float>(reader, "ActualMu");
  // table per slice of mu of 10: entries read, flag true, kept (flag = pass branch if any)
  const int nTab = 30;
  std::vector<long> tRead(nTab, 0), tFlag(nTab, 0), tKept(nTab, 0);
  auto tbin = [&](double m) { return std::max(0, std::min(nTab - 1, static_cast<int>(std::floor(m / 10.0)))); };
  if (maxEvents > 0) reader.SetEntriesRange(0, maxEvents);

  long nRead = 0, nKept = 0;
  long nNoTower = 0, nPassEmpty = 0, nPassFalse = 0, nNoMu = 0, nMuOut = 0, nNoZ = 0, nPtOut = 0;
  double muMin = 1e9, muMax = -1e9;
  while (reader.Next()) {
    if (reader.GetEntryStatus() != TTreeReader::kEntryValid) {
      std::cerr << "problem reading entry " << nRead << " (branch name or type mismatch?)\n";
      delete pt;
      delete pass;
      delete mu;
      return false;
    }
    ++nRead;
    if (useMu && mu->GetSize() > 0) {
      muMin = std::min(muMin, static_cast<double>((*mu)[0]));
      muMax = std::max(muMax, static_cast<double>((*mu)[0]));
    }
    const int tb = (mu && mu->GetSize() > 0) ? tbin((*mu)[0]) : -1;
    if (tb >= 0) ++tRead[tb];
    if (etMeV.GetSize() == 0) {  // e.g. prescaled data towers: no tower in this event
      ++nNoTower;
      continue;
    }
    if (pass && (**pass).empty()) {
      ++nPassEmpty;
      continue;
    }
    if (pass && !(**pass)[0]) {
      ++nPassFalse;
      continue;
    }
    if (tb >= 0) ++tFlag[tb];
    if (useMu) {
      if (mu->GetSize() == 0) {
        ++nNoMu;
        continue;
      }
      const double m = (*mu)[0];
      if (m < muLo || m >= muHi) {
        ++nMuOut;
        continue;
      }
    }
    double ptGeV = -1.0;
    if (pt) {
      ptGeV = **pt / 1000.0;
      if (ptGeV <= 0.0) {
        ++nNoZ;
        continue;
      }
      if ((ptMin > 0.0 && ptGeV < ptMin) || (ptMax > 0.0 && ptGeV >= ptMax)) {  // pseudo ZeroBias / signal split
        ++nPtOut;
        continue;
      }
    }
    for (std::size_t k = 0; k < etMeV.GetSize(); ++k)
      out.ts.addTower(static_cast<int>(etMeV[k]), eta[k], phi[k], src[k], simId[k], weights);
    out.ts.endEvent();
    out.ptGeV.push_back(ptGeV);
    if (mu) out.mu.push_back(mu->GetSize() > 0 ? static_cast<double>((*mu)[0]) : -1.0);
    if (tb >= 0) ++tKept[tb];
    ++nKept;
  }
  delete pt;
  delete pass;
  delete mu;
  std::printf("  %-40s read %ld entries, kept %ld events, %zu towers (~%.0f MB)\n", files.c_str(),
              nRead, nKept, out.ts.nTowers(),
              static_cast<double>(out.ts.nTowers()) * sizeof(jfexpu::Tower) / 1.0e6);
  if (ptMin > 0.0 || ptMax > 0.0)
    std::printf("    pT(Z) selection [%.1f, %s) GeV: %ld events outside\n", ptMin, ptMax > 0.0 ? std::to_string(ptMax).c_str() : "inf", nPtOut);
  std::printf("    rejected: no tower %ld, %s empty %ld, %s false %ld, no ActualMu %ld, outside mu window %ld, no Z (pT <= 0) %ld\n",
              nNoTower, passBranch.empty() ? "pass flag" : passBranch.c_str(), nPassEmpty,
              passBranch.empty() ? "pass flag" : passBranch.c_str(), nPassFalse, nNoMu, nMuOut, nNoZ);
  if (mu && !tRead.empty()) {
    long totRead = 0;
    for (long v : tRead) totRead += v;
    if (totRead > 0) {
      std::printf("    ActualMu table (slices of 10): entries with ActualMu | %s | kept (all cuts)\n",
                  passBranch.empty() ? "no flag" : (std::string("flag ") + passBranch + " true and towers present").c_str());
      for (int b = 0; b < nTab; ++b)
        if (tRead[b] > 0)
          std::printf("      mu %3d-%3d  %7ld  %7ld (%5.1f %%)  %7ld\n", 10 * b, 10 * b + 10, tRead[b], tFlag[b],
                      100.0 * static_cast<double>(tFlag[b]) / static_cast<double>(tRead[b]), tKept[b]);
    }
  }
  if (useMu && muMax >= muMin)
    std::printf("    ActualMu[0] seen in the first %ld entries: %.1f to %.1f, window [%.1f, %.1f)\n", nRead, muMin, muMax, muLo, muHi);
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
  setup.alphaScan = o.scanAlpha;
  if (!o.alphaStart.empty()) {
    const auto av = split(o.alphaStart, ',');
    if (static_cast<int>(av.size()) != jfexpu::kNAlpha) {
      std::cerr << "--alpha needs " << jfexpu::kNAlpha << " values (regions: EM<1.6, EM1.6-2.4, EM>=2.4, Tile<1.0, Tile>=1.0, HadLar<2.4, HadLar>=2.4, FCAL<3.8, FCAL>=3.8)\n";
      return 1;
    }
    for (int i = 0; i < jfexpu::kNAlpha; ++i)
      start[8 + i] = static_cast<int>(std::lround(std::atof(av[i].c_str()) * jfexpu::kAlphaOne));
  }
  if (!o.start.empty()) {
    const auto v = split(o.start, ',');
    if (v.size() != 8) {
      std::cerr << "--start needs 8 integers: lowEm,lowTrex,lowHadLar,lowFcal,highEm,highTrex,highHadLar,highFcal\n";
      return 1;
    }
    for (int i = 0; i < 8; ++i) start[i] = std::atoi(v[i].c_str());
  }
  if (!o.fix.empty()) {
    static const char* names[8 + jfexpu::kNAlpha] = {"lowEm", "lowTrex", "lowHadLar", "lowFcal", "highEm", "highTrex",
                                                     "highHadLar", "highFcal", "aEmCentral", "aEmMid", "aEmFwd", "aTileCentral",
                                                     "aTileOuter", "aHadLarMid", "aHadLarFwd", "aFcalLow", "aFcalHigh"};
    for (const auto& item : split(o.fix, ',')) {
      const auto kv = split(item, '=');
      int idx = -1;
      if (kv.size() == 2)
        for (int i = 0; i < 8 + jfexpu::kNAlpha; ++i)
          if (kv[0] == names[i]) idx = i;
      if (idx < 0) {
        std::cerr << "--fix: bad item '" << item << "' (expected name=value; thresholds in counts: lowEm lowTrex lowHadLar lowFcal highEm highTrex highHadLar highFcal;\n"
                     "       factors on PileUpWeight as floats: aEmCentral aEmMid aEmFwd aTileCentral aTileOuter aHadLarMid aHadLarFwd aFcalLow aFcalHigh)\n";
        return 1;
      }
      if (idx < 8) {
        start[idx] = std::atoi(kv[1].c_str());
        std::printf("coordinate %s frozen at %d\n", names[idx], start[idx]);
      } else {
        start[idx] = static_cast<int>(std::lround(std::atof(kv[1].c_str()) * jfexpu::kAlphaOne));
        std::printf("coordinate %s frozen at %.3f (%d/32)\n", names[idx], static_cast<double>(start[idx]) / jfexpu::kAlphaOne, start[idx]);
      }
      setup.frozen[idx] = true;
    }
  }
  {
    bool alphaUsed = setup.alphaScan;
    for (int i = 0; i < jfexpu::kNAlpha; ++i)
      if (start[8 + i] != jfexpu::kAlphaOne) alphaUsed = true;
    if (alphaUsed && !setup.fw) {
      std::cerr << "the factors on PileUpWeight need the firmware arithmetic (--arith fw)\n";
      return 1;
    }
  }
  if (!jfexpu::valid(start, setup)) {
    std::cerr << "invalid start point (need 0 <= low < high <= " << o.maxCount << ")\n";
    std::cerr << "  got, in the order lowEm,lowTrex,lowHadLar,lowFcal,highEm,highTrex,highHadLar,highFcal:";
    for (int i = 0; i < 8; ++i) std::cerr << " " << start[i];
    std::cerr << "  (alpha in 1/32:";
    for (int i = 0; i < jfexpu::kNAlpha; ++i) std::cerr << " " << start[8 + i];
    std::cerr << ")";
    std::cerr << "\n";
    return 1;
  }

  std::printf("Loading samples\n");
  jfexpu::Sample zb, z;
  const bool readMu = o.muDiag || o.muReweight;
  if (o.pseudoZbPt > 0.0) {
    if (o.pseudoZbPt > o.ptLo)
      std::printf("warning: --pseudo-zb-pt %.1f is above the efficiency window start %.1f: the two samples would not be disjoint in the window\n",
                  o.pseudoZbPt, o.ptLo);
    std::printf("PSEUDO ZeroBias: Z events with pT(Z) < %.1f GeV give the rate, the others the efficiency (file %s)\n", o.pseudoZbPt,
                o.zFile.c_str());
    if (!load(o.zFile, o.zTree, o.prefix, o.dimuonBranch, "", o.maxEvents, o.zMuLo, o.zMuHi, readMu, 0.0, o.pseudoZbPt, weights, zb)) return 1;
    if (!load(o.zFile, o.zTree, o.prefix, o.dimuonBranch, "", o.maxEvents, o.zMuLo, o.zMuHi, readMu, o.pseudoZbPt, 0.0, weights, z)) return 1;
  } else {
    if (!load(o.zbFile, o.zbTree, o.prefix, "", o.zbPassBranch, o.maxEvents, o.zbMuLo, o.zbMuHi, readMu, 0.0, 0.0, weights, zb)) return 1;
    if (!load(o.zFile, o.zTree, o.prefix, o.dimuonBranch, "", o.maxEvents, o.zMuLo, o.zMuHi, readMu, 0.0, 0.0, weights, z)) return 1;
  }
  if (o.muReweight && !jfexpu::reweightInMu(zb, z, o.muBin)) return 1;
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
  if (o.evalOnly) {
    // No fit: the set given by --start / --fix is evaluated on ALL events (T_new matched on all ZB, efficiency on all Z)
    // and on each parity half separately. If the set was chosen from a previous fit on these same events the numbers
    // are optimistic: use it to compare candidates, and confirm on independent data.
    const jfexpu::Params pSet = jfexpu::toMev(start, setup);
    std::printf("\nEVALUATION ONLY (no fit): %s\n", jfexpu::countsToString(start).c_str());
    if (!o.coolinitIn.empty()) {
      const std::string name = o.coolinitOut + "_eval";
      const int n = jfexpu::rewriteCoolinit(o.coolinitIn, name, start);
      std::printf("coolinit written: %s (%d keys replaced, 8 expected; HadHec pair and everything else unchanged)\n", name.c_str(), n);
    }
    for (const auto& thrStr : split(o.refThresholds, ',')) {
      const double tRef = std::atof(thrStr.c_str());
      std::printf("\n=========== T_ref = %.1f GeV ===========\n", tRef);
      double gSum = 0.0, eSq = 0.0;
      for (int part = 0; part < 3; ++part) {  // 0 = all, 1 = even half, 2 = odd half
        const int par = part == 0 ? -1 : part - 1;
        std::vector<double> mRef, zRef;
        {
          // same reference definition as in the scan
          jfexpu::ScanSetup tmp = setup;
          tmp.trainParity = (par < 0) ? 0 : par;
          const jfexpu::Split sp = (par < 0) ? jfexpu::Split::All : jfexpu::Split::Train;
          mRef = jfexpu::refMet(zb, ref, tmp, sp);
          zRef = jfexpu::refMet(z, ref, tmp, sp);
        }
        const double rateRef = jfexpu::fractionAbove(mRef, tRef, zb.weights());
        const std::vector<double> mNew = jfexpu::metOf(zb.ts, &pSet, setup, par, setup.fw);
        const std::vector<double> zNew = jfexpu::metOf(z.ts, &pSet, setup, par, setup.fw);
        const double tNew = jfexpu::thresholdForFraction(mNew, rateRef, zb.weights());
        const double rateNew = jfexpu::fractionAbove(mNew, tNew, zb.weights());
        const auto eRef = jfexpu::efficiencyWindow(zRef, z.ptGeV, tRef, setup.ptLo, setup.ptHi, z.weights());
        const auto eNew = jfexpu::efficiencyWindow(zNew, z.ptGeV, tNew, setup.ptLo, setup.ptHi, z.weights());
        const double gain = eNew.eff - eRef.eff;
        const double err = std::sqrt(eNew.err * eNew.err + eRef.err * eRef.err);
        const double nAbove = rateRef * jfexpu::effectiveCount(mRef, zb.weights());
        std::printf("  %-10s rate ref %.5f (%.0f ZB events above T_ref)  rate new %.5f  T_new %.2f GeV   eff ref %.4f+-%.4f  eff new %.4f+-%.4f  gain %+.4f +- %.4f\n",
                    part == 0 ? "all" : (part == 1 ? "even half" : "odd half"), rateRef, nAbove, rateNew, tNew, eRef.eff,
                    eRef.err, eNew.eff, eNew.err, gain, err);
        if (part == 0 && nAbove < 30.0)
          std::printf("  WARNING: only %.1f ZB events above T_ref: the rate (and so T_new and the gain) is dominated by statistical fluctuations\n", nAbove);
        if (part > 0) {
          gSum += gain;
          eSq += err * err;
        }
      }
      std::printf("  mean of the two halves = %+.4f +- %.4f\n", gSum / 2.0, std::sqrt(eSq) / 2.0);
    }
    return 0;
  }
  for (const auto& thrStr : split(o.refThresholds, ',')) {
    const double tRef = std::atof(thrStr.c_str());
    std::printf("\n=========== T_ref = %.1f GeV ===========\n", tRef);

    struct FoldOut {
      jfexpu::Counts best;
      jfexpu::Validation val;
      bool ok = false;
    };
    std::vector<FoldOut> outs;

    for (int fold = 0; fold < o.folds; ++fold) {
      setup.trainParity = fold;  // fold 0: train even / validate odd, fold 1: the reverse
      if (o.folds > 1)
        std::printf("\n  ---- fold %d: train on %s events, validate on %s events ----\n", fold,
                    fold == 0 ? "even" : "odd", fold == 0 ? "odd" : "even");
      const std::vector<double> metRefTrain = jfexpu::refMet(zb, ref, setup, jfexpu::Split::Train);
      const double target = jfexpu::fractionAbove(metRefTrain, tRef, zb.weights());
      const double nTrainZb = jfexpu::effectiveCount(metRefTrain, zb.weights());
      const double nTarget = target * nTrainZb;
      std::printf("  target fraction on train ZB = %.5f  (= %.1f events out of %.0f%s)\n", target, nTarget,
                  nTrainZb, zb.weights() ? " effective" : "");
      if (nTarget < 30.0)
        std::printf("  WARNING: only %.1f ZB events above T_ref in the train half. The rate is known to about %.0f %%\n"
                    "           and the result is dominated by statistical fluctuations. Use a lower T_ref (target of at least\n"
                    "           30 events) or more ZeroBias events.\n",
                    nTarget, nTarget > 0 ? 100.0 / std::sqrt(nTarget) : 100.0);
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
        std::snprintf(name, sizeof(name), "%s_Tref%.0f_fold%d.csv", o.outCsv.c_str(), tRef, fold);
        csv = std::fopen(name, "w");
      }
      FoldOut fo;
      fo.best = res.best;
      fo.val = jfexpu::validate(res.best, ref, tRef, zb, z, setup, target, true, csv);
      fo.ok = true;
      if (csv) std::fclose(csv);
      outs.push_back(fo);

      if (!o.coolinitIn.empty()) {
        char name[1024];
        std::snprintf(name, sizeof(name), "%s_Tref%.0f_fold%d", o.coolinitOut.c_str(), tRef, fold);
        const int n = jfexpu::rewriteCoolinit(o.coolinitIn, name, res.best);
        for (int i = 0; i < jfexpu::kNAlpha; ++i)
          if (res.best[8 + i] != jfexpu::kAlphaOne) {
            std::printf("  NOTE: the factors on PileUpWeight are NOT written in the coolinit yet (thresholds only)\n");
            break;
          }
        std::printf("  coolinit written: %s (%d keys replaced, 8 expected)\n", name, n);
      }
    }

    if (outs.empty()) continue;
    std::printf("\n  ---- summary T_ref = %.1f GeV (efficiency in [%.0f,%.0f) GeV, validation halves) ----\n", tRef,
                o.ptLo, o.ptHi);
    std::printf("  fold   best thresholds                                                 eff_ref          eff_new          gain\n");
    double gainMSum = 0.0, errMSq = 0.0;
    double gainSum = 0.0, errSq = 0.0;
    for (std::size_t f = 0; f < outs.size(); ++f) {
      const auto& v = outs[f].val;
      const double gain = v.effNewVal.eff - v.effRefVal.eff;
      // the two efficiencies are measured on the same events (positively correlated): this error is conservative
      const double err = std::sqrt(v.effNewVal.err * v.effNewVal.err + v.effRefVal.err * v.effRefVal.err);
      gainSum += gain;
      errSq += err * err;
      {
        const double gm = v.effNewValMatched.eff - v.effRefVal.eff;
        const double em = std::sqrt(v.effNewValMatched.err * v.effNewValMatched.err + v.effRefVal.err * v.effRefVal.err);
        gainMSum += gm;
        errMSq += em * em;
      }
      std::printf("  %zu      %-60s  %.4f+-%.4f   %.4f+-%.4f   %+.4f +- %.4f\n", f,
                  jfexpu::countsToString(outs[f].best).c_str(), v.effRefVal.eff, v.effRefVal.err,
                  v.effNewVal.eff, v.effNewVal.err, gain, err);
    }
    const double n = static_cast<double>(outs.size());
    std::printf("  combined gain (mean of the folds) = %+.4f +- %.4f  (%.1f sigma, conservative error)\n", gainSum / n,
                std::sqrt(errSq) / n, errSq > 0 ? (gainSum / n) / (std::sqrt(errSq) / n) : 0.0);
    std::printf("  combined gain with T_new re-tuned on the validation ZB (same rate as ref) = %+.4f +- %.4f\n",
                gainMSum / static_cast<double>(outs.size()), std::sqrt(errMSq) / static_cast<double>(outs.size()));
    if (outs.size() == 2) {
      int maxDiff = 0;
      for (int k = 0; k < 8; ++k) maxDiff = std::max(maxDiff, std::abs(outs[0].best[k] - outs[1].best[k]));
      std::printf("  largest difference between the two fitted thresholds sets: %d counts%s\n", maxDiff,
                  maxDiff > 8 ? "  -> the solution is not stable, do not use these values as they are" : "");
    }
  }
  return rc;
}