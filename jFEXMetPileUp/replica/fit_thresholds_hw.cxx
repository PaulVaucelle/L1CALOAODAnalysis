// fit_thresholds_hw.cxx
//
// Fit of the 8 pile-up thresholds (counts of the coolinit JfexSystemSettings) so that the
// replica (JFexPuReplica.h) reproduces the jFEX_MET branch (hardware TOBs or resim) event by event.
//
// Objective, in GeV, computed on the train half (even events):
//     sigma68(diff) + 2 * |median(diff)|        with diff = MET(replica) - MET(jFEX_MET)
// sigma68 = half of the 16%-84% interval of diff: robust against the tails.
// The validation half (odd events) is only used to report the result, never to choose.
//
// The search is a coordinate descent with steps 4, 2, 1 counts (Tile: steps of 1 count only,
// since one Tile count is 500 MeV). At the end, a sensitivity table shows how the objective
// moves when each parameter is shifted alone: a flat row means the data do not constrain it.
//
// Build (needs ROOT):
//   g++ -O2 -std=c++17 -ffp-contract=off fit_thresholds_hw.cxx -o fit_thresholds_hw $(root-config --cflags --libs)
// Run:
//   ./fit_thresholds_hw FILE.root --weights simID_weights.txt --prefix jTower --max-events 2000
//        --eta-mode buggy --out-csv fit_history.csv
// Options:
//   --tree T            tree name (default MetTree)
//   --prefix P          jTower or jTower_data (default jTower)
//   --weights W         weight file (required)
//   --max-events N      number of entries read (default 2000, <= 0: all)
//   --eta-mode M        fixed (default, validated) or buggy
//   --region-mode R     float (default) or intabs: abs(float eta) in getTowerRegion taken as int abs
//   --hec-mode H        none (default), overlap or all: which HEC towers use the HadHecOverlap pair (see JFexPuReplica.h);
//                       the pair is fitted only when the mode is not none
//   --no-fit            only evaluate the start values (no descent)
//   --start LIST        8 (or 10, with lowHec highHec) comma separated counts: low Em, low HadTrex, low HadLar, low Fcal,
//                       high Em, high HadTrex, high HadLar, high Fcal (default: the values printed by the job that made the sample, EM 20/80 ...)
//   --out-csv F         history of the accepted steps
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "TFile.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderArray.h"

#include "../include/JFexPuReplica.h"

namespace {

using Counts = std::array<int, 10>;  // low[4], high[4], group order: Em, HadTrex, HadLar, Fcal; then lowHec, highHec

const char* kNames[10] = {"lowEm", "lowHadTrex", "lowHadLar", "lowFcal", "highEm", "highHadTrex", "highHadLar", "highFcal", "lowHec", "highHec"};

jfexpu::Params toMev(const Counts& c) {
  jfexpu::Params counts{};
  for (int g = 0; g < 4; ++g) {
    counts.low[g] = c[g];
    counts.high[g] = c[4 + g];
  }
  counts.puNc = 0;
  counts.hecLow = c[8];
  counts.hecHigh = c[9];
  return jfexpu::dbCountsToMeV(counts);  // 25 MeV per count (LAr), 500 MeV per count (Tile)
}

// same thresholds but left in counts, for the firmware arithmetic (metGeVFw)
jfexpu::Params toCounts(const Counts& c) {
  jfexpu::Params counts;
  for (int g = 0; g < 4; ++g) {
    counts.low[g] = c[g];
    counts.high[g] = c[4 + g];
  }
  counts.puNc = 0;
  counts.hecLow = c[8];
  counts.hecHigh = c[9];
  return counts;
}

bool valid(const Counts& c) {
  for (int g = 0; g < 4; ++g) {
    if (c[g] < 0) return false;
    if (c[4 + g] <= c[g]) return false;
  }
  if (c[8] < 0 || c[9] <= c[8]) return false;
  return true;
}

std::string toString(const Counts& c) {
  std::ostringstream os;
  os << "low[" << c[0] << "," << c[1] << "," << c[2] << "," << c[3] << "] high[" << c[4] << "," << c[5] << "," << c[6]
     << "," << c[7] << "] hec[" << c[8] << "," << c[9] << "]";
  return os.str();
}

struct Stats {
  std::size_t n = 0;
  double median = 0, sigma68 = 0, meanAbs = 0, frac2 = 0;
  double objective = 1e9;
};

Stats computeStats(const std::vector<double>& met, const std::vector<float>& ref) {
  std::vector<double> d;
  double sumAbs = 0;
  std::size_t nClose = 0;
  for (std::size_t i = 0; i < met.size(); ++i) {
    if (!(std::isfinite(ref[i]) && ref[i] > 0)) continue;
    const double x = met[i] - ref[i];
    d.push_back(x);
    sumAbs += std::fabs(x);
    if (std::fabs(x) < 2.0) ++nClose;
  }
  Stats s;
  s.n = d.size();
  if (d.size() < 10) return s;
  std::sort(d.begin(), d.end());
  s.median = d[d.size() / 2];
  s.sigma68 = 0.5 * (d[static_cast<std::size_t>(0.84 * d.size())] - d[static_cast<std::size_t>(0.16 * d.size())]);
  s.meanAbs = sumAbs / d.size();
  s.frac2 = static_cast<double>(nClose) / d.size();
  s.objective = s.sigma68 + 2.0 * std::fabs(s.median);
  return s;
}

std::vector<int> parseList(const std::string& s) {
  std::vector<int> out;
  std::stringstream ss(s);
  std::string item;
  while (std::getline(ss, item, ',')) out.push_back(std::atoi(item.c_str()));
  return out;
}

void printStats(const char* label, const Stats& s) {
  std::printf("  %-12s n=%zu  median=%+.3f  sigma68=%.3f  mean|diff|=%.3f  frac|diff|<2 GeV=%.3f  objective=%.3f\n", label,
              s.n, s.median, s.sigma68, s.meanAbs, s.frac2, s.objective);
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) {
    std::cerr << "usage: fit_thresholds_hw FILE.root --weights W [--tree T] [--prefix P] [--max-events N] "
                 "[--eta-mode buggy|fixed] [--start a,b,c,d,e,f,g,h] [--out-csv F]\n";
    return 1;
  }
  const std::string file = argv[1];
  std::string treeName = "MetTree", prefix = "jTower", weightsPath, etaModeStr = "fixed", regionModeStr = "float", hecModeStr = "none", arithStr = "fw", metStage = "tob", csvPath, startStr;
  jfexpu::FwMetOpts fwOpts;
  bool noFit = false;
  long maxEvents = 2000;
  for (int i = 2; i < argc; i += 2) {
    const std::string key = argv[i];
    if (key == "--no-fit") {
      noFit = true;
      i -= 1;  // flag without value
      continue;
    }
    if (i + 1 >= argc) {
      std::cerr << "missing value for " << key << "\n";
      return 1;
    }
    const std::string val = argv[i + 1];
    if (key == "--tree") treeName = val;
    else if (key == "--prefix") prefix = val;
    else if (key == "--weights") weightsPath = val;
    else if (key == "--max-events") maxEvents = std::atol(val.c_str());
    else if (key == "--eta-mode") etaModeStr = val;
    else if (key == "--region-mode") regionModeStr = val;
    else if (key == "--hec-mode") hecModeStr = val;
    else if (key == "--met-stage") metStage = val;  // plain | trig (int cos/sin) | tob (int cos/sin + TOB floor)
    else if (key == "--res") fwOpts.resMeV = std::atoi(val.c_str());
    else if (key == "--hemi-flip") fwOpts.hemiFlip = (val != "0");
    else if (key == "--arith") arithStr = val;  // float (repo tool) or fw (firmware integer arithmetic)
    else if (key == "--start") startStr = val;
    else if (key == "--out-csv") csvPath = val;
    else {
      std::cerr << "unknown option " << key << "\n";
      return 1;
    }
  }
  if (weightsPath.empty()) {
    std::cerr << "--weights is required\n";
    return 1;
  }
  if (etaModeStr != "buggy" && etaModeStr != "fixed") {
    std::cerr << "--eta-mode must be buggy or fixed\n";
    return 1;
  }
  if (regionModeStr != "float" && regionModeStr != "intabs") {
    std::cerr << "--region-mode must be float or intabs\n";
    return 1;
  }
  if (hecModeStr != "none" && hecModeStr != "overlap" && hecModeStr != "all") {
    std::cerr << "--hec-mode must be none, overlap or all\n";
    return 1;
  }
  const jfexpu::HecMode hmode = (hecModeStr == "overlap") ? jfexpu::HecMode::Overlap
                                : (hecModeStr == "all")   ? jfexpu::HecMode::All
                                                          : jfexpu::HecMode::None;
  const bool useFw = (arithStr == "fw");
  fwOpts.intTrig = (metStage == "trig" || metStage == "tob");
  fwOpts.tobQuant = (metStage == "tob");
  const int nFree = (hmode == jfexpu::HecMode::None) ? 8 : 10;  // the Hec pair is only fitted when it is used
  const jfexpu::EtaMode mode = (etaModeStr == "buggy") ? jfexpu::EtaMode::Buggy : jfexpu::EtaMode::Fixed;
  const jfexpu::RegionMode rmode = (regionModeStr == "intabs") ? jfexpu::RegionMode::IntAbs : jfexpu::RegionMode::Float;

  Counts start;
  {
    const jfexpu::Params db = jfexpu::runCounts();  // values printed by the job that made the sample
    for (int g = 0; g < 4; ++g) {
      start[g] = db.low[g];
      start[4 + g] = db.high[g];
    }
    start[8] = db.hecLow;
    start[9] = db.hecHigh;
  }
  if (!startStr.empty()) {
    const std::vector<int> v = parseList(startStr);
    if (v.size() != 8 && v.size() != 10) {
      std::cerr << "--start needs 8 (or 10 with the Hec pair) comma separated integers\n";
      return 1;
    }
    for (std::size_t k = 0; k < v.size(); ++k) start[k] = v[k];
  }
  if (!valid(start)) {
    std::cerr << "invalid start counts (need 0 <= low < high for each group)\n";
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

  // two tower sets: train (even kept events) and validation (odd kept events)
  jfexpu::TowerSet tsTrain, tsValid;
  std::vector<float> refTrain, refValid;
  std::size_t nKept = 0, nEmpty = 0;
  while (reader.Next()) {
    if (etMeV.GetSize() == 0) {
      ++nEmpty;
      continue;
    }
    const bool isTrain = (nKept % 2 == 0);
    jfexpu::TowerSet& ts = isTrain ? tsTrain : tsValid;
    for (std::size_t k = 0; k < etMeV.GetSize(); ++k)
      ts.addTower(static_cast<int>(etMeV[k]), eta[k], phi[k], src[k], simId[k], weights);
    ts.endEvent();
    (isTrain ? refTrain : refValid).push_back(jfexMet.GetSize() > 0 ? jfexMet[0] : NAN);
    ++nKept;
  }
  std::printf("events with towers: %zu (train %zu, validation %zu), without towers (skipped): %zu\n", nKept,
              tsTrain.nEvents(), tsValid.nEvents(), nEmpty);
  if (tsTrain.nEvents() < 20 || tsValid.nEvents() < 20) {
    std::cerr << "not enough events for a train/validation split\n";
    return 1;
  }
  if (tsTrain.nMissingWeights())
    std::printf("warning: %zu towers without weight (weight 0 used)\n", tsTrain.nMissingWeights());
  std::printf("region mode: %s, hec mode: %s, no-fit: %s\n", regionModeStr.c_str(), hecModeStr.c_str(), noFit ? "yes" : "no");
  std::printf("eta mode: %s, arith: %s, met stage: %s, objective: sigma68 + 2 |median| (GeV), reference: jFEX_MET\n", etaModeStr.c_str(), arithStr.c_str(), metStage.c_str());

  std::map<Counts, Stats> cache;
  long nEval = 0;
  auto evalTrain = [&](const Counts& c) -> Stats {
    auto it = cache.find(c);
    if (it != cache.end()) return it->second;
    Stats s;
    if (useFw) {
      const jfexpu::Params p = toCounts(c);
      s = computeStats(tsTrain.metGeVFw(&p, mode, rmode, -1, fwOpts), refTrain);
    } else {
      const jfexpu::Params p = toMev(c);
      s = computeStats(tsTrain.metGeV(&p, mode, rmode, hmode), refTrain);
    }
    cache[c] = s;
    ++nEval;
    return s;
  };
  auto evalValid = [&](const Counts& c) -> Stats {
    if (useFw) {
      const jfexpu::Params p = toCounts(c);
      return computeStats(tsValid.metGeVFw(&p, mode, rmode, -1, fwOpts), refValid);
    }
    const jfexpu::Params p = toMev(c);
    return computeStats(tsValid.metGeV(&p, mode, rmode, hmode), refValid);
  };

  std::ofstream csv;
  if (!csvPath.empty()) {
    csv.open(csvPath);
    csv << "step,iteration,parameter,";
    for (int k = 0; k < 10; ++k) csv << kNames[k] << ",";
    csv << "median,sigma68,objective\n";
  }

  Counts cur = start;
  Stats curS = evalTrain(cur);
  std::printf("\nstart  %s\n", toString(cur).c_str());
  printStats("train", curS);
  printStats("validation", evalValid(cur));
  if (csv.is_open()) {
    csv << "0,0,start,";
    for (int k = 0; k < 10; ++k) csv << cur[k] << ",";
    csv << curS.median << "," << curS.sigma68 << "," << curS.objective << "\n";
  }

  const Stats startTrain = curS;
  const Stats startValid = evalValid(cur);
  const Counts startCounts = cur;

  int iteration = 0;
  for (int step = 4; step >= 1 && !noFit; step /= 2) {
    for (int sweep = 0; sweep < 20; ++sweep) {
      bool improved = false;
      for (int k = 0; k < nFree; ++k) {
        const bool isTile = (k == 1 || k == 5);
        const int sk = isTile ? 1 : step;
        Counts bestC = cur;
        Stats bestS = curS;
        for (int d : {-2 * sk, -sk, sk, 2 * sk}) {
          Counts c = cur;
          c[k] += d;
          if (!valid(c)) continue;
          const Stats s = evalTrain(c);
          if (s.objective < bestS.objective - 1e-9) {
            bestS = s;
            bestC = c;
          }
        }
        if (bestC != cur) {
          cur = bestC;
          curS = bestS;
          improved = true;
          ++iteration;
          std::printf("  step %d  %-12s -> %s  objective=%.3f (sigma68 %.3f, median %+.3f)\n", step, kNames[k],
                      toString(cur).c_str(), curS.objective, curS.sigma68, curS.median);
          if (csv.is_open()) {
            csv << step << "," << iteration << "," << kNames[k] << ",";
            for (int j = 0; j < 10; ++j) csv << cur[j] << ",";
            csv << curS.median << "," << curS.sigma68 << "," << curS.objective << "\n";
          }
        }
      }
      if (!improved) break;
    }
  }

  std::printf("\nresult after %ld evaluations\n", nEval);
  std::printf("start  %s\n", toString(startCounts).c_str());
  printStats("train", startTrain);
  printStats("validation", startValid);
  std::printf("best   %s\n", toString(cur).c_str());
  printStats("train", curS);
  const Stats bestValid = evalValid(cur);
  printStats("validation", bestValid);

  // sensitivity: shift each parameter alone around the best point
  std::printf("\nsensitivity (objective on train when one parameter is shifted, others at best)\n");
  std::printf("%-12s %7s %7s %7s %7s %7s\n", "parameter", "-2", "-1", "best", "+1", "+2");
  for (int k = 0; k < nFree; ++k) {
    std::printf("%-12s", kNames[k]);
    for (int d = -2; d <= 2; ++d) {
      Counts c = cur;
      c[k] += d;
      if (d == 0) std::printf(" %7.3f", curS.objective);
      else if (!valid(c)) std::printf(" %7s", "-");
      else std::printf(" %7.3f", evalTrain(c).objective);
    }
    std::printf("\n");
  }

  std::printf("\ncounts for the coolinit (JfexSystemSettings):\n");
  const char* groups[4] = {"Em", "HadTrex", "HadLar", "Fcal"};
  for (int g = 0; g < 4; ++g)
    std::printf("  PileUpThresholdLow%s = %d    PileUpThresholdHigh%s = %d\n", groups[g], cur[g], groups[g], cur[4 + g]);
  if (hmode != jfexpu::HecMode::None)
    std::printf("  PileUpThresholdLowHadHecOverlap = %d    PileUpThresholdHighHadHecOverlap = %d\n", cur[8], cur[9]);
  std::printf("\nreading: if the validation sigma68 is much better than the start and the values stay close to the\n"
              "DB ones, the coolinit used here is not exactly the one of the run. If sigma68 stays at ~3 GeV, the\n"
              "residual does not come from these 8 thresholds (weights, noise cut, algorithm details).\n");
  return 0;
}