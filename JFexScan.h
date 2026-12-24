// JFexScan.h
//
// Rate-matched scan engine for the jFEX pile-up thresholds (no ROOT, no Athena).
// Built on top of JFexPuReplica.h.
//
// Principle
//   1. A reference algorithm (no correction, default thresholds, or the DB
//      values) at a reference threshold T_ref fixes a target rate fraction on
//      the ZeroBias (minbias) sample: f = P(MET_ref > T_ref | ZB).
//   2. For a candidate set of thresholds, T_new is the MET threshold that gives
//      the same fraction f on the same ZeroBias sample.
//   3. The figure of merit is the efficiency P(MET_new > T_new | Z->mumu) for
//      events whose dimuon pT is inside [ptLo, ptHi].
//   4. A coordinate descent over the 8 integer thresholds (low/high for the
//      groups Em, HadTrex, HadLar, Fcal) maximises that efficiency.
//
// Train / validation split: events with even index are used to fit, events
// with odd index to validate (T_new is fixed on the train ZB, then applied
// to the validation samples).
//
#pragma once

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "JFexPuReplica.h"

namespace jfexpu {

// ---------------------------------------------------------------- samples

struct Sample {
  TowerSet ts;
  std::vector<double> ptGeV;  // dimuon pT per event, <= 0 means "not usable" (ZB: unused)
};

enum class Split { All, Train, Val };

inline int parityOf(Split s) { return s == Split::All ? -1 : (s == Split::Train ? 0 : 1); }

// ------------------------------------------------------------- statistics

// fraction of non-NaN entries with met > thr (strict)
inline double fractionAbove(const std::vector<double>& met, double thr) {
  std::size_t n = 0, pass = 0;
  for (double m : met) {
    if (std::isnan(m)) continue;
    ++n;
    if (m > thr) ++pass;
  }
  return n ? static_cast<double>(pass) / static_cast<double>(n) : 0.0;
}

// Smallest threshold T such that fraction(met > T) <= target.
// Returns -1 if even T = -1 satisfies it (target >= 1), i.e. everything passes.
inline double thresholdForFraction(const std::vector<double>& met, double target) {
  std::vector<double> v;
  v.reserve(met.size());
  for (double m : met)
    if (!std::isnan(m)) v.push_back(m);
  if (v.empty()) return -1.0;
  std::sort(v.begin(), v.end(), [](double a, double b) { return a > b; });
  const double nd = static_cast<double>(v.size());
  const std::size_t allowed = static_cast<std::size_t>(std::floor(target * nd + 1e-9));
  if (allowed >= v.size()) return -1.0;
  return v[allowed];  // events strictly above v[allowed] number at most 'allowed'
}

struct Eff {
  double eff = 0.0;
  double err = 0.0;
  std::size_t n = 0;
};

inline Eff binomial(std::size_t pass, std::size_t n) {
  Eff e;
  e.n = n;
  if (n == 0) return e;
  e.eff = static_cast<double>(pass) / static_cast<double>(n);
  e.err = std::sqrt(e.eff * (1.0 - e.eff) / static_cast<double>(n));
  return e;
}

// efficiency of (met > T) for events with pt in [lo, hi)
inline Eff efficiencyWindow(const std::vector<double>& met, const std::vector<double>& pt, double T,
                            double lo, double hi) {
  std::size_t n = 0, pass = 0;
  const std::size_t N = std::min(met.size(), pt.size());
  for (std::size_t i = 0; i < N; ++i) {
    if (std::isnan(met[i]) || pt[i] <= 0.0) continue;
    if (pt[i] < lo || pt[i] >= hi) continue;
    ++n;
    if (met[i] > T) ++pass;
  }
  return binomial(pass, n);
}

struct TurnOnBin {
  double lo, hi;
  Eff e;
};

inline std::vector<TurnOnBin> turnOn(const std::vector<double>& met, const std::vector<double>& pt,
                                     double T, double width = 10.0, double maxPt = 200.0) {
  std::vector<TurnOnBin> out;
  for (double lo = 0.0; lo < maxPt - 1e-9; lo += width) {
    out.push_back(TurnOnBin{lo, lo + width, efficiencyWindow(met, pt, T, lo, lo + width)});
  }
  return out;
}

// first bin whose efficiency reaches 95 percent (bin centre), -1 if none
inline double pt95(const std::vector<TurnOnBin>& t) {
  for (const auto& b : t)
    if (b.e.n > 0 && b.e.eff >= 0.95) return 0.5 * (b.lo + b.hi);
  return -1.0;
}

// -------------------------------------------------------------- the scan

struct ScanSetup {
  EtaMode etaMode = EtaMode::Fixed;
  // true: firmware integer arithmetic (jFEXPileupAndNoise, thresholds in counts, validated against
  // jFEX_MET with sigma68 = 0.000 GeV with the MET stage); false: float arithmetic of the repo tool (thresholds in MeV)
  bool fw = true;
  // MET stage of the firmware model (cos/sin x 512, >> 9, TOB floor to 200 MeV, FCAL bin centre angle):
  // validated against jFEX_MET (sigma68 0.000 GeV, mean|diff| 4 MeV on 2000 data HighMu events)
  FwMetOpts met = [] { FwMetOpts o; o.intTrig = true; o.tobQuant = true; o.resMeV = 200; o.fwdAngle = 1; return o; }();
  int hecLow = 16;   // HadHec (overlap) pair in counts, not scanned
  int hecHigh = 36;
  int larMev = 25;    // MeV per count for LAr like groups (see JFexPuReplica.h)
  int tileMev = 500;  // MeV per count for Tile
  double ptLo = 30.0;  // GeV, window of the figure of merit
  double ptHi = 100.0;
  int maxCount = 255;  // upper bound of every integer threshold
};

using Counts = std::array<int, 8>;  // low[0..3], high[0..3] in the order Em, HadTrex, HadLar, Fcal

inline Counts countsFromParams(const Params& p) {
  Counts c;
  for (int g = 0; g < 4; ++g) {
    c[g] = p.low[g];
    c[4 + g] = p.high[g];
  }
  return c;
}

inline Params toMev(const Counts& c, const ScanSetup& s) {
  Params p;
  p.hecLow = s.hecLow;
  p.hecHigh = s.hecHigh;
  for (int g = 0; g < 4; ++g) {
    const int scale = s.fw ? 1 : ((g == G_HAD_TREX) ? s.tileMev : s.larMev);
    p.low[g] = c[g] * scale;
    p.high[g] = c[4 + g] * scale;
  }
  p.puNc = 0;  // not a DB parameter, not scanned
  return p;
}

inline bool valid(const Counts& c, const ScanSetup& s) {
  for (int g = 0; g < 4; ++g) {
    if (c[g] < 0 || c[4 + g] > s.maxCount) return false;
    if (c[g] >= c[4 + g]) return false;
  }
  return true;
}

struct Result {
  double T = -1.0;
  double eff = 0.0;
  double err = 0.0;
  std::size_t n = 0;
  bool ok = false;
};

// better = higher efficiency, ties broken by the lower threshold
inline bool better(const Result& a, const Result& b) {
  if (!b.ok) return a.ok;
  if (!a.ok) return false;
  if (a.eff > b.eff + 1e-12) return true;
  if (a.eff < b.eff - 1e-12) return false;
  return a.T < b.T - 1e-12;
}

// MET of a sample with the arithmetic selected in the setup (fwArith false forces the float tool)
inline std::vector<double> metOf(const TowerSet& ts, const Params* p, const ScanSetup& s, int parity, bool fwArith) {
  if (!p) return fwArith ? ts.metGeVFw(nullptr, s.etaMode, RegionMode::Float, parity, s.met)
                         : ts.metGeV(nullptr, s.etaMode, RegionMode::Float, HecMode::None, parity);
  if (fwArith) return ts.metGeVFw(p, s.etaMode, RegionMode::Float, parity, s.met);
  return ts.metGeV(p, s.etaMode, RegionMode::Float, HecMode::None, parity);
}

// Rate matched evaluation on one split. params == nullptr: no correction.
inline Result evaluateMatched(const Params* params, const Sample& zb, const Sample& z,
                              double targetFraction, const ScanSetup& s, Split split) {
  Result r;
  const std::vector<double> metZb = metOf(zb.ts, params, s, parityOf(split), s.fw);
  r.T = thresholdForFraction(metZb, targetFraction);
  const std::vector<double> metZ = metOf(z.ts, params, s, parityOf(split), s.fw);
  const Eff e = efficiencyWindow(metZ, z.ptGeV, r.T, s.ptLo, s.ptHi);
  r.eff = e.eff;
  r.err = e.err;
  r.n = e.n;
  r.ok = (e.n > 0);
  return r;
}

struct HistoryStep {
  int iter;
  int coord;  // 0..7, or -1 for the start
  Counts counts;
  Result res;
};

struct ScanOutput {
  Counts best;
  Result trainRes;
  std::vector<HistoryStep> history;
  std::size_t nEval = 0;
};

inline std::string countsToString(const Counts& c) {
  std::ostringstream o;
  o << "low[Em,Trex,HadLar,Fcal]=(" << c[0] << "," << c[1] << "," << c[2] << "," << c[3]
    << ") high=(" << c[4] << "," << c[5] << "," << c[6] << "," << c[7] << ")";
  return o.str();
}

// Coordinate descent on the train split.
inline ScanOutput coordinateDescent(const Counts& start, const Sample& zb, const Sample& z,
                                    double targetFraction, const ScanSetup& s, int maxIter = 30,
                                    int startStep = 4, bool verbose = true) {
  ScanOutput out;
  std::map<Counts, Result> cache;

  auto eval = [&](const Counts& c) -> Result {
    auto it = cache.find(c);
    if (it != cache.end()) return it->second;
    const Params p = toMev(c, s);
    Result r = evaluateMatched(&p, zb, z, targetFraction, s, Split::Train);
    cache[c] = r;
    ++out.nEval;
    return r;
  };

  Counts cur = start;
  Result curRes = eval(cur);
  out.history.push_back(HistoryStep{0, -1, cur, curRes});
  if (verbose)
    std::printf("  start  %s  T=%.2f  eff=%.4f +- %.4f (n=%zu)\n", countsToString(cur).c_str(),
                curRes.T, curRes.eff, curRes.err, curRes.n);

  int step = startStep;
  for (int iter = 1; iter <= maxIter && step >= 1; ++iter) {
    bool improved = false;
    for (int k = 0; k < 8; ++k) {
      const bool isTile = (k == 1 || k == 5);
      const int sk = isTile ? std::max(1, step / 4) : step;
      const int deltas[4] = {-2 * sk, -sk, sk, 2 * sk};
      Counts bestC = cur;
      Result bestR = curRes;
      for (int d : deltas) {
        Counts c = cur;
        c[k] += d;
        if (!valid(c, s)) continue;
        Result r = eval(c);
        if (better(r, bestR)) {
          bestR = r;
          bestC = c;
        }
      }
      if (better(bestR, curRes)) {
        cur = bestC;
        curRes = bestR;
        improved = true;
        out.history.push_back(HistoryStep{iter, k, cur, curRes});
        if (verbose)
          std::printf("  it %2d c%d %s  T=%.2f  eff=%.4f +- %.4f\n", iter, k,
                      countsToString(cur).c_str(), curRes.T, curRes.eff, curRes.err);
      }
    }
    if (!improved) {
      step /= 2;
      if (verbose && step >= 1) std::printf("  no improvement, step -> %d\n", step);
    }
  }
  out.best = cur;
  out.trainRes = curRes;
  return out;
}

// ------------------------------------------------------------ reference

enum class RefKind { None, Defaults, Db };

inline const char* refName(RefKind k) {
  switch (k) {
    case RefKind::None: return "none";
    case RefKind::Defaults: return "defaults";
    default: return "db";
  }
}

// MET of the reference algorithm on a sample for a given split
inline std::vector<double> refMet(const Sample& smp, RefKind k, const ScanSetup& s, Split split) {
  const int par = parityOf(split);
  if (k == RefKind::None) return metOf(smp.ts, nullptr, s, par, s.fw);
  // Defaults: repo tool defaults (float, MeV). Db: the configuration of the baseline job
  // (runCounts: EM 20/80, HadLar 20/64, HadHec 16/36, HadTrex 0/3, FCAL 22/80).
  if (k == RefKind::Defaults) {
    const Params p = defaultParamsMeV();
    return metOf(smp.ts, &p, s, par, false);
  }
  const Params p = s.fw ? runCounts() : dbCountsToMeV(runCounts(), s.larMev, s.tileMev);
  return metOf(smp.ts, &p, s, par, s.fw);
}

// ------------------------------------------------------------- reporting

// Prints rate and efficiency of the reference and of the best set on the
// validation split. T_new is the one fitted on the train ZB.
struct Validation {
  double tNewTrain = -1.0;
  double rateRefVal = 0.0;
  double rateNewVal = 0.0;
  Eff effRefVal, effNewVal;
  double pt95Ref = -1.0, pt95New = -1.0;
};

inline Validation validate(const Counts& best, RefKind ref, double tRef, const Sample& zb,
                           const Sample& z, const ScanSetup& s, double targetFraction,
                           bool printTable = true, std::FILE* csv = nullptr) {
  Validation v;
  const Params pBest = toMev(best, s);

  // threshold fixed on the train ZB
  const std::vector<double> zbTrain = metOf(zb.ts, &pBest, s, 0, s.fw);
  v.tNewTrain = thresholdForFraction(zbTrain, targetFraction);

  // rates on the validation ZB
  const std::vector<double> zbRefVal = refMet(zb, ref, s, Split::Val);
  const std::vector<double> zbNewVal = metOf(zb.ts, &pBest, s, 1, s.fw);
  v.rateRefVal = fractionAbove(zbRefVal, tRef);
  v.rateNewVal = fractionAbove(zbNewVal, v.tNewTrain);

  // efficiencies on the validation Z
  const std::vector<double> zRefVal = refMet(z, ref, s, Split::Val);
  const std::vector<double> zNewVal = metOf(z.ts, &pBest, s, 1, s.fw);
  v.effRefVal = efficiencyWindow(zRefVal, z.ptGeV, tRef, s.ptLo, s.ptHi);
  v.effNewVal = efficiencyWindow(zNewVal, z.ptGeV, v.tNewTrain, s.ptLo, s.ptHi);

  const auto tRefTab = turnOn(zRefVal, z.ptGeV, tRef);
  const auto tNewTab = turnOn(zNewVal, z.ptGeV, v.tNewTrain);
  v.pt95Ref = pt95(tRefTab);
  v.pt95New = pt95(tNewTab);

  if (printTable) {
    std::printf("\n  Validation (odd events): T_new fixed on train ZB = %.2f GeV\n", v.tNewTrain);
    std::printf("    rate ref (T_ref=%.1f) = %.5f   rate new = %.5f   (target %.5f)\n", tRef,
                v.rateRefVal, v.rateNewVal, targetFraction);
    std::printf("    eff in [%.0f,%.0f) GeV: ref = %.4f +- %.4f   new = %.4f +- %.4f\n", s.ptLo,
                s.ptHi, v.effRefVal.eff, v.effRefVal.err, v.effNewVal.eff, v.effNewVal.err);
    std::printf("    pT at 95%% efficiency: ref = %.1f  new = %.1f GeV\n", v.pt95Ref, v.pt95New);
    std::printf("\n    pT bin (GeV)    n     eff_ref          eff_new\n");
    for (std::size_t i = 0; i < tRefTab.size(); ++i) {
      std::printf("    %3.0f - %3.0f  %6zu   %.3f +- %.3f   %.3f +- %.3f\n", tRefTab[i].lo,
                  tRefTab[i].hi, tRefTab[i].e.n, tRefTab[i].e.eff, tRefTab[i].e.err,
                  tNewTab[i].e.eff, tNewTab[i].e.err);
    }
  }
  if (csv) {
    std::fprintf(csv, "pt_lo,pt_hi,n,eff_ref,err_ref,eff_new,err_new\n");
    for (std::size_t i = 0; i < tRefTab.size(); ++i)
      std::fprintf(csv, "%.1f,%.1f,%zu,%.5f,%.5f,%.5f,%.5f\n", tRefTab[i].lo, tRefTab[i].hi,
                   tRefTab[i].e.n, tRefTab[i].e.eff, tRefTab[i].e.err, tNewTab[i].e.eff,
                   tNewTab[i].e.err);
  }
  return v;
}

// ------------------------------------------------------------- coolinit

// Replaces the 8 PileUpThreshold* integers in a coolinit file. Returns the
// number of keys replaced (8 expected). Only meaningful if the DB values are
// firmware counts (25 MeV LAr, 500 MeV Tile, see JFexPuReplica.h).
inline int rewriteCoolinit(const std::string& inPath, const std::string& outPath,
                           const Counts& c) {
  std::ifstream in(inPath);
  if (!in) return -1;
  std::stringstream buf;
  buf << in.rdbuf();
  std::string txt = buf.str();

  static const char* groupName[4] = {"Em", "HadTrex", "HadLar", "Fcal"};
  int replaced = 0;
  for (int hl = 0; hl < 2; ++hl) {
    for (int g = 0; g < 4; ++g) {
      const std::string key = std::string("PileUpThreshold") + (hl == 0 ? "Low" : "High") + groupName[g];
      std::size_t pos = txt.find(key);
      if (pos == std::string::npos) continue;
      pos = txt.find(':', pos);
      if (pos == std::string::npos) continue;
      ++pos;
      while (pos < txt.size() && txt[pos] == ' ') ++pos;
      std::size_t end = pos;
      while (end < txt.size() && std::isdigit(static_cast<unsigned char>(txt[end]))) ++end;
      if (end == pos) continue;
      txt.replace(pos, end - pos, std::to_string(c[hl * 4 + g]));
      ++replaced;
    }
  }
  std::ofstream out(outPath);
  if (!out) return -1;
  out << txt;
  return replaced;
}

}  // namespace jfexpu