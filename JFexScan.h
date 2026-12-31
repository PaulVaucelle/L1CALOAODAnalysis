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
  std::vector<double> mu;     // ActualMu[0] per event (empty if not read)
  std::vector<double> ew;     // event weight (empty = all 1), e.g. from the mu reweighting
  const std::vector<double>* weights() const { return ew.empty() ? nullptr : &ew; }
};

enum class Split { All, Train, Val };

// trainParity: parity of the event index used as train half (0 = even, 1 = odd); the other half validates
inline int parityOf(Split s, int trainParity = 0) {
  return s == Split::All ? -1 : (s == Split::Train ? trainParity : 1 - trainParity);
}

// ------------------------------------------------------------- statistics

// Event weights: ew == nullptr means all weights 1. Weighted statistics use the Kish effective number of
// events neff = (sum w)^2 / sum w^2 for the binomial errors.

inline double weightOf(const std::vector<double>* ew, std::size_t i) {
  return (ew && i < ew->size()) ? (*ew)[i] : 1.0;
}

// fraction of non-NaN entries with met > thr (strict), weighted
inline double fractionAbove(const std::vector<double>& met, double thr, const std::vector<double>* ew = nullptr) {
  double n = 0.0, pass = 0.0;
  for (std::size_t i = 0; i < met.size(); ++i) {
    if (std::isnan(met[i])) continue;
    const double w = weightOf(ew, i);
    n += w;
    if (met[i] > thr) pass += w;
  }
  return n > 0.0 ? pass / n : 0.0;
}

// number of non-NaN entries (events of the selected parity)
inline std::size_t countValid(const std::vector<double>& met) {
  std::size_t n = 0;
  for (double m : met)
    if (!std::isnan(m)) ++n;
  return n;
}

// effective number of non-NaN entries (= countValid for unit weights)
inline double effectiveCount(const std::vector<double>& met, const std::vector<double>* ew = nullptr) {
  double s = 0.0, s2 = 0.0;
  for (std::size_t i = 0; i < met.size(); ++i) {
    if (std::isnan(met[i])) continue;
    const double w = weightOf(ew, i);
    s += w;
    s2 += w * w;
  }
  return s2 > 0.0 ? s * s / s2 : 0.0;
}

// Smallest threshold T such that fraction(met > T) <= target.
// Returns -1 if even T = -1 satisfies it (target >= 1), i.e. everything passes.
inline double thresholdForFraction(const std::vector<double>& met, double target,
                                   const std::vector<double>* ew = nullptr) {
  if (!ew) {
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
  std::vector<std::pair<double, double>> v;  // (met, weight)
  v.reserve(met.size());
  double wtot = 0.0;
  for (std::size_t i = 0; i < met.size(); ++i) {
    if (std::isnan(met[i])) continue;
    const double w = weightOf(ew, i);
    if (w <= 0.0) continue;
    v.emplace_back(met[i], w);
    wtot += w;
  }
  if (v.empty()) return -1.0;
  std::sort(v.begin(), v.end(), [](const std::pair<double, double>& a, const std::pair<double, double>& b) {
    return a.first > b.first;
  });
  const double lim = target * wtot + 1e-9 * wtot;
  double cum = 0.0;
  for (const auto& e : v) {
    cum += e.second;
    if (cum > lim) return e.first;
  }
  return -1.0;
}

struct Eff {
  double eff = 0.0;
  double err = 0.0;
  std::size_t n = 0;   // number of events
  double neff = 0.0;   // effective number of events (= n for unit weights)
};

inline Eff binomial(std::size_t pass, std::size_t n) {
  Eff e;
  e.n = n;
  e.neff = static_cast<double>(n);
  if (n == 0) return e;
  e.eff = static_cast<double>(pass) / static_cast<double>(n);
  e.err = std::sqrt(e.eff * (1.0 - e.eff) / static_cast<double>(n));
  return e;
}

// efficiency of (met > T) for events with pt in [lo, hi), weighted
inline Eff efficiencyWindow(const std::vector<double>& met, const std::vector<double>& pt, double T,
                            double lo, double hi, const std::vector<double>* ew = nullptr) {
  std::size_t n = 0;
  double sw = 0.0, sw2 = 0.0, swp = 0.0;
  const std::size_t N = std::min(met.size(), pt.size());
  for (std::size_t i = 0; i < N; ++i) {
    if (std::isnan(met[i]) || pt[i] <= 0.0) continue;
    if (pt[i] < lo || pt[i] >= hi) continue;
    const double w = weightOf(ew, i);
    if (w <= 0.0) continue;
    ++n;
    sw += w;
    sw2 += w * w;
    if (met[i] > T) swp += w;
  }
  Eff e;
  e.n = n;
  if (n == 0 || sw <= 0.0) return e;
  e.eff = swp / sw;
  e.neff = sw * sw / sw2;
  e.err = std::sqrt(std::max(0.0, e.eff * (1.0 - e.eff)) / e.neff);
  return e;
}

struct TurnOnBin {
  double lo, hi;
  Eff e;
};

inline std::vector<TurnOnBin> turnOn(const std::vector<double>& met, const std::vector<double>& pt,
                                     double T, double width = 10.0, double maxPt = 200.0,
                                     const std::vector<double>* ew = nullptr) {
  std::vector<TurnOnBin> out;
  for (double lo = 0.0; lo < maxPt - 1e-9; lo += width) {
    out.push_back(TurnOnBin{lo, lo + width, efficiencyWindow(met, pt, T, lo, lo + width, ew)});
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
  std::array<bool, 8 + kNAlpha> frozen = {};  // coordinates not scanned (8 thresholds, then the kNAlpha factors)
  bool alphaScan = false;  // also scan the factors on PileUpWeight per region (firmware arithmetic only)
  int trainParity = 0;  // parity of the event index of the train half (0 even, 1 odd); the other half validates
};

// Point of the scan: low[0..3], high[0..3] in the order Em, HadTrex, HadLar, Fcal (counts), then the factors on
// PileUpWeight of the kNAlpha regions in units of 1/32 (32 = the weights of the file).
constexpr int kAlphaOne = 32;
constexpr int kNCoord = 8 + kNAlpha;
using Counts = std::array<int, kNCoord>;

inline Counts makeCounts(const std::array<int, 8>& th) {
  Counts c;
  for (int i = 0; i < 8; ++i) c[i] = th[i];
  for (int i = 0; i < kNAlpha; ++i) c[8 + i] = kAlphaOne;
  return c;
}

inline Counts countsFromParams(const Params& p) {
  Counts c;
  for (int g = 0; g < 4; ++g) {
    c[g] = p.low[g];
    c[4 + g] = p.high[g];
  }
  for (int i = 0; i < kNAlpha; ++i) c[8 + i] = static_cast<int>(std::lround(p.alpha[i] * kAlphaOne));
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
  for (int i = 0; i < kNAlpha; ++i) p.alpha[i] = static_cast<double>(c[8 + i]) / kAlphaOne;
  return p;
}

inline bool valid(const Counts& c, const ScanSetup& s) {
  for (int g = 0; g < 4; ++g) {
    if (c[g] < 0 || c[4 + g] > s.maxCount) return false;
    if (c[g] >= c[4 + g]) return false;
  }
  for (int i = 0; i < kNAlpha; ++i)
    if (c[8 + i] < 0 || c[8 + i] > 4 * kAlphaOne) return false;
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
  const std::vector<double> metZb = metOf(zb.ts, params, s, parityOf(split, s.trainParity), s.fw);
  r.T = thresholdForFraction(metZb, targetFraction, zb.weights());
  const std::vector<double> metZ = metOf(z.ts, params, s, parityOf(split, s.trainParity), s.fw);
  const Eff e = efficiencyWindow(metZ, z.ptGeV, r.T, s.ptLo, s.ptHi, z.weights());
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
  bool anyAlpha = false;
  for (int i = 0; i < kNAlpha; ++i)
    if (c[8 + i] != kAlphaOne) anyAlpha = true;
  if (anyAlpha) {
    o << std::fixed << std::setprecision(2) << " alpha[" ;
    for (int i = 0; i < kNAlpha; ++i) o << (i ? "," : "") << static_cast<double>(c[8 + i]) / kAlphaOne;
    o << "]";
  }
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
    const int nCoord = s.alphaScan ? kNCoord : 8;
    for (int k = 0; k < nCoord; ++k) {
      if (s.frozen[k]) continue;
      const bool isTile = (k == 1 || k == 5);
      const int sk = isTile ? std::max(1, step / 4) : step;  // alpha coordinates: units of 1/32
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
  const int par = parityOf(split, s.trainParity);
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
  // T_new re-tuned on the validation ZB so that the new rate equals the validation rate of the reference
  // (removes the effect of the statistical rate difference between train and validation halves)
  double tNewValMatched = -1.0;
  Eff effNewValMatched;
};

inline Validation validate(const Counts& best, RefKind ref, double tRef, const Sample& zb,
                           const Sample& z, const ScanSetup& s, double targetFraction,
                           bool printTable = true, std::FILE* csv = nullptr) {
  Validation v;
  const Params pBest = toMev(best, s);

  // threshold fixed on the train ZB
  const int parTrain = s.trainParity, parVal = 1 - s.trainParity;
  const std::vector<double> zbTrain = metOf(zb.ts, &pBest, s, parTrain, s.fw);
  v.tNewTrain = thresholdForFraction(zbTrain, targetFraction, zb.weights());

  // rates on the validation ZB
  const std::vector<double> zbRefVal = refMet(zb, ref, s, Split::Val);
  const std::vector<double> zbNewVal = metOf(zb.ts, &pBest, s, parVal, s.fw);
  v.rateRefVal = fractionAbove(zbRefVal, tRef, zb.weights());
  v.rateNewVal = fractionAbove(zbNewVal, v.tNewTrain, zb.weights());

  // efficiencies on the validation Z
  const std::vector<double> zRefVal = refMet(z, ref, s, Split::Val);
  const std::vector<double> zNewVal = metOf(z.ts, &pBest, s, parVal, s.fw);
  v.effRefVal = efficiencyWindow(zRefVal, z.ptGeV, tRef, s.ptLo, s.ptHi, z.weights());
  v.effNewVal = efficiencyWindow(zNewVal, z.ptGeV, v.tNewTrain, s.ptLo, s.ptHi, z.weights());

  v.tNewValMatched = thresholdForFraction(zbNewVal, v.rateRefVal, zb.weights());
  v.effNewValMatched = efficiencyWindow(zNewVal, z.ptGeV, v.tNewValMatched, s.ptLo, s.ptHi, z.weights());

  const auto tRefTab = turnOn(zRefVal, z.ptGeV, tRef, 10.0, 200.0, z.weights());
  const auto tNewTab = turnOn(zNewVal, z.ptGeV, v.tNewTrain, 10.0, 200.0, z.weights());
  v.pt95Ref = pt95(tRefTab);
  v.pt95New = pt95(tNewTab);

  if (printTable) {
    std::printf("\n  Validation (%s events, train = %s): T_new fixed on train ZB = %.2f GeV\n",
                parVal == 1 ? "odd" : "even", parTrain == 0 ? "even" : "odd", v.tNewTrain);
    std::printf("    rate ref (T_ref=%.1f) = %.5f   rate new = %.5f   (target %.5f)\n", tRef,
                v.rateRefVal, v.rateNewVal, targetFraction);
    std::printf("    validation ZB events above threshold (effective counts): ref = %.0f, new = %.0f (out of %.0f), a Poisson error of\n"
                "    sqrt(n) applies to each, new/ref = %.2f\n",
                v.rateRefVal * effectiveCount(zbRefVal, zb.weights()), v.rateNewVal * effectiveCount(zbNewVal, zb.weights()),
                effectiveCount(zbNewVal, zb.weights()),
                v.rateRefVal > 0 ? v.rateNewVal / v.rateRefVal : 0.0);
    std::printf("    eff in [%.0f,%.0f) GeV: ref = %.4f +- %.4f   new = %.4f +- %.4f\n", s.ptLo,
                s.ptHi, v.effRefVal.eff, v.effRefVal.err, v.effNewVal.eff, v.effNewVal.err);
    std::printf("    eff with T_new re-tuned on the validation ZB (same rate as ref, T = %.2f GeV): new = %.4f +- %.4f\n",
                v.tNewValMatched, v.effNewValMatched.eff, v.effNewValMatched.err);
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

// ------------------------------------------------------- mu reweighting

// Gives the ZB and the Z samples the same distribution of ActualMu. The common target density is
// the bin by bin minimum of the two normalised densities, so no weight exceeds 1 and no event is
// counted more than once: wZB = t / pZB, wZ = t / pZ. Events in bins where the other sample is
// empty get weight 0. Needs Sample::mu filled in both samples.
inline bool reweightInMu(Sample& zb, Sample& z, double binWidth, bool verbose = true) {
  if (zb.mu.size() != zb.ptGeV.size() || z.mu.size() != z.ptGeV.size() || zb.mu.empty() || z.mu.empty()) {
    std::fprintf(stderr, "mu reweighting: ActualMu not available in both samples\n");
    return false;
  }
  const int nb = 400;  // up to 400 / binWidth... bins are indexed by floor(mu / binWidth), clipped
  std::vector<double> hz(nb, 0.0), hb(nb, 0.0);
  auto bin = [&](double m) { return std::max(0, std::min(nb - 1, static_cast<int>(std::floor(m / binWidth)))); };
  for (double m : zb.mu) hb[bin(m)] += 1.0;
  for (double m : z.mu) hz[bin(m)] += 1.0;
  const double nzb = static_cast<double>(zb.mu.size()), nz = static_cast<double>(z.mu.size());
  std::vector<double> wb(nb, 0.0), wz(nb, 0.0);
  for (int b = 0; b < nb; ++b) {
    const double pb = hb[b] / nzb, pz = hz[b] / nz;
    const double t = std::min(pb, pz);
    if (pb > 0.0) wb[b] = t / pb;
    if (pz > 0.0) wz[b] = t / pz;
  }
  zb.ew.assign(zb.mu.size(), 0.0);
  z.ew.assign(z.mu.size(), 0.0);
  for (std::size_t i = 0; i < zb.mu.size(); ++i) zb.ew[i] = wb[bin(zb.mu[i])];
  for (std::size_t i = 0; i < z.mu.size(); ++i) z.ew[i] = wz[bin(z.mu[i])];
  if (verbose) {
    std::printf("\nmu reweighting (bin %.1f): common density = min(pZB, pZ)\n", binWidth);
    std::printf("    mu bin        nZB      nZ   weight ZB  weight Z\n");
    for (int b = 0; b < nb; ++b)
      if (hb[b] > 0.0 || hz[b] > 0.0)
        std::printf("   %5.1f-%5.1f  %6.0f  %6.0f   %7.3f   %7.3f\n", b * binWidth, (b + 1) * binWidth, hb[b], hz[b],
                    wb[b], wz[b]);
    double s = 0, s2 = 0, t = 0, t2 = 0;
    for (double w : zb.ew) { s += w; s2 += w * w; }
    for (double w : z.ew) { t += w; t2 += w * w; }
    std::printf("   effective statistics: ZB %.0f of %zu events, Z %.0f of %zu events\n",
                s2 > 0 ? s * s / s2 : 0.0, zb.mu.size(), t2 > 0 ? t * t / t2 : 0.0, z.mu.size());
  }
  return true;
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