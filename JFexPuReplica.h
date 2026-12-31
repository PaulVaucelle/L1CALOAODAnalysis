// JFexPuReplica.h
//
// Standalone C++ replica (no ROOT, no Athena) of the jFEX MET pile-up
// subtraction implemented in L1CaloAODAnalysis:
//   - Root/jFEXPileUpTool.cxx          (rho per block and region, subtraction)
//   - Root/jFEXMetAlgoEmulation.cxx    (vector sum of the corrected towers)
//
// The code follows the original line by line, with the same types (float
// accumulators, int Et, float to int truncation), so that the result can be
// compared bit for bit with the original. Compile WITHOUT fused multiply-add
// contraction (-ffp-contract=off) and without -ffast-math.
//
// Usage sketch:
//   jfexpu::Weights weights;  weights.load("simID_weights.txt");
//   jfexpu::TowerSet ts;
//   for each event { for each tower ts.addTower(et, eta, phi, src, id, weights);
//                    ts.endEvent(); }
//   std::vector<double> met = ts.metGeV(&params, jfexpu::EtaMode::Fixed);
//
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace jfexpu {

// calo sources, as in jFEXUtils::CaloSource
enum CaloSource { BARREL = 0, TILE = 1, EMEC = 2, HEC = 3, FCAL1 = 4, FCAL2 = 5, FCAL3 = 6 };

// regions used for rho (comment in jFEXPileUpTool::setupEvent)
enum Region { EM = 0, HAD1 = 1, HAD2 = 2, HAD3 = 3, FCAL = 4 };

// threshold groups: thresholds are chosen per calo source
enum Group { G_EM = 0, G_HAD_TREX = 1, G_HAD_LAR = 2, G_FCAL = 3 };

constexpr int kRegions = 5;
constexpr int kModules = 6;
constexpr int kBlocks = 12;  // 2 per module: phi half 0 (fpga 0) and 1 (fpga 3)
constexpr double kPi = 3.14159265358979323846;

// Fixed: compare the true eta. Buggy: int eta = tower->eta() as in
// jFEXPileUpTool.cxx line 65 (truncation toward zero).
enum class EtaMode { Fixed, Buggy };

// Region of the hadronic towers (jFEXPileUpTool::getTowerRegion). The original code writes
//   float absEta = abs(tower->eta());
// with an unqualified abs. Depending on the headers included in that file this is either the
// float overload (Float: true |eta|) or the C function int abs(int) (IntAbs: |eta| truncated to
// an integer before the comparisons, so HAD2 never exists and 1 <= |eta| < 2 gives HAD1).
// It can only be settled by a test in Athena or by the closure test.
enum class RegionMode { Float, IntAbs };

// Regions of the factor on the subtraction (PileUpWeight): group x |eta| range. alpha[i] multiplies the
// PileUpWeight of the towers of region i in the firmware arithmetic (effective weight = round(w * 2048 * alpha)).
//   0 EM |eta| < 1.6   1 EM 1.6-2.4   2 EM >= 2.4   3 Tile < 1.0   4 Tile >= 1.0
//   5 HadLar (HEC) < 2.4   6 HadLar >= 2.4   7 FCAL < 3.8   8 FCAL >= 3.8
constexpr int kNAlpha = 9;
inline const char* alphaName(int i) {
  static const char* n[kNAlpha] = {"EM<1.6", "EM1.6-2.4", "EM>=2.4", "Tile<1.0", "Tile>=1.0",
                                   "HadLar<2.4", "HadLar>=2.4", "FCAL<3.8", "FCAL>=3.8"};
  return n[i];
}

// thresholds per group (em, had_trex, had_lar, fcal) and floor puNC
struct Params {
  int low[4];
  int high[4];
  int puNc;
  // fifth pair of thresholds: PileUpThresholdLow/HighHadHecOverlap of the coolinit. Only used when
  // HecMode is not None (see below). Same units as the others.
  int hecLow = 0;
  int hecHigh = 0;
  // factor on PileUpWeight per region (see kNAlpha), 1 = the weights of the file. Firmware arithmetic only.
  std::array<double, kNAlpha> alpha = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
};

// Which HEC towers use the HadHecOverlap thresholds instead of the HadLar ones.
// The repo copy of jFEXPileUpTool has the property puThldLowHadHecOverlap but never uses it (every HEC
// tower uses HadLar). The Athena job prints a separate "HadHec" pair, so the Athena version probably
// uses it for some HEC towers. Which ones is NOT known: None = like the repo copy,
// Overlap = HEC towers of the overlap region 1.5 <= |eta| < 1.6 (HAD2), All = every HEC tower.
enum class HecMode { None, Overlap, All };

// defaults of jFEXPileUpTool.h, in MeV
inline Params defaultParamsMeV() { return Params{{100, 100, 100, 100}, {1000, 1000, 1000, 1000}, 0}; }

// values of the JfexSystemSettings folder (coolinit), in firmware counts
inline Params dbCounts() { return Params{{16, 0, 20, 22}, {80, 3, 64, 80}, 0, 16, 36}; }

// values printed by the jFEXMet job that produced the sample (Paulo, 16 December 2026), in counts:
// EM 20/80, HadLar 20/64, HadHec 16/36, HadTrex 0/3, FCAL 22/80.
// (dbCounts above is the test coolinit, which has EM 16/80.)
inline Params runCounts() { return Params{{20, 0, 20, 22}, {80, 3, 64, 80}, 0, 16, 36}; }

// Confirmed by Paulo (December 2026): LAr like groups are 25 MeV per
// count, Tile is 500 MeV per count (as in jFEXMet.cxx for the tower Et).
inline Params dbCountsToMeV(const Params& db, int larMevPerCount = 25, int tileMevPerCount = 500) {
  Params out = db;
  for (int g = 0; g < 4; ++g) {
    int scale = (g == G_HAD_TREX) ? tileMevPerCount : larMevPerCount;
    out.low[g] = db.low[g] * scale;
    out.high[g] = db.high[g] * scale;
  }
  out.hecLow = db.hecLow * larMevPerCount;
  out.hecHigh = db.hecHigh * larMevPerCount;
  return out;
}

// weights of simID_weights.txt (lines "id_source weight").
// A missing key gives 0, like std::map::operator[] in the original.
class Weights {
 public:
  bool load(const std::string& path) {
    std::ifstream in(path);
    if (!in) return false;
    std::string key;
    float value;
    while (in >> key >> value) {
      std::size_t pos = key.find('_');
      if (pos == std::string::npos) continue;
      int id = std::stoi(key.substr(0, pos));
      int src = std::stoi(key.substr(pos + 1));
      m_map[makeKey(id, src)] = value;
    }
    return !m_map.empty();
  }
  // additive: used by the toy generator and by weight scans
  void set(int id, int src, float w) { m_map[makeKey(id, src)] = w; }
  float get(int id, int src, bool* found = nullptr) const {
    auto it = m_map.find(makeKey(id, src));
    if (found) *found = (it != m_map.end());
    return it != m_map.end() ? it->second : 0.0f;
  }
  std::size_t size() const { return m_map.size(); }
  static long long makeKey(int id, int src) { return static_cast<long long>(id) * 10 + src; }

 private:
  std::unordered_map<long long, float> m_map;
};

// eta zone of jFEXPileUpTool::setupEvent (strict inequalities)
inline int zoneFromEta(double e) {
  if (e < -2.4) return 0;
  if (e > -2.4 && e < -1.6) return 1;
  if (e > -1.6 && e < -0.8) return 2;
  if (e > -0.8 && e < 0.0) return 3;
  if (e > 0.0 && e < 0.8) return 4;
  if (e > 0.8 && e < 1.6) return 5;
  if (e > 1.6 && e < 2.4) return 6;
  if (e > 2.4) return 7;
  return -1;
}

// bit m is set if the rho block of module m receives the tower
inline unsigned char zoneMask(int zone) {
  static const unsigned char masks[8] = {
      0x01,  // eta < -2.4         : module 0
      0x03,  // -2.4 .. -1.6       : modules 0 1
      0x07,  // -1.6 .. -0.8       : modules 0 1 2
      0x0E,  // -0.8 .. 0          : modules 1 2 3
      0x1C,  // 0 .. 0.8           : modules 2 3 4
      0x38,  // 0.8 .. 1.6         : modules 3 4 5
      0x30,  // 1.6 .. 2.4         : modules 4 5
      0x20   // > 2.4              : module 5
  };
  return (zone >= 0) ? masks[zone] : 0;
}

struct Tower {
  int etMeV;  // int in the original
  float w;
  // firmware (jFEXPileupAndNoise) fixed point quantities, see metGeVFw
  int cnt;    // Et in counts: etMeV/500 for Tile, etMeV/25 otherwise
  int gran;   // MeV per count
  int area;   // PileUpWeight   = round(w*2048)  (pu_Area = 11)
  int areaInv;  // InverseWeight = round(64/w)    (pu_AreaINV = 6), 0 if w == 0
  unsigned char region, regionIntAbs, group, half, module, counted, maskFixed, maskBuggy;
  unsigned char alphaIdx;  // region of the factor on the subtraction, see kNAlpha
  double cosPhi, sinPhi;
  float etaF;  // tower eta as float
  float phiF;  // tower phi as float, input of the firmware cos/sin (jFEXmetAlgo m_met_angle)
};

// PileUpWeight of a tower with the factor of its region (the file weight when alpha == 1)
inline int effArea(const Tower& t, const Params& p) {
  const double a = p.alpha[t.alphaIdx];
  if (a == 1.0) return t.area;
  return static_cast<int>(std::lround(static_cast<double>(t.w) * 2048.0 * a));
}

// Options of the firmware like MET stage (jFEXmetAlgo + jFEXFormTOBs + jFexMETRoI::Ex/Ey), see metGeVFw.
//   intTrig   : per tower factor cosInt = round(cos(phi) * 512 * hemisphere) (float arithmetic), per TOB
//               X = (sum Et * cosInt) >> 9, instead of a plain double precision sum
//   tobQuant  : each TOB component is floor(X / resMeV) (jFEXFormTOBs::formMetTOB) and the event MET is built
//               from the quantised components: Ex = -h * tobX * resMeV, h = +1 (FPGA 0, phi half 0), -1 (FPGA 3)
//   hemiFlip  : exchanges the hemisphere signs of the two halves (to test the convention against the data)
struct FwMetOpts {
  bool intTrig = false;
  bool tobQuant = false;
  int resMeV = 200;
  bool hemiFlip = false;
  // angle used for cos/sin of the forward rows (jFEXmetAlgo::buildFWDmet):
  //   0 = tower phi; 1 = centre of the 0.4 bin for |eta| > 3.2; 2 = 1 plus centre of the 0.2 bin for 2.4 < |eta| <= 3.2
  int fwdAngle = 1;  // validated against the TOBs: centre of the 0.4 bin for |eta| > 3.2
};

class TowerSet {
 public:
  TowerSet() : m_evBegin(1, 0) {}

  // returns false if the tower is a duplicate (same event, id, source) and was dropped
  bool addTower(int etMeV, float eta, float phi, int src, int id, const Weights& weights) {
    if (!m_seen.insert(Weights::makeKey(id, src)).second) {
      ++m_nDuplicates;
      return false;
    }
    Tower t;
    t.etMeV = etMeV;
    bool found = false;
    t.w = weights.get(id, src, &found);
    if (!found) ++m_nMissingWeights;
    t.gran = (src == TILE) ? 500 : 25;
    t.cnt = etMeV / t.gran;
    t.area = static_cast<int>(std::lround(static_cast<double>(t.w) * 2048.0));
    t.areaInv = (t.w > 0.f) ? static_cast<int>(std::lround(64.0 / static_cast<double>(t.w))) : 0;

    const double e = eta;    // float promoted to double, like the original comparisons
    const double ph = phi;

    // region (jFEXPileUpTool::getTowerRegion)
    const double absEta = std::fabs(e);
    if (src == BARREL || src == EMEC) {
      t.region = EM;
    } else if (src == FCAL1 || src == FCAL2 || src == FCAL3) {
      t.region = FCAL;
    } else if (absEta < 1.5) {
      t.region = HAD1;
    } else if (absEta < 1.6) {
      t.region = HAD2;
    } else {
      t.region = HAD3;
    }
    // same with absEta = int abs(int(eta)), see RegionMode
    if (src == BARREL || src == EMEC) {
      t.regionIntAbs = EM;
    } else if (src == FCAL1 || src == FCAL2 || src == FCAL3) {
      t.regionIntAbs = FCAL;
    } else {
      const int absInt = std::abs(static_cast<int>(eta));
      t.regionIntAbs = (absInt < 1.5) ? HAD1 : (absInt < 1.6) ? HAD2 : HAD3;
    }

    // threshold group
    switch (src) {
      case TILE: t.group = G_HAD_TREX; break;
      case HEC: t.group = G_HAD_LAR; break;
      case FCAL1:
      case FCAL2:
      case FCAL3: t.group = G_FCAL; break;
      default: t.group = G_EM; break;  // barrel, emec
    }

    // region of the factor on the subtraction (kNAlpha)
    {
      const double ae = std::fabs(e);
      switch (t.group) {
        case G_HAD_TREX: t.alphaIdx = (ae < 1.0) ? 3 : 4; break;
        case G_HAD_LAR: t.alphaIdx = (ae < 2.4) ? 5 : 6; break;
        case G_FCAL: t.alphaIdx = (ae < 3.8) ? 7 : 8; break;
        default: t.alphaIdx = (ae < 1.6) ? 0 : ((ae < 2.4) ? 1 : 2); break;
      }
    }

    // phi half: 0 for [-pi/4, 3pi/4), 1 for the complement
    const bool inHalf0 = (ph >= -kPi / 4 && ph < 3 * kPi / 4);
    const bool inHalf1 = ((ph >= 3 * kPi / 4 && ph < kPi) || (ph >= -kPi && ph < -kPi / 4));
    t.half = inHalf1 ? 1 : 0;
    t.counted = (inHalf0 || inHalf1) ? 1 : 0;

    // home module from eta (isTowerInEtaCore)
    if (e < -1.6) t.module = 0;
    else if (e < -0.8) t.module = 1;
    else if (e < 0.0) t.module = 2;
    else if (e < 0.8) t.module = 3;
    else if (e < 1.6) t.module = 4;
    else t.module = 5;

    t.etaF = eta;
    t.phiF = phi;
    t.cosPhi = std::cos(ph);
    t.sinPhi = std::sin(ph);

    t.maskFixed = zoneMask(zoneFromEta(e));
    t.maskBuggy = zoneMask(zoneFromEta(static_cast<double>(static_cast<int>(eta))));

    m_towers.push_back(t);
    return true;
  }

  void endEvent() {
    m_evBegin.push_back(m_towers.size());
    m_seen.clear();
  }

  // read access to the towers of an event (for the studies of the correction per tower)
  std::size_t evBegin(std::size_t ev) const { return m_evBegin[ev]; }
  std::size_t evEnd(std::size_t ev) const { return m_evBegin[ev + 1]; }
  const Tower& tower(std::size_t k) const { return m_towers[k]; }

  std::size_t nEvents() const { return m_evBegin.size() - 1; }
  std::size_t nTowers() const { return m_towers.size(); }
  std::size_t nDuplicates() const { return m_nDuplicates; }
  std::size_t nMissingWeights() const { return m_nMissingWeights; }

  // MET per event in GeV. params == nullptr means no correction at all.
  std::vector<double> metGeV(const Params* params, EtaMode mode, RegionMode rmode = RegionMode::Float,
                             HecMode hmode = HecMode::None, int parity = -1) const {
    // parity: -1 = all events; 0 or 1 = only events with index % 2 == parity (the others are NaN)
    std::vector<double> out(nEvents(), std::nan(""));
    for (std::size_t i = 0; i < nEvents(); ++i) {
      if (parity >= 0 && static_cast<int>(i % 2) != parity) continue;
      out[i] = eventMetGeV(m_evBegin[i], m_evBegin[i + 1], params, mode, rmode, hmode);
    }
    return out;
  }

  // Per TOB components (MeV) of one event, block = 2*module + half (half 0 = FPGA 0, half 1 = FPGA 3);
  // needs opts.intTrig and opts.tobQuant. out must hold 2*kBlocks doubles: Ex, Ey of each block.
  void blockComponents(std::size_t ev, const Params* params, EtaMode mode, RegionMode rmode, const FwMetOpts& opts,
                       double* out) const {
    for (int i = 0; i < 2 * kBlocks; ++i) out[i] = 0.;
    eventMetGeVFw(m_evBegin[ev], m_evBegin[ev + 1], params, mode, rmode, opts, out);
  }

  // rho of the firmware model for one event, per block (2 * module + phi half) and region, as used in
  // the subtraction. rho and n must hold kBlocks * kRegions values, index block * kRegions + region.
  //   rho : integer rho in "weighted counts" (value v = (count * InverseWeight) >> 6 units),
  //         rho = (sum of v * rhoDivLUT(n)) >> 20, 0 if n == 0
  //   n   : number of towers inside the (low, high) window of the block and region
  // The energy subtracted from a tower is ((rho * PileUpWeight) >> 11) * granularity (25 MeV, 500 MeV in Tile).
  void rhoBlocks(std::size_t ev, const Params* p, EtaMode mode, RegionMode rmode, long long* rho, long long* n) const {
    for (int i = 0; i < kBlocks * kRegions; ++i) {
      rho[i] = 0;
      n[i] = 0;
    }
    if (!p) return;
    long long sum[kBlocks * kRegions] = {0};
    for (std::size_t k = m_evBegin[ev]; k < m_evBegin[ev + 1]; ++k) {
      const Tower& t = m_towers[k];
      int lower = p->low[t.group];
      int upper = p->high[t.group];
      if (t.group == G_HAD_LAR && regionOf(t, rmode) == HAD2) {
        lower = p->hecLow;
        upper = p->hecHigh;
      }
      const int v = (t.cnt * t.areaInv) / (1 << 6);
      if (v > lower && v < upper) {
        const unsigned char mask = (mode == EtaMode::Buggy) ? t.maskBuggy : t.maskFixed;
        for (int m = 0; m < kModules; ++m) {
          if ((mask >> m) & 1) {
            const int idx = (t.half + 2 * m) * kRegions + regionOf(t, rmode);
            sum[idx] += v;
            n[idx] += 1;
          }
        }
      }
    }
    for (int i = 0; i < kBlocks * kRegions; ++i) rho[i] = (n[i] > 0) ? (sum[i] * rhoDivLut(n[i])) / (1LL << 20) : 0;
  }

  // Firmware like arithmetic (jFEXPileupAndNoise::CalculatePileup / SubtractPileup, constants of
  // FEXAlgoSpaceDefs.h: pu_AreaINV = 6, pu_Area = 11, pu_rhoLUT = 20).
  // params are in COUNTS here (25 MeV LAr, 500 MeV Tile), exactly the values of the coolinit;
  // the HEC overlap region (HAD2, HEC towers only) always uses hecLow/hecHigh as in the firmware code.
  // The grouping of towers into rho blocks (module x phi half, eta zone masks) is still the one of
  // the repo tool: only the arithmetic changes, not the FPGA algorithm space.
  // params == nullptr means no correction at all.
  std::vector<double> metGeVFw(const Params* params, EtaMode mode, RegionMode rmode = RegionMode::Float,
                               int parity = -1, const FwMetOpts& opts = FwMetOpts()) const {
    std::vector<double> out(nEvents(), std::nan(""));
    for (std::size_t i = 0; i < nEvents(); ++i) {
      if (parity >= 0 && static_cast<int>(i % 2) != parity) continue;
      out[i] = eventMetGeVFw(m_evBegin[i], m_evBegin[i + 1], params, mode, rmode, opts);
    }
    return out;
  }

 private:
  static int rhoDivLut(long long n) {
    const long long one = 1LL << 20;
    if (n == 1) return static_cast<int>(one - 1);
    return static_cast<int>((1.0 / static_cast<double>(n)) * static_cast<double>(one));
  }

  double eventMetGeVFw(std::size_t b, std::size_t e, const Params* p, EtaMode mode, RegionMode rmode,
                       const FwMetOpts& o, double* blkOut = nullptr) const {
    long long sum[kBlocks][kRegions];
    long long cntN[kBlocks][kRegions];
    long long rho[kBlocks][kRegions];
    for (int i = 0; i < kBlocks; ++i) {
      for (int j = 0; j < kRegions; ++j) {
        sum[i][j] = 0;
        cntN[i][j] = 0;
        rho[i][j] = 0;
      }
    }
    if (p) {
      for (std::size_t k = b; k < e; ++k) {
        const Tower& t = m_towers[k];
        int lower = p->low[t.group];
        int upper = p->high[t.group];
        if (t.group == G_HAD_LAR && regionOf(t, rmode) == HAD2) {
          lower = p->hecLow;
          upper = p->hecHigh;
        }
        const int v = (t.cnt * t.areaInv) / (1 << 6);
        if (v > lower && v < upper) {
          const unsigned char mask = (mode == EtaMode::Buggy) ? t.maskBuggy : t.maskFixed;
          for (int m = 0; m < kModules; ++m) {
            if ((mask >> m) & 1) {
              const int block = t.half + 2 * m;
              sum[block][regionOf(t, rmode)] += v;
              cntN[block][regionOf(t, rmode)] += 1;
            }
          }
        }
      }
      for (int i = 0; i < kBlocks; ++i) {
        for (int j = 0; j < kRegions; ++j) {
          rho[i][j] = (cntN[i][j] > 0) ? (sum[i][j] * rhoDivLut(cntN[i][j])) / (1LL << 20) : 0;
        }
      }
    }
    double ex = 0.;
    double ey = 0.;
    long long sx[kBlocks] = {0};
    long long sy[kBlocks] = {0};
    for (std::size_t k = b; k < e; ++k) {
      const Tower& t = m_towers[k];
      long long etOut = t.etMeV;
      if (p) {
        const long long sub = ((rho[2 * t.module + t.half][regionOf(t, rmode)] * effArea(t, *p)) / (1LL << 11)) * t.gran;
        etOut = static_cast<long long>(t.etMeV) - sub;
        if (etOut <= 0) etOut = 0;  // noise cut (CutMetPU* = 0): values <= cut are zeroed
      }
      if (!t.counted) continue;
      if (o.intTrig || o.tobQuant) {
        const int block = 2 * t.module + t.half;
        const int h = ((t.half == 0) != o.hemiFlip) ? 1 : -1;
        // jFEXmetAlgo::buildMetXComponent: int cos = std::round(std::cos(angle) * scale * hemisphere)
        float ang = t.phiF;
        int ci, si;
        const float ae = std::fabs(t.etaF);
        if (o.fwdAngle >= 3 && ae > 3.2f) {
          // double precision bin centre, as (static_cast<int>(iPhi / 4)) * (M_PI / 8) + M_PI / 16 in jFEXmetAlgo
          const double a02 = (t.phiF < 0.f) ? static_cast<double>(t.phiF) + 2. * M_PI : static_cast<double>(t.phiF);
          const double angD = std::floor(a02 / (M_PI / 8.)) * (M_PI / 8.) + M_PI / 16.;
          ci = static_cast<int>(std::round(std::cos(angD) * 512. * h));
          si = static_cast<int>(std::round(std::sin(angD) * 512. * h));
        } else {
          if (o.fwdAngle >= 1 && o.fwdAngle < 3 && (ae > 3.2f || (o.fwdAngle >= 2 && ae > 2.4f))) {
            const float bin = (ae > 3.2f) ? static_cast<float>(M_PI / 8.) : static_cast<float>(M_PI / 16.);
            float a02 = (ang < 0.f) ? ang + static_cast<float>(2. * M_PI) : ang;
            ang = (std::floor(a02 / bin) + 0.5f) * bin;
          }
          ci = static_cast<int>(std::round(std::cos(ang) * 512.f * static_cast<float>(h)));
          si = static_cast<int>(std::round(std::sin(ang) * 512.f * static_cast<float>(h)));
        }
        sx[block] += etOut * ci;
        sy[block] += etOut * si;
      } else {
        ex += static_cast<double>(etOut) * t.cosPhi;
        ey += static_cast<double>(etOut) * t.sinPhi;
      }
    }
    if (o.intTrig || o.tobQuant) {
      for (int blk = 0; blk < kBlocks; ++blk) {
        const int h = (((blk % 2) == 0) != o.hemiFlip) ? 1 : -1;
        const long long xs = sx[blk] >> 9;  // GetMetXComponent: >> firmware bit offset
        const long long ys = sy[blk] >> 9;
        if (o.tobQuant) {
          const double tx = std::floor(1.0 * static_cast<double>(xs) / o.resMeV);
          const double ty = std::floor(1.0 * static_cast<double>(ys) / o.resMeV);
          ex += -1.0 * h * tx * o.resMeV;  // jFexMETRoI::Ex = -1 * hemisphere * tobEx * scale
          ey += -1.0 * h * ty * o.resMeV;
          if (blkOut) {
            blkOut[2 * blk] = -1.0 * h * tx * o.resMeV;
            blkOut[2 * blk + 1] = -1.0 * h * ty * o.resMeV;
          }
        } else {
          ex += -1.0 * h * static_cast<double>(xs);
          ey += -1.0 * h * static_cast<double>(ys);
          if (blkOut) {  // unquantised block components (MeV), same sign convention as the TOB
            blkOut[2 * blk] = -1.0 * h * static_cast<double>(xs);
            blkOut[2 * blk + 1] = -1.0 * h * static_cast<double>(ys);
          }
        }
      }
    }
    return std::sqrt(ex * ex + ey * ey) / 1000.0;
  }

  static int regionOf(const Tower& t, RegionMode rmode) { return rmode == RegionMode::IntAbs ? t.regionIntAbs : t.region; }

  double eventMetGeV(std::size_t b, std::size_t e, const Params* p, EtaMode mode, RegionMode rmode, HecMode hmode) const {
    float rhos[kBlocks][kRegions];
    float counts[kBlocks][kRegions];
    for (int i = 0; i < kBlocks; ++i) {
      for (int j = 0; j < kRegions; ++j) {
        rhos[i][j] = 0.f;
        counts[i][j] = 0.f;
      }
    }

    if (p) {
      // jFEXPileUpTool::setupEvent
      for (std::size_t k = b; k < e; ++k) {
        const Tower& t = m_towers[k];
        float lower = static_cast<float>(p->low[t.group]);
        float upper = static_cast<float>(p->high[t.group]);
        // t.group == G_HAD_LAR identifies the HEC towers (the Tile ones are G_HAD_TREX)
        if (t.group == G_HAD_LAR && hmode != HecMode::None &&
            (hmode == HecMode::All || regionOf(t, rmode) == HAD2)) {
          lower = static_cast<float>(p->hecLow);
          upper = static_cast<float>(p->hecHigh);
        }
        const float ratio = static_cast<float>(t.etMeV) / t.w;  // inf or nan if w == 0
        if (ratio > lower && ratio < upper) {
          const unsigned char mask = (mode == EtaMode::Buggy) ? t.maskBuggy : t.maskFixed;
          for (int m = 0; m < kModules; ++m) {
            if ((mask >> m) & 1) {
              const int block = t.half + 2 * m;
              rhos[block][regionOf(t, rmode)] += ratio;
              counts[block][regionOf(t, rmode)] += 1.f;
            }
          }
        }
      }
      for (int i = 0; i < kBlocks; ++i) {
        for (int j = 0; j < kRegions; ++j) {
          if (counts[i][j] > 0) rhos[i][j] /= counts[i][j];
          else rhos[i][j] = 0.f;
        }
      }
    }

    // jFEXMetAlgoEmulation::process with jFEXPileUpTool::correctTowerEnergy
    double ex = 0.;
    double ey = 0.;
    for (std::size_t k = b; k < e; ++k) {
      const Tower& t = m_towers[k];
      int etOut;
      if (p) {
        float corr = static_cast<float>(t.etMeV) - rhos[2 * t.module + t.half][regionOf(t, rmode)] * t.w;
        if (corr < static_cast<float>(p->puNc)) corr = 0.f;
        etOut = static_cast<int>(corr);  // float to int, truncation toward zero
      } else {
        etOut = t.etMeV;
      }
      if (t.counted) {
        ex += etOut * t.cosPhi;
        ey += etOut * t.sinPhi;
      }
    }
    return std::sqrt(ex * ex + ey * ey) / 1000.0;
  }

  std::vector<Tower> m_towers;
  std::vector<std::size_t> m_evBegin;
  std::unordered_set<long long> m_seen;
  std::size_t m_nDuplicates = 0;
  std::size_t m_nMissingWeights = 0;
};

}  // namespace jfexpu