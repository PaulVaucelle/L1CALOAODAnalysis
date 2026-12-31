// scan_demo.cxx : unit checks and a full scan on a toy sample, no ROOT needed.
//
// Toy detector: 24 eta columns (0.2 wide, |eta| < 2.4) x 32 phi columns, two
// calo sources per column (0 and 1 for |eta| < 1.5, 2 and 3 above), weights
// 1.0 / 0.7 / 1.0 / 1.5. Pile-up: exponential energy with a per event lognormal
// scale plus a 3 percent hard tail. Z events: a 3x3 tower recoil of
// exponential pT in a random direction on top of the pile-up.
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <random>

#include "JFexScan.h"
#include "JFexEtaStudy.h"

using namespace jfexpu;

static int g_fail = 0;
#define CHECK(cond, msg)                                         \
  do {                                                           \
    if (!(cond)) {                                               \
      std::printf("  FAIL: %s  [%s]\n", msg, #cond);             \
      ++g_fail;                                                  \
    } else {                                                     \
      std::printf("  ok  : %s\n", msg);                          \
    }                                                            \
  } while (0)

static const int kEta = 24, kPhi = 32;
static const double kWsrc[4] = {1.0, 0.7, 1.0, 1.5};

static int srcOf(int ieta, int k) {  // k = 0 or 1 -> (0,1) central, (2,3) forward
  const double eta = -2.3 + 0.2 * ieta;
  return (std::fabs(eta) < 1.5 ? 0 : 2) + k;
}

static void makeWeights(Weights& w) {
  for (int ie = 0; ie < kEta; ++ie)
    for (int ip = 0; ip < kPhi; ++ip)
      for (int k = 0; k < 2; ++k) {
        const int src = srcOf(ie, k);
        w.set(ie * kPhi + ip, src, static_cast<float>(kWsrc[src]));
      }
}

static void fillEvent(Sample& s, const Weights& w, std::mt19937& rng, double zPt, double zEta,
                      double zPhi) {
  std::exponential_distribution<double> ex(1.0);
  std::normal_distribution<double> gauss(0.0, 0.35);
  std::uniform_real_distribution<double> uni(0.0, 1.0);
  const double scale = std::exp(gauss(rng));  // per event pile-up scale
  const int cEta = static_cast<int>((zEta + 2.4) / 0.2);
  const int cPhi = static_cast<int>((zPhi + kPi) / (2 * kPi / kPhi));
  for (int ie = 0; ie < kEta; ++ie) {
    const float eta = static_cast<float>(-2.3 + 0.2 * ie);
    for (int ip = 0; ip < kPhi; ++ip) {
      const float phi = static_cast<float>(-kPi + (ip + 0.5) * 2 * kPi / kPhi);
      for (int k = 0; k < 2; ++k) {
        const int src = srcOf(ie, k);
        double base = (k == 0 ? 400.0 : 500.0) * scale * ex(rng);  // MeV, "Et/w"-like
        if (uni(rng) < 0.03) base += 4000.0 * ex(rng);              // hard tail
        double et = base * kWsrc[src];
        if (zPt > 0 && k == 0 && std::abs(ie - cEta) <= 1) {
          int dp = std::abs(ip - cPhi);
          dp = std::min(dp, kPhi - dp);
          if (dp <= 1) et += zPt * 1000.0 / 9.0;
        }
        s.ts.addTower(static_cast<int>(et), eta, phi, src, ie * kPhi + ip, w);
      }
    }
  }
  s.ts.endEvent();
}

static Sample makeZb(const Weights& w, int n, unsigned seed) {
  Sample s;
  std::mt19937 rng(seed);
  for (int i = 0; i < n; ++i) {
    fillEvent(s, w, rng, 0.0, 0.0, 0.0);
    s.ptGeV.push_back(-1.0);
  }
  return s;
}

static Sample makeZ(const Weights& w, int n, unsigned seed) {
  Sample s;
  std::mt19937 rng(seed);
  std::exponential_distribution<double> ex(1.0);
  std::uniform_real_distribution<double> uni(0.0, 1.0);
  for (int i = 0; i < n; ++i) {
    const double pt = 8.0 + 35.0 * ex(rng);
    const double eta = -1.6 + 3.2 * uni(rng);
    const double phi = -kPi + 2 * kPi * uni(rng) * 0.999;
    fillEvent(s, w, rng, pt, eta, phi);
    s.ptGeV.push_back(pt);
  }
  return s;
}

int main() {
  std::printf("== unit checks ==\n");
  {
    std::vector<double> v;
    for (int i = 0; i < 100; ++i) v.push_back(i);
    const double T = thresholdForFraction(v, 0.10);
    CHECK(std::fabs(T - 89.0) < 1e-12, "threshold for 10 percent of 0..99 is 89");
    CHECK(std::fabs(fractionAbove(v, T) - 0.10) < 1e-12, "fraction above that threshold is 0.10");
    CHECK(thresholdForFraction(v, 1.0) == -1.0, "target 1 gives T=-1 (all pass)");
    CHECK(fractionAbove(v, thresholdForFraction(v, 0.0)) == 0.0, "target 0 gives no event");
    std::vector<double> ties(50, 3.0);
    CHECK(fractionAbove(ties, thresholdForFraction(ties, 0.2)) <= 0.2, "ties never exceed target");
    std::vector<double> withNan = v;
    withNan.push_back(std::nan(""));
    CHECK(std::fabs(fractionAbove(withNan, 89.0) - 0.10) < 1e-12, "NaN entries are ignored");
    std::vector<double> met = {10, 60, 70, 20, 80, 90};
    std::vector<double> pt = {40, 40, 40, 50, 50, 5};
    Eff e = efficiencyWindow(met, pt, 50.0, 30.0, 100.0);
    CHECK(e.n == 5 && std::fabs(e.eff - 3.0 / 5.0) < 1e-12, "efficiency window counts 3 of 5");
    // weights: unit weights reproduce the unweighted results, zero weights drop events
    std::vector<double> ones(v.size(), 1.0);
    CHECK(std::fabs(thresholdForFraction(v, 0.10, &ones) - 89.0) < 1e-12, "weighted threshold with unit weights");
    CHECK(std::fabs(fractionAbove(v, 89.0, &ones) - 0.10) < 1e-12, "weighted fraction with unit weights");
    std::vector<double> half(v.size(), 1.0);
    for (std::size_t i = 50; i < 100; ++i) half[i] = 0.0;  // drop 50..99
    CHECK(std::fabs(fractionAbove(v, 24.0, &half) - 0.5) < 1e-12, "zero weights drop events (25..49 above 24 of 0..49)");
    CHECK(std::fabs(effectiveCount(v, &half) - 50.0) < 1e-9, "effective count of 50 unit weights");
    std::vector<double> w2(v.size(), 1.0);
    for (std::size_t i = 0; i < 50; ++i) w2[i] = 3.0;
    CHECK(std::fabs(fractionAbove(v, 49.0, &w2) - 0.25) < 1e-12, "weighted fraction (50 events of weight 3 below, 50 of 1 above)");
    const double Tw = thresholdForFraction(v, 0.25, &w2);
    CHECK(fractionAbove(v, Tw, &w2) <= 0.25 + 1e-12, "weighted threshold respects the target");
    Eff ew = efficiencyWindow(met, pt, 50.0, 30.0, 100.0, &ones);
    CHECK(std::fabs(ew.eff - e.eff) < 1e-12 && std::fabs(ew.neff - 5.0) < 1e-9, "weighted efficiency with unit weights");
    CHECK(parityOf(Split::Train, 1) == 1 && parityOf(Split::Val, 1) == 0 && parityOf(Split::Train) == 0, "train parity swap");
  }
  {
    // mu reweighting: ZB flat in mu 100..200, Z peaked in 140..160 only
    Sample a, b;
    for (int i = 0; i < 1000; ++i) {
      a.mu.push_back(100.0 + 0.1 * i);
      a.ptGeV.push_back(-1.0);
    }
    for (int i = 0; i < 400; ++i) {
      b.mu.push_back(140.0 + 0.05 * i);
      b.ptGeV.push_back(40.0);
    }
    CHECK(reweightInMu(a, b, 5.0, false), "reweightInMu runs");
    double sa = 0, sb = 0;
    for (std::size_t i = 0; i < a.mu.size(); ++i) {
      if (a.mu[i] < 140.0 || a.mu[i] >= 160.0) CHECK(a.ew[i] == 0.0, "ZB weight 0 outside the Z range");
      sa += a.ew[i];
    }
    for (double wv : b.ew) sb += wv;
    CHECK(std::fabs(sa / 1000.0 - 0.2) < 1e-9, "ZB kept weight fraction 0.2 (flat vs flat)");
    CHECK(std::fabs(sb / 400.0 - 0.2) < 1e-9, "Z weight 0.2 (the Z peak is 5 times denser than the flat ZB)");
    CHECK(std::fabs(sa - 200.0) < 1e-9 && std::fabs(sb - 80.0) < 1e-9, "both samples then have the same shape (ZB 200 x 1, Z 400 x 0.2)");
  }

  std::printf("\n== toy samples ==\n");
  Weights w;
  makeWeights(w);
  Sample zb = makeZb(w, 1600, 11);
  Sample z = makeZ(w, 1600, 22);
  std::printf("  ZB events %zu, Z events %zu, towers/event %zu, duplicates %zu, missing w %zu\n",
              zb.ts.nEvents(), z.ts.nEvents(), zb.ts.nTowers() / zb.ts.nEvents(),
              zb.ts.nDuplicates() + z.ts.nDuplicates(), zb.ts.nMissingWeights() + z.ts.nMissingWeights());
  CHECK(zb.ts.nDuplicates() == 0 && zb.ts.nMissingWeights() == 0, "no duplicate or missing weight");

  ScanSetup s;
  s.fw = false;  // the toy generator works with the float arithmetic and MeV thresholds
  s.ptLo = 30.0;
  s.ptHi = 100.0;
  const double tRef = 45.0;
  const RefKind ref = RefKind::Db;

  const std::vector<double> refTrain = refMet(zb, ref, s, Split::Train);
  const double target = fractionAbove(refTrain, tRef);
  std::printf("  reference %s at T_ref=%.1f -> target fraction %.4f on train ZB\n", refName(ref),
              tRef, target);
  CHECK(target > 0.0 && target < 1.0, "target fraction is non trivial");

  {
    const Params pRef = dbCountsToMeV(runCounts(), s.larMev, s.tileMev);  // same as refMet Db, float arithmetic in the demo
    Result r = evaluateMatched(&pRef, zb, z, target, s, Split::Train);
    const double f = fractionAbove(metOf(zb.ts, &pRef, s, 0, false), r.T);
    CHECK(std::fabs(f - target) < 2.0 / (zb.ts.nEvents() / 2), "matching the reference to itself gives the same rate");
    CHECK(r.T <= tRef + 1e-9 && r.T > tRef - 1.0, "and T just below T_ref (largest MET value not passing)");
  }

  std::printf("\n== scan from a deliberately bad start ==\n");
  Counts start = makeCounts({2, 0, 2, 2, 6, 1, 6, 6});
  ScanOutput out = coordinateDescent(start, zb, z, target, s, 30, 4, true);
  std::printf("  evaluations: %zu, best: %s\n", out.nEval, countsToString(out.best).c_str());
  CHECK(out.trainRes.eff >= out.history.front().res.eff - 1e-12, "train efficiency did not decrease");
  bool mono = true;
  for (std::size_t i = 1; i < out.history.size(); ++i)
    if (out.history[i].res.eff < out.history[i - 1].res.eff - 1e-12) mono = false;
  CHECK(mono, "history is monotonic");
  CHECK(valid(out.best, s), "best set is valid (low < high, bounds)");

  const Validation v = validate(out.best, ref, tRef, zb, z, s, target, true);
  CHECK(std::fabs(v.rateNewVal - v.rateRefVal) < 0.05, "validation rate of new and ref compatible");

  std::printf("\n== second fold (train on odd events) and mu weights on the toy ==\n");
  {
    ScanSetup s1 = s;
    s1.trainParity = 1;
    const std::vector<double> refTrain1 = refMet(zb, ref, s1, Split::Train);
    const double target1 = fractionAbove(refTrain1, tRef);
    ScanOutput out1 = coordinateDescent(start, zb, z, target1, s1, 30, 4, false);
    const Validation v1 = validate(out1.best, ref, tRef, zb, z, s1, target1, false);
    std::printf("  fold 1 best: %s, val eff ref %.4f new %.4f\n", countsToString(out1.best).c_str(),
                v1.effRefVal.eff, v1.effNewVal.eff);
    CHECK(valid(out1.best, s1) && out1.trainRes.eff >= out1.history.front().res.eff - 1e-12, "fold 1 scan is sane");
    CHECK(std::fabs(v1.rateNewVal - v1.rateRefVal) < 0.05, "fold 1 validation rates compatible");
    // random-like weights: run the weighted path end to end
    Sample zbw = zb, zw = z;
    zbw.ew.assign(zbw.ts.nEvents(), 1.0);
    zw.ew.assign(zw.ts.nEvents(), 1.0);
    for (std::size_t i = 0; i < zbw.ew.size(); ++i) zbw.ew[i] = 0.5 + 0.5 * ((i * 7) % 5) / 4.0;
    for (std::size_t i = 0; i < zw.ew.size(); ++i) zw.ew[i] = 0.5 + 0.5 * ((i * 3) % 5) / 4.0;
    const double tgtW = fractionAbove(refMet(zbw, ref, s, Split::Train), tRef, zbw.weights());
    ScanOutput outW = coordinateDescent(start, zbw, zw, tgtW, s, 30, 4, false);
    const Validation vW = validate(outW.best, ref, tRef, zbw, zw, s, tgtW, false);
    std::printf("  weighted: target %.4f, best %s, val eff ref %.4f new %.4f (neff Z %.0f)\n", tgtW,
                countsToString(outW.best).c_str(), vW.effRefVal.eff, vW.effNewVal.eff, vW.effNewVal.neff);
    CHECK(valid(outW.best, s) && vW.effNewVal.neff > 0.0 && vW.effNewVal.neff <= static_cast<double>(vW.effNewVal.n) + 1e-9,
          "weighted scan runs, neff <= n");
  }

  std::printf("\n== frozen coordinates and rate matched validation ==\n");
  {
    ScanSetup sf = s;
    sf.frozen[3] = true;  // lowFcal
    sf.frozen[5] = true;  // highTrex
    Counts st = start;
    ScanOutput of = coordinateDescent(st, zb, z, target, sf, 30, 4, false);
    CHECK(of.best[3] == st[3] && of.best[5] == st[5], "frozen coordinates are not moved");
    const Validation vf = validate(of.best, ref, tRef, zb, z, sf, target, false);
    const Params pf = toMev(of.best, sf);
    const std::vector<double> zbv = metOf(zb.ts, &pf, sf, 1, false);
    CHECK(fractionAbove(zbv, vf.tNewValMatched) <= vf.rateRefVal + 1e-12, "T_new re-tuned on validation gives a rate <= ref rate");
    CHECK(vf.effNewValMatched.n > 0, "rate matched validation efficiency exists");
  }

  std::printf("\n== eta study on the toy (mu := 100 * event scale) ==\n");
  {
    // events with a known pile-up scale: raw energy per tower grows linearly with the scale
    Weights ws;
    makeWeights(ws);
    std::mt19937 rng(77);
    std::normal_distribution<double> gauss(0.0, 0.35);
    std::exponential_distribution<double> ex(1.0);
    EtaStudy es(0.4, 2.4);
    Params pa = runCounts();
    for (int i = 0; i < 300; ++i) {
      const double scale = std::exp(gauss(rng));
      TowerSet ts;
      for (int ie = 0; ie < kEta; ++ie)
        for (int ip = 0; ip < kPhi; ++ip)
          for (int k = 0; k < 2; ++k) {
            const int src = srcOf(ie, k);
            const double et = (k == 0 ? 400.0 : 500.0) * scale * ex(rng) * kWsrc[src];
            ts.addTower(static_cast<int>(et), static_cast<float>(-2.3 + 0.2 * ie),
                        static_cast<float>(-kPi + (ip + 0.5) * 2 * kPi / kPhi), src, ie * kPhi + ip, ws);
          }
      ts.endEvent();
      es.addEvent(ts, 0, pa, 100.0 * scale);
    }
    const EtaCell& c = es.cell(G_EM, 0);
    CHECK(c.raw.ok() && c.raw.slope() > 0.0, "raw energy per tower grows with the toy pile-up scale");
    CHECK(c.sub.slope() > 0.0 && c.sub.slope() < 3.0 * c.raw.slope(), "subtracted energy grows too, same order");
    CHECK(c.out.slope() < c.raw.slope(), "the corrected energy grows less than the raw one");
    std::printf("  EM |eta|<0.4: b_raw %.3f b_sub %.3f b_out %.3f MeV per tower per mu unit\n", c.raw.slope(), c.sub.slope(), c.out.slope());
    LinFit lf;
    for (int i = 0; i < 100; ++i) lf.add(i, 3.0 * i + 5.0);
    CHECK(std::fabs(lf.slope() - 3.0) < 1e-9 && lf.slopeErr() < 1e-9, "linear fit recovers an exact line");
  }

  std::printf("\n== factors on PileUpWeight per region (firmware arithmetic) ==\n");
  {
    Params pf = runCounts();
    pf.low[0] = 2; pf.low[1] = 0; pf.low[2] = 2; pf.low[3] = 2;
    pf.high[0] = 80; pf.high[1] = 80; pf.high[2] = 80; pf.high[3] = 80;
    const std::vector<double> m1 = zb.ts.metGeVFw(&pf, EtaMode::Fixed);
    Params pa1 = pf;
    for (double& a : pa1.alpha) a = 1.0;
    const std::vector<double> m2 = zb.ts.metGeVFw(&pa1, EtaMode::Fixed);
    bool same = true;
    for (std::size_t i = 0; i < m1.size(); ++i)
      if (m1[i] != m2[i]) same = false;
    CHECK(same, "alpha = 1 everywhere reproduces the MET of the file weights exactly");
    Params p0 = pf;
    for (double& a : p0.alpha) a = 0.0;
    const std::vector<double> mn = zb.ts.metGeVFw(nullptr, EtaMode::Fixed);
    const std::vector<double> m0 = zb.ts.metGeVFw(&p0, EtaMode::Fixed);
    double md = 0.0;
    for (std::size_t i = 0; i < mn.size(); ++i) md = std::max(md, std::fabs(mn[i] - m0[i]));
    CHECK(md < 1e-9, "alpha = 0 everywhere: nothing subtracted, same MET as no correction (toy energies are positive)");
    Params pe = pf;
    pe.alpha[0] = 0.5;  // EM |eta| < 1.6 only
    const std::vector<double> me = zb.ts.metGeVFw(&pe, EtaMode::Fixed);
    double dd = 0.0;
    for (std::size_t i = 0; i < m1.size(); ++i) dd += std::fabs(m1[i] - me[i]);
    CHECK(dd > 0.0, "changing the factor of one region changes the MET");
    // regions of the toy towers: EM (src 0) |eta| < 1.6 -> alphaIdx 0, src 2 (EMEC) at 1.6-2.3 -> 1
    bool idxOk = true;
    for (std::size_t k = zb.ts.evBegin(0); k < zb.ts.evEnd(0); ++k) {
      const Tower& t = zb.ts.tower(k);
      if (t.group == G_EM && t.alphaIdx > 2) idxOk = false;
      if (t.group == G_HAD_TREX && (t.alphaIdx != 3 && t.alphaIdx != 4)) idxOk = false;
      if (t.group == G_HAD_LAR && (t.alphaIdx != 5 && t.alphaIdx != 6)) idxOk = false;
    }
    CHECK(idxOk, "alpha region index consistent with the group");
    CHECK(effArea(zb.ts.tower(zb.ts.evBegin(0)), pe) >= 0, "effective area is non negative");

    // scan including the factors, firmware arithmetic, on the toy
    ScanSetup sa;
    sa.fw = true;
    sa.alphaScan = true;
    sa.ptLo = 30.0;
    sa.ptHi = 100.0;
    const Counts st0 = makeCounts({4, 0, 4, 4, 60, 8, 60, 60});
    const Params pst = toMev(st0, sa);
    const std::vector<double> refA = metOf(zb.ts, &pst, sa, 0, true);
    const double tgtA = fractionAbove(refA, 40.0);
    ScanOutput oa = coordinateDescent(st0, zb, z, tgtA, sa, 10, 4, false);
    bool monoA = true;
    for (std::size_t i = 1; i < oa.history.size(); ++i)
      if (oa.history[i].res.eff < oa.history[i - 1].res.eff - 1e-12) monoA = false;
    CHECK(monoA && valid(oa.best, sa), "scan with the alpha coordinates is monotonic and valid");
    std::printf("  best (toy, fw): %s\n", countsToString(oa.best).c_str());
  }

  std::printf("\n== no correction as extra reference point ==\n");
  {
    const std::vector<double> m0 = metOf(zb.ts, nullptr, s, 0, false);
    const double t0 = thresholdForFraction(m0, target);
    const std::vector<double> mz0 = metOf(z.ts, nullptr, s, 1, false);
    Eff e0 = efficiencyWindow(mz0, z.ptGeV, t0, s.ptLo, s.ptHi);
    std::printf("  no correction: T=%.2f GeV, val eff=%.4f +- %.4f\n", t0, e0.eff, e0.err);
  }

  std::printf("\n== coolinit rewrite ==\n");
  {
    const char* inp = "toy_in.coolinit";
    const char* outp = "toy_out.coolinit";
    std::ofstream f(inp);
    f << "<timeStamp>run-lumi</timeStamp>\n"
      << "sqlite://;schema=./x.db;dbname=CONDBR2\n/TRIGGER/L1Calo/V1/Calibration/JfexSystemSettings\n"
      << "JfexSystemSettings,0x00c00000,json:blob:{{\"PileUpCorrectionMET\": true, "
         "\"PileUpThresholdLowEm\": 16, \"PileUpThresholdHighEm\": 80, \"PileUpThresholdLowHadLar\": 20, "
         "\"PileUpThresholdHighHadLar\": 64, \"PileUpThresholdLowHadHecOverlap\": 16, "
         "\"PileUpThresholdHighHadHecOverlap\": 36, \"PileUpThresholdLowHadTrex\": 0, "
         "\"PileUpThresholdHighHadTrex\": 3, \"PileUpThresholdLowFcal\": 22, \"PileUpThresholdHighFcal\": 80}}\n";
    f.close();
    Counts c = makeCounts({1, 2, 3, 4, 50, 60, 70, 99});
    int n = rewriteCoolinit(inp, outp, c);
    CHECK(n == 8, "8 keys replaced");
    std::ifstream g(outp);
    std::stringstream b;
    b << g.rdbuf();
    const std::string t = b.str();
    CHECK(t.find("\"PileUpThresholdLowEm\": 1,") != std::string::npos, "LowEm = 1");
    CHECK(t.find("\"PileUpThresholdHighFcal\": 99}") != std::string::npos, "HighFcal = 99");
    CHECK(t.find("\"PileUpThresholdLowHadHecOverlap\": 16") != std::string::npos, "HecOverlap untouched");
    CHECK(t.find("\"PileUpCorrectionMET\": true") != std::string::npos, "other keys untouched");
    std::remove(inp);
    std::remove(outp);
  }

  std::printf("\n%s (%d failure%s)\n", g_fail ? "FAILED" : "ALL OK", g_fail, g_fail == 1 ? "" : "s");
  return g_fail ? 1 : 0;
}