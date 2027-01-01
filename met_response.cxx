// met_response.cxx
//
// MET response and resolution of the jFEX model versus the pT of the Z (Z->mumu sample), for three
// algorithms: no pile-up correction, the reference thresholds of the job, and a candidate set (default A).
// The ZeroBias sample is used to put the three algorithms at the same rate (rate matching, same
// procedure as scan_jfex), so that the response is compared at equal trigger rate:
//   for each T_ref, T_new is chosen such that the weighted ZB fraction above T_new (candidate) equals the
//   ZB fraction above T_ref (reference); T_none likewise for the no-correction algorithm.
//
// Hadronic recoil projection: the calorimeter MET of a Z->mumu event points along the Z direction
// (muons deposit little in the calorimeters), so
//     u_par  = (Ex cos(phiZ) + Ey sin(phiZ)) / 1000   [GeV],  response R = <u_par> / <pT(Z)>
//     u_perp = (-Ex sin(phiZ) + Ey cos(phiZ)) / 1000  [GeV],  resolution = RMS of u_perp
// The overall sign of (Ex, Ey) in the firmware convention is not assumed: it is fixed so that R > 0 on the
// no-correction algorithm for pT(Z) in [30,100) GeV (it is printed). Only ratios between algorithms matter
// for the conclusions, and the sign is common to all of them.
//
// Figures of merit per pT(Z) bin, for each algorithm:
//   R            response <u_par> / <pT>
//   rms_perp     resolution (GeV), RMS of u_perp
//   R*pT/rms     signal to noise, <u_par> / rms_perp, independent of the overall scale of the MET:
//                this is what decides the turn-on at equal rate, the scale itself does not matter.
//   <MET>        mean of |MET| (GeV)
// and the thresholds at equal rate. Events are weighted in ActualMu (same weights as the scan) if --mu-reweight 1.
//
// One event at a time is kept in memory (like eta_study). Needs ROOT.
// Build:  g++ -O2 -std=c++17 -ffp-contract=off -I../include met_response.cxx -o met_response $(root-config --cflags --libs)
// Example (one command line):
//   ./met_response --zb-file l1calo_hist_50k_data_HighPuZB.root --z-file l1calo_hist_50k_data_HighPeakMu.root
//        --weights simID_weights.txt --zb-pass-branch PassZB --mu-lo 50 --mu-hi 165 --mu-reweight 1
//        --t-ref 30,40,50 --out-csv met_response_A.csv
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

std::vector<std::string> splitStr(const std::string& s, char sep) {
  std::vector<std::string> out;
  std::stringstream ss(s);
  std::string item;
  while (std::getline(ss, item, sep))
    if (!item.empty()) out.push_back(item);
  return out;
}

constexpr int kNAlgo = 3;  // 0 none, 1 reference (job thresholds), 2 candidate
const char* algoName(int a) {
  static const char* n[kNAlgo] = {"none", "ref", "cand"};
  return n[a];
}

struct Options {
  std::string zbFile, zFile, tree = "MetTree", prefix = "jTower", weights, zbPass, outCsv, outTurnon;
  std::string cand = "20,2,4,6,84,6,48,80";  // candidate A
  std::string ref = "20,0,20,22,80,3,64,80";  // thresholds of the job (counts)
  std::string tRef = "30,40,50";
  double muLo = 50.0, muHi = 165.0, muBin = 5.0;
  bool muReweight = true;
  bool noZb = false;  // no ZeroBias sample (e.g. MC): response only, no rate matching, no mu reweighting
  bool useMu = true;  // false: ActualMu is not read (no mu window, no reweighting)
  double pseudoPt = 0.0;  // > 0: Z events with pT(Z) < this (GeV) serve as pseudo ZeroBias for the rate matching
  std::string rateFrac = "0.1192,0.0471,0.0206";  // target fractions of the pseudo ZB (the data values at T_ref 30, 40, 50)
  long maxEvents = 0;
};

bool parseCounts(const std::string& s, jfexpu::Params& p) {
  const auto v = splitStr(s, ',');
  if (v.size() != 8) return false;
  for (int g = 0; g < 4; ++g) {
    p.low[g] = std::atoi(v[g].c_str());
    p.high[g] = std::atoi(v[4 + g].c_str());
  }
  return true;
}

// Ex, Ey (MeV) of one event from the firmware model (cos/sin x512, >>9, TOB floor), sum of the TOB components
void metXY(const jfexpu::TowerSet& ts, const jfexpu::Params* p, const jfexpu::FwMetOpts& opts, double& ex, double& ey) {
  double blk[2 * jfexpu::kBlocks];
  ts.blockComponents(0, p, jfexpu::EtaMode::Fixed, jfexpu::RegionMode::Float, opts, blk);
  ex = 0.0;
  ey = 0.0;
  for (int b = 0; b < jfexpu::kBlocks; ++b) {
    ex += blk[2 * b];
    ey += blk[2 * b + 1];
  }
}

struct ZEvent {
  double pt, phi, mu;
  double ex[kNAlgo], ey[kNAlgo];
};

}  // namespace

int main(int argc, char** argv) {
  Options o;
  for (int i = 1; i + 1 < argc; i += 2) {
    const std::string k = argv[i], v = argv[i + 1];
    if (k == "--zb-file") o.zbFile = v;
    else if (k == "--z-file") o.zFile = v;
    else if (k == "--tree") o.tree = v;
    else if (k == "--prefix") o.prefix = v;
    else if (k == "--weights") o.weights = v;
    else if (k == "--zb-pass-branch") o.zbPass = v;
    else if (k == "--counts") o.cand = v;
    else if (k == "--ref-counts") o.ref = v;
    else if (k == "--t-ref") o.tRef = v;
    else if (k == "--mu-lo") o.muLo = std::atof(v.c_str());
    else if (k == "--mu-hi") o.muHi = std::atof(v.c_str());
    else if (k == "--mu-bin") o.muBin = std::atof(v.c_str());
    else if (k == "--mu-reweight") o.muReweight = (std::atoi(v.c_str()) != 0);
    else if (k == "--pseudo-zb-pt") o.pseudoPt = std::atof(v.c_str());
    else if (k == "--rate-frac") o.rateFrac = v;
    else if (k == "--no-zb") o.noZb = (std::atoi(v.c_str()) != 0);
    else if (k == "--no-mu") o.useMu = (std::atoi(v.c_str()) == 0);
    else if (k == "--max-events") o.maxEvents = std::atol(v.c_str());
    else if (k == "--out-csv") o.outCsv = v;
    else if (k == "--out-turnon") o.outTurnon = v;
    else {
      std::cerr << "unknown option " << k << "\n";
      return 1;
    }
  }
  if ((o.zbFile.empty() && !o.noZb) || o.zFile.empty() || o.weights.empty()) {
    std::cerr << "usage: met_response --zb-file F --z-file F --weights W [--zb-pass-branch PassZB] [--mu-lo 50 --mu-hi 165]\n"
                 "       [--mu-reweight 1 --mu-bin 5] [--counts 8 values (candidate)] [--ref-counts 8 values] [--t-ref 30,40,50]\n"
                 "       [--max-events N] [--out-csv f.csv] [--out-turnon f.csv]\n"
                 "       pseudo ZeroBias (Z events with pT(Z) < X GeV, X <= 30): --pseudo-zb-pt 10 [--rate-frac f1,f2,...]\n"
                 "       MC without ZeroBias: --no-zb 1 (response only, --zb-file not needed); --no-mu 1 if ActualMu is absent;\n"
                 "       the mu window is ignored when --mu-hi <= --mu-lo\n";
    return 1;
  }
  jfexpu::Params pRef = jfexpu::runCounts(), pCand = jfexpu::runCounts();  // keep the HadHec pair 16/36
  if (!parseCounts(o.ref, pRef) || !parseCounts(o.cand, pCand)) {
    std::cerr << "--counts and --ref-counts need 8 integers: lowEm,lowTrex,lowHadLar,lowFcal,highEm,highTrex,highHadLar,highFcal\n";
    return 1;
  }
  jfexpu::Weights weights;
  if (!weights.load(o.weights)) {
    std::cerr << "cannot read weights " << o.weights << "\n";
    return 1;
  }
  const jfexpu::Params* par[kNAlgo] = {nullptr, &pRef, &pCand};
  jfexpu::FwMetOpts opts;
  opts.intTrig = true;
  opts.tobQuant = true;
  opts.resMeV = 200;
  opts.fwdAngle = 1;

  // ------------------------------------------------------------ ZeroBias: |MET| per algorithm and ActualMu
  jfexpu::Sample zb;  // only mu and ptGeV are used (for the reweighting), no tower is kept
  std::vector<double> zbMet[kNAlgo];
  if (!o.noZb) {
    TChain chain(o.tree.c_str());
    for (const auto& f : splitStr(o.zbFile, ',')) chain.Add(f.c_str());
    if (chain.GetEntries() <= 0) {
      std::cerr << "no entry in " << o.zbFile << "\n";
      return 1;
    }
    TTreeReader reader(&chain);
    TTreeReaderArray<float> etMeV(reader, (o.prefix + "_et_MeV").c_str());
    TTreeReaderArray<float> eta(reader, (o.prefix + "_eta").c_str());
    TTreeReaderArray<float> phi(reader, (o.prefix + "_phi").c_str());
    TTreeReaderArray<int> src(reader, (o.prefix + "_calosource").c_str());
    TTreeReaderArray<int> simId(reader, (o.prefix + "_SimID").c_str());
    TTreeReaderArray<float> mu(reader, "ActualMu");
    TTreeReaderValue<std::vector<bool>>* pass = nullptr;
    if (!o.zbPass.empty()) pass = new TTreeReaderValue<std::vector<bool>>(reader, o.zbPass.c_str());
    if (o.maxEvents > 0) reader.SetEntriesRange(0, o.maxEvents);
    long nRead = 0;
    while (reader.Next()) {
      ++nRead;
      if (etMeV.GetSize() == 0 || mu.GetSize() == 0) continue;
      if (pass && ((**pass).empty() || !(**pass)[0])) continue;
      const double m = mu[0];
      if (m < o.muLo || m >= o.muHi) continue;
      jfexpu::TowerSet ts;
      for (std::size_t k = 0; k < etMeV.GetSize(); ++k)
        ts.addTower(static_cast<int>(etMeV[k]), eta[k], phi[k], src[k], simId[k], weights);
      ts.endEvent();
      for (int a = 0; a < kNAlgo; ++a) {
        double ex, ey;
        metXY(ts, par[a], opts, ex, ey);
        zbMet[a].push_back(std::sqrt(ex * ex + ey * ey) / 1000.0);
      }
      zb.mu.push_back(m);
      zb.ptGeV.push_back(1.0);
    }
    delete pass;
    std::printf("ZB: read %ld entries, kept %zu events with ActualMu in [%.0f, %.0f)\n", nRead, zb.mu.size(), o.muLo, o.muHi);
  }

  // ------------------------------------------------------------ Z sample: pT, phi, Ex, Ey per algorithm
  jfexpu::Sample zs;  // mu and ptGeV for the reweighting
  std::vector<ZEvent> zev;
  {
    TChain chain(o.tree.c_str());
    for (const auto& f : splitStr(o.zFile, ',')) chain.Add(f.c_str());
    if (chain.GetEntries() <= 0) {
      std::cerr << "no entry in " << o.zFile << "\n";
      return 1;
    }
    TTreeReader reader(&chain);
    TTreeReaderArray<float> etMeV(reader, (o.prefix + "_et_MeV").c_str());
    TTreeReaderArray<float> eta(reader, (o.prefix + "_eta").c_str());
    TTreeReaderArray<float> phi(reader, (o.prefix + "_phi").c_str());
    TTreeReaderArray<int> src(reader, (o.prefix + "_calosource").c_str());
    TTreeReaderArray<int> simId(reader, (o.prefix + "_SimID").c_str());
    TTreeReaderArray<float>* muR = o.useMu ? new TTreeReaderArray<float>(reader, "ActualMu") : nullptr;
    TTreeReaderValue<double> zPt(reader, "DiMuonPt");    // MeV
    TTreeReaderValue<double> zPhi(reader, "DiMuonPhi");  // rad, -999 if no Z
    if (o.maxEvents > 0) reader.SetEntriesRange(0, o.maxEvents);
    long nRead = 0;
    while (reader.Next()) {
      ++nRead;
      if (etMeV.GetSize() == 0) continue;
      double m = -1.0;
      if (muR) {
        if (muR->GetSize() == 0) continue;
        m = (*muR)[0];
        if (o.muHi > o.muLo && (m < o.muLo || m >= o.muHi)) continue;
      }
      if (*zPt <= 0.0 || *zPhi < -10.0) continue;
      jfexpu::TowerSet ts;
      for (std::size_t k = 0; k < etMeV.GetSize(); ++k)
        ts.addTower(static_cast<int>(etMeV[k]), eta[k], phi[k], src[k], simId[k], weights);
      ts.endEvent();
      ZEvent e;
      e.pt = *zPt / 1000.0;
      e.phi = *zPhi;
      e.mu = m;
      for (int a = 0; a < kNAlgo; ++a) metXY(ts, par[a], opts, e.ex[a], e.ey[a]);
      zev.push_back(e);
      zs.mu.push_back(m);
      zs.ptGeV.push_back(e.pt);
    }
    delete muR;
    if (muR && o.muHi > o.muLo)
      std::printf("Z : read %ld entries, kept %zu events with a Z and ActualMu in [%.0f, %.0f)\n", nRead, zev.size(), o.muLo, o.muHi);
    else
      std::printf("Z : read %ld entries, kept %zu events with a Z (no mu window)\n", nRead, zev.size());
  }
  if ((!o.noZb && zb.mu.empty()) || zev.empty()) {
    std::cerr << "no event kept\n";
    return 1;
  }
  if (!o.noZb && o.useMu && o.muReweight) jfexpu::reweightInMu(zb, zs, o.muBin, true);
  const std::vector<double>* ewB = zb.weights();
  const std::vector<double>* ewZ = zs.weights();

  // ------------------------------------------------------------ projections (sign fixed on the no-correction algorithm)
  const std::size_t nz = zev.size();
  std::vector<double> upar[kNAlgo], uperp[kNAlgo], metz[kNAlgo];
  for (int a = 0; a < kNAlgo; ++a) {
    upar[a].resize(nz);
    uperp[a].resize(nz);
    metz[a].resize(nz);
    for (std::size_t i = 0; i < nz; ++i) {
      const double c = std::cos(zev[i].phi), s = std::sin(zev[i].phi);
      upar[a][i] = (zev[i].ex[a] * c + zev[i].ey[a] * s) / 1000.0;
      uperp[a][i] = (-zev[i].ex[a] * s + zev[i].ey[a] * c) / 1000.0;
      metz[a][i] = std::sqrt(zev[i].ex[a] * zev[i].ex[a] + zev[i].ey[a] * zev[i].ey[a]) / 1000.0;
    }
  }
  double sgn = 1.0;
  {
    double sw = 0.0, su = 0.0;
    for (std::size_t i = 0; i < nz; ++i) {
      if (zev[i].pt < 30.0 || zev[i].pt >= 100.0) continue;
      const double w = ewZ ? (*ewZ)[i] : 1.0;
      sw += w;
      su += w * upar[0][i];
    }
    if (sw > 0.0 && su < 0.0) sgn = -1.0;
    std::printf("\nsign of the MET vector fixed so that R > 0 for the no-correction algorithm: sign = %+.0f\n", sgn);
  }
  for (int a = 0; a < kNAlgo; ++a)
    for (std::size_t i = 0; i < nz; ++i) upar[a][i] *= sgn;
  // u_perp has no meaning for its sign (only its RMS is used)

  // ------------------------------------------------------------ rate matching
  const auto trv = splitStr(o.tRef, ',');
  std::vector<double> tRefs;
  for (const auto& s : trv) tRefs.push_back(std::atof(s.c_str()));

  std::printf("\nCandidate counts: low %d %d %d %d, high %d %d %d %d; reference counts: low %d %d %d %d, high %d %d %d %d\n",
              pCand.low[0], pCand.low[1], pCand.low[2], pCand.low[3], pCand.high[0], pCand.high[1], pCand.high[2], pCand.high[3],
              pRef.low[0], pRef.low[1], pRef.low[2], pRef.low[3], pRef.high[0], pRef.high[1], pRef.high[2], pRef.high[3]);
  std::FILE* csv = o.outCsv.empty() ? nullptr : std::fopen(o.outCsv.c_str(), "w");
  if (csv) std::fprintf(csv, "algo,ptLo,ptHi,n,neff,meanPt,R,rmsPar,rmsPerp,snr,meanMet,meanMu\n");
  // turn-on curves at equal rate: one row per (mode, algo, T_ref, pT bin), mode = zb (real ZeroBias) or pseudo
  std::FILE* tcsv = o.outTurnon.empty() ? nullptr : std::fopen(o.outTurnon.c_str(), "w");
  if (tcsv) std::fprintf(tcsv, "mode,algo,tRef,frac,thr,ptLo,ptHi,n,neff,eff,err\n");
  auto writeTurnon = [&](const char* mode, int a, double tr, double frac, double thr) {
    if (!tcsv) return;
    const auto tb = jfexpu::turnOn(metz[a], zs.ptGeV, thr, 10.0, 200.0, ewZ);
    for (const auto& b : tb) {
      if (b.e.n == 0) continue;
      std::fprintf(tcsv, "%s,%s,%.1f,%.5f,%.3f,%.0f,%.0f,%zu,%.1f,%.5f,%.5f\n", mode, algoName(a), tr, frac, thr, b.lo, b.hi, b.e.n,
                   b.e.neff, b.e.eff, b.e.err);
    }
  };

  // response table by pT(Z) bin (does not depend on T_ref)
  std::printf("\nResponse and resolution versus pT(Z) (weights: %s)\n", ewZ ? "mu reweighting" : "none");
  std::printf("  pT bin (GeV)     n   | algo   R      rms_perp  R*pT/rms_perp  <MET>\n");
  double edges[] = {0, 10, 20, 30, 40, 50, 60, 70, 80, 100, 130, 200, 1000};
  const int nb = static_cast<int>(sizeof(edges) / sizeof(edges[0])) - 1;
  double rWin[kNAlgo] = {0, 0, 0}, snrWin[kNAlgo] = {0, 0, 0};
  for (int b = 0; b < nb + 1; ++b) {
    double lo, hi;
    if (b < nb) {
      lo = edges[b];
      hi = edges[b + 1];
    } else {  // extra line: the window of the figure of merit
      lo = 30.0;
      hi = 100.0;
    }
    for (int a = 0; a < kNAlgo; ++a) {
      double sw = 0.0, sw2 = 0.0, spt = 0.0, sup = 0.0, sumet = 0.0, smu = 0.0;
      long n = 0;
      for (std::size_t i = 0; i < nz; ++i) {
        if (zev[i].pt < lo || zev[i].pt >= hi) continue;
        const double w = ewZ ? (*ewZ)[i] : 1.0;
        if (w <= 0.0) continue;
        sw += w;
        sw2 += w * w;
        spt += w * zev[i].pt;
        sup += w * upar[a][i];
        sumet += w * metz[a][i];
        smu += w * zev[i].mu;
        ++n;
      }
      if (sw <= 0.0 || n < 2) continue;
      const double mpar = sup / sw;
      double vpar = 0.0, vperp = 0.0, mperp = 0.0;
      for (std::size_t i = 0; i < nz; ++i) {
        if (zev[i].pt < lo || zev[i].pt >= hi) continue;
        const double w = ewZ ? (*ewZ)[i] : 1.0;
        if (w <= 0.0) continue;
        mperp += w * uperp[a][i];
      }
      mperp /= sw;
      for (std::size_t i = 0; i < nz; ++i) {
        if (zev[i].pt < lo || zev[i].pt >= hi) continue;
        const double w = ewZ ? (*ewZ)[i] : 1.0;
        if (w <= 0.0) continue;
        vpar += w * (upar[a][i] - mpar) * (upar[a][i] - mpar);
        vperp += w * (uperp[a][i] - mperp) * (uperp[a][i] - mperp);
      }
      const double rmsPar = std::sqrt(vpar / sw), rmsPerp = std::sqrt(vperp / sw);
      const double meanPt = spt / sw;
      const double R = mpar / meanPt;
      const double snr = rmsPerp > 0.0 ? mpar / rmsPerp : 0.0;
      const double neff = sw2 > 0.0 ? sw * sw / sw2 : 0.0;
      if (b == nb) {
        rWin[a] = R;
        snrWin[a] = snr;
      }
      std::printf("  %4.0f - %4.0f  %6ld  | %-5s %6.3f  %7.2f   %8.2f      %7.2f%s\n", lo, hi, n, algoName(a), R, rmsPerp, snr,
                  sumet / sw, (b == nb) ? "   [window 30-100]" : "");
      if (csv)  // the last line (b == nb) is the [30,100) window of the figure of merit
        std::fprintf(csv, "%s,%.0f,%.0f,%ld,%.1f,%.2f,%.4f,%.3f,%.3f,%.3f,%.3f,%.2f\n", algoName(a), lo, hi, n, neff, meanPt, R, rmsPar,
                     rmsPerp, snr, sumet / sw, smu / sw);
    }
  }
  std::printf("\nWindow 30-100 GeV: R ref %.3f cand %.3f (cand/ref %.3f); R*pT/rms_perp ref %.2f cand %.2f (cand/ref %.3f)\n", rWin[1],
              rWin[2], rWin[1] > 0 ? rWin[2] / rWin[1] : 0.0, snrWin[1], snrWin[2], snrWin[1] > 0 ? snrWin[2] / snrWin[1] : 0.0);

  // equal rate thresholds and efficiencies (cross-check with scan_jfex, same events but no fold split)
  // pseudo ZeroBias: Z events with a small pT(Z) carry almost only pile-up in the calorimeter. The three algorithms are
  // each put at the same fraction of this sample (rate matching), then the efficiency in [30,100) GeV is measured on the
  // other events (disjoint as long as the pseudo ZB cut is <= 30 GeV). Validate it on data first (real ZB table below).
  if (o.pseudoPt > 0.0) {
    if (o.pseudoPt > 30.0) std::printf("\nWARNING: --pseudo-zb-pt %.1f overlaps the efficiency window [30,100)\n", o.pseudoPt);
    std::vector<double> pz[kNAlgo], pw;
    for (std::size_t i = 0; i < nz; ++i) {
      if (zev[i].pt >= o.pseudoPt) continue;
      for (int a = 0; a < kNAlgo; ++a) pz[a].push_back(metz[a][i]);
      pw.push_back(ewZ ? (*ewZ)[i] : 1.0);
    }
    std::printf("\nPseudo ZeroBias: %zu Z events with pT(Z) < %.1f GeV (weights: %s)\n", pz[0].size(), o.pseudoPt,
                ewZ ? "mu reweighting" : "none");
    std::printf("  fraction  n above(ref)   T_ref    T_none   T_cand  T_cand/T_ref   eff[30,100): ref    none    cand    gain(cand-ref)  gain(cand-none)\n");
    for (const auto& fs : splitStr(o.rateFrac, ',')) {
      const double f = std::atof(fs.c_str());
      double thr[kNAlgo];
      jfexpu::Eff e[kNAlgo];
      bool ok = true;
      for (int a = 0; a < kNAlgo; ++a) {
        thr[a] = jfexpu::thresholdForFraction(pz[a], f, &pw);
        if (thr[a] < 0.0) ok = false;
        e[a] = jfexpu::efficiencyWindow(metz[a], zs.ptGeV, thr[a], 30.0, 100.0, ewZ);
      }
      if (ok)
        for (int a = 0; a < kNAlgo; ++a) writeTurnon("pseudo", a, 0.0, f, thr[a]);
      if (!ok) {
        std::printf("  %.4f   threshold not found (too few pseudo ZB events)\n", f);
        continue;
      }
      double nAbove = 0.0;
      for (std::size_t k = 0; k < pz[1].size(); ++k)
        if (pz[1][k] > thr[1]) nAbove += 1.0;
      std::printf("  %.4f   %8.0f     %6.2f   %6.2f   %6.2f   %6.3f                      %.3f  %.3f  %.3f   %+.3f +- %.3f  %+.3f\n", f, nAbove,
                  thr[1], thr[0], thr[2], thr[1] > 0 ? thr[2] / thr[1] : 0.0, e[1].eff, e[0].eff, e[2].eff, e[2].eff - e[1].eff,
                  std::sqrt(e[1].err * e[1].err + e[2].err * e[2].err), e[2].eff - e[0].eff);
    }
    std::printf("  Caveat: the pseudo ZB keeps a small genuine recoil and the dimuon selection; compare with the real ZB table on data.\n");
  }

  if (o.noZb) {
    if (csv) std::fclose(csv);
    if (tcsv) std::fclose(tcsv);
    if (o.pseudoPt <= 0.0) std::printf("\nno ZeroBias sample (--no-zb 1): no rate matching, response and resolution only.\n");
    return 0;
  }
  std::printf("\nEqual ZB rate (weighted fraction above threshold of the reference = fraction above T_new)\n");
  std::printf("  T_ref   frac     T_none   T_cand   T_cand/T_ref   eff[30,100): ref   none    cand    gain(cand-ref)\n");
  for (double T : tRefs) {
    const double frac = jfexpu::fractionAbove(zbMet[1], T, ewB);
    const double tNone = jfexpu::thresholdForFraction(zbMet[0], frac, ewB);
    const double tCand = jfexpu::thresholdForFraction(zbMet[2], frac, ewB);
    const auto eRef = jfexpu::efficiencyWindow(metz[1], zs.ptGeV, T, 30.0, 100.0, ewZ);
    const auto eNone = jfexpu::efficiencyWindow(metz[0], zs.ptGeV, tNone, 30.0, 100.0, ewZ);
    const auto eCand = jfexpu::efficiencyWindow(metz[2], zs.ptGeV, tCand, 30.0, 100.0, ewZ);
    writeTurnon("zb", 0, T, frac, tNone);
    writeTurnon("zb", 1, T, frac, T);
    writeTurnon("zb", 2, T, frac, tCand);
    std::printf("  %5.1f  %.5f  %6.2f   %6.2f   %6.3f                      %.3f  %.3f  %.3f   %+.3f\n", T, frac, tNone, tCand,
                T > 0 ? tCand / T : 0.0, eRef.eff, eNone.eff, eCand.eff, eCand.eff - eRef.eff);
  }
  std::printf("\nReading: if R*pT/rms_perp of cand >= ref, the lower MET scale at equal rate is a change of scale (hence of\n"
              "the menu threshold) and not a loss of information; the menu threshold must then be rescaled by about T_cand/T_ref.\n");
  if (csv) std::fclose(csv);
  if (tcsv) std::fclose(tcsv);
  return 0;
}