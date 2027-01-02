// compare_data_emul.C
//
// Tower by tower comparison of the jFEX data towers (read out from the
// hardware, prescaled) and the emulated towers (rebuilt from the supercells,
// all events) in the MetTree written by jFEXMet.cxx.
//
// Only events that have data towers are used. Within an event, a data tower
// and an emulated tower are the same tower if they have the same
// (SimID, calosource), as in the weight file keys. A tower present in one
// container and absent in the other is counted as "missing", and its Et on
// the other side is taken as 0 in the sums.
//
// Branches read, for each prefix (default jTower for the emulated towers and
// jTower_data for the data towers):
//   <prefix>_et_MeV, <prefix>_eta   vector<float>
//   <prefix>_calosource, <prefix>_SimID   vector<int>
//   ActualMu   vector<float> (optional, for plot 6)
//
// Plots (PNG and PDF in outdir):
//   1_Et_emul_vs_data         Et emulated vs Et data for matched towers (log z)
//   2_diff_per_source         Et(emulated) - Et(data) in MeV, per calosource
//   3_relDiff_vs_EtData       mean of (emul - data) / data vs Et(data)
//   4_missing_vs_eta          fraction of towers (Et > 0) without partner, vs eta
//   5_sumEt_emul_vs_data      per event scalar sum of Et, emulated vs data
//   6_sumEtDiff_vs_mu         per event sum(emul) - sum(data) vs ActualMu
// Normalisation (last argument "normalize", default true): plots 1 and 2 are in
// towers per event, plot 5 in fraction of events; plots 3, 4, 6 are profiles.
// Use normalize=false for raw counts.
// and a table in the terminal: counts of matched, missing and identical towers.
//
// Run (ACLiC):
//   root -l -b -q 'compare_data_emul.C+("file.root")'
//   root -l -b -q 'compare_data_emul.C+("file.root", "plots_cmp", "MetTree", -1,
//        "#sqrt{s} = 13.6 TeV", "Data 2026", "Z#mu#mu", "jTower", "jTower_data")'
// AtlasStyle.C, AtlasLabels.C, AtlasUtils.C (and .h) must be in the current
// directory. Do not run it in the same root session as the other macros.

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "TCanvas.h"
#include "TChain.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TProfile.h"
#include "TROOT.h"
#include "TStyle.h"
#include "TSystem.h"

// these are not headers - do not treat them as such - needed for ROOT6
#include "AtlasLabels.C"
#include "AtlasUtils.C"
#include "AtlasStyle.C"

namespace {

bool gNorm = true;  // normalise the distributions to the number of events
const double kEtaMax = 4.9;
const int kEtaBins = 98;
const double kMuMin = 20.0, kMuMax = 180.0;
const int kMuBins = 80;
const char* kSourceName[7] = {"barrel", "tile", "emec", "hec", "fcal1", "fcal2", "fcal3"};
const int kColors[] = {kBlack, kRed + 1, kBlue + 1, kGreen + 2, kOrange + 1, kMagenta + 1, kCyan + 2};

std::string gLine2 = "#sqrt{s} = 13.6 TeV";
std::string gLine3 = "Data 2026";
std::string gLine4 = "Physics-Main, Z#mu#mu, L1CALO1";

void drawLabels() {
  ATLASLabel(0.20, 0.90, "Internal");
  TLatex latex;
  latex.SetNDC();
  latex.SetTextSize(0.032);
  if (!gLine2.empty()) latex.DrawLatexNDC(.20, .85, gLine2.c_str());
  if (!gLine3.empty()) latex.DrawLatexNDC(.20, .80, gLine3.c_str());
  if (!gLine4.empty()) latex.DrawLatexNDC(.20, .75, gLine4.c_str());
}

void save(TCanvas* c, const std::string& outdir, const std::string& name) {
  c->SaveAs((outdir + "/" + name + ".png").c_str());
  c->SaveAs((outdir + "/" + name + ".pdf").c_str());
}

long long makeKey(int id, int src) { return static_cast<long long>(id) * 10 + src; }

struct Entry {
  float et;   // MeV
  float eta;
  int src;
  bool seen;  // an emulated partner was found
};

struct Counts {
  long long nData = 0, nEmul = 0, nBoth = 0;
  long long onlyData = 0, onlyEmul = 0;        // all
  long long onlyDataPos = 0, onlyEmulPos = 0;  // with Et > 0
  long long equal = 0;                         // matched with identical Et (MeV)
  long long bothPos = 0;                       // matched, at least one Et > 0
  long long equalPos = 0;                      // matched, at least one Et > 0, identical
};

}  // namespace

// -------------------------------------------------------------- entry point
void compare_data_emul(const char* filename, const char* outdir = "plots_cmp", const char* treeName = "MetTree",
                       long maxEntries = -1, const char* line2 = "#sqrt{s} = 13.6 TeV",
                       const char* line3 = "Data 2026", const char* line4 = "Physics-Main, Z#mu#mu, L1CALO1",
                       const char* emulPrefix = "jTower", const char* dataPrefix = "jTower_data",
                       bool normalize = true) {
  gROOT->SetBatch(1);
  SetAtlasStyle();
  gLine2 = line2;
  gLine3 = line3;
  gLine4 = line4;
  gNorm = normalize;
  gSystem->mkdir(outdir, true);

  TChain chain(treeName);
  chain.Add(filename);
  const Long64_t nEntries = chain.GetEntries();
  if (nEntries <= 0) {
    std::cerr << "ERROR: no entry for '" << filename << "' with tree " << treeName << std::endl;
    return;
  }

  const std::string pe = emulPrefix, pd = dataPrefix;
  const char* suffixes[] = {"_et_MeV", "_eta", "_calosource", "_SimID"};
  for (const std::string& pre : {pe, pd}) {
    for (const char* sfx : suffixes) {
      if (!chain.GetBranch((pre + sfx).c_str())) {
        std::cerr << "ERROR: branch " << pre << sfx << " not found" << std::endl;
        return;
      }
    }
  }
  const bool hasMu = (chain.GetBranch("ActualMu") != nullptr);

  std::vector<float> *etE = nullptr, *etaE = nullptr, *etD = nullptr, *etaD = nullptr, *mu = nullptr;
  std::vector<int> *srcE = nullptr, *idE = nullptr, *srcD = nullptr, *idD = nullptr;
  chain.SetBranchStatus("*", 0);
  int bad = 0;
  auto attach = [&](const std::string& name, auto** addr) {  // typed overload of SetBranchAddress
    chain.SetBranchStatus(name.c_str(), 1);
    if (chain.SetBranchAddress(name.c_str(), addr) < 0) {
      std::cerr << "ERROR: cannot attach " << name << " (type mismatch?)" << std::endl;
      ++bad;
    }
  };
  attach(pe + "_et_MeV", &etE);
  attach(pe + "_eta", &etaE);
  attach(pe + "_calosource", &srcE);
  attach(pe + "_SimID", &idE);
  attach(pd + "_et_MeV", &etD);
  attach(pd + "_eta", &etaD);
  attach(pd + "_calosource", &srcD);
  attach(pd + "_SimID", &idD);
  if (hasMu) attach("ActualMu", &mu);
  if (bad) return;

  // ---- histograms
  TH2D* h2 = new TH2D("h2_et", ";Data tower E_{T} [GeV];Emulated tower E_{T} [GeV]", 100, 0., 20., 100, 0., 20.);
  TH1D* hDiff[7];
  for (int s = 0; s < 7; ++s)
    hDiff[s] = new TH1D(Form("h_diff_%d", s), ";E_{T}(emulated) - E_{T}(data) [MeV];Towers", 201, -2010., 2010.);
  TProfile* pRel = new TProfile("p_rel", ";Data tower E_{T} [GeV];<(E_{T}^{emul} - E_{T}^{data}) / E_{T}^{data}>",
                                40, 0., 20.);
  TProfile* pMissEmul = new TProfile("p_miss_emul", ";Tower #eta;Fraction of data towers (E_{T} > 0) without emulated partner",
                                     kEtaBins, -kEtaMax, kEtaMax);
  TProfile* pMissData = new TProfile("p_miss_data", ";Tower #eta;Fraction of emulated towers (E_{T} > 0) without data partner",
                                     kEtaBins, -kEtaMax, kEtaMax);

  Counts total;
  Counts bySrc[7];
  std::vector<float> sumD, sumE, muList, sumDiff;
  long long nEventsAll = 0, nEventsBoth = 0, nDupData = 0, nDupEmul = 0, nBadEvents = 0;

  const Long64_t n = (maxEntries > 0 && maxEntries < nEntries) ? maxEntries : nEntries;
  std::cout << "Reading " << n << " of " << nEntries << " events" << std::endl;

  std::unordered_map<long long, Entry> dmap;
  std::unordered_set<long long> seenEmul;

  for (Long64_t i = 0; i < n; ++i) {
    chain.GetEntry(i);
    ++nEventsAll;
    if (etD->empty() || etE->empty()) continue;  // only events with both
    if (etD->size() != etaD->size() || etD->size() != srcD->size() || etD->size() != idD->size() ||
        etE->size() != etaE->size() || etE->size() != srcE->size() || etE->size() != idE->size()) {
      ++nBadEvents;
      continue;
    }
    ++nEventsBoth;
    dmap.clear();
    seenEmul.clear();
    double sD = 0., sE = 0.;

    for (size_t k = 0; k < etD->size(); ++k) {
      const int s = (*srcD)[k];
      if (s < 0 || s > 6) continue;
      Entry e{(*etD)[k], (*etaD)[k], s, false};
      if (!dmap.emplace(makeKey((*idD)[k], s), e).second) {
        ++nDupData;
        continue;
      }
      sD += e.et;
    }

    for (size_t k = 0; k < etE->size(); ++k) {
      const int s = (*srcE)[k];
      if (s < 0 || s > 6) continue;
      const long long key = makeKey((*idE)[k], s);
      if (!seenEmul.insert(key).second) {
        ++nDupEmul;
        continue;
      }
      const float eE = (*etE)[k];
      sE += eE;
      ++total.nEmul;
      ++bySrc[s].nEmul;
      auto it = dmap.find(key);
      if (it == dmap.end()) {
        ++total.onlyEmul;
        ++bySrc[s].onlyEmul;
        if (eE > 0) {
          ++total.onlyEmulPos;
          ++bySrc[s].onlyEmulPos;
          pMissData->Fill((*etaE)[k], 1.0);
        }
        hDiff[s]->Fill(std::max(-2005.0, std::min(2005.0, static_cast<double>(eE))));  // data side counted as 0
        continue;
      }
      Entry& d = it->second;
      d.seen = true;
      ++total.nBoth;
      ++bySrc[s].nBoth;
      if (eE > 0) pMissData->Fill((*etaE)[k], 0.0);
      const double diff = static_cast<double>(eE) - d.et;
      hDiff[s]->Fill(std::max(-2005.0, std::min(2005.0, diff)));
      if (d.et > 0 || eE > 0) {
        ++total.bothPos;
        ++bySrc[s].bothPos;
        if (diff == 0.0) {
          ++total.equalPos;
          ++bySrc[s].equalPos;
        }
      }
      if (diff == 0.0) {
        ++total.equal;
        ++bySrc[s].equal;
      }
      h2->Fill(d.et / 1000.0, eE / 1000.0);
      if (d.et > 0) pRel->Fill(d.et / 1000.0, diff / d.et);
    }

    for (auto& kv : dmap) {
      const Entry& d = kv.second;
      ++total.nData;
      ++bySrc[d.src].nData;
      if (d.et > 0) pMissEmul->Fill(d.eta, d.seen ? 0.0 : 1.0);
      if (!d.seen) {
        ++total.onlyData;
        ++bySrc[d.src].onlyData;
        if (d.et > 0) {
          ++total.onlyDataPos;
          ++bySrc[d.src].onlyDataPos;
        }
        hDiff[d.src]->Fill(std::max(-2005.0, std::min(2005.0, -static_cast<double>(d.et))));  // emulated side 0
      }
    }

    sumD.push_back(static_cast<float>(sD / 1000.0));
    sumE.push_back(static_cast<float>(sE / 1000.0));
    if (hasMu && mu && !mu->empty()) {
      muList.push_back(mu->at(0));
      sumDiff.push_back(static_cast<float>((sE - sD) / 1000.0));
    } else {
      muList.push_back(-1.f);
      sumDiff.push_back(0.f);
    }
  }

  // ---- terminal summary
  std::cout << "\nEvents read: " << nEventsAll << ", with both tower containers: " << nEventsBoth
            << " (" << (nEventsAll ? 100.0 * nEventsBoth / nEventsAll : 0.0) << " %)" << std::endl;
  if (nBadEvents) std::cout << "WARNING: " << nBadEvents << " events with vectors of different sizes skipped" << std::endl;
  std::cout << "Duplicated keys dropped: data " << nDupData << ", emulated " << nDupEmul << std::endl;
  std::cout << "\nsource    data    emul  matched  onlyData(Et>0)  onlyEmul(Et>0)  identical(matched, one Et>0)" << std::endl;
  auto printRow = [](const char* name, const Counts& c) {
    std::cout << name << "  " << c.nData << "  " << c.nEmul << "  " << c.nBoth << "  " << c.onlyData << "("
              << c.onlyDataPos << ")  " << c.onlyEmul << "(" << c.onlyEmulPos << ")  " << c.equalPos << " / "
              << c.bothPos << " (" << (c.bothPos ? 100.0 * c.equalPos / c.bothPos : 0.0) << " %)" << std::endl;
  };
  for (int s = 0; s < 7; ++s)
    if (bySrc[s].nData + bySrc[s].nEmul > 0) printRow(kSourceName[s], bySrc[s]);
  printRow("total ", total);
  if (nEventsBoth == 0) {
    std::cout << "No event with both data and emulated towers: nothing to plot." << std::endl;
    return;
  }

  // ---- plot 1
  {
    TCanvas* c = new TCanvas("c1", "Et emul vs data", 900, 750);
    c->SetRightMargin(0.15);
    c->SetLogz();
    if (gNorm) h2->Scale(1.0 / nEventsBoth);
    h2->GetZaxis()->SetTitle(gNorm ? "Towers per event" : "Towers");
    h2->Draw("COLZ");
    drawLabels();
    save(c, outdir, "1_Et_emul_vs_data");
  }

  // ---- plot 2
  {
    TCanvas* c = new TCanvas("c2", "diff", 900, 750);
    c->SetLogy();
    TLegend* leg = new TLegend(0.58, 0.64, 0.92, 0.90);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextFont(42);
    leg->SetTextSize(0.032);
    leg->SetNColumns(2);
    double ymax = 0, ymin = 1e30;
    for (int s = 0; s < 7; ++s) {
      if (gNorm) hDiff[s]->Scale(1.0 / nEventsBoth);
      hDiff[s]->GetYaxis()->SetTitle(gNorm ? "Towers per event" : "Towers");
      ymax = std::max(ymax, hDiff[s]->GetMaximum());
      if (hDiff[s]->GetEntries() > 0) ymin = std::min(ymin, hDiff[s]->GetMinimum(0.));
    }
    bool first = true;
    for (int s = 0; s < 7; ++s) {
      if (hDiff[s]->GetEntries() == 0) continue;
      hDiff[s]->SetLineColor(kColors[s]);
      hDiff[s]->GetYaxis()->SetRangeUser(0.3 * ymin, 100.0 * ymax);
      hDiff[s]->Draw(first ? "HIST" : "HIST SAME");
      first = false;
      leg->AddEntry(hDiff[s], kSourceName[s], "l");
    }
    leg->Draw();
    drawLabels();
    save(c, outdir, "2_diff_per_source");
  }

  // ---- plot 3
  {
    TCanvas* c = new TCanvas("c3", "relative diff", 900, 750);
    pRel->SetMarkerStyle(20);
    pRel->Draw("E1");
    drawLabels();
    save(c, outdir, "3_relDiff_vs_EtData");
  }

  // ---- plot 4
  {
    TCanvas* c = new TCanvas("c4", "missing vs eta", 900, 750);
    TLegend* leg = new TLegend(0.40, 0.64, 0.92, 0.72);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextFont(42);
    leg->SetTextSize(0.032);
    pMissEmul->SetLineColor(kRed + 1);
    pMissEmul->SetMarkerColor(kRed + 1);
    pMissEmul->SetMarkerStyle(20);
    pMissData->SetLineColor(kBlue + 1);
    pMissData->SetMarkerColor(kBlue + 1);
    pMissData->SetMarkerStyle(24);
    pMissEmul->GetYaxis()->SetRangeUser(0., 1.9);
    pMissEmul->GetYaxis()->SetTitle("Fraction of towers (E_{T} > 0) without partner");
    pMissEmul->Draw("E1");
    pMissData->Draw("E1 SAME");
    leg->AddEntry(pMissEmul, "data towers without emulated partner", "lp");
    leg->AddEntry(pMissData, "emulated towers without data partner", "lp");
    leg->Draw();
    drawLabels();
    save(c, outdir, "4_missing_vs_eta");
  }

  // ---- plot 5
  {
    float vmax = 1.f;
    for (size_t i = 0; i < sumD.size(); ++i) vmax = std::max(vmax, std::max(sumD[i], sumE[i]));
    TH2D* h = new TH2D("h2_sum", ";Sum of data tower E_{T} [GeV];Sum of emulated tower E_{T} [GeV]", 100, 0.,
                       1.05 * vmax, 100, 0., 1.05 * vmax);
    for (size_t i = 0; i < sumD.size(); ++i) h->Fill(sumD[i], sumE[i]);
    if (gNorm && !sumD.empty()) h->Scale(1.0 / sumD.size());
    h->GetZaxis()->SetTitle(gNorm ? "Fraction of events" : "Events");
    TCanvas* c = new TCanvas("c5", "sum Et", 900, 750);
    c->SetRightMargin(0.15);
    c->SetLogz();
    h->Draw("COLZ");
    drawLabels();
    save(c, outdir, "5_sumEt_emul_vs_data");
  }

  // ---- plot 6
  if (hasMu) {
    TProfile* p = new TProfile("p_sumdiff", ";Actual #mu;<#sum E_{T}^{emul} - #sum E_{T}^{data}> [GeV]", kMuBins,
                               kMuMin, kMuMax);
    for (size_t i = 0; i < muList.size(); ++i)
      if (muList[i] > 0) p->Fill(muList[i], sumDiff[i]);
    if (p->GetEntries() > 0) {
      TCanvas* c = new TCanvas("c6", "sum diff vs mu", 900, 750);
      p->SetMarkerStyle(20);
      p->Draw("E1");
      drawLabels();
      save(c, outdir, "6_sumEtDiff_vs_mu");
    }
  } else {
    std::cout << "No ActualMu: plot 6 skipped" << std::endl;
  }

  std::cout << "Plots saved in " << outdir << "/" << std::endl;
}
