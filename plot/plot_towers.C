// plot_towers.C
//
// Plots from the jTower branches of the MetTree written by jFEXMet.cxx.
// Branches read (prefix = jTower for the emulated towers, jTower_data for the
// real data towers):
//   <prefix>_et_MeV, <prefix>_eta, <prefix>_phi   vector<float>
//   <prefix>_calosource, <prefix>_SimID           vector<int>
//   ActualMu                                      vector<float> (optional)
//
// Plots (PNG and PDF in outdir). The file names get a suffix saying which tower
// container was used: _emulated (prefix jTower) or _datatowers (prefix
// jTower_data), and the plots carry a matching label line.
//   1_EtOverW_<group>        distribution of Et/w per threshold group, with the
//                            low/high thresholds drawn (needs the weight file)
//   2a_meanEtOverW_vs_eta    mean Et/w vs eta per calo source (needs weights)
//   2b_rho_vs_eta            mean of Et/w inside the [low,high] window per group,
//                            which is what the pile-up tool uses as rho (needs weights)
//   3_map_<family>           eta-phi map of the mean tower Et (EM, HAD, FCAL)
//   4a_sumEt_vs_mu           scalar sum of the tower Et vs ActualMu (+ linear fit)
//   4b_nTowersAbove_vs_mu    number of towers above 0.2, 0.5, 1 GeV vs ActualMu
//   5_nTowers_per_event      tower multiplicity; duplicates (same SimID and
//                            source in one event) are counted and printed
//
// Normalisation (last argument "normalize", default true): plot 1 is in towers per
// event, plot 5 in fraction of events; the profiles and maps are means and need no
// normalisation. Use normalize=false for raw counts.
//
// Thresholds drawn on plot 1 (UNVERIFIED hypothesis): the JfexSystemSettings
// values are firmware counts, 25 MeV per count for LAr groups and 500 MeV per
// count for Tile. The repo defaults (100 and 1000 MeV) are drawn as well.
//
// Run (ACLiC):
//   root -l -b -q 'plot_towers.C+("file.root", "simID_weights.txt")'
//   root -l -b -q 'plot_towers.C+("file.root", "simID_weights.txt", "jTower", "plots_towers", "MetTree", -1,
//        "#sqrt{s} = 14 TeV", "MC21 #mu = 140", "Z#mu#mu")'
// Without a weight file only the plots that do not need weights are made.
// AtlasStyle.C, AtlasLabels.C, AtlasUtils.C (and .h) must be in the current directory.
// Do not run this macro and plot_MET_basic.C in the same root session (both
// include the ATLAS macros).

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "TCanvas.h"
#include "TChain.h"
#include "TF1.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TProfile.h"
#include "TProfile2D.h"
#include "TROOT.h"
#include "TStyle.h"
#include "TSystem.h"

// these are not headers - do not treat them as such - needed for ROOT6
#include "AtlasLabels.C"
#include "AtlasUtils.C"
#include "AtlasStyle.C"

namespace {

// ---------------------------------------------------------------- settings
const double kMuMin = 20.0;
const double kMuMax = 180.0;
const int kMuBins = 80;

const int kEtaBins = 98;  // 0.1 wide, -4.9 .. 4.9
const double kEtaMax = 4.9;
const int kPhiBins = 64;
const double kPi = 3.14159265358979323846;

const double kRatioMax = 4000.0;  // MeV, upper edge of the Et/w axis (overflow in the last bin)
const int kRatioBins = 100;

// threshold groups, same order as in JFexPuReplica.h: Em, HadTrex, HadLar, Fcal
const char* kGroupName[4] = {"EM (barrel, EMEC)", "Had Tile (Trex)", "Had HEC", "FCal"};
const char* kGroupTag[4] = {"EM", "HadTrex", "HadLar", "Fcal"};
const int kDbLow[4] = {16, 0, 20, 22};   // counts, JfexSystemSettings
const int kDbHigh[4] = {80, 3, 64, 80};  // counts
const double kRepoLow = 100.0, kRepoHigh = 1000.0;  // MeV, jFEXPileUpTool.h defaults

const char* kSourceName[7] = {"barrel", "tile", "emec", "hec", "fcal1", "fcal2", "fcal3"};
const int kColors[] = {kBlack, kRed + 1, kBlue + 1, kGreen + 2, kOrange + 1, kMagenta + 1, kCyan + 2};

std::string gLine2 = "#sqrt{s} = 13.6 TeV";
std::string gLine3 = "Data 2026";
std::string gLine4 = "Physics-Main, Z#mu#mu, L1CALO1";
// which tower container was used: suffix added to the file names and label on the plots
bool gNorm = true;  // normalise the distributions to the number of events
std::string gSuffix = "";
std::string gTowerLabel = "";

void drawLabels() {
  ATLASLabel(0.20, 0.90, "Internal");
  TLatex latex;
  latex.SetNDC();
  latex.SetTextSize(0.032);
  if (!gLine2.empty()) latex.DrawLatexNDC(.20, .85, gLine2.c_str());
  if (!gLine3.empty()) latex.DrawLatexNDC(.20, .80, gLine3.c_str());
  if (!gLine4.empty()) latex.DrawLatexNDC(.20, .75, gLine4.c_str());
  if (!gTowerLabel.empty()) latex.DrawLatexNDC(.20, .70, gTowerLabel.c_str());
}

void save(TCanvas* c, const std::string& outdir, const std::string& name) {
  c->SaveAs((outdir + "/" + name + gSuffix + ".png").c_str());
  c->SaveAs((outdir + "/" + name + gSuffix + ".pdf").c_str());
}

// calo source -> threshold group
int groupOf(int src) {
  switch (src) {
    case 1: return 1;
    case 3: return 2;
    case 4:
    case 5:
    case 6: return 3;
    default: return 0;  // barrel, emec
  }
}

// calo source -> family for the maps: 0 EM, 1 HAD, 2 FCAL
int familyOf(int src) {
  if (src == 1 || src == 3) return 1;
  if (src >= 4) return 2;
  return 0;
}

long long makeKey(int id, int src) { return static_cast<long long>(id) * 10 + src; }

bool loadWeights(const std::string& path, std::unordered_map<long long, float>& w) {
  std::ifstream in(path);
  if (!in) return false;
  std::string key;
  float value;
  while (in >> key >> value) {
    const std::size_t pos = key.find('_');
    if (pos == std::string::npos) continue;
    w[makeKey(std::stoi(key.substr(0, pos)), std::stoi(key.substr(pos + 1)))] = value;
  }
  return !w.empty();
}

// draws histograms on top of each other, y axis from 0 to factor * max
void overlay(const std::vector<TH1*>& hs, const char* opt, double factor) {
  double ymax = 0;
  for (auto* h : hs) ymax = std::max(ymax, h->GetMaximum());
  bool first = true;
  for (auto* h : hs) {
    h->GetYaxis()->SetRangeUser(0., factor * ymax);
    h->Draw(first ? opt : (std::string(opt) + " SAME").c_str());
    first = false;
  }
}

TLegend* makeLegend(double x1, double y1, double x2, double y2, int ncol = 1) {
  TLegend* leg = new TLegend(x1, y1, x2, y2);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextFont(42);
  leg->SetTextSize(0.032);
  leg->SetNColumns(ncol);
  return leg;
}

}  // namespace

// -------------------------------------------------------------- entry point
void plot_towers(const char* filename, const char* weightsFile = "", const char* prefix = "jTower",
                 const char* outdir = "plots_towers", const char* treeName = "MetTree", long maxEntries = -1,
                 const char* line2 = "#sqrt{s} = 13.6 TeV", const char* line3 = "Data 2026",
                 const char* line4 = "Physics-Main, Z#mu#mu, L1CALO1", int larMevPerCount = 25,
                 int tileMevPerCount = 500, bool normalize = true) {
  gROOT->SetBatch(1);
  SetAtlasStyle();
  gLine2 = line2;
  gLine3 = line3;
  gLine4 = line4;
  gNorm = normalize;
  // suffix and label from the tower prefix: jTower = emulated, jTower_data = data towers
  {
    const std::string p = prefix;
    if (p == "jTower") {
      gSuffix = "_emulated";
      gTowerLabel = "Emulated jFEX towers";
    } else if (p == "jTower_data") {
      gSuffix = "_datatowers";
      gTowerLabel = "Data jFEX towers";
    } else {
      gSuffix = "_" + p;
      gTowerLabel = "Towers: " + p;
    }
  }
  gSystem->mkdir(outdir, true);

  // ---- weights
  std::unordered_map<long long, float> weights;
  const bool hasW = (std::string(weightsFile).size() > 0) && loadWeights(weightsFile, weights);
  if (hasW) std::cout << "Weights loaded: " << weights.size() << std::endl;
  else std::cout << "No weight file: plots 1, 2a and 2b are skipped" << std::endl;

  // thresholds in MeV (hypothesis for the DB values)
  double dbLowMeV[4], dbHighMeV[4];
  for (int g = 0; g < 4; ++g) {
    const int scale = (g == 1) ? tileMevPerCount : larMevPerCount;
    dbLowMeV[g] = kDbLow[g] * scale;
    dbHighMeV[g] = kDbHigh[g] * scale;
  }

  // ---- chain and branches
  const std::string pre = prefix;
  TChain chain(treeName);
  chain.Add(filename);
  const Long64_t nEntries = chain.GetEntries();
  if (nEntries <= 0) {
    std::cerr << "ERROR: no entry for '" << filename << "' with tree " << treeName << std::endl;
    return;
  }
  const char* needed[] = {"_et_MeV", "_eta", "_phi", "_calosource", "_SimID"};
  for (const char* suffix : needed) {
    if (!chain.GetBranch((pre + suffix).c_str())) {
      std::cerr << "ERROR: branch " << pre << suffix
                << " not found. In MC use the prefix jTower (emulated towers); jTower_data exists only in data."
                << std::endl;
      return;
    }
  }
  const bool hasMu = (chain.GetBranch("ActualMu") != nullptr);

  std::vector<float>* etMeV = nullptr;
  std::vector<float>* eta = nullptr;
  std::vector<float>* phi = nullptr;
  std::vector<int>* src = nullptr;
  std::vector<int>* simId = nullptr;
  std::vector<float>* mu = nullptr;
  chain.SetBranchStatus("*", 0);
  int bad = 0;
  auto attach = [&](const std::string& name, auto** addr) {  // typed overload of SetBranchAddress
    chain.SetBranchStatus(name.c_str(), 1);
    if (chain.SetBranchAddress(name.c_str(), addr) < 0) {
      std::cerr << "ERROR: cannot attach " << name << " (type mismatch?)" << std::endl;
      ++bad;
    }
  };
  attach(pre + "_et_MeV", &etMeV);
  attach(pre + "_eta", &eta);
  attach(pre + "_phi", &phi);
  attach(pre + "_calosource", &src);
  attach(pre + "_SimID", &simId);
  if (hasMu) attach("ActualMu", &mu);
  if (bad) return;

  // ---- histograms
  TH1D* hRatio[4];
  for (int g = 0; g < 4; ++g)
    hRatio[g] = new TH1D(Form("h_ratio_%d", g), ";Tower E_{T} / w [MeV];Towers / 40 MeV", kRatioBins, 0.,
                         kRatioMax);

  TProfile* pMeanRatio[7];
  for (int s = 0; s < 7; ++s)
    pMeanRatio[s] = new TProfile(Form("p_meanratio_%d", s), ";Tower #eta;<E_{T} / w> [MeV]", kEtaBins,
                                 -kEtaMax, kEtaMax);
  TProfile* pRho[4];
  for (int g = 0; g < 4; ++g)
    pRho[g] = new TProfile(Form("p_rho_%d", g), ";Tower #eta;<E_{T} / w> in [low, high] window [MeV]",
                           kEtaBins, -kEtaMax, kEtaMax);

  const char* famName[3] = {"EM", "HAD", "FCAL"};
  TProfile2D* map[3];
  for (int f = 0; f < 3; ++f)
    map[f] = new TProfile2D(Form("map_%d", f), ";Tower #eta;Tower #phi;<E_{T}> [GeV]", kEtaBins, -kEtaMax,
                            kEtaMax, kPhiBins, -kPi, kPi);

  TProfile* pSum = new TProfile("p_sum", ";Actual #mu;<#sum tower E_{T}> [GeV]", kMuBins, kMuMin, kMuMax);
  const double nThrMeV[3] = {200., 500., 1000.};
  TProfile* pN[3];
  for (int i = 0; i < 3; ++i)
    pN[i] = new TProfile(Form("p_n_%d", i), ";Actual #mu;<Number of towers above threshold>", kMuBins, kMuMin,
                         kMuMax);
  TH1D* hN = new TH1D("h_ntowers", ";Number of towers per event;Events", 100, 0., 10000.);

  // ---- event loop
  const Long64_t n = (maxEntries > 0 && maxEntries < nEntries) ? maxEntries : nEntries;
  std::cout << "Reading " << n << " of " << nEntries << " events" << std::endl;
  std::vector<float> muList;
  long long nTowersTot = 0, nPositive = 0, nDup = 0, nMissingW = 0, nBadEvents = 0, nEventsWithDup = 0;
  long long nEventsUsed = 0;
  std::unordered_set<long long> seen;

  for (Long64_t i = 0; i < n; ++i) {
    chain.GetEntry(i);
    const size_t nt = etMeV->size();
    if (eta->size() != nt || phi->size() != nt || src->size() != nt || simId->size() != nt) {
      ++nBadEvents;
      continue;
    }
    ++nEventsUsed;
    seen.clear();
    double sumEt = 0.;
    int nAbove[3] = {0, 0, 0};
    long long dupThisEvent = 0;
    for (size_t k = 0; k < nt; ++k) {
      const double et = (*etMeV)[k];
      const int s = (*src)[k];
      const int id = (*simId)[k];
      if (s < 0 || s > 6) continue;
      if (!seen.insert(makeKey(id, s)).second) {
        ++dupThisEvent;
        continue;  // same convention as the replica: a duplicate is dropped
      }
      ++nTowersTot;
      if (et > 0) ++nPositive;
      sumEt += et;
      for (int j = 0; j < 3; ++j)
        if (et > nThrMeV[j]) ++nAbove[j];
      map[familyOf(s)]->Fill((*eta)[k], (*phi)[k], et / 1000.0);

      if (hasW) {
        auto it = weights.find(makeKey(id, s));
        if (it == weights.end()) {
          ++nMissingW;
        } else if (it->second > 0.f) {
          const double ratio = et / it->second;
          const int g = groupOf(s);
          pMeanRatio[s]->Fill((*eta)[k], ratio);
          if (ratio > 0) hRatio[g]->Fill(std::min(ratio, kRatioMax - 1e-3));
          if (ratio > dbLowMeV[g] && ratio < dbHighMeV[g]) pRho[g]->Fill((*eta)[k], ratio);
        }
      }
    }
    nDup += dupThisEvent;
    if (dupThisEvent > 0) ++nEventsWithDup;
    hN->Fill(static_cast<double>(nt - dupThisEvent));
    if (hasMu && mu && !mu->empty()) {
      const double m = mu->at(0);
      muList.push_back(static_cast<float>(m));
      pSum->Fill(m, sumEt / 1000.0);
      for (int j = 0; j < 3; ++j) pN[j]->Fill(m, nAbove[j]);
    }
  }

  std::cout << "Towers: " << nTowersTot << ", with Et > 0: " << nPositive << " ("
            << (nTowersTot ? 100.0 * nPositive / nTowersTot : 0.0) << " %)" << std::endl;
  std::cout << "Duplicated (SimID, source) in the same event: " << nDup << " towers in " << nEventsWithDup
            << " events" << std::endl;
  if (nBadEvents) std::cout << "WARNING: " << nBadEvents << " events with vectors of different sizes skipped" << std::endl;
  if (hasW) std::cout << "Towers without weight in the file: " << nMissingW << std::endl;

  // ---- plot 1: Et / w per group, with the thresholds
  if (hasW) {
    // per event normalisation: towers per event in each bin (keeps the absolute density,
    // so the number of towers in the [low, high] window can be compared between samples)
    for (int g = 0; g < 4; ++g) {
      if (gNorm && hRatio[g]->GetEntries() > 0) hRatio[g]->Scale(1.0 / hRatio[g]->GetEntries());//nEventsUsed
      hRatio[g]->GetYaxis()->SetTitle(gNorm ? "Towers per event / 40 MeV" : "Towers / 40 MeV");
    }
    for (int g = 0; g < 4; ++g) {
      if (hRatio[g]->GetEntries() == 0) continue;
      TCanvas* c = new TCanvas(Form("c1_%d", g), "Et over w", 900, 750);
      c->SetLogy();
      hRatio[g]->SetLineColor(kBlack);
      const double ymin = 0.3 * hRatio[g]->GetMinimum(0.), ymax = 300.0 * hRatio[g]->GetMaximum();
      hRatio[g]->GetYaxis()->SetRangeUser(ymin, ymax);
      hRatio[g]->Draw("HIST");
      TLegend* leg = makeLegend(0.50, 0.70, 0.92, 0.90);
      leg->AddEntry(hRatio[g], kGroupName[g], "l");
      TLine* l1 = new TLine(dbLowMeV[g], ymin, dbLowMeV[g], ymax/300.);
      TLine* l2 = new TLine(dbHighMeV[g], ymin, dbHighMeV[g], ymax/300.);
      TLine* l3 = new TLine(kRepoLow, ymin, kRepoLow, ymax/300.);
      TLine* l4 = new TLine(kRepoHigh, ymin, kRepoHigh, ymax/300.);
      for (TLine* l : {l1, l2}) {
        l->SetLineColor(kRed + 1);
        l->SetLineWidth(2);
        l->Draw();
      }
      for (TLine* l : {l3, l4}) {
        l->SetLineColor(kBlue + 1);
        l->SetLineStyle(2);
        l->SetLineWidth(2);
        l->Draw();
      }
      leg->AddEntry(l1, "DB low / high (counts x unit)", "l");
      leg->AddEntry(l3, "repo defaults 100 / 1000 MeV", "l");
      leg->Draw();
      drawLabels();
      save(c, outdir, std::string("1_EtOverW_") + kGroupTag[g]);
    }

    // ---- plot 2a: mean Et / w vs eta per source
    {
      TCanvas* c = new TCanvas("c2a", "mean Et over w", 900, 750);
      TLegend* leg = makeLegend(0.58, 0.66, 0.92, 0.90, 2);
      std::vector<TH1*> hs;
      for (int s = 0; s < 7; ++s) {
        if (pMeanRatio[s]->GetEntries() == 0) continue;
        pMeanRatio[s]->SetLineColor(kColors[s]);
        pMeanRatio[s]->SetMarkerColor(kColors[s]);
        pMeanRatio[s]->SetMarkerStyle(20 + (s % 4));
        hs.push_back(pMeanRatio[s]);
        leg->AddEntry(pMeanRatio[s], kSourceName[s], "lp");
      }
      if (!hs.empty()) {
        overlay(hs, "E1", 1.9);
        leg->Draw();
        drawLabels();
        save(c, outdir, "2a_meanEtOverW_vs_eta");
      }
    }

    // ---- plot 2b: rho-like quantity vs eta per group
    {
      TCanvas* c = new TCanvas("c2b", "rho vs eta", 900, 750);
      TLegend* leg = makeLegend(0.58, 0.66, 0.92, 0.90);
      std::vector<TH1*> hs;
      for (int g = 0; g < 4; ++g) {
        if (pRho[g]->GetEntries() == 0) continue;
        pRho[g]->SetLineColor(kColors[g + 1]);
        pRho[g]->SetMarkerColor(kColors[g + 1]);
        pRho[g]->SetMarkerStyle(20 + g);
        hs.push_back(pRho[g]);
        leg->AddEntry(pRho[g], kGroupName[g], "lp");
      }
      if (!hs.empty()) {
        overlay(hs, "E1", 1.9);
        leg->Draw();
        drawLabels();
        save(c, outdir, "2b_rho_vs_eta");
      }
    }
  }

  // ---- plot 3: eta-phi maps
  for (int f = 0; f < 3; ++f) {
    if (map[f]->GetEntries() == 0) continue;
    TCanvas* c = new TCanvas(Form("c3_%d", f), "map", 900, 750);
    c->SetRightMargin(0.15);
    map[f]->Draw("COLZ");
    map[f]->GetZaxis()->SetLabelSize(0.035);
    drawLabels();
    save(c, outdir, std::string("3_map_") + famName[f]);
  }

  // ---- plots 4: vs mu
  if (hasMu && !muList.empty()) {
    std::sort(muList.begin(), muList.end());
    const double lo = muList[static_cast<size_t>(0.05 * (muList.size() - 1))];
    const double hi = muList[static_cast<size_t>(0.95 * (muList.size() - 1))];

    TCanvas* c = new TCanvas("c4a", "sumEt vs mu", 900, 750);
    pSum->SetMarkerStyle(20);
    pSum->GetYaxis()->SetRangeUser(0., 1.9 * pSum->GetMaximum());
    pSum->Draw("E1");
    if (hi > lo) {
      pSum->Fit("pol1", "Q", "SAME", lo, hi);
      TF1* f = pSum->GetFunction("pol1");
      if (f) {
        f->SetLineColor(kRed + 1);
        TLatex t;
        t.SetNDC();
        t.SetTextFont(42);
        t.SetTextSize(0.032);
        t.DrawLatex(0.50, 0.86, Form("slope = %.2f GeV / unit of #mu", f->GetParameter(1)));
        t.DrawLatex(0.50, 0.81, Form("fit range #mu in [%.0f, %.0f]", lo, hi));
      }
    }
    drawLabels();
    save(c, outdir, "4a_sumEt_vs_mu");

    TCanvas* c2 = new TCanvas("c4b", "n towers vs mu", 900, 750);
    TLegend* leg = makeLegend(0.58, 0.66, 0.92, 0.90);
    std::vector<TH1*> hs;
    for (int j = 0; j < 3; ++j) {
      pN[j]->SetLineColor(kColors[j + 1]);
      pN[j]->SetMarkerColor(kColors[j + 1]);
      pN[j]->SetMarkerStyle(20 + j);
      hs.push_back(pN[j]);
      leg->AddEntry(pN[j], Form("E_{T} > %.1f GeV", nThrMeV[j] / 1000.0), "lp");
    }
    overlay(hs, "E1", 1.9);
    leg->Draw();
    drawLabels();
    save(c2, outdir, "4b_nTowersAbove_vs_mu");
  } else {
    std::cout << "No ActualMu: plots 4a and 4b skipped" << std::endl;
  }

  // ---- plot 5: multiplicity
  {
    TCanvas* c = new TCanvas("c5", "multiplicity", 900, 750);
    if (gNorm && hN->GetEntries() > 0) hN->Scale(1.0 / hN->GetEntries());
    hN->GetYaxis()->SetTitle(gNorm ? "Fraction of events" : "Events");
    hN->GetYaxis()->SetRangeUser(0., 1.9 * hN->GetMaximum());
    hN->SetLineColor(kBlack);
    hN->Draw("HIST");
    TLatex t;
    t.SetNDC();
    t.SetTextFont(42);
    t.SetTextSize(0.032);
    t.DrawLatex(0.50, 0.86, Form("duplicates (id, source): %lld in %lld events", nDup, nEventsWithDup));
    drawLabels();
    save(c, outdir, "5_nTowers_per_event");
  }

  std::cout << "Plots saved in " << outdir << "/" << std::endl;
}