// plot_rho_vs_mu.C
//
// Pile-up density rho of the jFEX MET algorithm as a function of ActualMu.
//
// rho is computed with the validated firmware model of JFexPuReplica.h (jfexpu::TowerSet::rhoBlocks): for each
// block (module x phi half) and each of the five regions (EM, HAD1, HAD2, HAD3, FCAL), rho is the integer mean of
// the weighted counts v = (count * InverseWeight) >> 6 of the towers with low < v < high (thresholds of the job
// log: EM 20/80, HadLar 20/64, HadHec 16/36, HadTrex 0/3, FCAL 22/80). The Et subtracted from a tower is
// ((rho * PileUpWeight) >> 11) * granularity.
//
// Units: rho is shown in GeV, rho_counts * granularity, with 500 MeV per count in the Tile region (HAD1, |eta| < 1.5)
// and 25 MeV per count in the other regions. It is the Et of a tower of weight 1, i.e. the pile-up Et per tower
// after normalisation by the weight, not the Et actually subtracted from a given tower.
//
// Branches read: <prefix>_et_MeV, _eta, _phi, _calosource, _SimID (vector), ActualMu (vector<float>, first element).
//
// Plots (PNG and PDF in outdir, file names get the suffix _emulated for jTower or _datatowers for jTower_data):
//   1_rho_vs_mu               mean rho vs mu for the five regions (mean over the blocks that have at least one tower
//                             in the window, then profile over events), with a linear fit
//   2_nWindow_vs_mu           mean number of towers inside the (low, high) window per block, same layout
//   3_rho_<region>_per_module rho vs mu for each of the six modules, one plot per region with entries
//   4_rho_distribution_<mu>   distribution of rho per region in a low and a high mu slice (4a, 4b) to see the width
//   5_rho_<region>_thresholds rho vs mu for several threshold sets overlaid (see thresholdSets), one plot per region,
//                             with a linear fit; this shows how the choice of the window changes the mu dependence
// The fit results (offset and slope per region) are printed.
//
// Run (compiled with ACLiC, same directory as AtlasStyle.C, AtlasUtils.C, AtlasLabels.C and JFexPuReplica.h, or add
// gSystem->AddIncludePath("-I../include") first):
//   root -l -b -q 'plot_rho_vs_mu.C+("file.root","simID_weights.txt","plots_rho")'
//   root -l -b -q 'plot_rho_vs_mu.C+("file.root","simID_weights.txt","plots_rho","MetTree","jTower",20000)'
//
// Arguments:
//   filename, weightsPath, outdir, treeName, prefix (jTower emulated, jTower_data data towers)
//   maxEntries  number of entries read (default 20000, <= 0: all)
//   line2, line3, line4  text lines under "ATLAS Internal"
//   tag         optional extra suffix for the file names
//   thresholdSets  sets of thresholds (counts) for plot 5, separated by ';', each "name:a,b,c,d,e,f,g,h[,i,j]" with
//               a,b = low,high EM; c,d = HadTrex; e,f = HadLar; g,h = FCAL; i,j = HadHec (default 16,36).
//               Default: the job log, EM low 10, EM low 0 and a wide window (EM 0/200, HadLar 0/200, FCAL 0/200).
//               Plots 1 to 4 always use the first set (the job log by default).

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TProfile.h"
#include "TROOT.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderArray.h"

#include "AtlasLabels.C"
#include "AtlasUtils.C"
#include "AtlasStyle.C"

#include "../include/JFexPuReplica.h"

namespace plot_rho_ns {

const char* kRegionName[jfexpu::kRegions] = {"EM", "HAD1 (Tile)", "HAD2 (HEC overlap)", "HAD3", "FCAL"};
const int kColor[jfexpu::kRegions] = {kBlack, kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1};
const double kMuBin = 5.0;

std::string gLine2 = "#sqrt{s} = 13.6 TeV";
std::string gLine3 = "Data 2026";
std::string gLine4 = "";
std::string gSuffix = "";

double granMeV(int region) { return region == jfexpu::HAD1 ? 500.0 : 25.0; }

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
  c->SaveAs((outdir + "/" + name + gSuffix + ".png").c_str());
  c->SaveAs((outdir + "/" + name + gSuffix + ".pdf").c_str());
}

struct EventRho {
  float mu;
  float rho[jfexpu::kBlocks * jfexpu::kRegions];  // counts
  float n[jfexpu::kBlocks * jfexpu::kRegions];
};

// profile with linear fit, returns the fitted offset and slope in fit[0], fit[1]
TProfile* makeProfile(const std::string& name, double muLo, double muHi, int color) {
  const int nb = std::max(1, static_cast<int>(std::lround((muHi - muLo) / kMuBin)));
  TProfile* p = new TProfile(name.c_str(), "", nb, muLo, muHi);
  p->SetLineColor(color);
  p->SetMarkerColor(color);
  p->SetMarkerStyle(20);
  p->SetMarkerSize(0.9);
  return p;
}

struct ThrSet {
  std::string name;
  jfexpu::Params p;
};

// "name:a,b,c,d,e,f,g,h[,i,j];name2:..." -> sets; returns false on a malformed entry
bool parseSets(const std::string& spec, std::vector<ThrSet>& out) {
  std::size_t pos = 0;
  while (pos < spec.size()) {
    std::size_t end = spec.find(';', pos);
    if (end == std::string::npos) end = spec.size();
    const std::string item = spec.substr(pos, end - pos);
    pos = end + 1;
    if (item.empty()) continue;
    const std::size_t colon = item.find(':');
    if (colon == std::string::npos) return false;
    ThrSet t;
    t.name = item.substr(0, colon);
    t.p = jfexpu::runCounts();
    std::vector<int> v;
    std::size_t q = colon + 1;
    while (q <= item.size()) {
      std::size_t c = item.find(',', q);
      if (c == std::string::npos) c = item.size();
      v.push_back(std::atoi(item.substr(q, c - q).c_str()));
      q = c + 1;
    }
    if (v.size() != 8 && v.size() != 10) return false;
    t.p.low[jfexpu::G_EM] = v[0];
    t.p.high[jfexpu::G_EM] = v[1];
    t.p.low[jfexpu::G_HAD_TREX] = v[2];
    t.p.high[jfexpu::G_HAD_TREX] = v[3];
    t.p.low[jfexpu::G_HAD_LAR] = v[4];
    t.p.high[jfexpu::G_HAD_LAR] = v[5];
    t.p.low[jfexpu::G_FCAL] = v[6];
    t.p.high[jfexpu::G_FCAL] = v[7];
    if (v.size() == 10) {
      t.p.hecLow = v[8];
      t.p.hecHigh = v[9];
    }
    out.push_back(t);
  }
  return !out.empty();
}

}  // namespace plot_rho_ns

void plot_rho_vs_mu(const char* filename, const char* weightsPath, const char* outdir = "plots_rho",
                    const char* treeName = "MetTree", const char* prefix = "jTower", long maxEntries = 20000,
                    const char* line2 = "#sqrt{s} = 13.6 TeV", const char* line3 = "Data 2026",
                    const char* line4 = "", const char* tag = "",
                    const char* thresholdSets = "") {
  using namespace plot_rho_ns;
  using jfexpu::kBlocks;
  using jfexpu::kRegions;
  SetAtlasStyle();
  gSystem->mkdir(outdir, true);
  gLine2 = line2;
  gLine3 = line3;
  gLine4 = line4;
  const std::string pfx = prefix;
  gSuffix = (pfx == "jTower") ? "_emulated" : (pfx == "jTower_data") ? "_datatowers" : "_" + pfx;
  gSuffix += tag;

  jfexpu::Weights weights;
  if (!weights.load(weightsPath)) {
    std::cerr << "ERROR: cannot read weights " << weightsPath << std::endl;
    return;
  }
  TFile* f = TFile::Open(filename);
  if (!f || f->IsZombie()) {
    std::cerr << "ERROR: cannot open " << filename << std::endl;
    return;
  }
  TTree* tree = dynamic_cast<TTree*>(f->Get(treeName));
  if (!tree) {
    std::cerr << "ERROR: no tree " << treeName << std::endl;
    return;
  }

  TTreeReader reader(tree);
  TTreeReaderArray<float> etMeV(reader, (pfx + "_et_MeV").c_str());
  TTreeReaderArray<float> eta(reader, (pfx + "_eta").c_str());
  TTreeReaderArray<float> phi(reader, (pfx + "_phi").c_str());
  TTreeReaderArray<int> src(reader, (pfx + "_calosource").c_str());
  TTreeReaderArray<int> simId(reader, (pfx + "_SimID").c_str());
  TTreeReaderArray<float> actualMu(reader, "ActualMu");
  if (maxEntries > 0) reader.SetEntriesRange(0, maxEntries);

  jfexpu::TowerSet ts;
  std::vector<float> mu;
  while (reader.Next()) {
    if (etMeV.GetSize() == 0 || actualMu.GetSize() == 0) continue;
    for (std::size_t k = 0; k < etMeV.GetSize(); ++k)
      ts.addTower(static_cast<int>(etMeV[k]), eta[k], phi[k], src[k], simId[k], weights);
    ts.endEvent();
    mu.push_back(actualMu[0]);
  }
  if (mu.empty()) {
    std::cerr << "ERROR: no event with towers" << std::endl;
    return;
  }
  std::cout << "events with towers: " << mu.size() << std::endl;
  if (ts.nMissingWeights())
    std::cout << "WARNING: " << ts.nMissingWeights() << " towers without weight (weight 0 used)" << std::endl;

  std::string spec = thresholdSets;
  if (spec.empty())
    spec = "job log:20,80,0,3,20,64,22,80,16,36;EM low 10:10,80,0,3,20,64,22,80,16,36;"
           "EM low 0:0,80,0,3,20,64,22,80,16,36;wide window:0,200,0,3,0,200,0,200,16,36";
  std::vector<ThrSet> sets;
  if (!parseSets(spec, sets)) {
    std::cerr << "ERROR: cannot parse thresholdSets '" << spec << "'" << std::endl;
    return;
  }
  const jfexpu::Params params = sets[0].p;
  std::vector<EventRho> ev(mu.size());
  for (std::size_t i = 0; i < mu.size(); ++i) {
    long long rho[kBlocks * kRegions], n[kBlocks * kRegions];
    ts.rhoBlocks(i, &params, jfexpu::EtaMode::Fixed, jfexpu::RegionMode::Float, rho, n);
    ev[i].mu = mu[i];
    for (int k = 0; k < kBlocks * kRegions; ++k) {
      ev[i].rho[k] = static_cast<float>(rho[k]);
      ev[i].n[k] = static_cast<float>(n[k]);
    }
  }

  const double muMinData = *std::min_element(mu.begin(), mu.end());
  const double muMaxData = *std::max_element(mu.begin(), mu.end());
  const double muLo = std::floor(muMinData / kMuBin) * kMuBin;
  double muHi = std::ceil(muMaxData / kMuBin) * kMuBin;
  if (muHi <= muLo) muHi = muLo + kMuBin;
  std::printf("ActualMu range of the sample: %.1f - %.1f\n", muMinData, muMaxData);

  // ---- 1 and 2: mean over the active blocks of each region, profile vs mu
  TProfile* pRho[kRegions];
  TProfile* pN[kRegions];
  bool used[kRegions];
  for (int r = 0; r < kRegions; ++r) {
    pRho[r] = makeProfile(Form("p_rho_%d", r), muLo, muHi, kColor[r]);
    pN[r] = makeProfile(Form("p_n_%d", r), muLo, muHi, kColor[r]);
    used[r] = false;
  }
  for (const EventRho& e : ev) {
    for (int r = 0; r < kRegions; ++r) {
      double s = 0., sn = 0.;
      int nb = 0;
      for (int b = 0; b < kBlocks; ++b) {
        const int k = b * kRegions + r;
        if (e.n[k] > 0) {
          s += e.rho[k] * granMeV(r) / 1000.0;
          sn += e.n[k];
          ++nb;
        }
      }
      if (nb > 0) {
        pRho[r]->Fill(e.mu, s / nb);
        pN[r]->Fill(e.mu, sn / nb);
        used[r] = true;
      }
    }
  }

  for (int which = 0; which < 2; ++which) {
    TProfile** prof = which == 0 ? pRho : pN;
    TCanvas* c = new TCanvas(Form("c_%d", which), "rho vs mu", 900, 750);
    double ymax = 0.;
    for (int r = 0; r < kRegions; ++r)
      if (used[r]) ymax = std::max(ymax, prof[r]->GetMaximum() + prof[r]->GetBinError(prof[r]->GetMaximumBin()));
    TH1D* frame = new TH1D(Form("frame_%d", which), which == 0
                               ? ";Actual #mu;Mean #rho per block [GeV]"
                               : ";Actual #mu;Mean number of towers in the window per block",
                           10, muLo, muHi);
    if (which == 1) {
      c->SetLogy();  // EM has ~50 towers in the window, the other regions a few
      frame->SetMinimum(0.05);
      frame->SetMaximum(300. * (ymax > 0 ? ymax : 1.));
    } else {
      frame->SetMinimum(0.);
      frame->SetMaximum(1.9 * (ymax > 0 ? ymax : 1.));
    }
    frame->Draw("AXIS");
    TLegend* leg = new TLegend(0.20, 0.50, 0.92, 0.50 + 0.045 * kRegions);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.026);
    for (int r = 0; r < kRegions; ++r) {
      if (!used[r]) continue;
      TProfile* p = prof[r];
      TF1* fit = new TF1(Form("fit_%d_%d", which, r), "pol1", muLo, muHi);
      fit->SetLineColor(kColor[r]);
      fit->SetLineStyle(2);
      p->Fit(fit, "Q0");
      p->Draw("SAME E1");
      fit->Draw("SAME");
      char buf[200];
      std::snprintf(buf, sizeof(buf), "%s: %.3f %+.4f #mu", kRegionName[r], fit->GetParameter(0), fit->GetParameter(1));
      leg->AddEntry(p, buf, "lp");
      std::printf("%s, %-20s offset %.4f, slope %+.5f per unit of mu%s\n", which == 0 ? "rho [GeV]" : "n towers",
                  kRegionName[r], fit->GetParameter(0), fit->GetParameter(1), which == 0 ? " (GeV)" : "");
    }
    leg->Draw();
    drawLabels();
    save(c, outdir, which == 0 ? "1_rho_vs_mu" : "2_nWindow_vs_mu");
  }

  // ---- 3: rho per module (both phi halves fill the same profile) for each region with entries
  for (int r = 0; r < kRegions; ++r) {
    if (!used[r]) continue;
    TProfile* pm[jfexpu::kModules];
    bool usedM[jfexpu::kModules];
    for (int m = 0; m < jfexpu::kModules; ++m) {
      pm[m] = makeProfile(Form("p_mod_%d_%d", r, m), muLo, muHi, kColor[m % kRegions] + (m >= kRegions ? 2 : 0));
      usedM[m] = false;
    }
    for (const EventRho& e : ev)
      for (int b = 0; b < kBlocks; ++b) {
        const int k = b * kRegions + r;
        if (e.n[k] > 0) {
          pm[b / 2]->Fill(e.mu, e.rho[k] * granMeV(r) / 1000.0);
          usedM[b / 2] = true;
        }
      }
    double ymax = 0.;
    for (int m = 0; m < jfexpu::kModules; ++m)
      if (usedM[m]) ymax = std::max(ymax, pm[m]->GetMaximum() + pm[m]->GetBinError(pm[m]->GetMaximumBin()));
    if (ymax <= 0.) continue;
    TCanvas* c = new TCanvas(Form("c_mod_%d", r), "rho per module", 900, 750);
    TH1D* frame = new TH1D(Form("frame_mod_%d", r), ";Actual #mu;Mean #rho per block [GeV]", 10, muLo, muHi);
    frame->SetMinimum(0.);
    frame->SetMaximum(1.9 * ymax);
    frame->Draw("AXIS");
    TLegend* leg = new TLegend(0.20, 0.45, 0.92, 0.60);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.026);
    leg->SetNColumns(2);
    for (int m = 0; m < jfexpu::kModules; ++m) {
      if (!usedM[m]) continue;
      pm[m]->Draw("SAME E1");
      leg->AddEntry(pm[m], Form("module %d", m), "lp");
    }
    leg->Draw();
    drawLabels();
    TLatex latex;
    latex.SetNDC();
    latex.SetTextSize(0.032);
    latex.DrawLatexNDC(.20, .70, Form("Region %s", kRegionName[r]));
    std::string nm = kRegionName[r];
    nm = nm.substr(0, nm.find(' '));
    save(c, outdir, "3_rho_" + nm + "_per_module");
  }

  // ---- 4: distribution of the per-event mean rho in a low and a high mu slice
  const double muMid = 0.5 * (muMinData + muMaxData);
  const double sliceW = std::max(kMuBin, 0.2 * (muMaxData - muMinData));
  for (int sl = 0; sl < 2; ++sl) {
    const double lo = sl == 0 ? muMinData : muMaxData - sliceW;
    const double hi = sl == 0 ? muMinData + sliceW : muMaxData + 1e-3;
    TCanvas* c = new TCanvas(Form("c_dist_%d", sl), "rho distribution", 900, 750);
    std::vector<TH1D*> hs;
    double xmax = 0.;
    for (const EventRho& e : ev)
      for (int k = 0; k < kBlocks * kRegions; ++k)
        if (e.n[k] > 0) xmax = std::max(xmax, e.rho[k] * granMeV(k % kRegions) / 1000.0);
    if (xmax <= 0.) break;
    TLegend* leg = new TLegend(0.40, 0.60, 0.93, 0.60 + 0.045 * kRegions);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.026);
    double ytop = 0.;
    for (int r = 0; r < kRegions; ++r) {
      if (!used[r]) continue;
      TH1D* h = new TH1D(Form("h_rho_%d_%d", sl, r), ";Mean #rho per block [GeV];Fraction of events", 50, 0., 1.05 * xmax);
      for (const EventRho& e : ev) {
        if (e.mu < lo || e.mu >= hi) continue;
        double s = 0.;
        int nb = 0;
        for (int b = 0; b < kBlocks; ++b) {
          const int k = b * kRegions + r;
          if (e.n[k] > 0) {
            s += e.rho[k] * granMeV(r) / 1000.0;
            ++nb;
          }
        }
        if (nb > 0) h->Fill(s / nb);
      }
      if (h->Integral() > 0) h->Scale(1. / h->Integral());
      h->SetLineColor(kColor[r]);
      h->SetLineWidth(2);
      ytop = std::max(ytop, h->GetMaximum());
      hs.push_back(h);
      leg->AddEntry(h, Form("%s: mean %.3f, RMS %.3f", kRegionName[r], h->GetMean(), h->GetRMS()), "l");
    }
    bool first = true;
    for (TH1D* h : hs) {
      h->SetMaximum(1.6 * ytop);
      h->Draw(first ? "HIST" : "HIST SAME");
      first = false;
    }
    leg->Draw();
    drawLabels();
    TLatex latex;
    latex.SetNDC();
    latex.SetTextSize(0.032);
    latex.DrawLatexNDC(.20, .70, Form("%.0f #leq #mu < %.0f", lo, hi));
    save(c, outdir, sl == 0 ? "4a_rho_distribution_lowmu" : "4b_rho_distribution_highmu");
  }

  // ---- 5: rho vs mu for several threshold sets, one plot per region
  if (sets.size() > 1) {
    const int nS = static_cast<int>(sets.size());
    const int setColor[8] = {kBlack, kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1, kOrange + 1, kCyan + 2, kGray + 2};
    std::vector<std::vector<TProfile*>> ps(nS, std::vector<TProfile*>(kRegions, nullptr));
    std::vector<std::vector<bool>> usedS(nS, std::vector<bool>(kRegions, false));
    for (int si = 0; si < nS; ++si) {
      for (int r = 0; r < kRegions; ++r) ps[si][r] = makeProfile(Form("p_set_%d_%d", si, r), muLo, muHi, setColor[si % 8]);
      for (std::size_t i = 0; i < mu.size(); ++i) {
        long long rho[kBlocks * kRegions], n[kBlocks * kRegions];
        ts.rhoBlocks(i, &sets[si].p, jfexpu::EtaMode::Fixed, jfexpu::RegionMode::Float, rho, n);
        for (int r = 0; r < kRegions; ++r) {
          double sum = 0.;
          int nb = 0;
          for (int b = 0; b < kBlocks; ++b) {
            const int k = b * kRegions + r;
            if (n[k] > 0) {
              sum += rho[k] * granMeV(r) / 1000.0;
              ++nb;
            }
          }
          if (nb > 0) {
            ps[si][r]->Fill(mu[i], sum / nb);
            usedS[si][r] = true;
          }
        }
      }
    }
    for (int r = 0; r < kRegions; ++r) {
      double ymax = 0.;
      bool any = false;
      for (int si = 0; si < nS; ++si)
        if (usedS[si][r]) {
          any = true;
          ymax = std::max(ymax, ps[si][r]->GetMaximum() + ps[si][r]->GetBinError(ps[si][r]->GetMaximumBin()));
        }
      if (!any || ymax <= 0.) continue;
      TCanvas* c = new TCanvas(Form("c_set_%d", r), "rho vs mu, threshold sets", 900, 750);
      TH1D* frame = new TH1D(Form("frame_set_%d", r), ";Actual #mu;Mean #rho per block [GeV]", 10, muLo, muHi);
      frame->SetMinimum(0.);
      frame->SetMaximum(2.0 * ymax);
      frame->Draw("AXIS");
      TLegend* leg = new TLegend(0.20, 0.52, 0.92, 0.52 + 0.045 * nS);
      leg->SetBorderSize(0);
      leg->SetFillStyle(0);
      leg->SetTextSize(0.026);
      for (int si = 0; si < nS; ++si) {
        if (!usedS[si][r]) continue;
        TProfile* p = ps[si][r];
        TF1* fit = new TF1(Form("fit_set_%d_%d", si, r), "pol1", muLo, muHi);
        fit->SetLineColor(setColor[si % 8]);
        fit->SetLineStyle(2);
        p->Fit(fit, "Q0");
        p->Draw("SAME E1");
        fit->Draw("SAME");
        char buf[200];
        std::snprintf(buf, sizeof(buf), "%s: %.3f %+.4f #mu", sets[si].name.c_str(), fit->GetParameter(0), fit->GetParameter(1));
        leg->AddEntry(p, buf, "lp");
        std::printf("rho [GeV], %-20s set %-14s offset %.4f, slope %+.5f per unit of mu, relative growth over the range %+.1f %%\n",
                    kRegionName[r], sets[si].name.c_str(), fit->GetParameter(0), fit->GetParameter(1),
                    fit->GetParameter(0) > 0 ? 100. * fit->GetParameter(1) * (muMaxData - muMinData) / fit->GetParameter(0) : 0.);
      }
      leg->Draw();
      drawLabels();
      TLatex latex;
      latex.SetNDC();
      latex.SetTextSize(0.032);
      latex.DrawLatexNDC(.20, .70, Form("Region %s", kRegionName[r]));
      std::string nm = kRegionName[r];
      nm = nm.substr(0, nm.find(' '));
      save(c, outdir, "5_rho_" + nm + "_thresholds");
    }
  }
  (void)muMid;
  f->Close();
}
