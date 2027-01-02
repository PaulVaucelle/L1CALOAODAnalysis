// plot_MET_basic.C
//
// Basic plots of the jFEX MET with only the branches jFEX_MET, ActualMu and
// AverageMu of the MetTree written by jFEXMet.cxx (one entry per event in each
// vector, read with at(0)).
//
// Plots (PNG and PDF in outdir):
//   1. MET vs ActualMu (2D, log z)
//   2. mean MET vs ActualMu (TProfile + linear fit) and spread (RMS) vs ActualMu
//   3. fraction of events with MET above a threshold vs ActualMu (TEfficiency)
//   4. MET distribution per ActualMu slice, and the fraction above threshold
//      (1 - cumulative, the "rate curve")
//   5. ActualMu vs AverageMu and their difference
//
// Run (compiled with ACLiC, recommended):
//   root -l -b -q 'plot_MET_basic.C+("l1calo_hist.root")'
//   root -l -b -q 'plot_MET_basic.C+("/path/files_*.root", "plots", "MetTree", -1,
//        "#sqrt{s} = 14 TeV", "MC21 #mu = 140", "Z#mu#mu")'
// The file argument accepts a wildcard (TChain).
// This macro does not read tower branches, so there is no automatic suffix: the last
// argument "tag" (e.g. "_data" or "_mc") is added to the output file names.
// Normalisation (last argument "normalize", default true): the 2D maps and the
// mu histograms are divided by the number of events, so samples of different
// size can be compared; the per mu slice distributions (4a, 4b) are always
// normalised to unit area. Use normalize=false for raw counts.
//
// ATLAS style and labels: AtlasStyle.C, AtlasLabels.C and AtlasUtils.C (and their
// .h) must be in the directory where you run root, exactly as in plot_MET_vs_mu.C.
// The label lines under "ATLAS Internal" are arguments of plot_MET_basic().

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TChain.h"
#include "TEfficiency.h"
#include "TF1.h"
#include "TH1D.h"
#include "TH1F.h"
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

// ---------------------------------------------------------------- settings
const double kMuMin = 20.0;    // lower edge of the mu axis
const double kMuMax = 180.0;   // upper edge of the mu axis
const int kMuBins = 80;        // 2 per bin
const double kMetMax = 200.0;  // GeV, upper edge of the MET axis (overflow goes in the last bin)
const int kMetBins = 100;      // 2 GeV per bin

// thresholds for the "fraction above threshold" plots, in GeV
const std::vector<double> kThresholds = {30.0, 50.0, 80.0};

// mu slices for the distributions: [lo, hi)
// const std::vector<std::pair<double, double> > kSlices = {
//     {80.0, 100.0}, {100.0, 120.0}, {120.0, 140.0}, {140.0, 160.0}};

const std::vector<std::pair<double, double> > kSlices = {
    {40.0, 50.0}, {50.0, 60.0}, {60.0, 70.0}, {70.0, 80.0}};

const int kColors[] = {kBlack, kRed + 1, kBlue + 1, kGreen + 2, kOrange + 1, kMagenta + 1};

// ------------------------------------------------------------------ labels
// text of the lines under "ATLAS Internal" (set by plot_MET_basic)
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

std::string gTag = "";  // optional suffix for the file names, e.g. "_data" or "_mc"
bool gNorm = true;      // normalise the distributions to the number of events

void save(TCanvas* c, const std::string& outdir, const std::string& name) {
  c->SaveAs((outdir + "/" + name + gTag + ".png").c_str());
  c->SaveAs((outdir + "/" + name + gTag + ".pdf").c_str());
}

// -------------------------------------------------------------------- data
struct Data {
  std::vector<float> met;      // GeV
  std::vector<float> mu;       // actual mu
  std::vector<float> avgMu;    // average mu (empty if the branch is missing)
  bool hasAvg = false;
};

bool readData(const std::string& file, const std::string& treeName, long maxEntries, Data& d) {
  TChain chain(treeName.c_str());
  chain.Add(file.c_str());
  const Long64_t nEntries = chain.GetEntries();
  if (nEntries <= 0) {
    std::cerr << "ERROR: no entry for '" << file << "' with tree " << treeName << std::endl;
    return false;
  }
  if (!chain.GetBranch("jFEX_MET") || !chain.GetBranch("ActualMu")) {
    std::cerr << "ERROR: missing branch jFEX_MET or ActualMu" << std::endl;
    return false;
  }
  d.hasAvg = (chain.GetBranch("AverageMu") != nullptr);

  std::vector<float>* met = nullptr;
  std::vector<float>* mu = nullptr;
  std::vector<float>* avg = nullptr;
  chain.SetBranchStatus("*", 0);
  chain.SetBranchStatus("jFEX_MET", 1);
  chain.SetBranchStatus("ActualMu", 1);
  if (chain.SetBranchAddress("jFEX_MET", &met) < 0 || chain.SetBranchAddress("ActualMu", &mu) < 0) {
    std::cerr << "ERROR: cannot attach jFEX_MET / ActualMu as vector<float>" << std::endl;
    return false;
  }
  if (d.hasAvg) {
    chain.SetBranchStatus("AverageMu", 1);
    if (chain.SetBranchAddress("AverageMu", &avg) < 0) {
      std::cerr << "WARNING: AverageMu is not a vector<float>, skipping it" << std::endl;
      d.hasAvg = false;
    }
  }

  const Long64_t n = (maxEntries > 0 && maxEntries < nEntries) ? maxEntries : nEntries;
  std::cout << "Reading " << n << " of " << nEntries << " entries" << std::endl;
  Long64_t nEmpty = 0;
  for (Long64_t i = 0; i < n; ++i) {
    chain.GetEntry(i);
    if (!met || !mu || met->empty() || mu->empty()) {
      ++nEmpty;
      continue;
    }
    d.met.push_back(met->at(0));
    d.mu.push_back(mu->at(0));
    if (d.hasAvg) d.avgMu.push_back((avg && !avg->empty()) ? avg->at(0) : -1.f);
  }
  std::cout << "Kept " << d.met.size() << " events (" << nEmpty << " with an empty vector skipped)"
            << std::endl;
  return !d.met.empty();
}

// ------------------------------------------------------------------- plots
void plotMetVsMu(const Data& d, const std::string& outdir) {
  TH2D* h = new TH2D("h_met_vs_mu", ";Actual #mu;jFEX E_{T}^{miss} [GeV]", kMuBins, kMuMin, kMuMax,
                     kMetBins, 0., kMetMax);
  for (size_t i = 0; i < d.met.size(); ++i) h->Fill(d.mu[i], std::min<double>(d.met[i], kMetMax - 1e-3));
  if (gNorm && !d.met.empty()) h->Scale(1.0 / d.met.size());
  h->GetZaxis()->SetTitle(gNorm ? "Fraction of events" : "Events");
  TCanvas* c = new TCanvas("c1", "MET vs mu", 900, 750);
  c->SetRightMargin(0.15);
  c->SetLogz();
  h->Draw("COLZ");
  drawLabels();
  save(c, outdir, "1_MET_vs_ActualMu");
}

void plotProfile(const Data& d, const std::string& outdir) {
  // option "s": the bin error of the profile is the spread (RMS) of MET in the bin
  TProfile* p = new TProfile("p_met_vs_mu", ";Actual #mu;<jFEX E_{T}^{miss}> [GeV]", kMuBins, kMuMin, kMuMax, 0., 1.0e4, "s");
  for (size_t i = 0; i < d.met.size(); ++i) p->Fill(d.mu[i], d.met[i]);

  // mean with the error on the mean: rebuild from the spread and the entries
  TH1D* mean = new TH1D("h_mean", ";Actual #mu;<jFEX E_{T}^{miss}> [GeV]", kMuBins, kMuMin, kMuMax);
  TH1D* rms = new TH1D("h_rms", ";Actual #mu;RMS of jFEX E_{T}^{miss} [GeV]", kMuBins, kMuMin, kMuMax);
  for (int b = 1; b <= kMuBins; ++b) {
    const double n = p->GetBinEntries(b);
    if (n < 5) continue;
    mean->SetBinContent(b, p->GetBinContent(b));
    mean->SetBinError(b, p->GetBinError(b) / std::sqrt(n));
    rms->SetBinContent(b, p->GetBinError(b));
    rms->SetBinError(b, p->GetBinError(b) / std::sqrt(2.0 * (n - 1.0)));
  }

  // fit range: 5th to 95th percentile of mu
  std::vector<float> m = d.mu;
  std::sort(m.begin(), m.end());
  const double lo = m[static_cast<size_t>(0.05 * (m.size() - 1))];
  const double hi = m[static_cast<size_t>(0.95 * (m.size() - 1))];

  TCanvas* c = new TCanvas("c2", "profile", 900, 750);
  mean->SetMarkerStyle(20);
  mean->SetMarkerColor(kBlack);
  mean->SetLineColor(kBlack);
  mean->GetYaxis()->SetRangeUser(0., 1.9 * mean->GetMaximum());
  mean->Draw("E1");
  if (hi > lo && mean->GetEntries() > 3) {
    mean->Fit("pol1", "Q", "SAME", lo, hi);
    TF1* f = mean->GetFunction("pol1");
    if (f) {
      f->SetLineColor(kRed + 1);
      TLatex t;
      t.SetNDC();
      t.SetTextFont(42);
      t.SetTextSize(0.032);
      t.DrawLatex(0.50, 0.86, Form("slope = %.3f GeV / unit of #mu", f->GetParameter(1)));
      t.DrawLatex(0.50, 0.81, Form("fit range #mu in [%.0f, %.0f]", lo, hi));
    }
  }
  drawLabels();
  save(c, outdir, "2a_meanMET_vs_ActualMu");

  TCanvas* c2 = new TCanvas("c2b", "spread", 900, 750);
  rms->SetMarkerStyle(20);
  rms->SetMarkerColor(kBlue + 1);
  rms->SetLineColor(kBlue + 1);
  rms->GetYaxis()->SetRangeUser(0., 1.9 * rms->GetMaximum());
  rms->Draw("E1");
  drawLabels();
  save(c2, outdir, "2b_RMS_MET_vs_ActualMu");
}

void plotFractionAbove(const Data& d, const std::string& outdir) {
  TCanvas* c = new TCanvas("c3", "fraction above threshold", 900, 750);
  c->DrawFrame(kMuMin, 0., kMuMax, 1.6, ";Actual #mu;Fraction of events with E_{T}^{miss} > threshold");
  TLegend* leg = new TLegend(0.58, 0.66, 0.92, 0.90);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextFont(42);
  leg->SetTextSize(0.04);
  for (size_t k = 0; k < kThresholds.size(); ++k) {
    TEfficiency* e = new TEfficiency(Form("eff_thr%zu", k), "", kMuBins, kMuMin, kMuMax);
    for (size_t i = 0; i < d.met.size(); ++i) e->Fill(d.met[i] > kThresholds[k], d.mu[i]);
    const int col = kColors[(k + 1) % 6];
    e->SetLineColor(col);
    e->SetMarkerColor(col);
    e->SetMarkerStyle(20 + static_cast<int>(k));
    e->Draw("P SAME");
    leg->AddEntry(e, Form("E_{T}^{miss} > %.0f GeV", kThresholds[k]), "lp");
  }
  leg->Draw();
  drawLabels();
  save(c, outdir, "3_fractionAbove_vs_ActualMu");
}

void plotSlices(const Data& d, const std::string& outdir) {
  std::vector<TH1D*> hs;
  for (size_t s = 0; s < kSlices.size(); ++s) {
    TH1D* h = new TH1D(Form("h_slice%zu", s), ";jFEX E_{T}^{miss} [GeV];Fraction of events / 2 GeV", kMetBins,
                       0., kMetMax);
    for (size_t i = 0; i < d.met.size(); ++i) {
      if (d.mu[i] >= kSlices[s].first && d.mu[i] < kSlices[s].second)
        h->Fill(std::min<double>(d.met[i], kMetMax - 1e-3));  // overflow in the last bin
    }
    const double integral = h->Integral();
    std::cout << "slice mu in [" << kSlices[s].first << "," << kSlices[s].second << "): "
              << static_cast<long>(integral) << " events" << std::endl;
    if (integral > 0) h->Scale(1.0 / integral);
    hs.push_back(h);
  }

  TLegend* leg = new TLegend(0.58, 0.62, 0.92, 0.86);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextFont(42);
  leg->SetTextSize(0.037);

  // distributions
  TCanvas* c = new TCanvas("c4", "MET per mu slice", 900, 750);
  c->SetLogy();
  double ymax = 0;
  for (auto* h : hs) ymax = std::max(ymax, h->GetMaximum());
  bool first = true;
  for (size_t s = 0; s < hs.size(); ++s) {
    hs[s]->SetLineColor(kColors[s % 6]);
    hs[s]->SetMarkerColor(kColors[s % 6]);
    hs[s]->GetYaxis()->SetRangeUser(1e-5, 30.0 * ymax);
    hs[s]->Draw(first ? "HIST" : "HIST SAME");
    first = false;
    leg->AddEntry(hs[s], Form("%.0f #leq #mu < %.0f", kSlices[s].first, kSlices[s].second), "l");
  }
  leg->Draw();
  drawLabels();
  save(c, outdir, "4a_MET_distribution_per_mu_slice");

  // fraction above threshold: reverse cumulative of the normalised histograms
  TCanvas* c2 = new TCanvas("c4b", "rate curve", 900, 750);
  c2->SetLogy();
  TLegend* leg2 = new TLegend(0.58, 0.62, 0.92, 0.86);
  leg2->SetBorderSize(0);
  leg2->SetFillStyle(0);
  leg2->SetTextFont(42);
  leg2->SetTextSize(0.037);
  first = true;
  for (size_t s = 0; s < hs.size(); ++s) {
    TH1* cum = hs[s]->GetCumulative(kFALSE);  // sum from this bin to the end
    cum->SetName(Form("cum_slice%zu", s));
    cum->SetTitle(";jFEX E_{T}^{miss} threshold [GeV];Fraction of events above threshold");
    cum->SetLineColor(kColors[s % 6]);
    cum->GetYaxis()->SetRangeUser(1e-5, 100.0);
    cum->Draw(first ? "HIST" : "HIST SAME");
    first = false;
    leg2->AddEntry(cum, Form("%.0f #leq #mu < %.0f", kSlices[s].first, kSlices[s].second), "l");
  }
  leg2->Draw();
  drawLabels();
  save(c2, outdir, "4b_fractionAbove_vs_threshold_per_mu_slice");
}

void plotMuVsAvg(const Data& d, const std::string& outdir) {
  if (!d.hasAvg) {
    std::cout << "No AverageMu branch: skipping plot 5" << std::endl;
    return;
  }
  TH2D* h = new TH2D("h_mu_avg", ";Average #mu;Actual #mu", kMuBins, kMuMin, kMuMax, kMuBins, kMuMin, kMuMax);
  TH1D* diff = new TH1D("h_mu_diff", ";Actual #mu - Average #mu;Events", 100, -50., 50.);
  for (size_t i = 0; i < d.mu.size(); ++i) {
    if (d.avgMu[i] < 0) continue;
    h->Fill(d.avgMu[i], d.mu[i]);
    diff->Fill(d.mu[i] - d.avgMu[i]);
  }
  if (gNorm && diff->GetEntries() > 0) {
    h->Scale(1.0 / diff->GetEntries());
    diff->Scale(1.0 / diff->GetEntries());
    diff->GetYaxis()->SetTitle("Fraction of events");
  }
  h->GetZaxis()->SetTitle(gNorm ? "Fraction of events" : "Events");
  TCanvas* c = new TCanvas("c5", "mu vs avg mu", 900, 750);
  c->SetRightMargin(0.15);
  c->SetLogz();
  h->Draw("COLZ");
  drawLabels();
  save(c, outdir, "5a_ActualMu_vs_AverageMu");

  TCanvas* c2 = new TCanvas("c5b", "mu - avg mu", 900, 750);
  diff->SetLineColor(kBlack);
  diff->Draw("HIST");
  drawLabels();
  save(c2, outdir, "5b_ActualMu_minus_AverageMu");
}

}  // namespace

// -------------------------------------------------------------- entry point
void plot_MET_basic(const char* filename, const char* outdir = "plots", const char* treeName = "MetTree",
                    long maxEntries = -1, const char* line2 = "#sqrt{s} = 13.6 TeV",
                    const char* line3 = "Data 2026", const char* line4 = "Physics-Main, Z#mu#mu, L1CALO1",
                    const char* tag = "", bool normalize = true) {
  gROOT->SetBatch(1);
  gTag = tag;
  gNorm = normalize;
  gLine2 = line2;
  gLine3 = line3;
  gLine4 = line4;
  SetAtlasStyle();
  gSystem->mkdir(outdir, true);

  Data d;
  if (!readData(filename, treeName, maxEntries, d)) return;

  plotMetVsMu(d, outdir);
  plotProfile(d, outdir);
  plotFractionAbove(d, outdir);
  plotSlices(d, outdir);
  plotMuVsAvg(d, outdir);
  std::cout << "Plots saved in " << outdir << "/" << std::endl;
}