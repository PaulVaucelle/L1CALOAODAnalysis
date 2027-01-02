// closure_diff.C
//
// Diagnostic of the closure test: where does replica - jFEX_MET come from?
//
// The replica (JFexPuReplica.h) is run on the towers of the MetTree and compared event
// by event with the jFEX_MET branch (sum of the TOBs computed by the hardware).
// diff = MET(replica) - MET(jFEX_MET), in GeV. Both eta modes (fixed and buggy) are drawn.
//
// How to read the plots:
//   - constant offset of diff vs MET(jFEX_MET) and vs mu  -> thresholds or weights are off
//   - diff growing with mu                                  -> rho is wrong (thresholds, weights, window)
//   - diff growing with MET(jFEX_MET) (ratio not flat)      -> scale problem (weights, units)
//   - only a broad spread around 0 with a flat profile      -> quantisation / small details
//
// Plots (file suffix _emulated for prefix jTower, _datatowers for jTower_data):
//   1. MET(replica) vs MET(jFEX_MET), 2D, with the diagonal
//   2. diff vs MET(jFEX_MET): 2D for the first mode + profiles of both modes
//   3. diff vs ActualMu: same
//   4. ratio MET(replica) / MET(jFEX_MET) vs MET(jFEX_MET): profiles of both modes
//   5. distribution of diff, both modes (normalised to the number of events)
//   6. diff vs (replica + jFEX_MET) / 2, with median and sigma68 (robust width) in the legend
//
// Needs JFexPuReplica.h (from replica_cpp or scan_cpp) in the same directory, or in a directory
// added with gSystem->AddIncludePath("-I/path") before loading the macro.
//
// Run (compiled with ACLiC):
//   root -l -b -q 'closure_diff.C+("file.root","simID_weights.txt","plots_closure","MetTree","jTower",2000,"db")'
//
// Arguments:
//   filename    ROOT file with the MetTree
//   weights     weight file (simID_weights.txt)
//   outdir      output directory
//   treeName    name of the tree
//   prefix      jTower (emulated towers) or jTower_data (hardware towers, prescaled)
//   maxEntries  number of entries read (-1: all)
//   paramSet    "fw" (default): full firmware model (integer pile-up + MET stage with TOB floor 200 MeV), eta fixed,
//                   thresholds of the job log, compared with integer pile-up only (no TOB stage) as second curve
//               "fwold": full firmware model against the old float repo tool (eta buggy)
//               "fweta": full firmware model, eta fixed against eta buggy
//               "db": float repo tool, test coolinit counts x 25 / 500 MeV, eta fixed against eta buggy (old behaviour)
//               "defaults": float repo tool, repo defaults 100-1000 MeV, eta fixed against eta buggy
//   line2..4    text lines under "ATLAS Internal"
//   tag         optional extra suffix for the file names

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
#include "TH2D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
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

namespace closure_diff_ns {

// ---------------------------------------------------------------- settings
const double kMetMax = 150.0;    // GeV, range of MET(jFEX_MET) and MET(replica)
const int kMetBins = 75;         // 2 GeV per bin
const int kProfMetBins = 30;     // 5 GeV per bin
const double kDiffMax = 30.0;    // GeV, |diff| range
const int kDiffBins = 120;       // 0.5 GeV per bin
const double kMuMin = 20.0;
const double kMuMax = 210.0; //n = (kmax-kmin)/nbin
const int kProfMuBins = 38;      // 5 per bin
const double kRatioMax = 3.0;

std::string gLine2 = "#sqrt{s} = 13.6 TeV";
std::string gLine3 = "Data 2026";
std::string gLine4 = "Physics-Main, Z#mu#mu, L1CALO1";
std::string gLine5 = "";   // tower container and parameter set
std::string gSuffix = "";

void drawLabels() {
  ATLASLabel(0.20, 0.90, "Internal");
  TLatex latex;
  latex.SetNDC();
  latex.SetTextSize(0.032);
  if (!gLine2.empty()) latex.DrawLatexNDC(.20, .85, gLine2.c_str());
  if (!gLine3.empty()) latex.DrawLatexNDC(.20, .80, gLine3.c_str());
  if (!gLine4.empty()) latex.DrawLatexNDC(.20, .75, gLine4.c_str());
  if (!gLine5.empty()) latex.DrawLatexNDC(.20, .70, gLine5.c_str());
}

void save(TCanvas* c, const std::string& outdir, const std::string& name) {
  c->SaveAs((outdir + "/" + name + gSuffix + ".png").c_str());
  c->SaveAs((outdir + "/" + name + gSuffix + ".pdf").c_str());
}

struct Mode {
  std::string name;
  int color;
  std::vector<double> met;  // GeV, replica, same order as ref
};

struct Sample {
  std::vector<float> ref;   // GeV, jFEX_MET (hardware)
  std::vector<float> mu;    // actual mu
  std::vector<Mode> modes;  // replica MET for the eta modes
};

// profile of y vs x filled with all the selected events of one mode
TProfile* makeProfile(const Sample& s, const Mode& m, bool vsMu, bool ratio, const std::string& name) {
  TProfile* p;
  if (vsMu) {
    p = new TProfile(name.c_str(), "", kProfMuBins, kMuMin, kMuMax);
  } else {
    p = new TProfile(name.c_str(), "", kProfMetBins, 0., kMetMax);
  }
  for (size_t i = 0; i < s.ref.size(); ++i) {
    const double x = vsMu ? s.mu[i] : s.ref[i];
    const double y = ratio ? m.met[i] / s.ref[i] : m.met[i] - s.ref[i];
    p->Fill(x, y);
  }
  p->SetLineColor(m.color);
  p->SetMarkerColor(m.color);
  p->SetMarkerStyle(20);
  p->SetMarkerSize(0.9);
  return p;
}

// ------------------------------------------------------------------- plots
void plotScatter(const Sample& s, const std::string& outdir) {
  const Mode& m = s.modes[0];
  TH2D* h = new TH2D("h_scatter", ";E_{T}^{miss} jFEX_MET (hardware) [GeV];E_{T}^{miss} replica [GeV]",
                     kMetBins, 0., kMetMax, kMetBins, 0., kMetMax);
  for (size_t i = 0; i < s.ref.size(); ++i)
    h->Fill(std::min<double>(s.ref[i], kMetMax - 1e-3), std::min<double>(m.met[i], kMetMax - 1e-3));
  if (!s.ref.empty()) h->Scale(1.0 / s.ref.size());
  h->GetZaxis()->SetTitle("Fraction of events");
  h->GetZaxis()->SetTitleOffset(1.5);
  TCanvas* c = new TCanvas("c_scatter", "scatter", 900, 750);
  c->SetRightMargin(0.18);
  c->SetLogz();
  h->Draw("COLZ");
  TLine* l = new TLine(0., 0., kMetMax, kMetMax);
  l->SetLineStyle(2);
  l->Draw();
  drawLabels();
  TLatex latex;
  latex.SetNDC();
  latex.SetTextSize(0.032);
  latex.DrawLatexNDC(.20, .65, ("Replica: " + m.name).c_str());
  save(c, outdir, "1_replica_vs_jFEXMET");
}

void plotDiffVs(const Sample& s, const std::string& outdir, bool vsMu) {
  const Mode& m0 = s.modes[0];
  const char* xTitle = vsMu ? "Actual #mu" : "E_{T}^{miss} jFEX_MET (hardware) [GeV]";
  const double xMin = vsMu ? kMuMin : 0.;
  const double xMax = vsMu ? kMuMax : kMetMax;
  const int xBins = vsMu ? 80 : kMetBins;
  TH2D* h = new TH2D(vsMu ? "h_diff_mu" : "h_diff_met",
                     (std::string(";") + xTitle + ";E_{T}^{miss} replica - jFEX_MET [GeV]").c_str(), xBins,
                     xMin, xMax, kDiffBins, -kDiffMax, kDiffMax);
  for (size_t i = 0; i < s.ref.size(); ++i) {
    const double x = vsMu ? s.mu[i] : s.ref[i];
    const double d = m0.met[i] - s.ref[i];
    h->Fill(std::min<double>(x, xMax - 1e-3),
            std::max<double>(-kDiffMax + 1e-3, std::min<double>(d, kDiffMax - 1e-3)));
  }
  if (!s.ref.empty()) h->Scale(1.0 / s.ref.size());
  h->GetZaxis()->SetTitle("Fraction of events");
  h->GetZaxis()->SetTitleOffset(1.5);
  TCanvas* c = new TCanvas(vsMu ? "c_dmu" : "c_dmet", "diff", 900, 750);
  c->SetRightMargin(0.18);
  c->SetLogz();
  h->Draw("COLZ");
  // profiles of all the modes on top, with a linear fit
  TLegend* leg = new TLegend(0.28, 0.17, 0.90, 0.17 + 0.06 * s.modes.size());
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextSize(0.024);
  for (size_t k = 0; k < s.modes.size(); ++k) {
    TProfile* p = makeProfile(s, s.modes[k], vsMu, false, std::string(vsMu ? "p_dmu_" : "p_dmet_") + std::to_string(k));
    TF1* f = new TF1((std::string(vsMu ? "f_dmu_" : "f_dmet_") + std::to_string(k)).c_str(), "pol1", xMin, xMax);
    f->SetLineColor(s.modes[k].color);
    f->SetLineStyle(2);
    p->Fit(f, "Q0");
    p->Draw("SAME E1");
    f->Draw("SAME");
    char buf[200];
    std::snprintf(buf, sizeof(buf), "%s: %.2f %+.3f x", s.modes[k].name.c_str(), f->GetParameter(0), f->GetParameter(1));
    leg->AddEntry(p, buf, "lp");
    std::printf("diff vs %s, %-28s offset %.3f GeV, slope %+.4f GeV per unit\n", vsMu ? "mu " : "MET", s.modes[k].name.c_str(),
                f->GetParameter(0), f->GetParameter(1));
  }
  leg->Draw();
  TLine* l0 = new TLine(xMin, 0., xMax, 0.);
  l0->SetLineStyle(3);
  l0->Draw();
  drawLabels();
  save(c, outdir, vsMu ? "3_diff_vs_ActualMu" : "2_diff_vs_jFEXMET");
}

void plotRatio(const Sample& s, const std::string& outdir) {
  TCanvas* c = new TCanvas("c_ratio", "ratio", 900, 750);
  TH1D* frame = new TH1D("frame_ratio", ";E_{T}^{miss} jFEX_MET (hardware) [GeV];<E_{T}^{miss} replica / jFEX_MET>", 10, 0., kMetMax);
  frame->SetMinimum(0.);
  frame->SetMaximum(2.0);
  frame->Draw("AXIS");
  TLegend* leg = new TLegend(0.50, 0.17, 0.85, 0.17 + 0.05 * s.modes.size());
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextSize(0.03);
  for (size_t k = 0; k < s.modes.size(); ++k) {
    TProfile* p = makeProfile(s, s.modes[k], false, true, "p_ratio_" + std::to_string(k));
    p->Draw("SAME E1");
    leg->AddEntry(p, s.modes[k].name.c_str(), "lp");
  }
  leg->Draw();
  TLine* l1 = new TLine(0., 1., kMetMax, 1.);
  l1->SetLineStyle(2);
  l1->Draw();
  drawLabels();
  save(c, outdir, "4_ratio_vs_jFEXMET");
}

// range and bins: wide view (+-30 GeV, 0.5 GeV bins) and zoom (+-3 GeV, 0.05 GeV bins) for a replica
// that reproduces jFEX_MET to a few hundred MeV
void plotDiffDist(const Sample& s, const std::string& outdir, double range = kDiffMax, int bins = kDiffBins,
                  const char* fileName = "5_diff_distribution") {
  const std::string tag = (range < kDiffMax) ? std::string("_") + fileName : "";
  TCanvas* c = new TCanvas(("c_dist" + tag).c_str(), "diff distribution", 900, 750);
  TLegend* leg = new TLegend(0.28, 0.50, 0.92, 0.50 + 0.06 * s.modes.size());
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextSize(0.024);
  double ymax = 0.;
  std::vector<TH1D*> hs;
  for (size_t k = 0; k < s.modes.size(); ++k) {
    TH1D* h = new TH1D(("h_dist" + tag + "_" + std::to_string(k)).c_str(), ";E_{T}^{miss} replica - jFEX_MET [GeV];Fraction of events", bins,
                       -range, range);
    for (size_t i = 0; i < s.ref.size(); ++i) {
      const double d = s.modes[k].met[i] - s.ref[i];
      h->Fill(std::max<double>(-range + 1e-3, std::min<double>(d, range - 1e-3)));
    }
    if (!s.ref.empty()) h->Scale(1.0 / s.ref.size());
    h->SetLineColor(s.modes[k].color);
    h->SetLineWidth(2);
    ymax = std::max(ymax, h->GetMaximum());
    hs.push_back(h);
    char buf[200];
    std::snprintf(buf, sizeof(buf), "%s: mean %.2f, RMS %.2f GeV", s.modes[k].name.c_str(), h->GetMean(), h->GetRMS());
    leg->AddEntry(h, buf, "l");
  }
  for (size_t k = 0; k < hs.size(); ++k) {
    if (k == 0) {
      hs[k]->SetMaximum(1.5 * ymax);
      hs[k]->Draw("HIST");
    } else {
      hs[k]->Draw("HIST SAME");
    }
  }
  leg->Draw();
  drawLabels();
  save(c, outdir, fileName);
}

// diff vs the average of the two MET values, (replica + jFEX_MET) / 2.
// Binning in the hardware MET alone gives a negative slope even for an unbiased but noisy
// replica (regression to the mean, MET >= 0). The average treats both values symmetrically,
// so a slope seen here is a real bias. Also shows the robust summary: median and the core width.
void plotDiffVsAverage(const Sample& s, const std::string& outdir) {
  TCanvas* c = new TCanvas("c_davg", "diff vs average", 900, 750);
  TH1D* frame = new TH1D("frame_davg", ";(E_{T}^{miss} replica + jFEX_MET) / 2 [GeV];<E_{T}^{miss} replica - jFEX_MET> [GeV]", 10, 0., kMetMax);
  frame->SetMinimum(-10.);
  frame->SetMaximum(10.);
  frame->Draw("AXIS");
  TLegend* leg = new TLegend(0.22, 0.17, 0.90, 0.17 + 0.06 * s.modes.size());
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextSize(0.024);
  for (size_t k = 0; k < s.modes.size(); ++k) {
    const Mode& m = s.modes[k];
    TProfile* p = new TProfile(("p_davg_" + std::to_string(k)).c_str(), "", kProfMetBins, 0., kMetMax);
    std::vector<double> d;
    for (size_t i = 0; i < s.ref.size(); ++i) {
      const double diff = m.met[i] - s.ref[i];
      p->Fill(0.5 * (m.met[i] + s.ref[i]), diff);
      d.push_back(diff);
    }
    p->SetLineColor(m.color);
    p->SetMarkerColor(m.color);
    p->SetMarkerStyle(20);
    p->SetMarkerSize(0.9);
    TF1* f = new TF1(("f_davg_" + std::to_string(k)).c_str(), "pol1", 0., kMetMax);
    f->SetLineColor(m.color);
    f->SetLineStyle(2);
    p->Fit(f, "Q0");
    p->Draw("SAME E1");
    f->Draw("SAME");
    // robust numbers: median and half of the 16%-84% interval of diff
    std::sort(d.begin(), d.end());
    const double med = d[d.size() / 2];
    const double sig = 0.5 * (d[static_cast<size_t>(0.84 * d.size())] - d[static_cast<size_t>(0.16 * d.size())]);
    char buf[220];
    std::snprintf(buf, sizeof(buf), "%s: %.2f %+.3f x, median %.2f, #sigma_{68} %.2f GeV", m.name.c_str(), f->GetParameter(0),
                  f->GetParameter(1), med, sig);
    leg->AddEntry(p, buf, "lp");
    std::printf("diff vs average, %-12s offset %.3f, slope %+.4f, median %.3f GeV, sigma68 %.3f GeV\n", m.name.c_str(),
                f->GetParameter(0), f->GetParameter(1), med, sig);
  }
  leg->Draw();
  TLine* l0 = new TLine(0., 0., kMetMax, 0.);
  l0->SetLineStyle(3);
  l0->Draw();
  drawLabels();
  save(c, outdir, "6_diff_vs_average");
}

}  // namespace closure_diff_ns

void closure_diff(const char* filename, const char* weightsPath, const char* outdir = "plots_closure",
                  const char* treeName = "MetTree", const char* prefix = "jTower", long maxEntries = 2000,
                  const char* paramSet = "fw", const char* line2 = "#sqrt{s} = 13.6 TeV",
                  const char* line3 = "Data 2026", const char* line4 = "Physics-Main, Z#mu#mu, L1CALO1",
                  const char* tag = "") {
  using namespace closure_diff_ns;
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
  TTreeReaderArray<float> jfexMet(reader, "jFEX_MET");
  TTreeReaderArray<float> actualMu(reader, "ActualMu");
  if (maxEntries > 0) reader.SetEntriesRange(0, maxEntries);

  jfexpu::TowerSet ts;
  std::vector<float> ref;
  std::vector<float> mu;
  long nEmpty = 0;
  while (reader.Next()) {
    if (etMeV.GetSize() == 0) {
      ++nEmpty;
      continue;
    }
    for (std::size_t k = 0; k < etMeV.GetSize(); ++k)
      ts.addTower(static_cast<int>(etMeV[k]), eta[k], phi[k], src[k], simId[k], weights);
    ts.endEvent();
    ref.push_back(jfexMet.GetSize() > 0 ? jfexMet[0] : NAN);
    mu.push_back(actualMu.GetSize() > 0 ? actualMu[0] : NAN);
  }
  std::cout << "events with towers: " << ts.nEvents() << ", without towers (skipped): " << nEmpty << std::endl;
  if (ts.nEvents() == 0) {
    std::cerr << "ERROR: no tower read with prefix " << pfx << std::endl;
    return;
  }
  if (ts.nMissingWeights())
    std::cout << "WARNING: " << ts.nMissingWeights() << " towers without weight in the weight file (weight 0 used)" << std::endl;

  const std::string set = paramSet;
  std::string setName, nameA, nameB;
  std::vector<double> metFixed, metBuggy;
  if (set == "fw" || set == "fwold" || set == "fweta") {
    // thresholds of the job log (EM 20/80, HadLar 20/64, HadHec 16/36, HadTrex 0/3, FCAL 22/80), in counts
    const jfexpu::Params counts = jfexpu::runCounts();
    setName = "firmware model, job log thresholds";
    // full firmware model: integer pile-up + MET stage (cos/sin x 512, >> 9, TOB floor 200 MeV,
    // FCAL angle = centre of the 0.4 phi bin). Validated: sigma68 0.000 GeV, mean|diff| 4 MeV (2000 events)
    jfexpu::FwMetOpts full;
    full.intTrig = true;
    full.tobQuant = true;
    full.resMeV = 200;
    full.fwdAngle = 1;
    metFixed = ts.metGeVFw(&counts, jfexpu::EtaMode::Fixed, jfexpu::RegionMode::Float, -1, full);
    nameA = "full firmware model";
    if (set == "fw") {
      // second curve: integer pile-up only, plain double precision MET sum (no TOB stage)
      metBuggy = ts.metGeVFw(&counts, jfexpu::EtaMode::Fixed);
      nameB = "pile-up only (no TOB stage)";
    } else if (set == "fwold") {
      const jfexpu::Params mev = jfexpu::dbCountsToMeV(counts);
      metBuggy = ts.metGeV(&mev, jfexpu::EtaMode::Buggy);
      nameB = "float tool, eta buggy";
    } else {
      metBuggy = ts.metGeVFw(&counts, jfexpu::EtaMode::Buggy, jfexpu::RegionMode::Float, -1, full);
      nameB = "full model, eta buggy";
    }
  } else {
    const bool useDefaults = (set == "defaults");
    const jfexpu::Params params = useDefaults ? jfexpu::defaultParamsMeV() : jfexpu::dbCountsToMeV(jfexpu::dbCounts());
    setName = useDefaults ? "repo defaults" : "DB counts";
    metFixed = ts.metGeV(&params, jfexpu::EtaMode::Fixed);
    metBuggy = ts.metGeV(&params, jfexpu::EtaMode::Buggy);
    nameA = "eta fixed";
    nameB = "eta buggy";
  }
  gLine5 = (pfx == "jTower" ? "Emulated towers, " : pfx == "jTower_data" ? "Data towers, " : pfx + ", ") + setName;

  // keep only the events with a valid jFEX_MET > 0 and a valid mu
  Sample s;
  Mode mFixed{nameA, kBlack, {}};
  Mode mBuggy{nameB, kRed + 1, {}};
  for (size_t i = 0; i < ref.size(); ++i) {
    if (!(std::isfinite(ref[i]) && ref[i] > 0 && std::isfinite(mu[i]))) continue;
    s.ref.push_back(ref[i]);
    s.mu.push_back(mu[i]);
    mFixed.met.push_back(metFixed[i]);
    mBuggy.met.push_back(metBuggy[i]);
  }
  s.modes.push_back(mFixed);
  s.modes.push_back(mBuggy);
  std::cout << "events used (jFEX_MET > 0): " << s.ref.size() << std::endl;
  if (s.ref.size() < 3) {
    std::cerr << "ERROR: not enough events" << std::endl;
    return;
  }

  plotScatter(s, outdir);
  plotDiffVs(s, outdir, false);
  plotDiffVs(s, outdir, true);
  plotRatio(s, outdir);
  plotDiffDist(s, outdir);
  plotDiffDist(s, outdir, 3.0, 120, "5b_diff_distribution_zoom");
  plotDiffDist(s, outdir, 0.5, 101, "5c_diff_distribution_fine");
  plotDiffVsAverage(s, outdir);
  std::cout << "Plots written in " << outdir << std::endl;
}
