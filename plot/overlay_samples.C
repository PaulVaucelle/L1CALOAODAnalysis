// overlay_samples.C
//
// Overlay of the key plots for several samples (data and MC, mu ~ 60 and
// mu ~ 140, data towers and emulated towers...), with a ratio panel to the
// FIRST sample. Each sample is read once from its MetTree.
//
// Samples are given as comma separated lists (wildcards allowed in a file
// name, like for a TChain):
//   files     "dataMu60.root,mcMu60.root,mcMu140.root"
//   labels    "Data #mu=60,MC #mu=60,MC #mu=140"
//   prefixes  tower branch prefix, one for all samples ("jTower") or one per sample
//             ("jTower_data,jTower,jTower"); jTower = emulated, jTower_data = data towers
//
// Plots (PNG and PDF in outdir, up to 4 samples):
//   1_MET_distribution          jFEX MET, per event (log y)
//   2_meanMET_vs_mu             mean MET vs ActualMu
//   3_EtOverW_<group>           Et / w per threshold group, towers per event (log y)
//   4_rho_vs_eta_<group>        mean Et / w inside the [low, high] window vs eta
//   5_sumEt_vs_mu               scalar sum of tower Et vs ActualMu
//   6_nTowers_per_event         tower multiplicity, fraction of events
// Plots 3 and 4 need the weight file; 3 to 6 need the tower branches.
//
// Normalisation (argument "normalize", default true): distributions are divided
// by the number of events used in that sample; profiles are means. The ratio
// panel is sample / first sample.
//
// Thresholds in plots 3 and 4 use the DB values times 25 MeV (LAr groups) and
// 500 MeV (Tile): an UNVERIFIED hypothesis (counts to MeV), as in plot_towers.C.
//
// Run (ACLiC):
//   root -l -b -q 'overlay_samples.C+("a.root,b.root", "Data #mu=60,MC #mu=60", "simID_weights.txt", "jTower")'
// AtlasStyle.C, AtlasLabels.C, AtlasUtils.C (and .h) must be in the current
// directory. Do not run it in the same root session as the other macros.

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "TCanvas.h"
#include "TChain.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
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
bool gNorm = true;
std::string gTag = "";
std::string gLine2 = "#sqrt{s} = 13.6 TeV";
std::string gLine3 = "Data 2026";
std::string gLine4 = "Physics-Main, Z#mu#mu, L1CALO1";

const int kMaxSamples = 4;
const int kColors[kMaxSamples] = {kBlack, kRed + 1, kBlue + 1, kGreen + 2};

const double kMuMin = 20.0, kMuMax = 180.0;
const int kMuBins = 80;
const double kMetMax = 200.0;
const int kMetBins = 100;
const double kEtaMax = 4.9;
const int kEtaBins = 98;
const double kRatioMax = 4000.0;  // MeV
const int kRatioBins = 100;

const char* kGroupName[4] = {"EM (barrel, EMEC)", "Had Tile (Trex)", "Had HEC", "FCal"};
const char* kGroupTag[4] = {"EM", "HadTrex", "HadLar", "Fcal"};
const int kDbLow[4] = {16, 0, 20, 22};
const int kDbHigh[4] = {80, 3, 64, 80};

void drawLabels() {
  ATLASLabel(0.20, 0.90, "Internal");
  TLatex latex;
  latex.SetNDC();
  latex.SetTextSize(0.032);
  if (!gLine2.empty()) latex.DrawLatexNDC(.20, .85, gLine2.c_str());
  if (!gLine3.empty()) latex.DrawLatexNDC(.20, .80, gLine3.c_str());
  if (!gLine4.empty()) latex.DrawLatexNDC(.20, .75, gLine4.c_str());
}

std::vector<std::string> split(const std::string& s, char sep) {
  std::vector<std::string> out;
  std::stringstream ss(s);
  std::string item;
  while (std::getline(ss, item, sep))
    if (!item.empty()) out.push_back(item);
  return out;
}

int groupOf(int src) {
  switch (src) {
    case 1: return 1;
    case 3: return 2;
    case 4:
    case 5:
    case 6: return 3;
    default: return 0;
  }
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

// ------------------------------------------------------------- one sample
struct SampleHists {
  std::string label;
  bool ok = false;
  bool hasTowers = false;
  long long nEventsMet = 0, nEventsTow = 0;
  TH1D* hMet = nullptr;
  TProfile* pMetMu = nullptr;
  TProfile* pSumMu = nullptr;
  TH1D* hRatio[4] = {nullptr, nullptr, nullptr, nullptr};
  TProfile* pRho[4] = {nullptr, nullptr, nullptr, nullptr};
  TH1D* hN = nullptr;
};

bool fillSample(int idx, const std::string& files, const std::string& label, const std::string& prefix,
                const std::string& treeName, long maxEntries,
                const std::unordered_map<long long, float>& weights, bool hasW, const double* lowMeV,
                const double* highMeV, SampleHists& s) {
  s.label = label;
  const std::string tag = Form("s%d", idx);

  TChain chain(treeName.c_str());
  chain.Add(files.c_str());
  const Long64_t nEntries = chain.GetEntries();
  if (nEntries <= 0) {
    std::cerr << "ERROR: no entry for '" << files << "' with tree " << treeName << std::endl;
    return false;
  }
  if (!chain.GetBranch("jFEX_MET")) {
    std::cerr << "ERROR: branch jFEX_MET not found in " << files << std::endl;
    return false;
  }
  const bool hasMu = (chain.GetBranch("ActualMu") != nullptr);
  const char* sfx[] = {"_et_MeV", "_eta", "_calosource", "_SimID"};
  s.hasTowers = true;
  for (const char* x : sfx)
    if (!chain.GetBranch((prefix + x).c_str())) s.hasTowers = false;
  if (!s.hasTowers)
    std::cerr << "WARNING: " << label << ": tower branches with prefix " << prefix
              << " not found, tower plots skipped for this sample" << std::endl;

  std::vector<float> *met = nullptr, *mu = nullptr, *etMeV = nullptr, *eta = nullptr;
  std::vector<int> *src = nullptr, *simId = nullptr;
  chain.SetBranchStatus("*", 0);
  int bad = 0;
  auto attach = [&](const std::string& name, auto** addr) {  // typed overload of SetBranchAddress
    chain.SetBranchStatus(name.c_str(), 1);
    if (chain.SetBranchAddress(name.c_str(), addr) < 0) {
      std::cerr << "ERROR: cannot attach " << name << " (type mismatch?)" << std::endl;
      ++bad;
    }
  };
  attach("jFEX_MET", &met);
  if (hasMu) attach("ActualMu", &mu);
  if (s.hasTowers) {
    attach(prefix + "_et_MeV", &etMeV);
    attach(prefix + "_eta", &eta);
    attach(prefix + "_calosource", &src);
    attach(prefix + "_SimID", &simId);
  }
  if (bad) return false;

  s.hMet = new TH1D(("hMet_" + tag).c_str(), ";jFEX E_{T}^{miss} [GeV];", kMetBins, 0., kMetMax);
  s.pMetMu = new TProfile(("pMetMu_" + tag).c_str(), ";Actual #mu;<jFEX E_{T}^{miss}> [GeV]", kMuBins, kMuMin,
                          kMuMax);
  s.pSumMu = new TProfile(("pSumMu_" + tag).c_str(), ";Actual #mu;<#sum tower E_{T}> [GeV]", kMuBins, kMuMin,
                          kMuMax);
  for (int g = 0; g < 4; ++g) {
    s.hRatio[g] = new TH1D(Form("hRatio_%s_%d", tag.c_str(), g), ";Tower E_{T} / w [MeV];", kRatioBins, 0.,
                           kRatioMax);
    s.pRho[g] = new TProfile(Form("pRho_%s_%d", tag.c_str(), g),
                             ";Tower #eta;<E_{T} / w> in [low, high] window [MeV]", kEtaBins, -kEtaMax, kEtaMax);
  }
  s.hN = new TH1D(("hN_" + tag).c_str(), ";Number of towers per event;", 100, 0., 10000.);

  const Long64_t n = (maxEntries > 0 && maxEntries < nEntries) ? maxEntries : nEntries;
  std::cout << label << ": reading " << n << " of " << nEntries << " events" << std::endl;
  std::unordered_set<long long> seen;
  for (Long64_t i = 0; i < n; ++i) {
    chain.GetEntry(i);
    const bool muOk = hasMu && mu && !mu->empty();
    if (met && !met->empty()) {
      ++s.nEventsMet;
      s.hMet->Fill(std::min<double>(met->at(0), kMetMax - 1e-3));
      if (muOk) s.pMetMu->Fill(mu->at(0), met->at(0));
    }
    if (!s.hasTowers) continue;
    const size_t nt = etMeV->size();
    if (nt == 0 || eta->size() != nt || src->size() != nt || simId->size() != nt) continue;
    ++s.nEventsTow;
    seen.clear();
    double sumEt = 0.;
    int nUnique = 0;
    for (size_t k = 0; k < nt; ++k) {
      const int sc = (*src)[k];
      if (sc < 0 || sc > 6) continue;
      const int id = (*simId)[k];
      if (!seen.insert(makeKey(id, sc)).second) continue;  // duplicate dropped
      const double et = (*etMeV)[k];
      ++nUnique;
      sumEt += et;
      if (hasW) {
        auto it = weights.find(makeKey(id, sc));
        if (it != weights.end() && it->second > 0.f) {
          const double ratio = et / it->second;
          const int g = groupOf(sc);
          if (ratio > 0) s.hRatio[g]->Fill(std::min(ratio, kRatioMax - 1e-3));
          if (ratio > lowMeV[g] && ratio < highMeV[g]) s.pRho[g]->Fill((*eta)[k], ratio);
        }
      }
    }
    s.hN->Fill(nUnique);
    if (muOk) s.pSumMu->Fill(mu->at(0), sumEt / 1000.0);
  }
  std::cout << "   events with MET: " << s.nEventsMet << ", events with towers: " << s.nEventsTow << std::endl;

  if (gNorm) {
    if (s.nEventsMet > 0) s.hMet->Scale(1.0 / s.nEventsMet);
    if (s.nEventsTow > 0) {
      for (int g = 0; g < 4; ++g) s.hRatio[g]->Scale(1.0 / s.nEventsTow);
      s.hN->Scale(1.0 / s.nEventsTow);
    }
  }
  s.ok = true;
  return true;
}

// ---------------------------------------------------------------- drawing
// tops: objects drawn in the upper pad (profiles are drawn as they are, so that
// empty bins are not drawn); ratioSrc: histograms used for the ratio (for a
// profile, its projection). Index 0 of the valid objects is the reference.
void drawOverlay(const std::vector<TH1*>& tops, const std::vector<TH1*>& ratioSrc,
                 const std::vector<std::string>& labels, const std::string& outdir, const std::string& name,
                 const char* xTitle, const char* yTitle, bool logy, const char* drawOpt) {
  std::vector<int> idx;
  for (size_t i = 0; i < tops.size(); ++i)
    if (tops[i] && tops[i]->GetEntries() > 0) idx.push_back(static_cast<int>(i));
  if (idx.empty()) {
    std::cout << "No data for plot " << name << ": skipped" << std::endl;
    return;
  }

  TCanvas* c = new TCanvas(("c_" + name).c_str(), name.c_str(), 900, 900);
  TPad* p1 = new TPad(("p1_" + name).c_str(), "", 0., 0.30, 1., 1.);
  p1->SetBottomMargin(0.02);
  p1->Draw();
  TPad* p2 = new TPad(("p2_" + name).c_str(), "", 0., 0., 1., 0.30);
  p2->SetTopMargin(0.03);
  p2->SetBottomMargin(0.36);
  p2->Draw();

  // ---- upper pad
  p1->cd();
  double ymax = 0, ymin = 1e30;
  for (int i : idx) {
    ymax = std::max(ymax, tops[i]->GetMaximum());
    ymin = std::min(ymin, tops[i]->GetMinimum(0.));
  }
  if (logy && ymin >= 1e29) logy = false;
  p1->SetLogy(logy);
  TLegend* leg = new TLegend(0.58, 0.64, 0.92, 0.90);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextFont(42);
  leg->SetTextSize(0.034);
  bool first = true;
  for (int i : idx) {
    TH1* h = tops[i];
    h->SetLineColor(kColors[i]);
    h->SetMarkerColor(kColors[i]);
    h->SetMarkerStyle(20 + i);
    h->SetLineWidth(2);
    if (first) {
      h->GetYaxis()->SetTitle(yTitle);
      h->GetYaxis()->SetRangeUser(logy ? 0.3 * ymin : 0., logy ? 30.0 * ymax : 1.9 * ymax);
      h->GetXaxis()->SetLabelSize(0);
      h->GetXaxis()->SetTitleSize(0);
    }
    h->Draw(first ? drawOpt : (std::string(drawOpt) + " SAME").c_str());
    first = false;
    leg->AddEntry(h, labels[i].c_str(), (std::string(drawOpt).find("E1") != std::string::npos) ? "lp" : "l");
  }
  leg->Draw();
  drawLabels();
  p1->RedrawAxis();

  // ---- ratio pad
  p2->cd();
  TH1* ref = ratioSrc[idx[0]];
  TH1* frame = static_cast<TH1*>(ref->Clone(("frame_" + name).c_str()));
  frame->Reset();
  frame->SetStats(0);
  frame->GetXaxis()->SetTitle(xTitle);
  frame->GetXaxis()->SetTitleSize(0.11);
  frame->GetXaxis()->SetLabelSize(0.10);
  frame->GetXaxis()->SetTitleOffset(1.2);
  frame->GetYaxis()->SetTitle(("Ratio to " + labels[idx[0]]).c_str());
  frame->GetYaxis()->SetTitleSize(0.085);
  frame->GetYaxis()->SetLabelSize(0.095);
  frame->GetYaxis()->SetTitleOffset(0.55);
  frame->GetYaxis()->SetNdivisions(505);
  frame->GetYaxis()->SetRangeUser(0.5, 1.5);
  frame->Draw("AXIS");
  TLine* one = new TLine(frame->GetXaxis()->GetXmin(), 1., frame->GetXaxis()->GetXmax(), 1.);
  one->SetLineStyle(2);
  one->Draw();
  for (size_t k = 1; k < idx.size(); ++k) {
    const int i = idx[k];
    TH1* r = static_cast<TH1*>(ratioSrc[i]->Clone(Form("ratio_%s_%d", name.c_str(), i)));
    r->Divide(ref);
    r->SetLineColor(kColors[i]);
    r->SetMarkerColor(kColors[i]);
    r->SetMarkerStyle(20 + i);
    r->SetLineWidth(2);
    r->Draw("E1 SAME");
  }
  p2->RedrawAxis();

  c->SaveAs((outdir + "/" + name + gTag + ".png").c_str());
  c->SaveAs((outdir + "/" + name + gTag + ".pdf").c_str());
}

TH1* projection(TProfile* p, const std::string& name) {
  return p ? static_cast<TH1*>(p->ProjectionX(name.c_str())) : nullptr;
}

}  // namespace

// -------------------------------------------------------------- entry point
void overlay_samples(const char* files, const char* labels, const char* weightsFile = "",
                     const char* prefixes = "jTower", const char* outdir = "plots_overlay",
                     const char* treeName = "MetTree", long maxEntries = -1,
                     const char* line2 = "#sqrt{s} = 13.6 TeV", const char* line3 = "",
                     const char* line4 = "", bool normalize = true, const char* tag = "",
                     int larMevPerCount = 25, int tileMevPerCount = 500) {
  gROOT->SetBatch(1);
  SetAtlasStyle();
  gLine2 = line2;
  gLine3 = line3;
  gLine4 = line4;
  gNorm = normalize;
  gTag = tag;
  gSystem->mkdir(outdir, true);

  const std::vector<std::string> fileList = split(files, ',');
  const std::vector<std::string> labelList = split(labels, ',');
  std::vector<std::string> prefixList = split(prefixes, ',');
  if (fileList.empty() || fileList.size() != labelList.size()) {
    std::cerr << "ERROR: files and labels must have the same number of comma separated items" << std::endl;
    return;
  }
  if (static_cast<int>(fileList.size()) > kMaxSamples) {
    std::cerr << "ERROR: at most " << kMaxSamples << " samples" << std::endl;
    return;
  }
  if (prefixList.size() == 1) prefixList.assign(fileList.size(), prefixList[0]);
  if (prefixList.size() != fileList.size()) {
    std::cerr << "ERROR: prefixes must be one item or one per sample" << std::endl;
    return;
  }

  std::unordered_map<long long, float> weights;
  const bool hasW = (std::string(weightsFile).size() > 0) && loadWeights(weightsFile, weights);
  if (hasW) std::cout << "Weights loaded: " << weights.size() << std::endl;
  else std::cout << "No weight file: plots 3 and 4 are skipped" << std::endl;

  double lowMeV[4], highMeV[4];
  for (int g = 0; g < 4; ++g) {
    const int scale = (g == 1) ? tileMevPerCount : larMevPerCount;
    lowMeV[g] = kDbLow[g] * scale;
    highMeV[g] = kDbHigh[g] * scale;
  }

  const int ns = static_cast<int>(fileList.size());
  std::vector<SampleHists> samples(ns);
  for (int i = 0; i < ns; ++i)
    if (!fillSample(i, fileList[i], labelList[i], prefixList[i], treeName, maxEntries, weights, hasW, lowMeV,
                    highMeV, samples[i]))
      std::cerr << "Sample " << labelList[i] << " not usable, left out of the plots" << std::endl;

  // vectors of objects, nullptr for an unusable sample
  auto pick = [&](auto member) {
    std::vector<TH1*> v(ns, nullptr);
    for (int i = 0; i < ns; ++i)
      if (samples[i].ok) v[i] = member(samples[i]);
    return v;
  };

  // 1: MET distribution
  {
    auto tops = pick([](SampleHists& s) -> TH1* { return s.hMet; });
    drawOverlay(tops, tops, labelList, outdir, "1_MET_distribution", "jFEX E_{T}^{miss} [GeV]",
                gNorm ? "Fraction of events / 2 GeV" : "Events / 2 GeV", true, "HIST");
  }
  // 2: mean MET vs mu
  {
    auto tops = pick([](SampleHists& s) -> TH1* { return s.pMetMu; });
    std::vector<TH1*> src(ns, nullptr);
    for (int i = 0; i < ns; ++i)
      if (samples[i].ok) src[i] = projection(samples[i].pMetMu, Form("pxMet_%d", i));
    drawOverlay(tops, src, labelList, outdir, "2_meanMET_vs_mu", "Actual #mu", "<jFEX E_{T}^{miss}> [GeV]", false,
                "E1");
  }
  // 3 and 4: per threshold group
  if (hasW) {
    for (int g = 0; g < 4; ++g) {
      auto tops = pick([g](SampleHists& s) -> TH1* { return s.hasTowers ? s.hRatio[g] : nullptr; });
      drawOverlay(tops, tops, labelList, outdir, std::string("3_EtOverW_") + kGroupTag[g],
                  "Tower E_{T} / w [MeV]", gNorm ? "Towers per event / 40 MeV" : "Towers / 40 MeV", true, "HIST");

      auto tops4 = pick([g](SampleHists& s) -> TH1* { return s.hasTowers ? s.pRho[g] : nullptr; });
      std::vector<TH1*> src4(ns, nullptr);
      for (int i = 0; i < ns; ++i)
        if (samples[i].ok && samples[i].hasTowers) src4[i] = projection(samples[i].pRho[g], Form("pxRho_%d_%d", g, i));
      drawOverlay(tops4, src4, labelList, outdir, std::string("4_rho_vs_eta_") + kGroupTag[g], "Tower #eta",
                  "<E_{T} / w> in window [MeV]", false, "E1");
    }
  }
  // 5: sum Et vs mu
  {
    auto tops = pick([](SampleHists& s) -> TH1* { return s.hasTowers ? s.pSumMu : nullptr; });
    std::vector<TH1*> src(ns, nullptr);
    for (int i = 0; i < ns; ++i)
      if (samples[i].ok && samples[i].hasTowers) src[i] = projection(samples[i].pSumMu, Form("pxSum_%d", i));
    drawOverlay(tops, src, labelList, outdir, "5_sumEt_vs_mu", "Actual #mu", "<#sum tower E_{T}> [GeV]", false, "E1");
  }
  // 6: multiplicity
  {
    auto tops = pick([](SampleHists& s) -> TH1* { return s.hasTowers ? s.hN : nullptr; });
    drawOverlay(tops, tops, labelList, outdir, "6_nTowers_per_event", "Number of towers per event",
                gNorm ? "Fraction of events" : "Events", false, "HIST");
  }

  std::cout << "Plots saved in " << outdir << "/" << std::endl;
}
