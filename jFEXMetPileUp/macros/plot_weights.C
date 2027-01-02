// plot_weights.C
//
// Pile-up weights w_i of simID_weights.txt as a function of eta and phi.
//
// The weight file only knows (SimID, calosource); the position of a tower is taken from the
// tower branches of the MetTree (first events with towers), so no other input is needed.
// Four panels per plot, one per threshold group: EM (barrel + EMEC), Had Tile, Had HEC, FCal.
//
// Plots (written as png and pdf):
//   1_weight_vs_eta      profile of w vs eta (error bar = spread of the weights in the bin)
//   2_weight_vs_phi      profile of w vs phi
//   3_weight_map_eta_phi mean weight in the (eta, phi) plane
//   4_weight_distribution distribution of the weights
//   5_zero_weight_map    towers with a weight of 0 or without any entry in the file
//   6_weight_vs_SimID    weight of each tower as a function of its SimID (all entries of the weight file)
//
// An optional second weight file (for example PileUpWeightsOriginalFile) is overlaid in red
// in the plots 1, 2 and 4.
//
// Run (compiled with ACLiC, same directory as AtlasStyle.C, AtlasUtils.C, AtlasLabels.C):
//   root -l -b -q 'plot_weights.C+("file.root","simID_weights.txt","plots_weights","MetTree","jTower",20)'
//   root -l -b -q 'plot_weights.C+("file.root","w_sim.txt","plots_weights","MetTree","jTower",20,"#sqrt{s} = 13.6 TeV","Data 2026","Weights","w_orig.txt","original")'
//
// Arguments:
//   filename     ROOT file with the MetTree (only used to get the tower positions)
//   weightsPath  weight file, lines "SimID_calosource weight"
//   outdir       output directory
//   treeName     tree name
//   prefix       jTower (emulated towers) or jTower_data
//   maxEntries   number of entries scanned to find all the towers (default 20)
//   line2, line3 text lines under "ATLAS Internal"
//   label1       legend label of the first weight file
//   weightsPath2 optional second weight file ("" for none)
//   label2       legend label of the second weight file

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TProfile.h"
#include "TProfile2D.h"
#include "TROOT.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderArray.h"

#include "AtlasLabels.C"
#include "AtlasUtils.C"
#include "AtlasStyle.C"

namespace plot_weights_ns {

const int kGroups = 4;
const char* kGroupName[kGroups] = {"EM (barrel + EMEC)", "Had Tile", "Had HEC", "FCal"};
const int kEtaBins = 98;      // 0.1 per bin
const double kEtaMax = 4.9;
const int kPhiBins = 64;
const double kPi = 3.14159265358979323846;

std::string gLine2 = "#sqrt{s} = 13.6 TeV";
std::string gLine3 = "Data 2026";

int groupOf(int src) {
  switch (src) {
    case 1: return 1;                 // tile
    case 3: return 2;                 // hec
    case 4: case 5: case 6: return 3; // fcal
    default: return 0;                // barrel, emec
  }
}

struct TowerPos {
  float eta, phi;
  int src, id;
};

bool loadWeights(const std::string& path, std::map<std::string, float>& w) {
  std::ifstream in(path.c_str());
  if (!in) return false;
  std::string key;
  float value;
  while (in >> key >> value) w[key] = value;
  return !w.empty();
}

std::string towerKey(int id, int src) { return std::to_string(id) + "_" + std::to_string(src); }

void labelPad(int g, bool withAtlas) {
  if (withAtlas) ATLASLabel(0.20, 0.88, "Internal");
  TLatex latex;
  latex.SetNDC();
  latex.SetTextSize(0.045);
  latex.DrawLatexNDC(0.20, withAtlas ? 0.80 : 0.88, kGroupName[g]);
  if (withAtlas) {
    latex.SetTextSize(0.035);
    if (!gLine2.empty()) latex.DrawLatexNDC(0.20, 0.73, gLine2.c_str());
    if (!gLine3.empty()) latex.DrawLatexNDC(0.20, 0.67, gLine3.c_str());
  }
}

void save(TCanvas* c, const std::string& outdir, const std::string& name) {
  c->SaveAs((outdir + "/" + name + ".png").c_str());
  c->SaveAs((outdir + "/" + name + ".pdf").c_str());
}

// profile of the weights of one weight file, one per group
struct Profiles {
  TProfile* eta[kGroups];
  TProfile* phi[kGroups];
  TH1D* dist[kGroups];
};

Profiles makeProfiles(const std::string& tag, int color) {
  Profiles p;
  for (int g = 0; g < kGroups; ++g) {
    const std::string n = tag + "_" + std::to_string(g);
    p.eta[g] = new TProfile(("pe_" + n).c_str(), ";#eta;Weight", kEtaBins, -kEtaMax, kEtaMax, "s");
    p.phi[g] = new TProfile(("pp_" + n).c_str(), ";#phi;Weight", kPhiBins, -kPi, kPi, "s");
    p.dist[g] = new TH1D(("pd_" + n).c_str(), ";Weight;Fraction of towers", 100, 0., 1.);  // range reset later
    TProfile* ps[2] = {p.eta[g], p.phi[g]};
    for (int k = 0; k < 2; ++k) {
      ps[k]->SetLineColor(color);
      ps[k]->SetMarkerColor(color);
      ps[k]->SetMarkerStyle(20);
      ps[k]->SetMarkerSize(0.5);
    }
    p.dist[g]->SetLineColor(color);
    p.dist[g]->SetLineWidth(2);
  }
  return p;
}

}  // namespace plot_weights_ns

void plot_weights(const char* filename, const char* weightsPath, const char* outdir = "plots_weights",
                  const char* treeName = "MetTree", const char* prefix = "jTower", long maxEntries = 20,
                  const char* line2 = "#sqrt{s} = 13.6 TeV", const char* line3 = "Data 2026",
                  const char* label1 = "Weights", const char* weightsPath2 = "", const char* label2 = "Weights 2") {
  using namespace plot_weights_ns;
  SetAtlasStyle();
  gSystem->mkdir(outdir, true);
  gLine2 = line2;
  gLine3 = line3;

  std::map<std::string, float> w1, w2;
  if (!loadWeights(weightsPath, w1)) {
    std::cerr << "ERROR: cannot read weights " << weightsPath << std::endl;
    return;
  }
  const bool haveSecond = (std::string(weightsPath2) != "");
  if (haveSecond && !loadWeights(weightsPath2, w2)) {
    std::cerr << "ERROR: cannot read weights " << weightsPath2 << std::endl;
    return;
  }

  // ---- tower positions from the first events of the tree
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
  const std::string pfx = prefix;
  TTreeReader reader(tree);
  TTreeReaderArray<float> eta(reader, (pfx + "_eta").c_str());
  TTreeReaderArray<float> phi(reader, (pfx + "_phi").c_str());
  TTreeReaderArray<int> src(reader, (pfx + "_calosource").c_str());
  TTreeReaderArray<int> simId(reader, (pfx + "_SimID").c_str());
  if (maxEntries > 0) reader.SetEntriesRange(0, maxEntries);

  std::vector<TowerPos> towers;
  std::set<std::string> seen;
  while (reader.Next()) {
    for (std::size_t k = 0; k < eta.GetSize(); ++k) {
      const std::string key = towerKey(simId[k], src[k]);
      if (!seen.insert(key).second) continue;
      towers.push_back(TowerPos{eta[k], phi[k], src[k], simId[k]});
    }
  }
  std::cout << "distinct towers found: " << towers.size() << " (weights in file: " << w1.size() << ")" << std::endl;
  if (towers.empty()) {
    std::cerr << "ERROR: no tower read with prefix " << pfx << std::endl;
    return;
  }

  // ---- fill
  Profiles p1 = makeProfiles("w1", kBlack);
  Profiles p2 = makeProfiles("w2", kRed + 1);
  TProfile2D* map[kGroups];
  TH2D* zero[kGroups];
  double wMax = 0.;
  for (const auto& kv : w1) wMax = std::max<double>(wMax, kv.second);
  for (const auto& kv : w2) wMax = std::max<double>(wMax, kv.second);
  if (wMax <= 0.) wMax = 1.;
  for (int g = 0; g < kGroups; ++g) {
    map[g] = new TProfile2D(("map_" + std::to_string(g)).c_str(), ";#eta;#phi;<Weight>", kEtaBins, -kEtaMax, kEtaMax,
                            kPhiBins, -kPi, kPi);
    zero[g] = new TH2D(("zero_" + std::to_string(g)).c_str(), ";#eta;#phi;Towers", kEtaBins, -kEtaMax, kEtaMax,
                       kPhiBins, -kPi, kPi);
    p1.dist[g]->SetBins(100, 0., 1.05 * wMax);
    p2.dist[g]->SetBins(100, 0., 1.05 * wMax);
  }

  std::size_t nCount[kGroups] = {0, 0, 0, 0};
  std::size_t nZero[kGroups] = {0, 0, 0, 0};
  std::size_t nMissing[kGroups] = {0, 0, 0, 0};
  double sumW[kGroups] = {0, 0, 0, 0};
  for (const TowerPos& t : towers) {
    const int g = groupOf(t.src);
    const std::string key = towerKey(t.id, t.src);
    ++nCount[g];
    auto it = w1.find(key);
    if (it == w1.end()) {
      ++nMissing[g];
      zero[g]->Fill(t.eta, t.phi);
    } else {
      const double w = it->second;
      p1.eta[g]->Fill(t.eta, w);
      p1.phi[g]->Fill(t.phi, w);
      p1.dist[g]->Fill(w);
      map[g]->Fill(t.eta, t.phi, w);
      sumW[g] += w;
      if (w == 0.) {
        ++nZero[g];
        zero[g]->Fill(t.eta, t.phi);
      }
    }
    if (haveSecond) {
      auto it2 = w2.find(key);
      if (it2 != w2.end()) {
        p2.eta[g]->Fill(t.eta, it2->second);
        p2.phi[g]->Fill(t.phi, it2->second);
        p2.dist[g]->Fill(it2->second);
      }
    }
  }
  std::printf("%-22s %8s %10s %12s %12s\n", "group", "towers", "<weight>", "weight = 0", "no entry");
  for (int g = 0; g < kGroups; ++g)
    std::printf("%-22s %8zu %10.3f %12zu %12zu\n", kGroupName[g], nCount[g],
                nCount[g] > nMissing[g] ? sumW[g] / (nCount[g] - nMissing[g]) : 0., nZero[g], nMissing[g]);

  // ---- plots
  auto drawProfiles = [&](bool vsEta, const std::string& name) {
    TCanvas* c = new TCanvas(("c_" + name).c_str(), name.c_str(), 1300, 950);
    c->Divide(2, 2);
    for (int g = 0; g < kGroups; ++g) {
      c->cd(g + 1);
      TProfile* a = vsEta ? p1.eta[g] : p1.phi[g];
      TProfile* b = vsEta ? p2.eta[g] : p2.phi[g];
      double top = std::max(a->GetMaximum(), haveSecond ? b->GetMaximum() : 0.);
      a->SetMinimum(0.);
      a->SetMaximum(1.6 * (top > 0 ? top : 1.));
      a->Draw("E1");
      if (haveSecond) b->Draw("E1 SAME");
      labelPad(g, g == 0);
      if (haveSecond) {
        TLegend* leg = new TLegend(0.55, 0.75, 0.90, 0.90);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->SetTextSize(0.04);
        leg->AddEntry(a, label1, "lp");
        leg->AddEntry(b, label2, "lp");
        leg->Draw();
      }
    }
    save(c, outdir, name);
  };
  drawProfiles(true, "1_weight_vs_eta");
  drawProfiles(false, "2_weight_vs_phi");

  TCanvas* c3 = new TCanvas("c_map", "map", 1300, 950);
  c3->Divide(2, 2);
  for (int g = 0; g < kGroups; ++g) {
    c3->cd(g + 1);
    gPad->SetRightMargin(0.18);
    map[g]->GetZaxis()->SetTitleOffset(1.3);
    map[g]->Draw("COLZ");
    labelPad(g, g == 0);
  }
  save(c3, outdir, "3_weight_map_eta_phi");

  TCanvas* c4 = new TCanvas("c_dist", "distribution", 1300, 950);
  c4->Divide(2, 2);
  for (int g = 0; g < kGroups; ++g) {
    c4->cd(g + 1);
    gPad->SetLogy();
    TH1D* a = p1.dist[g];
    TH1D* b = p2.dist[g];
    if (a->Integral() > 0) a->Scale(1.0 / a->Integral());
    if (haveSecond && b->Integral() > 0) b->Scale(1.0 / b->Integral());
    double top = std::max(a->GetMaximum(), haveSecond ? b->GetMaximum() : 0.);
    a->SetMaximum(20. * (top > 0 ? top : 1.));
    a->SetMinimum(1e-4);
    a->Draw("HIST");
    if (haveSecond) b->Draw("HIST SAME");
    labelPad(g, g == 0);
  }
  save(c4, outdir, "4_weight_distribution");

  TCanvas* c5 = new TCanvas("c_zero", "zero weights", 1300, 950);
  c5->Divide(2, 2);
  for (int g = 0; g < kGroups; ++g) {
    c5->cd(g + 1);
    gPad->SetRightMargin(0.18);
    zero[g]->GetZaxis()->SetTitleOffset(1.3);
    zero[g]->Draw("COLZ");
    labelPad(g, g == 0);
  }
  save(c5, outdir, "5_zero_weight_map");

  // ---- weight vs SimID, straight from the weight file(s) (every entry of the file, no tower needed)
  auto splitKey = [](const std::string& key, int& id, int& srcOut) {
    const std::size_t pos = key.find('_');
    if (pos == std::string::npos) return false;
    id = std::atoi(key.substr(0, pos).c_str());
    srcOut = std::atoi(key.substr(pos + 1).c_str());
    return true;
  };
  double idMin = 1e18, idMax = -1e18, wTop = 0.;
  std::vector<double> gx1[kGroups], gy1[kGroups], gx2[kGroups], gy2[kGroups];
  for (const auto& kv : w1) {
    int id, s;
    if (!splitKey(kv.first, id, s)) continue;
    const int g = groupOf(s);
    gx1[g].push_back(id);
    gy1[g].push_back(kv.second);
    idMin = std::min<double>(idMin, id);
    idMax = std::max<double>(idMax, id);
    wTop = std::max<double>(wTop, kv.second);
  }
  for (const auto& kv : w2) {
    int id, s;
    if (!splitKey(kv.first, id, s)) continue;
    const int g = groupOf(s);
    gx2[g].push_back(id);
    gy2[g].push_back(kv.second);
    idMin = std::min<double>(idMin, id);
    idMax = std::max<double>(idMax, id);
    wTop = std::max<double>(wTop, kv.second);
  }
  if (idMax > idMin) {
    TCanvas* c6 = new TCanvas("c_id", "weight vs id", 1300, 950);
    c6->Divide(2, 2);
    const double pad = 0.02 * (idMax - idMin);
    for (int g = 0; g < kGroups; ++g) {
      c6->cd(g + 1);
      TH1D* frame = new TH1D(("frame_id_" + std::to_string(g)).c_str(), ";SimID;Weight", 100, idMin - pad, idMax + pad);
      frame->SetMinimum(0.);
      frame->SetMaximum(1.6 * (wTop > 0 ? wTop : 1.));
      frame->Draw("AXIS");
      TGraph* a = nullptr;
      TGraph* b = nullptr;
      if (!gx1[g].empty()) {
        a = new TGraph(gx1[g].size(), gx1[g].data(), gy1[g].data());
        a->SetMarkerStyle(20);
        a->SetMarkerSize(0.3);
        a->SetMarkerColor(kBlack);
        a->Draw("P SAME");
      }
      if (haveSecond && !gx2[g].empty()) {
        b = new TGraph(gx2[g].size(), gx2[g].data(), gy2[g].data());
        b->SetMarkerStyle(24);
        b->SetMarkerSize(0.3);
        b->SetMarkerColor(kRed + 1);
        b->Draw("P SAME");
      }
      labelPad(g, g == 0);
      if (haveSecond && a && b) {
        TLegend* leg = new TLegend(0.55, 0.75, 0.90, 0.90);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->SetTextSize(0.04);
        leg->AddEntry(a, label1, "p");
        leg->AddEntry(b, label2, "p");
        leg->Draw();
      }
    }
    save(c6, outdir, "6_weight_vs_SimID");
  }
  std::cout << "Plots written in " << outdir << std::endl;
}
