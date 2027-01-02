// tail_events.C
//
// Two checks on the replica, using the branches added to the MetTree
// (jTower_module, jTower_fpga, jTower_isSat, DiMuonPt, DiMuonMass, ActualMu, jFEX_MET):
//
//  1. module / fpga consistency: the module and fpga stored with each tower against the ones
//     recomputed from eta and phi, as the replica does. A mismatch means the replica
//     uses another module (so another rho block) than the original code for that tower.
//
//  2. tail events: events where |replica - jFEX_MET| is large (default > 10 GeV) against the bulk
//     (default < 3 GeV): mean mu, MET, sumEt, number of saturated towers, Z pT, sign of the difference,
//     plus a table of the largest differences. A tail that has more saturated towers, a higher mu or
//     a particular MET points to a cause (saturation, noise cut, thresholds).
//
// The replica is JFexPuReplica.h: thresholds printed by the job that made the sample
// (EM 20/80, HadLar 20/64, HadHec 16/36, HadTrex 0/3, FCAL 22/80). Default model: the validated firmware
// model (integer pile-up + integer MET stage with TOB floor 200 MeV, eta fixed), which reproduces jFEX_MET
// to a few MeV on data HighMu. The tail is then every event with |diff| > 0.5 GeV (should be almost empty)
// and the bulk |diff| < 0.1 GeV. With arith = "float" the old model of the repo tool is used (set
// etaMode "buggy", tailCut 10, bulkCut 3 to get the former behaviour).
//
// Plots (png and pdf, suffix _emulated): 1_tail_vs_bulk (normalised distributions), 2_diff_vs_nSat.
//
// Branch types are those of jFEXMet_extra_branches.patch: DiMuonPt and DiMuonMass are double scalars
// (MeV), jTower_module / fpga are vector<int>, jTower_isSat is vector<bool>, ActualMu and jFEX_MET are
// vector<float>. If your branches have other types (for example float scalars), change the
// TTreeReaderValue / TTreeReaderArray declarations below: ROOT tells you the type it found.
//
// Run (compiled with ACLiC, same directory as AtlasStyle.C, AtlasUtils.C, AtlasLabels.C, JFexPuReplica.h):
//   root -l -b -q 'tail_events.C+("file.root","simID_weights.txt","plots_tail","MetTree","jTower",2000)'
//
// Arguments:
//   filename, weightsPath, outdir, treeName
//   prefix      jTower (the module, fpga and saturation branches only exist for this prefix)
//   maxEntries  number of entries read (default 2000, <= 0: all)
//   tailCut     |diff| above which an event is in the tail, GeV (default 0.5)
//   bulkCut     |diff| below which an event is in the bulk, GeV (default 0.1)
//   etaMode     "fixed" (default, correct for the resim) or "buggy"
//   hecMode     "none" (default), "overlap" or "all" (see JFexPuReplica.h)
//   regionMode  "float" (default) or "intabs"
//   line2, line3  text lines under "ATLAS Internal"
//   arith       "fw" (default, firmware integer model) or "float" (old repo tool model)
//   metStage    with arith "fw": "tob" (default: integer cos/sin and TOB floor), "trig" or "plain"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

#include "TCanvas.h"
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
#include "TTreeReaderValue.h"

#include "AtlasLabels.C"
#include "AtlasUtils.C"
#include "AtlasStyle.C"

#include "JFexPuReplica.h"

namespace tail_events_ns {

struct EventInfo {
  long entry;
  float mu, hw, rep, diff, sumEt, zPt, zMass;
  int nSat, nZeroW;
};

int moduleFromEta(double e) {
  if (e < -1.6) return 0;
  if (e < -0.8) return 1;
  if (e < 0.0) return 2;
  if (e < 0.8) return 3;
  if (e < 1.6) return 4;
  return 5;
}

int fpgaFromPhi(double ph) {
  const double pi = 3.14159265358979323846;
  if (ph >= 0 && ph < pi / 2) return 0;
  if (ph >= pi / 2 && ph < pi) return 1;
  if (ph >= -pi / 2 && ph < 0) return 2;
  return 3;
}

double mean(const std::vector<double>& v) {
  if (v.empty()) return 0.;
  double s = 0;
  for (double x : v) s += x;
  return s / v.size();
}

struct Group {
  std::vector<double> mu, hw, sumEt, nSat, zPt, diff;
  std::size_t nWithSat = 0, nPositive = 0;
  void add(const EventInfo& e) {
    mu.push_back(e.mu);
    hw.push_back(e.hw);
    sumEt.push_back(e.sumEt);
    nSat.push_back(e.nSat);
    zPt.push_back(e.zPt / 1000.);
    diff.push_back(e.diff);
    if (e.nSat > 0) ++nWithSat;
    if (e.diff > 0) ++nPositive;
  }
  std::size_t n() const { return mu.size(); }
};

void printGroup(const char* name, const Group& g) {
  const double n = g.n() > 0 ? static_cast<double>(g.n()) : 1.;
  std::printf("%-6s %6zu  mu %6.1f  MET(hw) %6.1f GeV  sumEt %8.1f GeV  <nSat> %5.2f  frac(nSat>0) %5.3f  Zpt %6.1f GeV  frac(replica > hw) %5.3f\n", name,
              g.n(), mean(g.mu), mean(g.hw), mean(g.sumEt), mean(g.nSat), g.nWithSat / n, mean(g.zPt), g.nPositive / n);
}

void save(TCanvas* c, const std::string& outdir, const std::string& name) {
  c->SaveAs((outdir + "/" + name + "_emulated.png").c_str());
  c->SaveAs((outdir + "/" + name + "_emulated.pdf").c_str());
}

// normalised overlay of tail (red) and bulk (black) for one variable
void overlay(const std::vector<double>& bulk, const std::vector<double>& tail, const char* title, double lo, double hi,
             const std::string& tag, bool logy) {
  TH1D* hb = new TH1D(("hb_" + tag).c_str(), title, 40, lo, hi);
  TH1D* ht = new TH1D(("ht_" + tag).c_str(), title, 40, lo, hi);
  for (double x : bulk) hb->Fill(std::min(std::max(x, lo + 1e-6), hi - 1e-6));
  for (double x : tail) ht->Fill(std::min(std::max(x, lo + 1e-6), hi - 1e-6));
  if (hb->Integral() > 0) hb->Scale(1. / hb->Integral());
  if (ht->Integral() > 0) ht->Scale(1. / ht->Integral());
  hb->SetLineColor(kBlack);
  hb->SetLineWidth(2);
  ht->SetLineColor(kRed + 1);
  ht->SetLineWidth(2);
  const double top = std::max(hb->GetMaximum(), ht->GetMaximum());
  hb->SetMaximum(logy ? 30. * top : 1.5 * top);
  if (logy) hb->SetMinimum(1e-3);
  if (logy) gPad->SetLogy();
  hb->GetYaxis()->SetTitle("Fraction of events");
  hb->Draw("HIST");
  ht->Draw("HIST SAME");
}

}  // namespace tail_events_ns

void tail_events(const char* filename, const char* weightsPath, const char* outdir = "plots_tail",
                 const char* treeName = "MetTree", const char* prefix = "jTower", long maxEntries = 2000,
                 double tailCut = 0.5, double bulkCut = 0.1, const char* etaMode = "fixed", const char* hecMode = "none",
                 const char* regionMode = "float", const char* line2 = "#sqrt{s} = 13.6 TeV",
                 const char* line3 = "Data 2026", const char* arith = "fw", const char* metStage = "tob") {
  using namespace tail_events_ns;
  SetAtlasStyle();
  gSystem->mkdir(outdir, true);
  const std::string pfx = prefix;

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
  TTreeReaderArray<int> module(reader, (pfx + "_module").c_str());
  TTreeReaderArray<int> fpga(reader, (pfx + "_fpga").c_str());
  TTreeReaderValue<std::vector<bool>> isSat(reader, (pfx + "_isSat").c_str());
  TTreeReaderArray<float> jfexMet(reader, "jFEX_MET");
  TTreeReaderArray<float> actualMu(reader, "ActualMu");
  TTreeReaderValue<double> zPt(reader, "DiMuonPt");
  TTreeReaderValue<double> zMass(reader, "DiMuonMass");
  if (maxEntries > 0) reader.SetEntriesRange(0, maxEntries);

  jfexpu::TowerSet ts;
  std::vector<EventInfo> info;
  // module / fpga consistency, per source (0 barrel, 1 tile, 2 emec, 3 hec, 4-6 fcal)
  long nTowers = 0, nBadModule = 0, nBadFpga = 0;
  long badModuleSrc[7] = {0, 0, 0, 0, 0, 0, 0};
  long nSatTotal = 0;
  long nEmpty = 0;
  while (reader.Next()) {
    if (etMeV.GetSize() == 0) {
      ++nEmpty;
      continue;
    }
    EventInfo e{};
    e.entry = reader.GetCurrentEntry();
    double sumEt = 0.;
    for (std::size_t k = 0; k < etMeV.GetSize(); ++k) {
      ts.addTower(static_cast<int>(etMeV[k]), eta[k], phi[k], src[k], simId[k], weights);
      sumEt += etMeV[k] / 1000.;
      bool found = false;
      const float w = weights.get(simId[k], src[k], &found);
      if (!found || w == 0.f) ++e.nZeroW;
      if (k < isSat->size() && (*isSat)[k]) ++e.nSat;
      ++nTowers;
      if (k < module.GetSize() && module[k] != moduleFromEta(eta[k])) {
        ++nBadModule;
        if (src[k] >= 0 && src[k] < 7) ++badModuleSrc[src[k]];
      }
      if (k < fpga.GetSize() && fpga[k] != fpgaFromPhi(phi[k])) ++nBadFpga;
    }
    nSatTotal += e.nSat;
    ts.endEvent();
    e.mu = actualMu.GetSize() > 0 ? actualMu[0] : NAN;
    e.hw = jfexMet.GetSize() > 0 ? jfexMet[0] : NAN;
    e.sumEt = sumEt;
    e.zPt = static_cast<float>(*zPt);
    e.zMass = static_cast<float>(*zMass);
    info.push_back(e);
  }
  std::printf("events with towers: %zu, without towers (skipped): %ld\n", info.size(), nEmpty);
  if (info.empty()) {
    std::cerr << "ERROR: no events" << std::endl;
    return;
  }

  // ---- check 1: module and fpga
  std::printf("\ncheck 1: module and fpga of the container against the ones recomputed from eta and phi\n");
  std::printf("  towers: %ld, module mismatches: %ld (%.4f %%), fpga mismatches: %ld (%.4f %%)\n", nTowers, nBadModule,
              100. * nBadModule / std::max(1L, nTowers), nBadFpga, 100. * nBadFpga / std::max(1L, nTowers));
  if (nBadModule > 0) {
    std::printf("  module mismatches per source:");
    for (int s = 0; s < 7; ++s) std::printf(" %d:%ld", s, badModuleSrc[s]);
    std::printf("\n");
  }
  std::printf("  total saturated towers: %ld\n", nSatTotal);
  std::printf("  (fpga: the stored fpga can legitimately differ from the core fpga for overlap towers;\n"
              "   a module mismatch is the one that matters: it changes the rho block of the tower)\n");

  // ---- replica
  const jfexpu::EtaMode em = (std::string(etaMode) == "fixed") ? jfexpu::EtaMode::Fixed : jfexpu::EtaMode::Buggy;
  const jfexpu::RegionMode rm = (std::string(regionMode) == "intabs") ? jfexpu::RegionMode::IntAbs : jfexpu::RegionMode::Float;
  const std::string hm = hecMode;
  const jfexpu::HecMode hecm = (hm == "overlap") ? jfexpu::HecMode::Overlap : (hm == "all") ? jfexpu::HecMode::All : jfexpu::HecMode::None;
  std::vector<double> met;
  if (std::string(arith) == "fw") {
    // validated model: firmware integer pile-up (thresholds in counts) + MET stage
    const jfexpu::Params p = jfexpu::runCounts();
    jfexpu::FwMetOpts fo;
    const std::string ms = metStage;
    fo.intTrig = (ms == "trig" || ms == "tob");
    fo.tobQuant = (ms == "tob");
    fo.resMeV = 200;
    fo.fwdAngle = 1;
    met = ts.metGeVFw(&p, em, rm, -1, fo);
    std::printf("\nreplica: firmware model, met stage %s, run counts, eta %s, region %s\n", metStage, etaMode, regionMode);
  } else {
    // old float model of the repo tool (jFEXPileUpTool), kept for comparison
    const jfexpu::Params p = jfexpu::dbCountsToMeV(jfexpu::runCounts());
    met = ts.metGeV(&p, em, rm, hecm);
    std::printf("\nreplica: float repo tool, run counts, eta %s, region %s, hec %s\n", etaMode, regionMode, hecMode);
  }

  Group tail, bulk, all;
  std::vector<EventInfo> used;
  for (std::size_t i = 0; i < info.size(); ++i) {
    EventInfo e = info[i];
    if (!(std::isfinite(e.hw) && e.hw > 0 && std::isfinite(e.mu))) continue;
    e.rep = met[i];
    e.diff = e.rep - e.hw;
    used.push_back(e);
    all.add(e);
    if (std::fabs(e.diff) > tailCut) tail.add(e);
    else if (std::fabs(e.diff) < bulkCut) bulk.add(e);
  }
  std::printf("\ncheck 2: tail (|diff| > %.2f GeV) against bulk (|diff| < %.2f GeV)\n", tailCut, bulkCut);
  printGroup("all", all);
  printGroup("bulk", bulk);
  printGroup("tail", tail);
  if (tail.n() == 0)
    std::printf("  no event in the tail: the replica reproduces jFEX_MET within %.2f GeV for all %zu events\n", tailCut, all.n());

  std::vector<EventInfo> sorted = used;
  std::sort(sorted.begin(), sorted.end(), [](const EventInfo& a, const EventInfo& b) { return std::fabs(a.diff) > std::fabs(b.diff); });
  std::printf("\nlargest differences\n%8s %6s %9s %9s %9s %5s %7s %9s %8s\n", "entry", "mu", "MET hw", "MET rep", "diff", "nSat",
              "nW=0", "sumEt", "Zpt");
  for (std::size_t i = 0; i < std::min<std::size_t>(15, sorted.size()); ++i) {
    const EventInfo& e = sorted[i];
    std::printf("%8ld %6.1f %9.2f %9.2f %+9.2f %5d %7d %9.1f %8.1f\n", e.entry, e.mu, e.hw, e.rep, e.diff, e.nSat, e.nZeroW, e.sumEt, e.zPt / 1000.);
  }

  if (tail.n() < 3 || bulk.n() < 3) {
    std::printf("\nnot enough events in the tail (%zu) or the bulk (%zu) for the plots\n", tail.n(), bulk.n());
    return;
  }

  // ---- plots
  double sumEtMax = 0., nSatMax = 0.;
  for (const EventInfo& e : used) {
    sumEtMax = std::max<double>(sumEtMax, e.sumEt);
    nSatMax = std::max<double>(nSatMax, e.nSat);
  }
  TCanvas* c1 = new TCanvas("c_tail", "tail vs bulk", 1300, 900);
  c1->Divide(3, 2);
  c1->cd(1);
  overlay(bulk.hw, tail.hw, ";E_{T}^{miss} jFEX_MET [GeV]", 0., 150., "hw", true);
  c1->cd(2);
  overlay(bulk.mu, tail.mu, ";Actual #mu", 20., 180., "mu", false);
  c1->cd(3);
  overlay(bulk.sumEt, tail.sumEt, ";Sum of tower E_{T} [GeV]", 0., 1.05 * sumEtMax, "sumet", false);
  c1->cd(4);
  overlay(bulk.nSat, tail.nSat, ";Number of saturated towers", -0.5, nSatMax + 1.5, "nsat", true);
  c1->cd(5);
  overlay(bulk.zPt, tail.zPt, ";Dimuon p_{T} [GeV]", 0., 100., "zpt", true);
  c1->cd(6);
  {
    TLegend* leg = new TLegend(0.15, 0.55, 0.90, 0.80);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.06);
    TH1D* a = new TH1D("leg_a", "", 1, 0, 1);
    a->SetLineColor(kBlack);
    a->SetLineWidth(2);
    TH1D* b = new TH1D("leg_b", "", 1, 0, 1);
    b->SetLineColor(kRed + 1);
    b->SetLineWidth(2);
    char buf[100];
    std::snprintf(buf, sizeof(buf), "bulk, |diff| < %.0f GeV (%zu)", bulkCut, bulk.n());
    leg->AddEntry(a, buf, "l");
    std::snprintf(buf, sizeof(buf), "tail, |diff| > %.0f GeV (%zu)", tailCut, tail.n());
    leg->AddEntry(b, buf, "l");
    leg->Draw();
    ATLASLabel(0.15, 0.90, "Internal");
    TLatex latex;
    latex.SetNDC();
    latex.SetTextSize(0.05);
    latex.DrawLatexNDC(0.15, 0.83, line2);
    latex.DrawLatexNDC(0.15, 0.76, line3);
    latex.DrawLatexNDC(0.15, 0.40, "Emulated towers, replica run counts");
  }
  save(c1, outdir, "1_tail_vs_bulk");

  TCanvas* c2 = new TCanvas("c_nsat", "diff vs nSat", 900, 750);
  const int nb = 21;
  TProfile* pr = new TProfile("p_nsat", ";Number of saturated towers;<E_{T}^{miss} replica - jFEX_MET> [GeV]", nb, -0.5, nb - 0.5, "s");
  for (const EventInfo& e : used) pr->Fill(std::min<double>(e.nSat, nb - 1), e.diff);
  pr->SetMarkerStyle(20);
  pr->Draw("E1");
  ATLASLabel(0.20, 0.90, "Internal");
  TLatex latex;
  latex.SetNDC();
  latex.SetTextSize(0.032);
  latex.DrawLatexNDC(.20, .85, line2);
  latex.DrawLatexNDC(.20, .80, line3);
  latex.DrawLatexNDC(.20, .75, "Emulated towers, replica run counts");
  save(c2, outdir, "2_diff_vs_nSat");
  std::cout << "Plots written in " << outdir << std::endl;
}