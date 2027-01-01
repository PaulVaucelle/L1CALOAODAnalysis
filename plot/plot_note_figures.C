// plot_note_figures.C
//
// Figures of the note on the jFEX MET pile-up subtraction, from the two CSV files written by
// scan/met_response:
//   --out-csv     response table: algo,ptLo,ptHi,n,neff,meanPt,R,rmsPar,rmsPerp,snr,meanMet,meanMu
//                 (one row per pT(Z) bin and one row for the window [30,100) of the figure of merit)
//   --out-turnon  equal rate turn-on table: mode,algo,tRef,frac,thr,ptLo,ptHi,n,neff,eff,err
//                 (mode zb = real ZeroBias, mode pseudo = pseudo ZeroBias; algo none, ref, cand)
// The three algorithms are: none (no pile-up correction), ref (job reference thresholds), cand (candidate A).
//
// Two entry points:
//
//   plot_note_figures(respCsv, turnonCsv, sampleLabel, outdir, mode, xMax)
//     - turnon_<tRef>.png/.pdf : efficiency versus pT(Z) at equal rate, one figure per T_ref (mode zb) or per rate fraction (mode pseudo)
//     - response_vs_pt.png/.pdf : R = <u_par>/<pT> versus pT(Z)
//     - snr_vs_pt.png/.pdf      : S/B = <u_par>/rms(u_perp) versus pT(Z)
//     - noise_vs_pt.png/.pdf    : rms(u_perp) versus pT(Z)
//
//   plot_noise_vs_mu(respCsvs, labels, outdir)
//     - noise_vs_mu.png/.pdf : rms(u_perp) in the window [30,100) GeV versus the mean mu of the sample, one curve per
//       algorithm; respCsvs is a comma separated list of response CSV files (one per sample), labels are only printed.
//
// Run (compiled with ACLiC, same directory as AtlasStyle.C, AtlasUtils.C, AtlasLabels.C):
//   root -l -b -q 'plot_note_figures.C+("met_response_A.csv","turnon_A.csv","Data, #mu #approx 138","plots_note","zb",200)'
//   root -l -b -q 'plot_note_figures.C+("met_response_mc140.csv","turnon_mc140.csv","MC Z#mu#mu, #mu = 140","plots_mc140","pseudo",200)'
//   root -l -b -q -e '.L plot_note_figures.C+' -e 'plot_noise_vs_mu("met_response_A.csv,met_response_mc140.csv,met_response_mc200.csv","Data,MC 140,MC 200","plots_note")'
//   (ACLiC only runs the function named like the file, hence the .L for the second entry point)
//
// NOTE: in mode pseudo the pT(Z) bins below the pseudo ZeroBias cut (10 GeV by default) contain the events that define the rate:
// their efficiency is not meaningful, only the bins above the cut are.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TGraphErrors.h"
#include "TH1F.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMultiGraph.h"
#include "TROOT.h"
#include "TStyle.h"
#include "TSystem.h"

#include "AtlasLabels.C"
#include "AtlasUtils.C"
#include "AtlasStyle.C"

namespace plot_note_ns {

std::vector<std::string> split(const std::string& s, char sep = ',') {
  std::vector<std::string> out;
  std::stringstream ss(s);
  std::string item;
  while (std::getline(ss, item, sep)) out.push_back(item);
  return out;
}

struct RespRow {
  std::string algo;
  double ptLo, ptHi, n, neff, meanPt, R, rmsPar, rmsPerp, snr, meanMet, meanMu;
};

struct TurnRow {
  std::string mode, algo;
  double tRef, frac, thr, ptLo, ptHi, n, neff, eff, err;
};

std::vector<RespRow> readResp(const std::string& path) {
  std::vector<RespRow> out;
  std::ifstream in(path.c_str());
  if (!in) {
    std::cerr << "ERROR: cannot open " << path << std::endl;
    return out;
  }
  std::string line;
  std::getline(in, line);  // header
  while (std::getline(in, line)) {
    const auto f = split(line);
    if (f.size() < 12) continue;
    RespRow r;
    r.algo = f[0];
    r.ptLo = std::atof(f[1].c_str());
    r.ptHi = std::atof(f[2].c_str());
    r.n = std::atof(f[3].c_str());
    r.neff = std::atof(f[4].c_str());
    r.meanPt = std::atof(f[5].c_str());
    r.R = std::atof(f[6].c_str());
    r.rmsPar = std::atof(f[7].c_str());
    r.rmsPerp = std::atof(f[8].c_str());
    r.snr = std::atof(f[9].c_str());
    r.meanMet = std::atof(f[10].c_str());
    r.meanMu = std::atof(f[11].c_str());
    out.push_back(r);
  }
  return out;
}

std::vector<TurnRow> readTurn(const std::string& path) {
  std::vector<TurnRow> out;
  std::ifstream in(path.c_str());
  if (!in) {
    std::cerr << "ERROR: cannot open " << path << std::endl;
    return out;
  }
  std::string line;
  std::getline(in, line);
  while (std::getline(in, line)) {
    const auto f = split(line);
    if (f.size() < 11) continue;
    TurnRow r;
    r.mode = f[0];
    r.algo = f[1];
    r.tRef = std::atof(f[2].c_str());
    r.frac = std::atof(f[3].c_str());
    r.thr = std::atof(f[4].c_str());
    r.ptLo = std::atof(f[5].c_str());
    r.ptHi = std::atof(f[6].c_str());
    r.n = std::atof(f[7].c_str());
    r.neff = std::atof(f[8].c_str());
    r.eff = std::atof(f[9].c_str());
    r.err = std::atof(f[10].c_str());
    out.push_back(r);
  }
  return out;
}

const char* algoLabel(const std::string& a) {
  if (a == "none") return "No correction";
  if (a == "ref") return "Reference (job)";
  return "Candidate A";
}

void algoStyle(const std::string& a, int& color, int& marker) {
  if (a == "none") {
    color = kGray + 2;
    marker = 25;
  } else if (a == "ref") {
    color = kBlack;
    marker = 20;
  } else {
    color = kBlue + 1;
    marker = 22;
  }
}

void decorate(const char* sampleLabel, const char* line2, double x = 0.20, double y = 0.90) {
  ATLASLabel(x, y, "Internal");
  TLatex latex;
  latex.SetNDC();
  latex.SetTextSize(0.032);
  latex.DrawLatexNDC(x, y - 0.05, sampleLabel);
  if (std::string(line2) != "") latex.DrawLatexNDC(x, y - 0.10, line2);
}

void save(TCanvas* c, const std::string& base) {
  c->SaveAs((base + ".png").c_str());
  c->SaveAs((base + ".pdf").c_str());
  std::cout << "Plot written: " << base << ".png" << std::endl;
}

// graph versus pT(Z) of one quantity of the response table, one graph per algorithm, in a legend-ready TMultiGraph
void drawVsPt(const std::vector<RespRow>& rows, double RespRow::*member, const char* yTitle, const std::string& base,
              const char* sampleLabel, double xMax, double yMin, double yMax, double minN, bool legTop = false) {
  const char* algos[] = {"none", "ref", "cand"};
  TCanvas* c = new TCanvas(("c_" + base).c_str(), "", 800, 600);
  TH1F* frame = new TH1F(("frame_" + base).c_str(), "", 10, 0., xMax);
  frame->GetXaxis()->SetTitle("p_{T}(Z) [GeV]");
  frame->GetYaxis()->SetTitle(yTitle);
  frame->SetMinimum(yMin);
  frame->SetMaximum(yMax);
  frame->Draw("AXIS");
  // legend: bottom right, or under the labels on the left for curves that rise to the right (S/B)
  TLegend* leg = legTop ? new TLegend(0.20, 0.58, 0.52, 0.74) : new TLegend(0.58, 0.20, 0.90, 0.36);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextSize(0.035);
  for (const char* a : algos) {
    TGraphErrors* g = new TGraphErrors();
    for (const auto& r : rows) {
      if (r.algo != a || r.ptHi > xMax + 1e-6 || r.n < minN) continue;
      if (std::fabs(r.ptLo - 30.0) < 1e-6 && std::fabs(r.ptHi - 100.0) < 1e-6) continue;  // window line
      const int k = g->GetN();
      g->SetPoint(k, r.meanPt, r.*member);
      g->SetPointError(k, 0.0, 0.0);
    }
    if (g->GetN() == 0) continue;
    int color, marker;
    algoStyle(a, color, marker);
    g->SetMarkerColor(color);
    g->SetLineColor(color);
    g->SetMarkerStyle(marker);
    g->SetMarkerSize(1.2);
    g->Draw("PL SAME");
    leg->AddEntry(g, algoLabel(a), "lp");
  }
  leg->Draw();
  decorate(sampleLabel, "Z#rightarrow#mu#mu recoil projection");
  save(c, base);
}

}  // namespace plot_note_ns

void plot_note_figures(const char* respCsv, const char* turnonCsv, const char* sampleLabel = "Data",
                       const char* outdir = "plots_note", const char* mode = "zb", double xMax = 200.) {
  using namespace plot_note_ns;
  SetAtlasStyle();
  gSystem->mkdir(outdir, true);

  // ---------------------------------------------------------------- response, S/B, noise versus pT(Z)
  const auto resp = readResp(respCsv);
  if (!resp.empty()) {
    drawVsPt(resp, &RespRow::R, "Response #LT u_{#parallel}#GT / #LT p_{T}(Z)#GT", std::string(outdir) + "/response_vs_pt", sampleLabel, xMax,
             0.0, 1.0, 20);
    drawVsPt(resp, &RespRow::snr, "Signal / noise", std::string(outdir) + "/snr_vs_pt", sampleLabel, xMax, 0.0, 6.0, 20, true);
    drawVsPt(resp, &RespRow::rmsPerp, "Noise, RMS of u_{#perp} [GeV]", std::string(outdir) + "/noise_vs_pt", sampleLabel, xMax, 0.0, 50.0, 20);
  }

  // ---------------------------------------------------------------- turn-on at equal rate
  const auto turn = readTurn(turnonCsv);
  std::map<double, int> keys;  // tRef (zb) or frac (pseudo) -> figure index
  for (const auto& r : turn) {
    if (r.mode != mode) continue;
    const double key = (std::string(mode) == "zb") ? r.tRef : r.frac;
    keys[key] = 1;
  }
  const char* algos[] = {"none", "ref", "cand"};
  for (const auto& kv : keys) {
    const double key = kv.first;
    const bool isZb = (std::string(mode) == "zb");
    char tag[64];
    if (isZb)
      std::snprintf(tag, sizeof(tag), "Tref%.0f", key);
    else
      std::snprintf(tag, sizeof(tag), "frac%.4f", key);
    TCanvas* c = new TCanvas((std::string("c_turn_") + tag).c_str(), "", 800, 600);
    TH1F* frame = new TH1F((std::string("frame_turn_") + tag).c_str(), "", 10, 0., xMax);
    frame->GetXaxis()->SetTitle("p_{T}(Z) [GeV]");
    frame->GetYaxis()->SetTitle("Efficiency");
    frame->SetMinimum(0.0);
    frame->SetMaximum(1.6);
    frame->Draw("AXIS");
    TLegend* leg = new TLegend(0.48, 0.655, 0.95, 0.78);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.035);
    char thrText[200] = "";
    for (const char* a : algos) {
      TGraphErrors* g = new TGraphErrors();
      double thr = 0.0;
      for (const auto& r : turn) {
        if (r.mode != mode || r.algo != a) continue;
        const double k2 = isZb ? r.tRef : r.frac;
        if (std::fabs(k2 - key) > 1e-9) continue;
        if (r.ptHi > xMax + 1e-6 || r.n < 5) continue;
        const int k = g->GetN();
        g->SetPoint(k, 0.5 * (r.ptLo + r.ptHi), r.eff);
        g->SetPointError(k, 0.5 * (r.ptHi - r.ptLo), r.err);
        thr = r.thr;
      }
      if (g->GetN() == 0) continue;
      int color, marker;
      algoStyle(a, color, marker);
      g->SetMarkerColor(color);
      g->SetLineColor(color);
      g->SetMarkerStyle(marker);
      g->SetMarkerSize(1.1);
      g->Draw("PE SAME");
      char entry[160];
      std::snprintf(entry, sizeof(entry), "%s (E_{T}^{miss} > %.1f GeV)", algoLabel(a), thr);
      leg->AddEntry(g, entry, "lp");
    }
    leg->Draw();
    TLine* l1 = new TLine(0., 1., xMax, 1.);
    l1->SetLineStyle(2);
    l1->Draw();
    if (isZb)
      std::snprintf(thrText, sizeof(thrText), "Equal ZeroBias rate, job reference at %.0f GeV", key);
    else
      std::snprintf(thrText, sizeof(thrText), "Equal pseudo-ZeroBias rate, fraction %.4f", key);
    decorate(sampleLabel, thrText);
    save(c, std::string(outdir) + "/turnon_" + tag);
  }
}

// rms(u_perp) in the window [30,100) GeV versus the mean mu of each sample
void plot_noise_vs_mu(const char* respCsvs, const char* labels = "", const char* outdir = "plots_note") {
  using namespace plot_note_ns;
  SetAtlasStyle();
  gSystem->mkdir(outdir, true);
  const auto files = split(respCsvs);
  const auto labs = split(labels);
  const char* algos[] = {"none", "ref", "cand"};
  TCanvas* c = new TCanvas("c_noise_mu", "", 800, 600);
  double muMin = 1e9, muMax = 0.0;
  std::map<std::string, TGraphErrors*> gr;
  for (const char* a : algos) gr[a] = new TGraphErrors();
  for (std::size_t i = 0; i < files.size(); ++i) {
    const auto rows = readResp(files[i]);
    for (const auto& r : rows) {
      if (std::fabs(r.ptLo - 30.0) > 1e-6 || std::fabs(r.ptHi - 100.0) > 1e-6) continue;
      TGraphErrors* g = gr[r.algo];
      if (!g) continue;
      const int k = g->GetN();
      g->SetPoint(k, r.meanMu, r.rmsPerp);
      g->SetPointError(k, 0.0, 0.0);
      muMin = std::min(muMin, r.meanMu);
      muMax = std::max(muMax, r.meanMu);
      if (r.algo == "cand") std::printf("sample %s : mean mu %.1f, rms_perp none/ref/cand printed in the table\n", i < labs.size() ? labs[i].c_str() : files[i].c_str(), r.meanMu);
    }
  }
  if (muMax <= muMin) {
    std::cerr << "ERROR: need at least two samples with different mean mu" << std::endl;
    return;
  }
  TH1F* frame = new TH1F("frame_noise_mu", "", 10, muMin - 20., muMax + 20.);
  frame->GetXaxis()->SetTitle("#LT#mu#GT of the sample");
  frame->GetYaxis()->SetTitle("Noise, RMS of u_{#perp} [GeV]");
  frame->SetMinimum(0.0);
  frame->SetMaximum(60.0);
  frame->Draw("AXIS");
  TLegend* leg = new TLegend(0.20, 0.66, 0.60, 0.80);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextSize(0.035);
  for (const char* a : algos) {
    TGraphErrors* g = gr[a];
    if (g->GetN() == 0) continue;
    g->Sort();
    int color, marker;
    algoStyle(a, color, marker);
    g->SetMarkerColor(color);
    g->SetLineColor(color);
    g->SetMarkerStyle(marker);
    g->SetMarkerSize(1.2);
    g->Draw("PL SAME");
    leg->AddEntry(g, algoLabel(a), "lp");
  }
  leg->Draw();
  decorate("Z#rightarrow#mu#mu, data and MC", "");
  save(c, std::string(outdir) + "/noise_vs_mu");
}