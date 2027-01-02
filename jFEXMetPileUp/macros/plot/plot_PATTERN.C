#include <iostream>
#include <vector>

#include "TFile.h"
#include "TTree.h"
#include "TH2F.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLatex.h"
#include "TROOT.h"

// #include "AtlasLabels.h"
// #include "AtlasStyle.h"
// #include "AtlasUtils.h"
// these are not headers - do not treat them as such - needed for ROOT6
#include "AtlasLabels.C"
#include "AtlasUtils.C"
#include "AtlasStyle.C"

void plot_MET_vs_mu(const char* filename)
{
    gROOT->SetBatch(1);
    SetAtlasStyle();
    // gROOT->LoadMacro("AtlasLabels.C");
    // gROOT->LoadMacro("AtlasUtils.C");
    // gROOT->LoadMacro("AtlasStyle.C");
    // Open ROOT file
    // /eos/user/p/pvaucell/ATLAS/run/l1calo_hist.root
    TFile* file = TFile::Open(filename, "READ");

    if (!file || file->IsZombie()) {
        std::cerr << "ERROR: Cannot open file " << filename << std::endl;
        return;
    }

    // Retrieve TTree
    TTree* tree = dynamic_cast<TTree*>(file->Get("MetTree"));

    if (!tree) {
        std::cerr << "ERROR: Cannot find METTree in " << filename << std::endl;
        file->Close();
        return;
    }

    // Check branches
    if (!tree->GetBranch("jFEX_MET") ||
        !tree->GetBranch("ActualMu")) {
        std::cerr << "ERROR: Missing required branches" << std::endl;
        file->Close();
        return;
    }

    // Branch variables
    std::vector<float>* jFEX_MET=0;
    std::vector<float>* ActualMu=0;
        // Activate only required branches
    tree->SetBranchStatus("*", 0);
    tree->SetBranchStatus("jFEX_MET", 1);
    tree->SetBranchStatus("ActualMu", 1);

    tree->SetBranchAddress("jFEX_MET", &jFEX_MET);
    tree->SetBranchAddress("ActualMu",&ActualMu);

    // Histogram
    TH2F* h_MET_vs_mu = new TH2F(
        "h_MET_vs_mu",
        ";Actual #mu;jFEX E_{T}^{miss} [GeV]",
        80, 20., 180.,
        100, 0., 200.
    );

    // Loop over events
    Long64_t nEntries = tree->GetEntries();

    std::cout << "Processing " << nEntries << " events" << std::endl;

    for (Long64_t i = 0; i < nEntries; ++i) {
        tree->GetEntry(i);
        if (ActualMu->empty() || jFEX_MET->empty()) continue;
            h_MET_vs_mu->Fill( ActualMu->at(0),jFEX_MET->at(0) );
    }

    // Canvas
    TCanvas* canvas = new TCanvas("canvas", "MET vs ActualMu", 900, 750);
    canvas->SetRightMargin (0.15);
    h_MET_vs_mu->GetXaxis()->SetTitle("Actual #mu");
    h_MET_vs_mu->GetYaxis()->SetTitle("jFEX E_{T}^{miss} [GeV]");

    h_MET_vs_mu->Draw("COLZ");
    h_MET_vs_mu->GetZaxis()->SetLabelSize(0.035);
    h_MET_vs_mu->GetZaxis()->SetLabelColor(kBlack);
    h_MET_vs_mu->GetZaxis()->SetLabelOffset(0.01);

    // ATLAS label
    TLatex latex;
    latex.SetNDC();
    // latex.SetTextFont(72);
    // latex.SetTextSize(0.045);
    // latex.DrawLatex(0.18, 0.88, "ATLAS");

    // latex.SetTextFont(42);
    // latex.SetTextSize(0.04);
    // latex.DrawLatex(0.18, 0.82, "Internal");


     ATLASLabel(0.20,0.90,"Internal");
    latex.SetTextSize(0.032);
    latex.DrawLatexNDC(.20,.85,"#sqrt{s} = 13.6 TeV");
    latex.DrawLatexNDC(.20,.80,"Data 2026");
    latex.DrawLatexNDC(.20,.75,"Physics-Main, Z#mu#mu, L1CALO1");
//   latex.DrawLatexNDC(.20,.60,"Rate-Matched");

    // Save
    canvas->SetLogz();
    canvas->SaveAs("jFEX_MET_vs_ActualMu.png");
    canvas->SaveAs("jFEX_MET_vs_ActualMu.pdf");

    std::cout << "Plot saved." << std::endl;

    file->Close();
}

