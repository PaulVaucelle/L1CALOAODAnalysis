# L1CALOAODAnalysis
Dev directory for the correction of the met 

# \plot

Directory for plotting tree information for the MET, jFEXTowers, rates


___________________________
.L plot_towers.C
- plot_towers("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPeakMu.root", "/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","jTower_data","./plots_highPU2026_ZMM")

- plot_towers("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_AveMu.root", "/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","jTower_data","./plots_AvePU2026_ZMM")

plot_towers("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_mc2026_mu140_ZMM.root", "/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","jTower","./plots_MC_mu140_zmm","MetTree",-1,"#sqrt{s} = 13.6 TeV","MC Run 4","#mu = 140",25,500)

plot_towers("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_mc2026_mu200_ZMM.root", "/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","jTower","./plots_MC_mu200_zmm","MetTree",-1,"#sqrt{s} = 13.6 TeV","MC Run 4","#mu = 200",25,500)

___________________________
.L plot_MET_basic.C
plot_MET_basic("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPeakMu.root","plots_highPU2026_ZMM")
plot_MET_basic("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_AveMu.root","plots_AvePU2026_ZMM")
plot_MET_basic("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_data_HighPeakMu_LowerTh0.root","plots_HighPeakMu_Lower0")
plot_MET_basic("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_mc2026_mu140_ZMM.root","plots_MC_mu140_zmm","MetTree",-1,"#sqrt{s} = 13.6 TeV","MC Run 4","#mu = 140")
plot_MET_basic("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_mc2026_mu200_ZMM.root","plots_MC_mu200_zmm","MetTree",-1,"#sqrt{s} = 13.6 TeV","MC Run 4","#mu = 200")
