# L1CALOAODAnalysis
Dev directory for the correction of the met 

# \plot

Directory for plotting tree information for the MET, jFEXTowers, rates

_____________________________________
.L plot_weights.C
- plot_weights("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPeakMu.root","/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","plots_highPU2026_ZMMweights","MetTree","jTower",20)
_____________________________________
g++ -O2 -std=c++17 -ffp-contract=off fit_thresholds_hw.cxx -o fit_thresholds_hw $(root-config --cflags --libs)

./fit_thresholds_hw /eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPeakMu.root --prefix jTower --max-events 2000 --weights /eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt --arith fw --eta-mode fixed --no-fit

./fit_thresholds_hw /eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPeakMu.root --prefix jTower --max-events 4000 --weights /eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt --arith fw --eta-mode buggy --no-fit

./fit_thresholds_hw /eos/user/p/pvaucell/ATLAS/run/l1calo_hist_mc2026_mu140_ZMM.root --prefix jTower --max-events 4000 --weights /eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt --arith fw --eta-mode buggy --no-fit

./fit_thresholds_hw /eos/user/p/pvaucell/ATLAS/run/l1calo_hist_mc2026_mu200_ZMM.root --prefix jTower --max-events 4000 --weights /eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt --arith fw --eta-mode buggy --no-fit

____________________________________
.L closure_diff.C
- closure_diff("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPeakMu.root","/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","plots_highPU2026_ZMM_closure","MetTree","jTower",4000,"fw")

- closure_diff("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_AveMu.root","/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","plots_highPU2026_ZMM_closure","MetTree","jTower",4000,"fw")

- closure_diff("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_mc2026_mu140_ZMM.root","/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","./plots_MC_mu140_zmm_closure","MetTree","jTower",4000,"fw")

- closure_diff("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_mc2026_mu200_ZMM.root","/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","./plots_MC_mu200_zmm_closure","MetTree","jTower",4000,"fw")

____________________________________
.L compare_data_emul.C
- compare_data_emul("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPeakMu.root", "plots_highPU2026_ZMM_cmp", "MetTree", -1,"#sqrt{s} = 13.6 TeV", "Data 2026", "Z#mu#mu", "jTower", "jTower_data")

- compare_data_emul("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_AveMu.root", "plots_AvePU2026_ZMM_cmp", "MetTree", -1,"#sqrt{s} = 13.6 TeV", "Data 2026", "Z#mu#mu", "jTower", "jTower_data")
___________________________________

 g++ -O2 -std=c++17 -ffp-contract=off closure_jfex.cxx -o closure_jfex $(root-config --cflags --libs)

./closure_jfex /eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPeakMu.root --tree MetTree --prefix jTower --weights /eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt --max-events 2000

./closure_jfex /eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_AveMu.root --tree MetTree --prefix jTower --weights /eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt --max-events 2000


./closure_jfex /eos/user/p/pvaucell/ATLAS/run/l1calo_hist_mc2026_mu140_ZMM.root --tree MetTree --prefix jTower --weights /eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt --max-events 2000

./closure_jfex /eos/user/p/pvaucell/ATLAS/run/l1calo_hist_mc2026_mu200_ZMM.root --tree MetTree --prefix jTower --weights /eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt --max-events 2000
______________________


.L plot_towers.C
- plot_towers("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPeakMu.root", "/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","jTower_data","./plots_highPU2026_ZMM")

- plot_towers("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_AveMu.root", "/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","jTower_data","./plots_AvePU2026_ZMM")

- plot_towers("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_mc2026_mu140_ZMM.root", "/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","jTower","./plots_MC_mu140_zmm","MetTree",-1,"#sqrt{s} = 13.6 TeV","MC Run 4","#mu = 140",25,500)

- plot_towers("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_mc2026_mu200_ZMM.root", "/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","jTower","./plots_MC_mu200_zmm","MetTree",-1,"#sqrt{s} = 13.6 TeV","MC Run 4","#mu = 200",25,500)

___________________________
.L plot_MET_basic.C
- plot_MET_basic("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPeakMu.root","plots_highPU2026_ZMM")
- plot_MET_basic("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_AveMu.root","plots_AvePU2026_ZMM")
- plot_MET_basic("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_data_HighPeakMu_LowerTh0.root","plots_HighPeakMu_Lower0")
- plot_MET_basic("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_mc2026_mu140_ZMM.root","plots_MC_mu140_zmm","MetTree",-1,"#sqrt{s} = 13.6 TeV","MC Run 4","#mu = 140")
- plot_MET_basic("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_mc2026_mu200_ZMM.root","plots_MC_mu200_zmm","MetTree",-1,"#sqrt{s} = 13.6 TeV","MC Run 4","#mu = 200")
_______________________________
