# jFEX MET pile-up study (L1Calo, Phase 2)

Tools to study and optimise the pile-up subtraction of the jFEX MET algorithm, outside Athena.
The core is a C++ replica of the firmware emulation (`include/JFexPuReplica.h`) that reproduces the
`jFEX_MET` branch of the `MetTree` written by `jFEXMet.cxx`, and a rate-matched scan of the pile-up
thresholds built on top of it. Plain C++17 plus ROOT macros; no Athena is needed once the `MetTree` files exist.

## Results

Replica validated against `jFEX_MET` (resim, `dojFex = True`): sigma68 of (replica - jFEX_MET) = 0.000 GeV, 100 % of events
within 0.5 GeV, for the job thresholds on data (2000 events) and for candidate A on data and on MC mu 200 (10000 events).

Candidate A (counts, low: Em 20, HadTrex 2, HadLar 4, Fcal 6; high: Em 84, HadTrex 6, HadLar 48, Fcal 80; HadHec unchanged,
official weights) against the job thresholds (Em 20/80, HadTrex 0/3, HadLar 20/64, Fcal 22/80), efficiency on Z->mumu with
pT(Z) in [30,100) GeV at equal ZeroBias rate (data, ZB and Z in ActualMu 50-165):

| rate of the job MET cut | 30 GeV (11.9 %) | 40 GeV (4.7 %) | 50 GeV (2.1 %) |
|---|---|---|---|
| efficiency, job | 0.258 | 0.128 | 0.067 |
| efficiency, A | 0.487 | 0.347 | 0.255 |

A keeps the MET response of the job and divides the noise (RMS of the component perpendicular to the Z) by about 1.7.
On MC mu 140 and 200 (pseudo ZeroBias) the gain of A over no correction is +0.15 / +0.13 / +0.10 and +0.11 / +0.10 / +0.07.

## What the model does

It follows the firmware emulation (`jFEXFPGA`, `jFEXPileupAndNoise`, `jFEXmetAlgo`, `jFEXFormTOBs`,
`jFexMETRoI_v1`), not the float `jFEXPileUpTool` of the repo.

Pile-up stage (integers, `pu_AreaINV = 6`, `pu_Area = 11`, `pu_rhoLUT = 20`):
- count = Et / 25 MeV (LAr) or Et / 500 MeV (Tile); selection value v = (count * InverseWeight) >> 6;
- a tower enters rho if low < v < high (strict), per threshold group;
- rho = (sum * rhoDivLUT(n)) >> 20, with rhoDivLUT(n) = int(2^20 / n), and 2^20 - 1 for n = 1;
- subtracted Et = Et - ((rho * PileUpWeight) >> 11) * granularity, values <= 0 set to 0;
- PileUpWeight = round(w * 2048), InverseWeight = round(64 / w), w from `simID_weights.txt`;
- region by integer eta index (< 15 Tile, < 16 HEC overlap, < 32 rest, >= 32 FCAL); the HEC towers of the
  HAD2 region use the HadHec pair. No MET noise cut (0 in the DB when `PileUpCorrectionMET = 1`).

MET stage:
- tower Et summed per block (module x FPGA 0 or 3), weighted by round(cos(phi) * 512) and round(sin(phi) * 512);
- block component X = sum >> 9, TOB value floor(X / 200 MeV); Ex = -hemisphere * tobEx * 200 MeV, hemisphere = +1 (FPGA 0), -1 (FPGA 3);
- FCAL (|eta| > 3.2, towers of 0.4 in phi): the angle is the centre of the 0.4 bin, `int(iPhi / 4) * pi/8 + pi/16`.

## Layout

```
include/JFexPuReplica.h   the replica (header only, namespace jfexpu)
replica/                  validation: closure tests and toy tests (Makefile)
scan/                     rate-matched threshold scan and MET response (Makefile, run_scan.sh)
macros/                   ROOT macros (ATLAS style)
docs/                     patches to add branches to jFEXMet
```

### include/JFexPuReplica.h
- `Weights`: reads `simID_weights.txt`. `TowerSet`: towers of many events; `metGeVFw(...)` is the firmware model,
  `metGeV(...)` the float model of the repo tool (kept for the closure comparison only).
- `FwMetOpts` selects the MET stage. The validated full model is `intTrig = tobQuant = true`, `resMeV = 200`, `fwdAngle = 1`.
- `EtaMode::Fixed` is the correct one; `Buggy` reproduces an int/float eta bug of the float tool and is only kept for the closure table.
- `blockComponents(...)`: Ex, Ey per block. `rhoBlocks(...)`: integer rho and number of towers in the window per block and region.
- `runCounts()`: thresholds of the job.

### replica/ (validation)
`make check` runs the toy tests without ROOT (`test_fw`, `test_met`). With ROOT: `make closure_fw closure_tob`.

| Program | Purpose |
|---|---|
| `closure_fw` | MET closure vs `jFEX_MET`: no correction, float tool, firmware pile-up, + integer trig, + TOB floor. The last rows are the full model. `--counts` gives the thresholds of the job that made the file (e.g. `20,2,4,6,84,6,48,80` for candidate A). |
| `closure_tob` | Closure per TOB (needs the `jFEX_tob_*` branches, see `docs/`). |

```
./closure_fw  FILE.root --tree MetTree --prefix jTower --weights simID_weights.txt --max-events 2000 [--counts 20,2,4,6,84,6,48,80]
./closure_tob FILE.root --prefix jTower --weights simID_weights.txt --max-events 2000
```

### scan/
Rate-matched optimisation: for each candidate set of thresholds the MET cut is chosen so that the ZeroBias rate equals the
reference rate, and the figure of merit is the efficiency on Z->mumu in a pT(Z) window. Train/validation split by event parity
(two folds, both directions); the reported gain uses the MET cut re-tuned on the validation ZeroBias. Firmware arithmetic and the
validated MET stage only.

- `scan_jfex` (ROOT): `--zb-file`, `--z-file`, `--weights`, `--prefix`, `--ref db|none|defaults`, `--ref-threshold`,
  `--start` (8 counts: lowEm,lowTrex,lowHadLar,lowFcal,highEm,highTrex,highHadLar,highFcal), `--fix name=value,...`,
  `--eval-only 1` (evaluate `--start`/`--fix` without a fit; writes a `..._eval` coolinit), `--folds`, `--mu-reweight 1 --mu-bin`,
  `--zb-mu-lo/hi`, `--z-mu-lo/hi`, `--zb-pass-branch PassZB`, `--pt-lo/--pt-hi`, `--pseudo-zb-pt X` (MC without ZeroBias: Z events with
  pT(Z) < X GeV are the pseudo ZeroBias), `--coolinit-in/--coolinit-out`, `--out-csv`, `--max-events`, `--max-iter`, `--step`, `--max-count`,
  `--mu-diag`.
- `run_scan.sh` + `scan_config.txt`: run the scan from an annotated text file (`./run_scan.sh scan_config.txt`, `--dry-run` prints the command).
  On MC use `REF = none`, `PSEUDO_ZB_PT = 10`, no mu window (`Z_MU_LO = Z_MU_HI = 0`), no mu reweighting.
- `met_response` (ROOT): MET response and resolution versus pT(Z) for no correction, reference thresholds and a candidate (default A),
  with rate matching on the ZeroBias (or the pseudo ZeroBias). Recoil projection u_par = Ex cos(phiZ) + Ey sin(phiZ), R = <u_par>/<pT>,
  noise = RMS of u_perp, S/B = <u_par>/rms_perp. Needs `DiMuonPhi` (see `docs/`). Options: `--counts`, `--ref-counts`, `--t-ref`,
  `--mu-lo/--mu-hi`, `--mu-reweight`, `--no-zb 1` (MC: no ZeroBias file), `--pseudo-zb-pt 10`, `--rate-frac`, `--out-csv` (response per pT bin
  plus the [30,100) window with the mean mu), `--out-turnon` (turn-ons at equal rate).
- `scan_demo`: toy-data test of the scan, no ROOT (`make check`).

Examples:
```
# data, real ZeroBias
./met_response --zb-file ZB.root --z-file Z.root --weights simID_weights.txt --zb-pass-branch PassZB \
  --mu-lo 50 --mu-hi 165 --mu-reweight 1 --t-ref 30,40,50 --out-csv resp_data.csv --out-turnon turnon_data.csv
# MC, pseudo ZeroBias
./met_response --z-file ZmmMC.root --weights simID_weights.txt --no-zb 1 --pseudo-zb-pt 10 --mu-lo 0 --mu-hi 0 \
  --out-csv resp_mc.csv --out-turnon turnon_mc.csv
```

### macros/
ROOT macros, run with ACLiC from a directory that contains `AtlasStyle.C`, `AtlasUtils.C`, `AtlasLabels.C`
(`closure_diff.C` includes `JFexPuReplica.h`: copy it next to the macro or `gSystem->AddIncludePath("-I../include")`).

| Macro | Content |
|---|---|
| `plot_note_figures.C` | Figures of the note from the `met_response` CSV files: turn-ons at equal rate, response, S/B and noise versus pT(Z), noise versus mu. Commands in its header. |
| `closure_diff.C` | Replica vs `jFEX_MET`: scatter, difference vs MET and vs mu, distributions. |
| `plot_rho_vs_mu.C` | Pile-up density rho vs ActualMu per region and module, number of towers in the window. |
| `plot_weights.C` | Weights w vs eta, phi, SimID; zero-weight map. |
| `compare_data_emul.C` | Data towers vs emulated towers, tower by tower. |

### docs/
- `jFEXMet_extra_branches.patch`: extra tower branches (`jTower_module`, `jTower_fpga`, `jTower_isSat`, global eta/phi), `DiMuonPt`, `DiMuonMass`.
- `jFEXMet_tob_branches.txt`: branches per TOB, needed by `closure_tob`.

## Input: the MetTree

Written by `jFEXMet.cxx`. Branches used: towers with prefix `jTower` (emulated, all events) or `jTower_data` (hardware, prescaled)
(`<prefix>_et_MeV`, `_eta`, `_phi`, `_calosource`, `_SimID`); `jFEX_MET` (sum of the TOBs of `L1_jFexMETRoI`), `ActualMu`, `AverageMu`,
`DiMuonPt` (MeV), `DiMuonPhi`; optional `jTower_module`, `jTower_fpga`, `jFEX_tob_*`, `PassZB`.

## Caveats
- The replica reproduces `jFEX_MET` for samples produced with `dojFex = True` (resim) and the thresholds of the job; for another  configuration give the thresholds with `--counts` (closure) or `--start` (scan).
- Units: thresholds are in counts (25 MeV LAr, 500 MeV Tile), as in `JfexSystemSettings.coolinit`.
- The MC has no ZeroBias: the rate comes from Z events with pT(Z) < 10 GeV. On data this underestimates the gain of A by 0.014 to 0.024.
- The job thresholds are not representative on the MC samples: compare candidates to no correction there.
- The ROOT programs were validated on data (closure_fw, closure_tob, closure_diff, scan_jfex, met_response); `plot_note_figures.C` and the other macros were only checked by reading.

## Examples 

____________________________
/eos/user/p/pvaucell/ATLAS/condor/l1caloDaod/20261229.1440_Zmumu_jFEXMet/
In /afs/cern.ch/user/p/pvaucell/L1CALO/run_batch/
cp -a /eos/home-p/pvaucell/ATLAS/chemin/suball_20261229.1440_Zmumu .

In l1calo_job_exec.sh,
# source ./*/setup.sh
source "$build_dir/build/x86_64-el9-gcc15-opt/setup.sh"

 To submit:
 cd suball_20261229.1440_Zmumu; ./suball.sh

 To hadd jobs once finished:
 cd suball_20261229.1440_Zmumu; ./hadd_all.sh

 To post-process jobs once hadded:
 cd suball_20261229.1440_Zmumu; ./post_process.sh

 To run a test job, start a fresh shell, then:
 cd suball_20261229.1440_Zmumu; ./test.sh
____________________________

.L plot_rho_vs_mu.C

plot_rho_vs_mu("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPeakMu.root", "/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","plots_HighPu2026_ZMM_rho", "MetTree", "jTower", -1)

plot_rho_vs_mu("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPuZB.root", "/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","plots_highPU2026_ZB_rho", "MetTree", "jTower", -1,"#sqrt{s} = 13.6 TeV", "Data 2026","Physics-ZB, L1CALO2")
____________________________
make closure_tob
./closure_tob /eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPeakMu.root --weights /eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt --prefix jTower --max-events 2000
____________________________

g++ -O2 -std=c++17 -ffp-contract=off closure_fw.cxx -o closure_fw $(root-config --cflags --libs)

 ./closure_fw /eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPuZB.root --tree MetTree --prefix jTower --weights /eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt --max-events 2000

 ./closure_fw /eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPeakMu.root --tree MetTree --prefix jTower --weights /eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt --max-events 2000
 
 ./closure_fw /eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_AveMu.root --tree MetTree --prefix jTower --weights /eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt --max-events 2000

 ./closure_fw /eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_mc_mu140.root --tree MetTree --prefix jTower --weights /eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt --max-events 2000

 ./closure_fw /eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_mc_mu200.root --tree MetTree --prefix jTower --weights /eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt --max-events 2000

____________________________________
.L plot_weights.C
- plot_weights("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPeakMu.root","/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","plots_highPU2026_ZMMweights","MetTree","jTower",20)
_____________________________________
g++ -O2 -std=c++17 -ffp-contract=off fit_thresholds_hw.cxx -o fit_thresholds_hw $(root-config --cflags --libs)

./fit_thresholds_hw /eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPeakMu.root --prefix jTower --max-events 2000 --weights /eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt --eta-mode fixed --arith fw --met-stage tob

____________________________________

.L closure_diff.C

- closure_diff("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPuZB.root","/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","plots_highPU2026_ZB_closure","MetTree","jTower",-1,"fw", "#sqrt{s} = 13.6 TeV","Data 2026","Physics-ZB, L1CALO2")

- closure_diff("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPeakMu.root","/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","plots_highPU2026_ZMM_closure","MetTree","jTower",4000,"fw")

- closure_diff("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_AveMu.root","/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","plots_AvePU2026_ZMM_closure","MetTree","jTower",4000,"fw")

- closure_diff("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_mc_mu140.root","/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","./plots_MC_mu140_zmm_closure","MetTree","jTower",4000,"fw")

- closure_diff("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_mc_mu200.root","/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","./plots_MC_mu200_zmm_closure","MetTree","jTower",4000,"fw")

____________________________________

.L compare_data_emul.C

- compare_data_emul("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPuZB.root", "plots_highPU2026_ZB_cmp", "MetTree", -1,"#sqrt{s} = 13.6 TeV", "Data 2026", "ZB", "jTower", "jTower_data")

- compare_data_emul("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPeakMu.root", "plots_highPU2026_ZMM_cmp", "MetTree", -1,"#sqrt{s} = 13.6 TeV", "Data 2026", "Z#mu#mu", "jTower", "jTower_data")

- compare_data_emul("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_AveMu.root", "plots_AvePU2026_ZMM_cmp", "MetTree", -1,"#sqrt{s} = 13.6 TeV", "Data 2026", "Z#mu#mu", "jTower", "jTower_data")
___________________________________

 g++ -O2 -std=c++17 -ffp-contract=off closure_jfex.cxx -o closure_jfex $(root-config --cflags --libs)

./closure_jfex /eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPeakMu.root --tree MetTree --prefix jTower --weights /eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt --max-events 2000

./closure_jfex /eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_AveMu.root --tree MetTree --prefix jTower --weights /eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt --max-events 2000

./closure_jfex /eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_mc_mu140.root --tree MetTree --prefix jTower --weights /eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt --max-events 2000

./closure_jfex /eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_mc_mu200.root --tree MetTree --prefix jTower --weights /eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt --max-events 2000
______________________

.L plot_towers.C

- plot_towers("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPuZB.root", "/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","jTower","./plots_highPU2026_ZB","MetTree",-1,"#sqrt{s} = 13.6 TeV","Physics-ZB, L1CALO2")
- plot_towers("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPeakMu.root", "/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","jTower_data","./plots_highPU2026_ZMM")

- plot_towers("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_AveMu.root", "/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","jTower_data","./plots_AvePU2026_ZMM")

- plot_towers("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_mc_mu140.root", "/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","jTower","./plots_MC_mu140_zmm","MetTree",-1,"#sqrt{s} = 13.6 TeV","MC Run 4","#mu = 140",25,500)

- plot_towers("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_mc_mu200.root", "/eos/user/p/pvaucell/ATLAS/source/L1CaloAODAnalysis/data/jFEXParameters/simID_weights.txt","jTower","./plots_MC_mu200_zmm","MetTree",-1,"#sqrt{s} = 13.6 TeV","MC Run 4","#mu = 200",25,500)

___________________________

.L plot_MET_basic.C
- plot_MET_basic("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPuZB.root","plots_highPU2026_ZB","MetTree",-1,"#sqrt{s} = 13.6 TeV","#sqrt{s} = 13.6 TeV","Physics-ZB, L1CALO2")
- plot_MET_basic("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_HighPeakMu.root","plots_highPU2026_ZMM")
- plot_MET_basic("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_data_AveMu.root","plots_AvePU2026_ZMM")
- plot_MET_basic("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_mc_mu140.root","plots_MC_mu140_zmm","MetTree",-1,"#sqrt{s} = 13.6 TeV","MC Run 4","#mu = 140")
- plot_MET_basic("/eos/user/p/pvaucell/ATLAS/run/l1calo_hist_50k_mc_mu200.root","plots_MC_mu200_zmm","MetTree",-1,"#sqrt{s} = 13.6 TeV","MC Run 4","#mu = 200")
_______________________________
