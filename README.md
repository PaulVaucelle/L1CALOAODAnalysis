# jFEX MET pile-up study (L1Calo, Phase 2)

Tools to study and optimise the pile-up subtraction of the jFEX MET algorithm, outside Athena.
The core is a C++ replica of the firmware emulation (`include/JFexPuReplica.h`) that reproduces the
`jFEX_MET` branch of the `MetTree` written by `jFEXMet.cxx`, followed by a rate-matched scan of the pile-up
thresholds built on top of it.

Everything is plain C++17 plus ROOT macros. No Athena is needed once the `MetTree` files exist.

## Validated result

On 2000 events of the data HighMu sample (emulated towers `jTower`, `dojFex=True`, thresholds of the job log),
the replica compared to `jFEX_MET` gives:

| Model | sigma68 of (replica - jFEX_MET) |
|---|---|
| no pile-up correction | 16.5 GeV |
| float algorithm of the repo tool (`jFEXPileUpTool`) | 1.6 to 2.5 GeV |
| firmware integer pile-up only | 0.24 GeV |
| + integer cos/sin and TOB quantisation (full model) | 0.000 GeV, mean abs diff 4 MeV, 100 % of events within 0.5 GeV |

At TOB level, modules 1 to 4 are exact for 100 % of the components. Modules 0 and 5 (forward) are exact for
99.6 %; the 59 remaining components out of 48000 differ by exactly one quantisation step (200 MeV), from a
sub-MeV difference before the floor. They are not caused by the pile-up weights (checked against the
coolinit).

The threshold fit started from the job thresholds does not move: the minimum is unique and sits at
EM 20/80, HadLar 20/64, HadHec 16/36, HadTrex 0/3, FCAL 22/80 (counts, low/high).

## What the model does

It follows the firmware emulation (`jFEXFPGA`, `jFEXPileupAndNoise`, `jFEXmetAlgo`, `jFEXFormTOBs`,
`jFexMETRoI_v1`), not the float `jFEXPileUpTool` of the repo.

Pile-up stage (integers, constants of `FEXAlgoSpaceDefs.h`: `pu_AreaINV = 6`, `pu_Area = 11`, `pu_rhoLUT = 20`):
- count = Et / 25 MeV (LAr) or Et / 500 MeV (Tile); selection value v = (count * InverseWeight) >> 6;
- a tower enters rho if low < v < high (strict), per threshold group;
- rho = (sum * rhoDivLUT(n)) >> 20, with rhoDivLUT(n) = int(2^20 / n), and 2^20 - 1 for n = 1;
- subtracted Et = Et - ((rho * PileUpWeight) >> 11) * granularity, values <= 0 set to 0;
- PileUpWeight = round(w * 2048), InverseWeight = round(64 / w), with w from `simID_weights.txt`.
  The MET noise cuts are 0 in the DB when `PileUpCorrectionMET = 1`, so no extra cut is applied;
- region by integer eta index (< 15 Tile, < 16 HEC overlap, < 32 rest, >= 32 FCAL); the HEC towers of the
  HAD2 region use the HadHec pair.

MET stage:
- tower Et summed per block (module x FPGA 0 or 3), weighted by round(cos(phi) * 512) and round(sin(phi) * 512);
- block component X = sum >> 9, then TOB value floor(X / 200 MeV); Ex = -hemisphere * tobEx * 200 MeV,
  hemisphere = +1 (FPGA 0) and -1 (FPGA 3);
- FCAL (|eta| > 3.2, towers of 0.4 in phi): the angle is the centre of the 0.4 bin,
  `int(iPhi / 4) * pi/8 + pi/16`, not the tower phi.

Geometry: phi rows of 0.1; MET only for FPGA 0 and 3 (the third physical FPGA is the exact complement of
FPGA 0).

## Layout

```
include/JFexPuReplica.h   the replica (header only, namespace jfexpu)
replica/                  closure tests, threshold fit, toy tests (Makefile)
scan/                     rate-matched threshold scan (Makefile, run_scan.sh)
macros/                   ROOT plotting macros (ATLAS style)
docs/                     patches to add branches to jFEXMet
```

### include/JFexPuReplica.h
- `jfexpu::Weights`: reads `simID_weights.txt` (lines `SimID_source weight`).
- `jfexpu::TowerSet`: stores the towers of many events; `metGeV(...)` is the float model of the repo tool,
  `metGeVFw(...)` is the firmware model. `FwMetOpts` selects the MET stage:
  `intTrig` (integer cos/sin and `>> 9`), `tobQuant` (TOB floor, `resMeV`), `fwdAngle` (1 = FCAL bin centre,
  default and validated), `hemiFlip`. The full model is `intTrig = tobQuant = true`, `resMeV = 200`.
- `EtaMode::Fixed` is the correct one for the resim (the `Buggy` mode reproduces an int/float eta bug of the
  float repo tool and is only kept for comparison).
- `blockComponents(...)` returns Ex, Ey per block, to compare with the TOBs.
- `rhoBlocks(...)` returns the integer rho and the number of towers in the window for each block and region.
- `runCounts()` gives the thresholds of the job (EM 20/80, HadLar 20/64, HadHec 16/36, HadTrex 0/3, FCAL 22/80).

### replica/
Build with `make closure_fw closure_tob fit_thresholds_hw` (needs ROOT, `root-config` in the path).
`make check` runs the toy tests without ROOT.

| Program | Purpose |
|---|---|
| `closure_fw` | MET closure vs `jFEX_MET`: no correction, float tool, firmware pile-up, + integer trig, + TOB floor at several resolutions. The last rows are the full model. |
| `closure_tob` | Closure per TOB (needs the `jFEX_tob_*` branches, see `docs/`): per module and FPGA, angle variants, list of non-exact TOBs with the distance of the unquantised value to the 200 MeV boundary. |
| `fit_thresholds_hw` | Coordinate descent on the 8 thresholds (train on even events, validation on odd events), sensitivity table, thresholds for the coolinit. Defaults: `--eta-mode fixed --arith fw --met-stage tob`. Used on a Z sample it is a check of the replica (the minimum must be at the job thresholds), not an optimisation of pile-up. |
| `closure_jfex` | Older closure with the float model, kept for comparison. |
| `crosscheck_jfex` | Replica MET from a text file of towers (no ROOT). |
| `test_fw`, `test_met` | Toy tests of the integer arithmetic and of the MET stage. |

Example:
```
cd replica
make closure_fw closure_tob fit_thresholds_hw
./closure_fw   FILE.root --prefix jTower --weights simID_weights.txt --max-events 2000 [--counts 20,2,4,6,84,6,48,80]   # --counts: thresholds of the job that made the file
./closure_tob  FILE.root --prefix jTower --weights simID_weights.txt --max-events 2000
./fit_thresholds_hw FILE.root --prefix jTower --weights simID_weights.txt --max-events 2000
```

### scan/
Rate-matched optimisation: for each candidate set of thresholds, the MET cut is chosen so that the
ZeroBias rate equals the reference rate, and the figure of merit is the efficiency on Z->mumu in a window of
dimuon pT. The train/validation split is by event parity (two folds by default, both directions), the reported rate is the one on the validation half.
The scan uses the validated firmware model (`ScanSetup::met`).
- `scan_jfex`: the scan (needs ROOT), options `--zb-file`, `--z-file`, `--weights`, `--prefix`, `--ref`,
  `--ref-threshold`, `--coolinit-in`, `--coolinit-out`, `--out-csv`, `--pt-lo`, `--pt-hi`,
  `--zb-pass-branch` (PassZB, a vector<bool>), `--zb-mu-lo/--zb-mu-hi` and `--z-mu-lo/--z-mu-hi` (window on ActualMu, to
  compare the two samples at the same pile-up), `--folds` (2 by default: fit on even and validate on odd events,
  then the reverse; the summary gives the combined gain and flags unstable solutions), `--mu-reweight 1` and `--mu-bin`
  (give ZB and Z the same ActualMu distribution with event weights; rates, efficiencies and errors are weighted and the
  effective statistics are printed), `--fix name=value,...` (freeze thresholds, the others are scanned), `--scan-alpha 1`, `--alpha a0,...,a8` (scan of 9 factors on `PileUpWeight` per group and |eta| region: EM <1.6 / 1.6-2.4 / >=2.4,
  Tile <1.0 / >=1.0, HadLar <2.4 / >=2.4, FCAL <3.8 / >=3.8; effective weight `round(w*2048*alpha)`, firmware arithmetic only, steps of 1/32;
  `--fix` accepts `aEmCentral`, `aEmMid`, `aEmFwd`, `aTileCentral`, `aTileOuter`, `aHadLarMid`, `aHadLarFwd`, `aFcalLow`, `aFcalHigh`; the
  factors are not yet written in the coolinit), `--eval-only 1` (writes a `..._eval` coolinit from the set and prints the number of ZB events above T_ref; no fit: the
  set given by `--start`/`--fix` is evaluated on all events and on each half with the same rate matching; optimistic if
  the set was chosen on the same events), the summary also gives the gain with T_new re-tuned on the validation ZB so that
  both rates are equal, `--mu-diag` (table per slice of mu of the entries read, of the PassZB flag and of
  the kept events), `--max-events`. It writes the best thresholds into a copy of `JfexSystemSettings.coolinit`.
- `run_scan.sh`: builds and runs it. All the settings are read from a text file (`./run_scan.sh scan_config.txt`, one
  `KEY = value` per line, `#` for comments; `--dry-run` as second argument prints the command without running it).
  `scan_config.txt` is an annotated example with every key. The config used is copied to the output directory.
- `scan_jfex --pseudo-zb-pt X` (key `PSEUDO_ZB_PT`): for MC without ZeroBias, the Z events with pT(Z) < X GeV are the pseudo ZB for the
  rate and the others the signal for the efficiency (same file, two reads; no `--zb-file` needed). On MC use `--ref none` and
  `--ref-threshold` = the no-correction MET at the wanted rates (mu 140: 67, 80, 91 GeV for 12 / 4.7 / 2.1 % of the pseudo ZB; mu 200: 78, 95, 107),
  and no mu reweighting. The pseudo ZB underestimates the gain of A by about 0.02 on data (validated with `met_response`), so a new set
  is only worth keeping if it beats A on both folds.
- `eta_study` (needs ROOT; header `include/JFexEtaStudy.h`): per calorimeter group (EM, Tile, HadLar, FCAL) and |eta| bin,
  mean raw, subtracted and corrected energy per tower on the ZeroBias sample and their slopes against ActualMu. The
  ratio b_raw / b_sub estimates the factor on the subtraction (PileUpWeight) that would cancel the growth of the residual
  with pile-up; b_out (after the clipping at zero) is the residual seen by the MET. Build:
  `g++ -O2 -std=c++17 -ffp-contract=off -I../include eta_study.cxx -o eta_study $(root-config --cflags --libs)`.
- `met_response` (needs ROOT): MET response and resolution versus pT(Z) on the Z sample for three algorithms (no
  pile-up correction, reference thresholds of the job, candidate set, default A), with the ZeroBias sample used to
  match the rates (same procedure as the scan, optional mu reweighting). The hadronic recoil projection is
  u_par = Ex cos(phiZ) + Ey sin(phiZ), R = <u_par> / <pT>, resolution = RMS of u_perp, and the scale independent signal to
  noise <u_par> / rms_perp, which decides the turn-on at equal rate. Prints the equal-rate thresholds T_cand / T_ref, i.e.
  the rescaling of the menu thresholds. Needs DiMuonPhi in the tree (jFEXMet_extra_branches.patch). Build:
  `g++ -O2 -std=c++17 -ffp-contract=off -I../include met_response.cxx -o met_response $(root-config --cflags --libs)`
  (or `make met_response`). Example, one command line:
  `./met_response --zb-file l1calo_hist_50k_data_HighPuZB.root --z-file l1calo_hist_50k_data_HighPeakMu.root --weights simID_weights.txt --zb-pass-branch PassZB --mu-lo 50 --mu-hi 165 --mu-reweight 1 --t-ref 30,40,50 --out-csv met_response_A.csv`.
  MC Zmm (no ZeroBias MC): `./met_response --z-file mc_Zmm_mu140.root --weights simID_weights.txt --no-zb 1 --mu-lo 0 --mu-hi 0 --out-csv met_response_mc140.csv`
  gives the response and resolution only (no rate matching, no mu reweighting); `--no-mu 1` if ActualMu is not in the tree.
  The MC event weights (if any) are not applied.
  Pseudo ZeroBias (MC has no ZB): `--pseudo-zb-pt 10 [--rate-frac 0.1192,0.0471,0.0206]` puts the three algorithms at the same
  fraction of the Z events with pT(Z) < 10 GeV (almost only pile-up in the calorimeter) and measures the efficiency in [30,100) GeV
  on the other events. Validate it on data first by running with the real ZB and `--pseudo-zb-pt 10`: the pseudo table gives T_ref
  at the fractions of the real ZB (0.1192, 0.0471, 0.0206 are those of T_ref 30, 40, 50) and the gain A - ref to compare with +0.228 / +0.219 / +0.187.
  Figures of the note: `--out-turnon f.csv` writes the turn-on curves at equal rate (mode zb with the real ZB, mode pseudo with
  the pseudo ZB; algo none, ref, cand; pT(Z) bins of 10 GeV with binomial errors), and the `--out-csv` table now also has the
  [30,100) window line and the mean mu (column meanMu). `macros/plot_note_figures.C` draws from these two files the turn-ons at
  equal rate, the response, S/B and noise versus pT(Z) (`plot_note_figures`), and the noise versus mu of several samples
  (`plot_noise_vs_mu`); see its header for the commands. In mode pseudo, the pT(Z) bins below the pseudo ZB cut are the events that
  define the rate and must be ignored. The macro was only reviewed by reading, ROOT is not available where it was written.
- `scan_demo`: toy-data test of the scan, no ROOT (`make check`).

The scan has not been run on real data yet: it needs a ZeroBias sample at the same pile-up as the Z sample.

### macros/
ROOT macros, run with ACLiC from a directory that contains `AtlasStyle.C`, `AtlasUtils.C`, `AtlasLabels.C`
(the macros that use the replica, `closure_diff.C` and `tail_events.C`, include `JFexPuReplica.h`: copy it next to them or add `gSystem->AddIncludePath("-I../include")` before compiling).

| Macro | Content |
|---|---|
| `closure_diff.C` | Replica vs `jFEX_MET`: scatter, difference vs MET and vs mu, ratio, difference distributions (full, +-3 GeV, +-0.5 GeV), difference vs average. Default `paramSet = "fw"`: full model against pile-up only. |
| `plot_MET_basic.C` | MET vs mu, spread, fraction above a threshold, rate curves, mu vs average mu. |
| `plot_towers.C` | Et/w distributions, rho vs eta, eta-phi maps, sum Et vs mu, tower multiplicity. |
| `plot_rho_vs_mu.C` | Pile-up density rho of the firmware model (`rhoBlocks`) vs ActualMu, per region (EM, HAD1, HAD2, HAD3, FCAL) and per module, number of towers in the window, rho distributions at low and high mu, linear fits, and rho vs mu for several threshold sets (argument `thresholdSets`). |
| `plot_weights.C` | Weights w vs eta, phi, SimID; zero-weight map. |
| `plot_turnon.C` | Turn-on curves from the booked histograms (denominator = dimuon pT). |
| `compare_data_emul.C` | Data towers vs emulated towers, tower by tower. |
| `overlay_samples.C` | Overlay of the key plots for several samples with a ratio panel. |
| `tail_events.C` | Module/FPGA consistency of the stored towers, and analysis of the events where the replica and `jFEX_MET` differ. Uses the full firmware model by default (tail: difference above 0.5 GeV, bulk below 0.1 GeV; `arith = "float"` gives the old model). |

### docs/
- `jFEXMet_extra_branches.patch`: extra tower branches (`jTower_module`, `jTower_fpga`, `jTower_isSat`, global
  eta/phi), `DiMuonPt` and `DiMuonMass`.
- `jFEXMet_tob_branches.txt`: branches per TOB (`jFEX_tob_module`, `_fpga`, `_exMeV`, `_eyMeV`, `_exRaw`,
  `_eyRaw`, `_res`, `_scale`, `_sat`), needed by `closure_tob`.

## Input: the MetTree

Written by `jFEXMet.cxx`. Branches used:
- towers, prefix `jTower` (emulated, all events) or `jTower_data` (hardware, prescaled):
  `<prefix>_et_MeV`, `_eta`, `_phi`, `_calosource`, `_SimID`;
- `jFEX_MET` (sum of the TOBs of `L1_jFexMETRoI`), `ActualMu`, `AverageMu`, `DiMuonPt` (MeV);
- optional: `jTower_module`, `jTower_fpga`, `jFEX_tob_*`, `PassZB`.

`jTower_isCore` is always 1 in the files used so far, so it cannot be used to separate core and halo towers.

## Caveats
- The replica reproduces `jFEX_MET` when the sample was produced with `dojFex = True` (resim) and the thresholds
  of the job. For another configuration, give the thresholds with `--start` (fit) or edit `runCounts()`.
- The ROOT programs were validated by running them on data (closure_fw, closure_tob, fit_thresholds_hw,
  closure_diff); `scan_jfex` and the other macros were only checked by reading and by syntax.
- Units: thresholds are in counts (25 MeV LAr, 500 MeV Tile), as in `JfexSystemSettings.coolinit`.

## Next steps
- Run the scan with a ZeroBias sample (same pile-up as the Z sample), then at mu around 60 and 140.
- Pile-up weights w_i: parametrisation by eta ring, then scan (fixed point: PileUpWeight 16 bits, InverseWeight).
- Cross-check in Athena: resim with the optimised coolinit and comparison with the replica prediction.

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
