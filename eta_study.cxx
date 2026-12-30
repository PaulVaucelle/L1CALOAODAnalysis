// eta_study.cxx
//
// Pile-up correction per calorimeter group and |eta| bin on the ZeroBias sample: mean raw energy, mean
// subtracted energy and mean corrected energy per tower, and their slope against ActualMu.
// See JFexEtaStudy.h for the definitions. Needs ROOT.
//
// Build (from the scan directory):
//   g++ -O2 -std=c++17 -ffp-contract=off -I../include eta_study.cxx -o eta_study $(root-config --cflags --libs)
// Example (the candidate A thresholds are the default):
//   ./eta_study --zb-file l1calo_hist_50k_data_HighPuZB.root --weights simID_weights.txt --pass-branch PassZB
//               --mu-lo 50 --mu-hi 165 --out-csv eta_study_A.csv   (one command line)
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "TChain.h"
#include "TTreeReader.h"
#include "TTreeReaderArray.h"
#include "TTreeReaderValue.h"

#include "JFexEtaStudy.h"

static std::vector<std::string> splitStr(const std::string& s, char sep) {
  std::vector<std::string> out;
  std::stringstream ss(s);
  std::string item;
  while (std::getline(ss, item, sep))
    if (!item.empty()) out.push_back(item);
  return out;
}

int main(int argc, char** argv) {
  std::string zbFile, tree = "MetTree", prefix = "jTower", weightsPath, passBranch, outCsv;
  std::string counts = "20,2,4,6,84,6,48,80";  // candidate A
  double muLo = 50.0, muHi = 165.0, etaBin = 0.2, mu0 = 138.0;
  long maxEvents = 0;
  for (int i = 1; i + 1 < argc; i += 2) {
    const std::string k = argv[i], v = argv[i + 1];
    if (k == "--zb-file") zbFile = v;
    else if (k == "--tree") tree = v;
    else if (k == "--prefix") prefix = v;
    else if (k == "--weights") weightsPath = v;
    else if (k == "--pass-branch") passBranch = v;
    else if (k == "--counts") counts = v;
    else if (k == "--mu-lo") muLo = std::atof(v.c_str());
    else if (k == "--mu-hi") muHi = std::atof(v.c_str());
    else if (k == "--eta-bin") etaBin = std::atof(v.c_str());
    else if (k == "--mu0") mu0 = std::atof(v.c_str());
    else if (k == "--max-events") maxEvents = std::atol(v.c_str());
    else if (k == "--out-csv") outCsv = v;
    else {
      std::cerr << "unknown option " << k << "\n";
      return 1;
    }
  }
  if (zbFile.empty() || weightsPath.empty()) {
    std::cerr << "usage: eta_study --zb-file F --weights W [--pass-branch PassZB] [--mu-lo 50 --mu-hi 165] [--counts 8 values] [--eta-bin 0.2] [--mu0 138] [--max-events N] [--out-csv f.csv]\n";
    return 1;
  }
  const auto cv = splitStr(counts, ',');
  if (cv.size() != 8) {
    std::cerr << "--counts needs 8 integers: lowEm,lowTrex,lowHadLar,lowFcal,highEm,highTrex,highHadLar,highFcal\n";
    return 1;
  }
  jfexpu::Params p = jfexpu::runCounts();  // keeps the HadHec pair 16/36
  for (int g = 0; g < 4; ++g) {
    p.low[g] = std::atoi(cv[g].c_str());
    p.high[g] = std::atoi(cv[4 + g].c_str());
  }
  jfexpu::Weights weights;
  if (!weights.load(weightsPath)) {
    std::cerr << "cannot read weights " << weightsPath << "\n";
    return 1;
  }

  TChain chain(tree.c_str());
  for (const auto& f : splitStr(zbFile, ',')) chain.Add(f.c_str());
  if (chain.GetEntries() <= 0) {
    std::cerr << "no entry in " << zbFile << "\n";
    return 1;
  }
  TTreeReader reader(&chain);
  TTreeReaderArray<float> etMeV(reader, (prefix + "_et_MeV").c_str());
  TTreeReaderArray<float> eta(reader, (prefix + "_eta").c_str());
  TTreeReaderArray<float> phi(reader, (prefix + "_phi").c_str());
  TTreeReaderArray<int> src(reader, (prefix + "_calosource").c_str());
  TTreeReaderArray<int> simId(reader, (prefix + "_SimID").c_str());
  TTreeReaderArray<float> mu(reader, "ActualMu");
  TTreeReaderValue<std::vector<bool>>* pass = nullptr;
  if (!passBranch.empty()) pass = new TTreeReaderValue<std::vector<bool>>(reader, passBranch.c_str());
  if (maxEvents > 0) reader.SetEntriesRange(0, maxEvents);

  jfexpu::EtaStudy study(etaBin);
  long nRead = 0, nKept = 0;
  while (reader.Next()) {
    ++nRead;
    if (etMeV.GetSize() == 0 || mu.GetSize() == 0) continue;
    if (pass && ((**pass).empty() || !(**pass)[0])) continue;
    const double m = mu[0];
    if (m < muLo || m >= muHi) continue;
    jfexpu::TowerSet ts;  // one event at a time: nothing is kept in memory
    for (std::size_t k = 0; k < etMeV.GetSize(); ++k)
      ts.addTower(static_cast<int>(etMeV[k]), eta[k], phi[k], src[k], simId[k], weights);
    ts.endEvent();
    study.addEvent(ts, 0, p, m);
    ++nKept;
  }
  delete pass;
  std::printf("read %ld entries, used %ld events with ActualMu in [%.0f, %.0f)\n", nRead, nKept, muLo, muHi);
  std::printf("thresholds (counts): low %d %d %d %d, high %d %d %d %d, HadHec %d/%d\n", p.low[0], p.low[1], p.low[2], p.low[3],
              p.high[0], p.high[1], p.high[2], p.high[3], p.hecLow, p.hecHigh);
  std::FILE* csv = outCsv.empty() ? nullptr : std::fopen(outCsv.c_str(), "w");
  study.print(mu0, csv);
  if (csv) std::fclose(csv);
  return 0;
}