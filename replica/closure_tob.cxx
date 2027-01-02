// Compare the replica with each MET TOB of jFEX_MET (needs the branches jFEX_tob_* of jFEXMet_tob_branches.txt).
// usage: closure_tob FILE.root --weights W [--tree MetTree] [--prefix jTower] [--max-events 2000]
// Per (module, fpga): difference replica - TOB of Ex and Ey in MeV, with the sign convention of jFexMETRoI::Ex()
// and with the opposite sign, to let the data decide.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include "TFile.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderArray.h"

#include "JFexPuReplica.h"

namespace {
struct Acc {
  std::vector<double> d, dNeg;
  std::size_t nExact = 0;
};
double quant(std::vector<double> v, double q) {
  if (v.empty()) return 0.;
  std::sort(v.begin(), v.end());
  return v[static_cast<std::size_t>(q * (v.size() - 1))];
}
void print(const char* name, const Acc& a) {
  const double s68 = 0.5 * (quant(a.d, 0.84) - quant(a.d, 0.16));
  const double s68n = 0.5 * (quant(a.dNeg, 0.84) - quant(a.dNeg, 0.16));
  std::printf("%-22s n=%5zu  median=%+8.1f  sigma68=%8.1f  exact(|d|<1MeV)=%.3f   | opposite sign: median=%+9.1f sigma68=%9.1f\n",
              name, a.d.size(), quant(a.d, 0.5), s68, a.d.empty() ? 0. : double(a.nExact) / a.d.size(),
              quant(a.dNeg, 0.5), s68n);
}
}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) {
    std::cerr << "usage: closure_tob FILE.root --weights W [--tree T] [--prefix P] [--max-events N]\n";
    return 1;
  }
  const std::string file = argv[1];
  std::string treeName = "MetTree", prefix = "jTower", weightsPath;
  long maxEvents = 2000;
  for (int i = 2; i + 1 < argc; i += 2) {
    const std::string key = argv[i], val = argv[i + 1];
    if (key == "--tree") treeName = val;
    else if (key == "--prefix") prefix = val;
    else if (key == "--weights") weightsPath = val;
    else if (key == "--max-events") maxEvents = std::atol(val.c_str());
    else { std::cerr << "unknown option " << key << "\n"; return 1; }
  }
  jfexpu::Weights weights;
  if (weightsPath.empty() || !weights.load(weightsPath)) { std::cerr << "need readable --weights\n"; return 1; }
  TFile* f = TFile::Open(file.c_str());
  if (!f || f->IsZombie()) { std::cerr << "cannot open " << file << "\n"; return 1; }
  TTree* tree = dynamic_cast<TTree*>(f->Get(treeName.c_str()));
  if (!tree) { std::cerr << "no tree\n"; return 1; }

  TTreeReader reader(tree);
  TTreeReaderArray<float> etMeV(reader, (prefix + "_et_MeV").c_str());
  TTreeReaderArray<float> eta(reader, (prefix + "_eta").c_str());
  TTreeReaderArray<float> phi(reader, (prefix + "_phi").c_str());
  TTreeReaderArray<int> src(reader, (prefix + "_calosource").c_str());
  TTreeReaderArray<int> simId(reader, (prefix + "_SimID").c_str());
  TTreeReaderArray<int> tobMod(reader, "jFEX_tob_module");
  TTreeReaderArray<int> tobFpga(reader, "jFEX_tob_fpga");
  TTreeReaderArray<int> tobEx(reader, "jFEX_tob_exMeV");
  TTreeReaderArray<int> tobEy(reader, "jFEX_tob_eyMeV");
  if (maxEvents > 0) reader.SetEntriesRange(0, maxEvents);

  jfexpu::TowerSet ts;
  struct Tob { int mod, fpga, ex, ey; };
  std::vector<std::vector<Tob>> tobs;
  std::map<std::size_t, std::size_t> nTobHist;
  while (reader.Next()) {
    if (etMeV.GetSize() == 0) continue;
    for (std::size_t k = 0; k < etMeV.GetSize(); ++k)
      ts.addTower(static_cast<int>(etMeV[k]), eta[k], phi[k], src[k], simId[k], weights);
    ts.endEvent();
    std::vector<Tob> v;
    for (std::size_t k = 0; k < tobMod.GetSize(); ++k) v.push_back({tobMod[k], tobFpga[k], tobEx[k], tobEy[k]});
    ++nTobHist[v.size()];
    tobs.push_back(v);
  }
  std::printf("events %zu\nTOBs per event (count: events):", ts.nEvents());
  for (auto& kv : nTobHist) std::printf("  %zu: %zu", kv.first, kv.second);
  std::printf("\n");
  std::map<std::pair<int, int>, int> seen;
  for (auto& v : tobs) for (auto& t : v) ++seen[{t.mod, t.fpga}];
  std::printf("(module, fpga) combinations seen in the TOBs:");
  for (auto& kv : seen) std::printf("  (%d,%d): %d", kv.first.first, kv.first.second, kv.second);
  std::printf("\n\n");

  const jfexpu::Params p = jfexpu::runCounts();
  const char* variantName[4] = {"tower phi", "centre of 0.4 bin for |eta|>3.2", "plus centre of 0.2 bin for 2.4<|eta|<=3.2", "variant 1 in double precision"};
  for (int variant = 0; variant < 4; ++variant) {
    jfexpu::FwMetOpts o;
    o.intTrig = true;
    o.tobQuant = true;
    o.resMeV = 200;
    o.fwdAngle = variant;
    std::map<int, Acc> accMod;  // per module, Ex and Ey together
    std::vector<double> fwdAbs;
    for (std::size_t ev = 0; ev < ts.nEvents(); ++ev) {
      double comp[2 * jfexpu::kBlocks];
      ts.blockComponents(ev, &p, jfexpu::EtaMode::Fixed, jfexpu::RegionMode::Float, o, comp);
      for (const Tob& t : tobs[ev]) {
        if (t.mod < 0 || t.mod >= 6) continue;
        const int blk = 2 * t.mod + (t.fpga == 0 ? 0 : 1);
        const double d[2] = {comp[2 * blk] - t.ex, comp[2 * blk + 1] - t.ey};
        for (int c = 0; c < 2; ++c) {
          Acc& a = accMod[t.mod];
          a.d.push_back(d[c]);
          if (std::fabs(d[c]) < 1.) ++a.nExact;
          if (t.mod == 0 || t.mod == 5) if (std::fabs(d[c]) >= 1.) fwdAbs.push_back(std::fabs(d[c]));
        }
      }
    }
    if (variant == 1) {
      // For each non exact component: distance (MeV) of the UNQUANTISED replica value to the nearest
      // 200 MeV boundary. If all are small (< few MeV) the mismatch is a sub-LSB tower level difference.
      jfexpu::FwMetOpts oraw = o;
      oraw.tobQuant = false;
      std::vector<double> distNon, distAll;
      std::printf("non exact components with variant 1 (event, module, fpga, comp, replica, TOB, raw replica before floor, distance to 200 MeV boundary, MeV)\n");
      int shown = 0;
      for (std::size_t ev = 0; ev < ts.nEvents(); ++ev) {
        double comp[2 * jfexpu::kBlocks], raw[2 * jfexpu::kBlocks];
        ts.blockComponents(ev, &p, jfexpu::EtaMode::Fixed, jfexpu::RegionMode::Float, o, comp);
        ts.blockComponents(ev, &p, jfexpu::EtaMode::Fixed, jfexpu::RegionMode::Float, oraw, raw);
        for (const Tob& t : tobs[ev]) {
          if (t.mod != 0 && t.mod != 5) continue;
          const int blk = 2 * t.mod + (t.fpga == 0 ? 0 : 1);
          const double hs = (blk % 2 == 0) ? 1.0 : -1.0;
          const int tv[2] = {t.ex, t.ey};
          for (int c = 0; c < 2; ++c) {
            const double internal = -hs * raw[2 * blk + c];  // value that is floored
            double m = internal - 200.0 * std::floor(internal / 200.0);
            const double dist = std::min(m, 200.0 - m);
            distAll.push_back(dist);
            if (std::fabs(comp[2 * blk + c] - tv[c]) >= 1.) {
              distNon.push_back(dist);
              if (shown++ < 40)
                std::printf("  %5zu  %d %d  %s  %9.0f %9d  raw=%11.1f  dist=%6.1f\n", ev, t.mod, t.fpga, c == 0 ? "Ex" : "Ey", comp[2 * blk + c], tv[c], raw[2 * blk + c], dist);
            }
          }
        }
      }
      std::printf("  distance to boundary, non exact: n=%zu 50%%=%.1f 90%%=%.1f max=%.1f MeV\n", distNon.size(), quant(distNon, 0.5), quant(distNon, 0.9), quant(distNon, 1.0));
      std::printf("  distance to boundary, all forward components: n=%zu 50%%=%.1f (expected ~50 if uniform)\n", distAll.size(), quant(distAll, 0.5));
    }
    std::printf("variant %d: angle = %s\n", variant, variantName[variant]);
    for (auto& kv : accMod) {
      char name[48];
      std::snprintf(name, sizeof(name), "  module %d (Ex+Ey)", kv.first);
      std::printf("%-22s n=%5zu  exact=%.4f  mean|d|=%8.1f MeV\n", name, kv.second.d.size(),
                  double(kv.second.nExact) / kv.second.d.size(), [&]{ double s = 0; for (double x : kv.second.d) s += std::fabs(x); return s / kv.second.d.size(); }());
    }
    std::printf("  forward non exact components: n=%zu  quantiles |d| (MeV) 50%%=%.0f 90%%=%.0f 99%%=%.0f max=%.0f\n", fwdAbs.size(),
                quant(fwdAbs, 0.5), quant(fwdAbs, 0.9), quant(fwdAbs, 0.99), quant(fwdAbs, 1.0));
  }
  return 0;
}
