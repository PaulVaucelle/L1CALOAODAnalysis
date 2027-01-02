// firmware MET stage: no correction, compare options on a toy event (no ROOT)
#include <cstdio>
#include "JFexPuReplica.h"
int main() {
  using namespace jfexpu;
  Weights w;
  TowerSet ts;
  FILE* f = std::fopen("toy_w.txt", "w");
  for (int i = 0; i < 64; ++i) std::fprintf(f, "%d_0 1.0\n", 100000 + i);
  std::fclose(f);
  w.load("toy_w.txt");
  for (int i = 0; i < 64; ++i) ts.addTower((30 + 7 * i % 90) * 25, 0.05f, -3.1f + 0.1f * i, BARREL, 100000 + i, w);
  ts.endEvent();
  FwMetOpts plain, trig, quant;
  trig.intTrig = true;
  quant.intTrig = true;
  quant.tobQuant = true;
  std::printf("plain %.5f  intTrig %.5f  tobQuant %.5f GeV\n", ts.metGeVFw(nullptr, EtaMode::Fixed, RegionMode::Float, -1, plain)[0],
              ts.metGeVFw(nullptr, EtaMode::Fixed, RegionMode::Float, -1, trig)[0],
              ts.metGeVFw(nullptr, EtaMode::Fixed, RegionMode::Float, -1, quant)[0]);
  return 0;
}
