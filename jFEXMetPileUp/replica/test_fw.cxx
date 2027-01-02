// Quick sanity test of the firmware like arithmetic with a toy event (no ROOT).
#include <cstdio>
#include "JFexPuReplica.h"
int main() {
  using namespace jfexpu;
  Weights w;
  TowerSet ts;
  // 6 barrel towers around eta 0.05 with weight 1 (missing key gives 0, so write a weights file first)
  FILE* f = std::fopen("toy_weights.txt", "w");
  for (int i = 0; i < 6; ++i) std::fprintf(f, "%d_0 1.0\n", 100000 + i);
  std::fclose(f);
  w.load("toy_weights.txt");
  const int et[6] = {50 * 25, 40 * 25, 60 * 25, 30 * 25, 500 * 25, 0};  // counts * 25 MeV
  for (int i = 0; i < 6; ++i) ts.addTower(et[i], 0.05f, 0.05f + 0.1f * i, BARREL, 100000 + i, w);
  ts.endEvent();
  Params p = runCounts();
  std::vector<double> a = ts.metGeVFw(&p, EtaMode::Fixed);
  std::vector<double> n = ts.metGeVFw(nullptr, EtaMode::Fixed);
  std::printf("no corr %.4f GeV, fw corr %.4f GeV\n", n[0], a[0]);
  // expected rho: towers with 20 < v < 80 : 50,40,60,30 -> sum 180, n=4, rho = 180 * (2^20/4) >> 20 = 45
  return 0;
}
