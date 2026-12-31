// JFexEtaStudy.h
//
// Study of the pile-up correction per calorimeter group and |eta| bin (no ROOT, no Athena).
// For every tower of an event, with the firmware model of JFexPuReplica.h:
//   raw  = Et of the tower (MeV)
//   sub  = energy subtracted, ((rho * PileUpWeight) >> 11) * granularity (MeV)
//   out  = max(0, raw - sub), the value that enters the MET sum
// The per event mean of each quantity over the towers of a cell (group, |eta| bin) is fitted
// linearly against ActualMu. The slopes are in MeV per tower per unit of mu.
//   b_raw : growth of the raw energy with pile-up
//   b_sub : growth of the subtracted energy
//   b_out : residual growth after the correction and the clipping at zero (what the MET sees)
//   alpha = b_raw / b_sub : factor on the subtraction (PileUpWeight) that would cancel the growth of the
//           unclipped residual (raw - sub); alpha > 1 means the cell is under-subtracted.
// The residual of the hard scatter does not depend on mu, so b_out should be compatible with 0.
#pragma once

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "JFexPuReplica.h"

namespace jfexpu {

struct LinFit {
  double n = 0, sx = 0, sy = 0, sxx = 0, sxy = 0, syy = 0;
  void add(double x, double y) {
    n += 1;
    sx += x;
    sy += y;
    sxx += x * x;
    sxy += x * y;
    syy += y * y;
  }
  bool ok() const { return n > 3 && (n * sxx - sx * sx) > 0; }
  double slope() const { return ok() ? (n * sxy - sx * sy) / (n * sxx - sx * sx) : 0.0; }
  double slopeErr() const {
    if (!ok()) return 0.0;
    const double sxxc = sxx - sx * sx / n;
    const double sxyc = sxy - sx * sy / n;
    const double syyc = syy - sy * sy / n;
    const double ssr = std::max(0.0, syyc - sxyc * sxyc / sxxc);
    return std::sqrt(ssr / std::max(1.0, n - 2.0) / sxxc);
  }
  double mean() const { return n > 0 ? sy / n : 0.0; }
  double meanX() const { return n > 0 ? sx / n : 0.0; }
  double valueAt(double x0) const { return mean() + slope() * (x0 - meanX()); }
};

struct EtaCell {
  LinFit raw, sub, out;
  double towersPerEvent = 0.0;
};

class EtaStudy {
 public:
  explicit EtaStudy(double etaBin = 0.2, double etaMax = 5.0) : m_bin(etaBin), m_nBins(static_cast<int>(std::ceil(etaMax / etaBin))) {
    m_cells.resize(4 * m_nBins);
  }

  int nBins() const { return m_nBins; }
  double etaBin() const { return m_bin; }
  const EtaCell& cell(int group, int bin) const { return m_cells[group * m_nBins + bin]; }

  // adds one event (index ev of ts) at pile-up mu
  void addEvent(const TowerSet& ts, std::size_t ev, const Params& p, double mu, EtaMode mode = EtaMode::Fixed) {
    long long rho[kBlocks * kRegions], n[kBlocks * kRegions];
    ts.rhoBlocks(ev, &p, mode, RegionMode::Float, rho, n);
    std::vector<double> sr(4 * m_nBins, 0.0), ss(4 * m_nBins, 0.0), so(4 * m_nBins, 0.0), nt(4 * m_nBins, 0.0);
    for (std::size_t k = ts.evBegin(ev); k < ts.evEnd(ev); ++k) {
      const Tower& t = ts.tower(k);
      if (!t.counted) continue;
      int bin = static_cast<int>(std::fabs(static_cast<double>(t.etaF)) / m_bin);
      if (bin >= m_nBins) bin = m_nBins - 1;
      const int idx = t.group * m_nBins + bin;
      const int blk = 2 * t.module + t.half;
      long long sub = ((rho[blk * kRegions + t.region] * effArea(t, p)) / (1LL << 11)) * t.gran;
      long long out = static_cast<long long>(t.etMeV) - sub;
      if (out <= 0) out = 0;
      sr[idx] += t.etMeV;
      ss[idx] += static_cast<double>(sub);
      so[idx] += static_cast<double>(out);
      nt[idx] += 1.0;
    }
    for (int i = 0; i < 4 * m_nBins; ++i) {
      if (nt[i] <= 0.0) continue;
      EtaCell& c = m_cells[i];
      c.raw.add(mu, sr[i] / nt[i]);
      c.sub.add(mu, ss[i] / nt[i]);
      c.out.add(mu, so[i] / nt[i]);
      c.towersPerEvent = nt[i];
    }
  }

  static const char* groupName(int g) {
    static const char* names[4] = {"EM", "Tile", "HadLar", "FCAL"};
    return names[g];
  }

  // table on stdout; csv optional
  void print(double mu0, std::FILE* csv = nullptr) const {
    std::printf("\n  per group and |eta| bin (%.2f wide), slopes in MeV per tower per unit of mu, values at mu = %.0f\n", m_bin, mu0);
    std::printf("  group   |eta|        towers  <raw>   <sub>   <out>   b_raw           b_sub           b_out            alpha=b_raw/b_sub  b_out/b_raw\n");
    if (csv) std::fprintf(csv, "group,eta_lo,eta_hi,towers,raw_at_mu0,sub_at_mu0,out_at_mu0,b_raw,err_b_raw,b_sub,err_b_sub,b_out,err_b_out,alpha,err_alpha\n");
    for (int g = 0; g < 4; ++g) {
      for (int b = 0; b < m_nBins; ++b) {
        const EtaCell& c = cell(g, b);
        if (!c.raw.ok()) continue;
        const double br = c.raw.slope(), er = c.raw.slopeErr();
        const double bs = c.sub.slope(), es = c.sub.slopeErr();
        const double bo = c.out.slope(), eo = c.out.slopeErr();
        double alpha = 0.0, ealpha = 0.0;
        if (std::fabs(bs) > 1e-12 && er >= 0) {
          alpha = br / bs;
          // the raw and the subtracted slopes are strongly correlated, this error is conservative
          ealpha = std::fabs(alpha) * std::sqrt((er / (std::fabs(br) + 1e-12)) * (er / (std::fabs(br) + 1e-12)) +
                                                (es / (std::fabs(bs) + 1e-12)) * (es / (std::fabs(bs) + 1e-12)));
        }
        std::printf("  %-7s %.1f-%.1f  %5.0f  %7.1f %7.1f %7.1f  %7.3f+-%6.3f  %7.3f+-%6.3f  %7.3f+-%6.3f   %7.2f+-%5.2f   %6.2f\n",
                    groupName(g), b * m_bin, (b + 1) * m_bin, c.towersPerEvent, c.raw.valueAt(mu0), c.sub.valueAt(mu0),
                    c.out.valueAt(mu0), br, er, bs, es, bo, eo, alpha, ealpha, std::fabs(br) > 1e-12 ? bo / br : 0.0);
        if (csv)
          std::fprintf(csv, "%s,%.2f,%.2f,%.0f,%.3f,%.3f,%.3f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.4f,%.4f\n", groupName(g), b * m_bin,
                       (b + 1) * m_bin, c.towersPerEvent, c.raw.valueAt(mu0), c.sub.valueAt(mu0), c.out.valueAt(mu0), br, er, bs,
                       es, bo, eo, alpha, ealpha);
      }
    }
  }

 private:
  double m_bin;
  int m_nBins;
  std::vector<EtaCell> m_cells;
};

}  // namespace jfexpu