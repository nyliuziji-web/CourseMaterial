#ifndef COURSE_MC_COMMON_H
#define COURSE_MC_COMMON_H
#include <TRandom3.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TSystem.h>
#include <TString.h>
#include <cmath>
#include <iostream>
#include <vector>
#include <numeric>
#include <fstream>
#include <iomanip>
#include <stdexcept>
// Export every displayed bin; plotting is delegated to the root Python preamble.
inline void save_hist(TH1 &h, const char *name) {
  gSystem->mkdir("mc_output", true);
  const TString path = TString::Format("mc_output/%s.csv", name);
  std::ofstream out(path.Data());
  if (!out) throw std::runtime_error("Cannot write histogram CSV");
  out << "# dimension: " << h.GetDimension() << '\n'
      << "# title: " << h.GetTitle() << '\n'
      << "# xlabel: " << h.GetXaxis()->GetTitle() << '\n'
      << "# ylabel: " << h.GetYaxis()->GetTitle() << '\n'
      << "xlow,xhigh,ylow,yhigh,count\n" << std::setprecision(17);
  const int ny = h.GetDimension() == 2 ? h.GetNbinsY() : 1;
  for (int ix = 1; ix <= h.GetNbinsX(); ++ix) {
    for (int iy = 1; iy <= ny; ++iy) {
      const int bin = h.GetDimension() == 2 ? h.GetBin(ix, iy) : ix;
      out << h.GetXaxis()->GetBinLowEdge(ix) << ','
          << h.GetXaxis()->GetBinUpEdge(ix) << ','
          << (h.GetDimension() == 2 ? h.GetYaxis()->GetBinLowEdge(iy) : 0) << ','
          << (h.GetDimension() == 2 ? h.GetYaxis()->GetBinUpEdge(iy) : 1) << ','
          << h.GetBinContent(bin) << '\n';
    }
  }
  std::cout << "Saved " << path << "; render with render_root_histograms.py.\n";
}
inline double pmt(TRandom3 &rng, int stages, double first) {
  double z = 1;
  for (int i = 0; i < stages && z > 0; ++i)
    z = rng.PoissonD((i == 0 ? first : 3.0) * z);
  return z;
}
#endif
