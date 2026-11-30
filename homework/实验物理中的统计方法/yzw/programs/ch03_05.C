#include "mc_common.h"
void ch03_05() {
  TRandom3 rng(20261125);
  const double tau[3] = {1, .05, 5};
  const double sigma = .5;
  for (int k = 0; k < 3; ++k) {
    TH1D h(TString::Format("decay%d", k),
           TString::Format("tau=%g s; y (s); counts", tau[k]),
           100, -2, 8*tau[k] + 2);
    for (int i = 0; i < 10000; ++i)
      h.Fill(rng.Exp(tau[k]) + rng.Gaus(0, sigma));
    save_hist(h, TString::Format("ch03_05_case%d", k));
  }
}
