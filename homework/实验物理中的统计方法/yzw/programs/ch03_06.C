#include "mc_common.h"
void ch03_06() {
  TRandom3 rng(20261126);
  const double pi = std::acos(-1.0);
  TH1D h("cauchy", "Cauchy; x; counts", 100, -10, 10);
  TH1D hm("mean", "Mean of ten; mean; counts", 100, -10, 10);
  for (int rep = 0; rep < 10000; ++rep) {
    h.Fill(std::tan(pi*(rng.Rndm()-.5)));
    double sum = 0;
    for (int j = 0; j < 10; ++j)
      sum += std::tan(pi*(rng.Rndm()-.5));
    hm.Fill(sum/10);
  }
  save_hist(h, "ch03_06_cauchy");
  save_hist(hm, "ch03_06_means");
  std::cout << "Events outside plotting range are retained"
            << " in underflow/overflow bins.\n";
}
