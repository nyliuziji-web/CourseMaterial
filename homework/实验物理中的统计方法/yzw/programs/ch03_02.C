#include "mc_common.h"
void ch03_02() {
  TH1D h("count", "Third bin; n_{3}; experiments", 101, -.5, 100.5);
  TH2D h2("pairs", "Bin counts; n_{1}; n_{2}",
          41, -.5, 40.5, 41, -.5, 40.5);
  for (int rep = 0; rep < 100; ++rep) {
    TRandom3 rng(20261122 + rep);
    int counts[5] = {0, 0, 0, 0, 0};
    for (int i = 0; i < 100; ++i) ++counts[int(5*rng.Rndm())];
    h.Fill(counts[2]);
    h2.Fill(counts[0], counts[1]);
  }
  save_hist(h, "ch03_02_counts");
  save_hist(h2, "ch03_02_pairs");
}
