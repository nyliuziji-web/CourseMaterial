#include "mc_common.h"
void ch03_03() {
  TRandom3 rng(20261123);
  TH1D inv("inv", "Inverse transform; x; counts", 50, 0, 1);
  TH1D rej("rej", "Rejection; x; counts", 50, 0, 1);
  for (int i = 0; i < 10000; ++i) {
    inv.Fill(std::sqrt(rng.Rndm()));
    double x;
    do { x = rng.Rndm(); } while (rng.Rndm() >= x);
    rej.Fill(x);
  }
  save_hist(inv, "ch03_03_inverse");
  save_hist(rej, "ch03_03_rejection");
}
