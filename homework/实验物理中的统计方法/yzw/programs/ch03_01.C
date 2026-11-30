#include "mc_common.h"
void ch03_01() {
  TRandom3 rng(20261122);
  TH1D h("uniform", "Uniform; x; counts", 100, 0, 1);
  for (int i = 0; i < 10000; ++i) h.Fill(rng.Rndm());
  save_hist(h, "ch03_01");
}
