#include "mc_common.h"
void ch03_04() {
  TRandom3 rng(20261124);
  for (int n = 1; n <= 20; ++n) {
    TH1D h(TString::Format("clt%d", n),
           TString::Format("n=%d; z; counts", n), 100, -8, 8);
    for (int rep = 0; rep < 10000; ++rep) {
      double sum = 0;
      for (int i = 0; i < n; ++i) sum += rng.Rndm();
      h.Fill((sum - n/2.0)/std::sqrt(n/12.0));
    }
    save_hist(h, TString::Format("ch03_04_n%02d", n));
  }
}
