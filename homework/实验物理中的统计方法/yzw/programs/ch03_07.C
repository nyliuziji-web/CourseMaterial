#include "mc_common.h"
void ch03_07() {
  TRandom3 rng(20261127);
  for (int config = 0; config < 3; ++config) {
    int stages = config == 2 ? 12 : 6;
    int M = config == 2 ? 10000 : 1000;
    double first = config == 0 ? 3 : 6;
    TH1D h(TString::Format("pmt%d", config),
           "PMT; output electrons; events", 50, 0,
           config == 2 ? 5.e6 : 5000);
    double sum = 0, sum2 = 0;
    for (int m = 0; m < M; ++m) {
      double z = pmt(rng, stages, first);
      h.Fill(z); sum += z; sum2 += z*z;
    }
    double mean = sum/M, variance = (sum2-M*mean*mean)/(M-1);
    std::cout << stages << " " << first << " mean=" << mean
              << " variance=" << variance
              << " relative_sd=" << std::sqrt(variance)/mean << '\n';
    save_hist(h, TString::Format("ch03_07_case%d", config));
  }
  const int librarySize = 100000;
  std::vector<double> front(librarySize), back(librarySize);
  TH1D hf("front", "First six stages; electrons; events", 50, 0, 5000);
  TH1D hb("back", "Last six stages; electrons; events", 50, 0, 5000);
  for (int i = 0; i < librarySize; ++i) {
    front[i] = pmt(rng, 6, 6);
    back[i] = pmt(rng, 6, 3);
    hf.Fill(front[i]); hb.Fill(back[i]);
  }
  TH1D joined("joined", "Empirical blocks; output electrons; events", 50, 0, 5.e6);
  double sum = 0, sum2 = 0;
  for (int rep = 0; rep < 10000; ++rep) {
    int k = int(front[int(librarySize*rng.Rndm())]);
    double output = 0;
    for (int j = 0; j < k; ++j)
      output += back[int(librarySize*rng.Rndm())];
    joined.Fill(output); sum += output; sum2 += output*output;
  }
  double mean = sum/10000;
  double variance = (sum2-10000*mean*mean)/9999;
  std::cout << "Empirical blocks: mean=" << mean
            << " variance=" << variance
            << " relative_sd=" << std::sqrt(variance)/mean << '\n';
  save_hist(hf, "ch03_07_front_library");
  save_hist(hb, "ch03_07_back_library");
  save_hist(joined, "ch03_07_empirical");
}
