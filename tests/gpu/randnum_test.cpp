// Check that RandNumHD (include/RandNumHD.h), the host-device random number
// generator of FLEKS, draws exactly the same numbers as RandNum
// (share/Library/src/RandNum.h), the generator FLEKS used before the GPU port.
// The particle initial conditions and sources depend on it bit for bit.
//
// Build and run from the FLEKS root (the AMReX headers only provide the
// AMREX_GPU_HOST_DEVICE qualifier):
//   g++ -std=c++17 -Iinclude -Ishare/Library/src -Iutil/AMREX/InstallDir/include
//       tests/gpu/randnum_test.cpp -o /tmp/randnum_test && /tmp/randnum_test

#include <cstdio>
#include <cstring>

#include "RandNum.h"
#include "RandNumHD.h"

int main() {
  // Seeds of the form used by Particles::calc_random_seed, including large
  // values that overflow 32 bits, plus small and special ones.
  const long seeds[] = { 0,          1,           2,          7,
                         123459876,  2147483647L, 2147483648L, 4294967296L,
                         -5,         987654321012L, 3 * 7 * 64 * 1234567L,
                         (5 + 3) * 7 * 787L * 1000003L };
  long nDraw = 0;
  for (long seed : seeds) {
    RandNum ref;
    RandNumHD hd;
    ref.set_seed(seed);
    hd.set_seed(seed);
    for (int i = 0; i < 100000; ++i) {
      const double a = ref();
      const double b = hd();
      if (std::memcmp(&a, &b, sizeof(double)) != 0) {
        std::printf("FAILED: seed %ld draw %d: %.17g != %.17g\n", seed, i, a,
                    b);
        return 1;
      }
      ++nDraw;
    }
  }
  std::printf("PASSED: %ld draws are bitwise identical\n", nDraw);

  // Check RandNumHD::mix_seed avoids 1024-cycle power-of-two wraparound on
  // Mars-scale L4 grids and always produces positive non-MASK 31-bit seeds.
  constexpr long kIM = 2147483647L;
  constexpr long kMASK = 123459876L;
  const int testCycles[] = { 0, 512, 1024, 1536, 2048, 4096 };
  const int nCycles = sizeof(testCycles) / sizeof(testCycles[0]);
  long mixed[nCycles];
  for (int i = 0; i < nCycles; ++i) {
    mixed[i] = RandNumHD::mix_seed(/*speciesID=*/1, /*iLev=*/4, testCycles[i],
                                   /*ci=*/100, /*cj=*/200, /*ck=*/50,
                                   /*tag=*/313L * 313L * 313L);
    if (mixed[i] <= 0 || mixed[i] >= kIM || mixed[i] == kMASK) {
      std::printf("FAILED: out-of-range mixed seed %ld at cycle %d\n", mixed[i],
                  testCycles[i]);
      return 1;
    }
    for (int j = 0; j < i; ++j) {
      if (mixed[i] == mixed[j]) {
        std::printf("FAILED: seed collision between cycles %d and %d: %ld\n",
                    testCycles[j], testCycles[i], mixed[i]);
        return 1;
      }
    }
    RandNum ref;
    RandNumHD hd;
    ref.set_seed(mixed[i]);
    hd.set_seed(mixed[i]);
    for (int k = 0; k < 1000; ++k) {
      const double a = ref();
      const double b = hd();
      if (std::memcmp(&a, &b, sizeof(double)) != 0) {
        std::printf("FAILED: mixed seed %ld draw %d: %.17g != %.17g\n",
                    mixed[i], k, a, b);
        return 1;
      }
    }
  }
  std::printf("PASSED: %d L4 mixed seeds are unique, valid, and identical\n",
              nCycles);

  // Also check species-independent position seed path (speciesID = -3).
  for (int i = 0; i < nCycles; ++i) {
    const long posSeed = RandNumHD::mix_seed(
        /*speciesID=*/-3, /*iLev=*/4, testCycles[i], /*ci=*/100, /*cj=*/200,
        /*ck=*/50, /*tag=*/313L * 313L * 313L);
    if (posSeed <= 0 || posSeed >= kIM || posSeed == kMASK) {
      std::printf("FAILED: out-of-range position seed %ld at cycle %d\n",
                  posSeed, testCycles[i]);
      return 1;
    }
    RandNum ref;
    RandNumHD hd;
    ref.set_seed(posSeed);
    hd.set_seed(posSeed);
    for (int k = 0; k < 1000; ++k) {
      const double a = ref();
      const double b = hd();
      if (std::memcmp(&a, &b, sizeof(double)) != 0) {
        std::printf("FAILED: position seed %ld draw %d: %.17g != %.17g\n",
                    posSeed, k, a, b);
        return 1;
      }
    }
  }
  std::printf("PASSED: %d L4 species-independent position seeds verified\n",
              nCycles);
  return 0;
}
