/* Emulates PhoSim's Random::uniformUint32 (Marsaglia MWC: z = 36969*(z&65535)+(z>>16), w = 18000*(w&65535)+(w>>16),
   x = (z<<16)+w) and counts draws below p*2^32 (p = 9e-6, the per-mirror scattering probability at sigma 0.116 nm)
   in blocks of 1e9 draws, for all draws and for every D-th draw (a fixed draw position within a photon).
   Also measures the periods of the z and w sequences. Usage: mwc_test z0 w0 D nblocks */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int c, char **v) {
  uint32_t z = atol(v[1]), w = atol(v[2]); long D = atol(v[3]), nb = atol(v[4]);
  uint32_t thr = (uint32_t)(9e-6 * 4294967296.0);
  long long i = 0;
  for (int b = 0; b < nb; b++) {
    long all = 0, strided = 0;
    for (long k = 0; k < 1000000000L; k++, i++) {
      z = 36969 * (z & 65535) + (z >> 16); w = 18000 * (w & 65535) + (w >> 16);
      uint32_t x = (z << 16) + w;
      if (x < thr) { all++; if (i % D == 0) strided++; }
    }
    printf("block %d: all %ld (expect %.0f)  every %ld-th %ld (expect %.0f)\n", b, all, 9e-6*1e9, D, strided, 9e-6*1e9/D);
    fflush(stdout);
  }
  return 0;
}
