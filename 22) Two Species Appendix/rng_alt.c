/* rng_alt.c - second random-number generator for item 24 (APPENDIX_2SPECIES.md A.1, B.1).
 *
 * Drop-in replacement for mt19937ar_lib.c: it exports the same functions that tasep2.c
 * calls (init_genrand, genrand_res53; genrand_int32 for completeness), so the UNCHANGED
 * tasep2.c can be linked with a generator of a different family. Link it INSTEAD of
 * mt19937ar_lib.o (build.bat -> tasep2_alt.exe).
 *
 * Generator: xoshiro256** 1.0 (D. Blackman, S. Vigna, 2018; public domain reference code
 * https://prng.di.unimi.it/xoshiro256starstar.c), a 256-bit-state linear generator with a
 * nonlinear scrambler; unrelated to the Mersenne Twister recurrence.
 * Seeding: the 64-bit seed is expanded into the 4 state words by splitmix64 (the seeding
 * method recommended by the authors), so a zero state cannot occur.
 * Output in [0,1): (x >> 11) * 2^-53, 53 random bits, same resolution as genrand_res53.
 * Checked bit by bit against an independent Python implementation (test Z1).
 */
#include <stdint.h>
#include "mt19937ar.h"   /* the prototypes tasep2.c was compiled against */

static uint64_t s[4];    /* generator state, never all zero after seeding */

static inline uint64_t rotl(const uint64_t x, int k)
{
    return (x << k) | (x >> (64 - k));
}

/* splitmix64 step: used only to fill the state from one seed */
static uint64_t splitmix64(uint64_t *x)
{
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

/* xoshiro256** step: returns 64 random bits */
static uint64_t next64(void)
{
    const uint64_t result = rotl(s[1] * 5, 7) * 9;
    const uint64_t t = s[1] << 17;
    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = rotl(s[3], 45);
    return result;
}

void init_genrand(unsigned long seed)          /* same name as MT: seed with one integer */
{
    uint64_t x = (uint64_t)seed;
    for (int i = 0; i < 4; i++) s[i] = splitmix64(&x);
}

void init_by_array(unsigned long init_key[], int key_length)   /* not used by tasep2 */
{
    uint64_t x = 0;
    for (int i = 0; i < key_length; i++) x = x * 0x100000001b3ULL ^ (uint64_t)init_key[i];
    init_genrand((unsigned long)x);
}

unsigned long genrand_int32(void)              /* upper 32 bits (the better bits) */
{
    return (unsigned long)(next64() >> 32);
}

double genrand_res53(void)                     /* uniform on [0,1) with 53-bit resolution */
{
    return (double)(next64() >> 11) * 0x1.0p-53;
}

int mt19937ar_reference_main(void) { return 0; }   /* placeholder: header prototype only */

#ifdef RNG_ALT_DUMP
/* Test Z1 helper: print the first n doubles for a seed (17 significant digits, hex bits). */
#include <stdio.h>
#include <stdlib.h>
int main(int argc, char **argv)
{
    unsigned long seed = argc > 1 ? strtoul(argv[1], NULL, 10) : 1UL;
    long n = argc > 2 ? atol(argv[2]) : 10;
    init_genrand(seed);
    for (long i = 0; i < n; i++) printf("%.17g\n", genrand_res53());
    return 0;
}
#endif
