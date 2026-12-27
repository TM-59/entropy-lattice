/* The SplitMix64 random number generator. */
#include "rng.h"

#include <math.h>

double rng_uniform(uint64_t *state)
{
    uint64_t z = (*state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return (double)((z ^ (z >> 31)) >> 11) * 0x1.0p-53;
}

double rng_normal(uint64_t *state)
{
    double r = sqrt(-2 * log(1 - rng_uniform(state)));
    return r * cos(2 * acos(-1.0) * rng_uniform(state));
}
