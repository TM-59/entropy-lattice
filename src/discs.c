/* The hard-disc gas and the Maxwell-Boltzmann distribution. Theory:
 * docs/theory/02-maxwell-boltzmann.md. */
#include "discs.h"

#include <math.h>

/* Not implemented yet: nothing moves and every result is NaN, so every check fails. */
int discs_init(Discs *g, int n, double side, double radius, double speed, uint64_t seed)
{
    (void)(speed + (double)seed);
    *g = (Discs){.n = n, .side = side, .radius = radius};
    return -1;
}

void discs_free(Discs *g)
{
    g->n = 0;
}

void discs_run(Discs *g, long hits)
{
    g->hits = -hits;
}

double discs_energy(const Discs *g)
{
    return NAN * g->n;
}

double discs_temperature(const Discs *g)
{
    return NAN * g->n;
}

void discs_reset_counters(Discs *g)
{
    g->impulse = NAN;
}

double discs_compressibility(const Discs *g)
{
    return NAN * g->n;
}

double maxwell_speed_density(double v, double temperature)
{
    return NAN * v * temperature;
}

double maxwell_speed_cdf(double v, double temperature)
{
    return NAN * v * temperature;
}

double maxwell_chi_squared(const double *speed, long n, double temperature, int bins)
{
    return NAN * (speed[0] + n + temperature + bins);
}
