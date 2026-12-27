/* A gas of hard discs in a square box with elastic walls, moved from collision to collision, and
 * the two-dimensional Maxwell-Boltzmann distribution it relaxes to. Units: disc mass 1, k_B = 1.
 * Theory: docs/theory/02-maxwell-boltzmann.md. */
#ifndef DISCS_H
#define DISCS_H

#include <stdint.h>

typedef struct {
    int n;           /* number of discs */
    double side;     /* side of the box */
    double radius;   /* radius of a disc */
    double *x, *y;   /* centres at the present time */
    double *vx, *vy; /* velocities */
    double *when;    /* time of the next collision of each disc */
    int *with;       /* its partner: a disc, or one of the four walls (negative) */
    double time;
    double impulse;  /* momentum given to the four walls since discs_reset_counters */
    double since;    /* time of that call */
    long hits;       /* collisions between discs since the start */
} Discs;

/* n discs on a square grid, all with the same speed in random directions. Returns 0, or -1 when
 * the grid does not fit or memory runs out. */
int discs_init(Discs *gas, int n, double side, double radius, double speed, uint64_t seed);
void discs_free(Discs *gas);

/* Move the gas until `hits` more collisions between discs have happened. */
void discs_run(Discs *gas, long hits);

/* Total kinetic energy; it is constant. */
double discs_energy(const Discs *gas);

/* The temperature E / N: two quadratic degrees of freedom per disc. */
double discs_temperature(const Discs *gas);

void discs_reset_counters(Discs *gas);

/* Pressure on the line that the centres cannot cross, times the area inside it, over N T, since
 * discs_reset_counters. It is 1 for an ideal gas. */
double discs_compressibility(const Discs *gas);

/* The Maxwell-Boltzmann density v / T exp(-v^2 / 2T) of the speed in two dimensions. */
double maxwell_speed_density(double v, double temperature);

/* The probability of a speed below v: 1 - exp(-v^2 / 2T). */
double maxwell_speed_cdf(double v, double temperature);

/* Pearson's chi-squared of n speeds against the distribution at the given temperature, in `bins`
 * bins of equal probability; the sum has bins - 1 degrees of freedom. */
double maxwell_chi_squared(const double *speed, long n, double temperature, int bins);

#endif
