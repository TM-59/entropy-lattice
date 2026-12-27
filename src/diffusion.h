/* A dye made of independent random walkers on a line of sites. Lengths are in sites and times in
 * steps. Theory: docs/theory/08-fick.md. */
#ifndef DIFFUSION_H
#define DIFFUSION_H

#include <stdint.h>

typedef struct {
    int sites;
    double hop;    /* probability that a walker moves in a step, half of it to either side */
    long *count;   /* walkers on every site; fill in after dye_init */
    long *next;    /* scratch for one step */
    long *crossed; /* crossed[i]: net number that went from site i to i + 1 so far */
    int held;      /* whether the two end sites are kept at the counts below */
    long left, right;
    uint64_t rng;
} DyeLine;

/* An empty line whose ends are closed. Returns 0 on success. */
int dye_init(DyeLine *line, int sites, double hop, uint64_t seed);
void dye_free(DyeLine *line);

/* From now on keep the end sites at these numbers of walkers, like large stirred vessels. */
void dye_hold(DyeLine *line, long left, long right);

/* Every walker moves to the left, to the right or not at all. */
void dye_step(DyeLine *line);

/* The diffusion coefficient of the walk, hop spacing^2 / (2 dt). */
double dye_diffusion(double hop, double spacing, double dt);

/* Density at x of one walker that started at 0. */
double dye_point_source(double x, double diffusion, double t);

/* Concentration at x of a dye that filled x < 0 with the concentration 1: erfc(x / sqrt(4 D t)) / 2. */
double dye_front(double x, double diffusion, double t);

/* The amount of that dye beyond x = 0, sqrt(D t / pi). */
double dye_front_amount(double diffusion, double t);

#endif
