/* A Brownian particle. Theory: docs/theory/05-brownian-motion.md. */
#include "brownian.h"

#include <math.h>

const double BOLTZMANN = 1.380649e-23;

/* Not implemented yet: every result is NaN, so every check against theory fails. */
double brownian_mass(const Colloid *c)
{
    return NAN * c->radius;
}

double brownian_friction(const Colloid *c)
{
    return NAN * c->radius;
}

double brownian_relaxation_time(const Colloid *c)
{
    return NAN * c->radius;
}

double brownian_diffusion(const Colloid *c)
{
    return NAN * c->radius;
}

double brownian_msd(const Colloid *c, double t)
{
    return NAN * c->radius * t;
}

double brownian_thermal_velocity(const Colloid *c, uint64_t *state)
{
    return NAN * c->radius * (double)*state;
}

void brownian_step(const Colloid *c, double force, double dt, double *x, double *v,
                   uint64_t *state)
{
    (void)state;
    *x = *v = NAN * c->radius * force * dt;
}
