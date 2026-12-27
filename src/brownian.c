/* A Brownian particle. Theory: docs/theory/05-brownian-motion.md. */
#include "brownian.h"
#include "rng.h"

#include <math.h>

const double BOLTZMANN = 1.380649e-23;

/* S13 */
double brownian_mass(const Colloid *c)
{
    return 4.0 / 3 * acos(-1.0) * pow(c->radius, 3) * c->density;
}

/* S13 */
double brownian_friction(const Colloid *c)
{
    return 6 * acos(-1.0) * c->viscosity * c->radius;
}

/* S13 */
double brownian_relaxation_time(const Colloid *c)
{
    return brownian_mass(c) / brownian_friction(c);
}

/* S15 */
double brownian_diffusion(const Colloid *c)
{
    return BOLTZMANN * c->temperature / brownian_friction(c);
}

/* S14 */
double brownian_msd(const Colloid *c, double t)
{
    double tau = brownian_relaxation_time(c);
    return 2 * brownian_diffusion(c) * (t + tau * expm1(-t / tau));
}

/* S13: equipartition. */
double brownian_thermal_velocity(const Colloid *c, uint64_t *state)
{
    return sqrt(BOLTZMANN * c->temperature / brownian_mass(c)) * rng_normal(state);
}

/* S13: the velocity relative to the drift F / gamma and its integral over the step are jointly
 * normal with the variances and the covariance below. */
void brownian_step(const Colloid *c, double force, double dt, double *x, double *v,
                   uint64_t *state)
{
    double tau = brownian_relaxation_time(c), heat = BOLTZMANN * c->temperature / brownian_mass(c);
    double drift = force / brownian_friction(c), h = dt / tau, keep = exp(-h), lost = -expm1(-h);
    double var_v = heat * -expm1(-2 * h);
    double var_x = heat * tau * tau * (2 * h - 2 * lost - lost * lost);
    double cov = heat * tau * lost * lost;
    double n1 = rng_normal(state), n2 = rng_normal(state), w = *v - drift;
    double rest = var_x - cov * cov / var_v;
    *x += drift * dt + tau * lost * w + cov / sqrt(var_v) * n1 + sqrt(rest > 0 ? rest : 0) * n2;
    *v = drift + keep * w + sqrt(var_v) * n1;
}
