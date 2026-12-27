/* A small sphere in a liquid pushed about by thermal noise: the Langevin equation
 * m dv/dt = F - gamma v + noise in one dimension, in SI units.
 * Theory: docs/theory/05-brownian-motion.md. */
#ifndef BROWNIAN_H
#define BROWNIAN_H

#include <stdint.h>

/* Boltzmann's constant in J/K, exact in the SI since 2019. */
extern const double BOLTZMANN;

typedef struct {
    double radius;      /* of the sphere, m */
    double density;     /* of the sphere, kg/m^3 */
    double viscosity;   /* of the liquid, Pa s */
    double temperature; /* K */
} Colloid;

double brownian_mass(const Colloid *c);

/* Stokes's friction coefficient 6 pi eta a. */
double brownian_friction(const Colloid *c);

/* The time m / gamma in which the velocity is forgotten. */
double brownian_relaxation_time(const Colloid *c);

/* The Einstein relation: D = k_B T / (6 pi eta a). */
double brownian_diffusion(const Colloid *c);

/* The mean-square displacement after the time t: 2 D (t - tau (1 - exp(-t / tau))). */
double brownian_msd(const Colloid *c, double t);

/* A velocity in equilibrium with the liquid. */
double brownian_thermal_velocity(const Colloid *c, uint64_t *state);

/* Advance position and velocity by dt under the constant force F. The step has the exact joint
 * distribution for any dt. */
void brownian_step(const Colloid *c, double force, double dt, double *x, double *v,
                   uint64_t *state);

#endif
