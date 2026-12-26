/* The two-dimensional Ising model on a periodic L x L square lattice, sampled with the Metropolis
 * rule. Units: J = 1, k_B = 1. See docs/theory/01-ising.md. */
#ifndef ISING_H
#define ISING_H

#include <stdint.h>

typedef struct {
    int L;              /* side of the lattice */
    int n;              /* number of spins, L * L */
    signed char *spin;  /* n spins, +1 or -1, row by row */
    double temperature; /* T in units of J / k_B */
    double accept[2];   /* exp(-4 / T) and exp(-8 / T): acceptance of dE = 4 and dE = 8 */
    int energy;         /* running total H, kept up to date by ising_sweep */
    int magnetisation;  /* running total M, kept up to date by ising_sweep */
    uint64_t rng;       /* SplitMix64 state */
    long proposed[5];   /* proposals by dE = -8, -4, 0, 4, 8 */
    long accepted[5];   /* accepted proposals by dE */
} Ising;

/* Averages per spin over a run (S01). */
typedef struct {
    double energy;          /* <H> / N */
    double abs_magnetisation; /* <|M|> / N */
    double specific_heat;   /* (<H^2> - <H>^2) / (N T^2) */
    double binder;          /* 1 - <M^4> / (3 <M^2>^2) */
} IsingResult;

/* Allocate an L x L lattice at temperature T; all spins up when cold is nonzero, random otherwise.
 * Returns 0 on success. */
int ising_init(Ising *model, int L, double temperature, uint64_t seed, int cold);
void ising_free(Ising *model);
/* Change the temperature and the two acceptance probabilities. */
void ising_set_temperature(Ising *model, double temperature);
/* Uniform random number in [0, 1). */
double ising_uniform(Ising *model);
/* H and M counted afresh from the spins. */
int ising_energy(const Ising *model);
int ising_magnetisation(const Ising *model);
/* One sweep: N Metropolis proposals at uniformly random sites. Returns the number accepted. */
long ising_sweep(Ising *model);
/* Discard `equilibrate` sweeps, then average over `sweeps` sweeps (one sample per sweep). */
IsingResult ising_run(Ising *model, int equilibrate, int sweeps);
/* Onsager's critical temperature 2 / ln(1 + sqrt 2). */
double ising_critical_temperature(void);
/* Onsager's energy per spin of the infinite lattice. */
double ising_onsager_energy(double temperature);
/* Yang's spontaneous magnetisation of the infinite lattice (0 at and above T_c). */
double ising_yang_magnetisation(double temperature);

#endif
