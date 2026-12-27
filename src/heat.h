/* Heat conduction u_t = alpha u_xx along a rod whose ends are kept at zero, on a grid with explicit
 * steps. Theory: docs/theory/04-heat-equation.md. */
#ifndef HEAT_H
#define HEAT_H

typedef struct {
    int n;         /* intervals; the grid points are 0 .. n */
    double length; /* of the rod */
    double alpha;  /* thermal diffusivity */
    double *u;     /* n + 1 temperatures above that of the ends */
    double *next;  /* scratch for one step */
} HeatRod;

/* Allocate a rod at zero. Returns 0 on success. */
int heat_init(HeatRod *rod, int n, double length, double alpha);
void heat_free(HeatRod *rod);

/* Add `amplitude` sin(mode pi x / length) to the temperatures. */
void heat_add_mode(HeatRod *rod, int mode, double amplitude);

/* One explicit step of length dt. */
void heat_step(HeatRod *rod, double dt);

/* The amplitude of sin(mode pi x / length) in the present temperatures. */
double heat_mode_amplitude(const HeatRod *rod, int mode);

/* The decay of a sine mode with wave number k: exp(-alpha k^2 t). */
double heat_decay(double alpha, double k, double t);

/* The factor by which one step multiplies a mode: 1 - 4 r sin^2(mode pi / 2n), with
 * r = alpha dt / dx^2. */
double heat_step_factor(int n, int mode, double r);

/* The longest stable step, dx^2 / (2 alpha). */
double heat_stable_step(const HeatRod *rod);

#endif
