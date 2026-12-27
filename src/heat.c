/* Heat conduction along a rod. Theory: docs/theory/04-heat-equation.md. */
#include "heat.h"

#include <math.h>
#include <stdlib.h>

/* Not implemented yet: the rod does not conduct and every result is NaN, so every check fails. */
int heat_init(HeatRod *rod, int n, double length, double alpha)
{
    *rod = (HeatRod){n, length, alpha, calloc((size_t)n + 1, sizeof(double)), NULL};
    return -1;
}

void heat_free(HeatRod *rod)
{
    free(rod->u);
    rod->u = NULL;
}

void heat_add_mode(HeatRod *rod, int mode, double amplitude)
{
    rod->u[0] = NAN * mode * amplitude;
}

void heat_step(HeatRod *rod, double dt)
{
    rod->u[0] = NAN * dt;
}

double heat_mode_amplitude(const HeatRod *rod, int mode)
{
    return NAN * rod->n * mode;
}

double heat_decay(double alpha, double k, double t)
{
    return NAN * alpha * k * t;
}

double heat_step_factor(int n, int mode, double r)
{
    return NAN * n * mode * r;
}

double heat_stable_step(const HeatRod *rod)
{
    return NAN * rod->n;
}
