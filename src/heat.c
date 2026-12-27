/* Heat conduction along a rod. Theory: docs/theory/04-heat-equation.md. */
#include "heat.h"

#include <math.h>
#include <stdlib.h>

static double pi(void)
{
    return acos(-1.0);
}

int heat_init(HeatRod *rod, int n, double length, double alpha)
{
    if (n < 2 || !(length > 0) || !(alpha > 0)) {
        return -1;
    }
    *rod = (HeatRod){n, length, alpha, calloc((size_t)n + 1, sizeof(double)),
                     calloc((size_t)n + 1, sizeof(double))};
    if (!rod->u || !rod->next) {
        heat_free(rod);
        return -1;
    }
    return 0;
}

void heat_free(HeatRod *rod)
{
    free(rod->u);
    free(rod->next);
    rod->u = rod->next = NULL;
}

/* S11 */
void heat_add_mode(HeatRod *rod, int mode, double amplitude)
{
    for (int i = 1; i < rod->n; i++) {
        rod->u[i] += amplitude * sin(mode * pi() * i / rod->n);
    }
}

/* S11 and S12: forward in time, centred in space; the ends stay at zero. */
void heat_step(HeatRod *rod, double dt)
{
    double dx = rod->length / rod->n, r = rod->alpha * dt / (dx * dx);
    for (int i = 1; i < rod->n; i++) {
        rod->next[i] = rod->u[i] + r * (rod->u[i - 1] - 2 * rod->u[i] + rod->u[i + 1]);
    }
    double *old = rod->u;
    rod->u = rod->next;
    rod->next = old;
}

/* S11: the sines are orthogonal on the grid, with the square sum n / 2. */
double heat_mode_amplitude(const HeatRod *rod, int mode)
{
    double sum = 0;
    for (int i = 1; i < rod->n; i++) {
        sum += rod->u[i] * sin(mode * pi() * i / rod->n);
    }
    return 2 * sum / rod->n;
}

/* S11 */
double heat_decay(double alpha, double k, double t)
{
    return exp(-alpha * k * k * t);
}

/* S12 */
double heat_step_factor(int n, int mode, double r)
{
    double s = sin(mode * pi() / (2.0 * n));
    return 1 - 4 * r * s * s;
}

/* S12 */
double heat_stable_step(const HeatRod *rod)
{
    double dx = rod->length / rod->n;
    return dx * dx / (2 * rod->alpha);
}
