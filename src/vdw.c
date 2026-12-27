/* The van der Waals gas. Theory: docs/theory/06-van-der-waals.md. */
#include "vdw.h"

#include <math.h>

const double GAS_CONSTANT = 8.31446261815324;

/* S16 */
double vdw_pressure(const Vdw *g, double volume, double temperature)
{
    return GAS_CONSTANT * temperature / (volume - g->b) - g->a / (volume * volume);
}

/* S16 */
double vdw_slope(const Vdw *g, double volume, double temperature)
{
    double free = volume - g->b;
    return 2 * g->a / (volume * volume * volume) - GAS_CONSTANT * temperature / (free * free);
}

/* The slope as a function to bisect, its derivative, and the pressure above a level. */
typedef struct {
    const Vdw *gas;
    double temperature, level;
} Isotherm;

static double slope(const Isotherm *i, double v)
{
    return vdw_slope(i->gas, v, i->temperature);
}

static double curvature(const Isotherm *i, double v)
{
    return 2 * GAS_CONSTANT * i->temperature / pow(v - i->gas->b, 3) - 6 * i->gas->a / pow(v, 4);
}

static double above(const Isotherm *i, double v)
{
    return vdw_pressure(i->gas, v, i->temperature) - i->level;
}

/* The volume between lo and hi where f changes sign, to the last digit. */
static double root(double (*f)(const Isotherm *, double), const Isotherm *i, double lo, double hi)
{
    int sign = f(i, hi) > 0;
    for (int k = 0; k < 200; k++) {
        double mid = 0.5 * (lo + hi);
        if ((f(i, mid) > 0) == sign) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    return 0.5 * (lo + hi);
}

/* The volume of the largest slope: the inflection of the isotherm between b and 4b. */
static double steepest(const Vdw *g, double temperature)
{
    Isotherm i = {g, temperature, 0};
    return root(curvature, &i, g->b * (1 + 1e-9), 4 * g->b);
}

/* S17: the largest slope falls as the temperature rises; bisect for the one where it is zero. */
VdwCritical vdw_critical(const Vdw *g)
{
    double lo = 0.01 * g->a / (GAS_CONSTANT * g->b), hi = 31 * lo;
    for (int k = 0; k < 200; k++) {
        double mid = 0.5 * (lo + hi);
        if (vdw_slope(g, steepest(g, mid), mid) > 0) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    double t = 0.5 * (lo + hi), v = steepest(g, t);
    return (VdwCritical){t, v, vdw_pressure(g, v, t)};
}

/* S18 */
int vdw_spinodal(const Vdw *g, double temperature, double *liquid, double *gas)
{
    double edge = 2 * g->a / (GAS_CONSTANT * temperature), top;
    Isotherm i = {g, temperature, 0};
    if (!(temperature > 0) || edge <= 4 * g->b) {
        return -1; /* above 27/16 of the critical temperature */
    }
    top = steepest(g, temperature);
    if (!(vdw_slope(g, top, temperature) > 0)) {
        return -1;
    }
    *liquid = root(slope, &i, g->b * (1 + 1e-9), top);
    *gas = root(slope, &i, top, edge);
    return 0;
}

/* S18: raise the level until the area above it on the gas side no longer exceeds the area below it
 * on the liquid side. */
int vdw_coexistence(const Vdw *g, double temperature, VdwCoexistence *out)
{
    double vl, vg;
    if (vdw_spinodal(g, temperature, &vl, &vg) != 0) {
        return -1;
    }
    double rt = GAS_CONSTANT * temperature;
    double lo = fmax(0, vdw_pressure(g, vl, temperature)), hi = vdw_pressure(g, vg, temperature);
    for (int k = 0; k < 200; k++) {
        double p = 0.5 * (lo + hi);
        Isotherm i = {g, temperature, p};
        double l = root(above, &i, g->b * (1 + 1e-9), vl), v = root(above, &i, vg, g->b + rt / p);
        double area = rt * log((v - g->b) / (l - g->b)) + g->a * (1 / v - 1 / l) - p * (v - l);
        *out = (VdwCoexistence){l, v, p};
        if (area > 0) {
            lo = p;
        } else {
            hi = p;
        }
    }
    return 0;
}
