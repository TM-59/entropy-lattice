/* The van der Waals gas. Theory: docs/theory/06-van-der-waals.md. */
#include "vdw.h"

#include <math.h>

const double GAS_CONSTANT = 8.31446261815324;

/* Not implemented yet: every result is NaN, so every check against theory fails. */
double vdw_pressure(const Vdw *g, double volume, double temperature)
{
    return NAN * g->a * volume * temperature;
}

double vdw_slope(const Vdw *g, double volume, double temperature)
{
    return NAN * g->a * volume * temperature;
}

VdwCritical vdw_critical(const Vdw *g)
{
    return (VdwCritical){NAN * g->a, NAN, NAN};
}

int vdw_spinodal(const Vdw *g, double temperature, double *liquid, double *gas)
{
    *liquid = *gas = NAN * g->a * temperature;
    return 1;
}

int vdw_coexistence(const Vdw *g, double temperature, VdwCoexistence *out)
{
    *out = (VdwCoexistence){NAN * g->a * temperature, NAN, NAN};
    return 1;
}
