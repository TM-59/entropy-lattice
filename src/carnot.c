/* The Carnot engine. Theory: docs/theory/03-carnot.md. */
#include "carnot.h"

#include <math.h>

/* Not implemented yet: every result is NaN, so every check against theory fails. */
double carnot_efficiency(double hot, double cold)
{
    return NAN * hot * cold;
}

double carnot_lagged_efficiency(const CarnotEngine *e)
{
    return NAN * e->hot;
}

int carnot_run(const CarnotEngine *e, int steps, CarnotCycle *out, double *v, double *p)
{
    (void)v;
    (void)p;
    *out = (CarnotCycle){NAN * e->hot * steps, NAN, NAN, NAN, NAN, NAN};
    return -1;
}
