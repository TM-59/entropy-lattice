/* Random walkers and Fick's law. Theory: docs/theory/08-fick.md. Not implemented yet. */
#include "diffusion.h"

#include <math.h>

int dye_init(DyeLine *line, int sites, double hop, uint64_t seed)
{
    *line = (DyeLine){sites, hop, 0, 0, 0, 0, 0, 0, seed};
    return -1;
}

void dye_free(DyeLine *line)
{
    (void)line;
}

void dye_hold(DyeLine *line, long left, long right)
{
    (void)line, (void)left, (void)right;
}

void dye_step(DyeLine *line)
{
    (void)line;
}

double dye_diffusion(double hop, double spacing, double dt)
{
    (void)hop, (void)spacing, (void)dt;
    return NAN;
}

double dye_point_source(double x, double diffusion, double t)
{
    (void)x, (void)diffusion, (void)t;
    return NAN;
}

double dye_front(double x, double diffusion, double t)
{
    (void)x, (void)diffusion, (void)t;
    return NAN;
}

double dye_front_amount(double diffusion, double t)
{
    (void)diffusion, (void)t;
    return NAN;
}
