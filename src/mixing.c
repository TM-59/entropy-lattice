/* Entropy of mixing. Theory: docs/theory/07-entropy-of-mixing.md. Not implemented yet. */
#include "mixing.h"

#include <math.h>

double mixing_entropy(int kinds, const double *fraction)
{
    (void)kinds, (void)fraction;
    return NAN;
}

uint64_t mixing_list_states(int kinds, const int *count)
{
    (void)kinds, (void)count;
    return 0;
}

void mixing_log_binomials(int sites, double *out)
{
    for (int k = 0; k <= sites; k++) {
        out[k] = NAN;
    }
}

double mixing_log_states(int kinds, const int *count)
{
    (void)kinds, (void)count;
    return NAN;
}

int mixing_init(MixingBox *box, int columns, int rows, uint64_t seed)
{
    *box = (MixingBox){columns, rows, 0, 0, seed};
    return -1;
}

void mixing_free(MixingBox *box)
{
    (void)box;
}

void mixing_sweep(MixingBox *box)
{
    (void)box;
}

double mixing_box_entropy(const MixingBox *box)
{
    (void)box;
    return NAN;
}

double mixing_box_equilibrium(const MixingBox *box)
{
    (void)box;
    return NAN;
}
