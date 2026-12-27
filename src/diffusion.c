/* Random walkers and Fick's law. Theory: docs/theory/08-fick.md. */
#include "diffusion.h"

#include "rng.h"

#include <math.h>
#include <stdlib.h>

int dye_init(DyeLine *line, int sites, double hop, uint64_t seed)
{
    *line = (DyeLine){sites, hop, NULL, NULL, NULL, 0, 0, 0, seed};
    if (sites < 2 || !(hop > 0) || hop > 1) {
        return -1;
    }
    line->count = calloc((size_t)sites, sizeof(long));
    line->next = calloc((size_t)sites, sizeof(long));
    line->crossed = calloc((size_t)sites, sizeof(long));
    if (!line->count || !line->next || !line->crossed) {
        dye_free(line);
        return -1;
    }
    return 0;
}

void dye_free(DyeLine *line)
{
    free(line->count);
    free(line->next);
    free(line->crossed);
    line->count = line->next = line->crossed = NULL;
}

/* S22 */
void dye_hold(DyeLine *line, long left, long right)
{
    line->held = 1;
    line->left = left;
    line->right = right;
    line->count[0] = left;
    line->count[line->sites - 1] = right;
}

/* S21 and S22: one random number per walker decides between left, right and staying. */
void dye_step(DyeLine *line)
{
    int last = line->sites - 1;
    for (int i = 0; i <= last; i++) {
        line->next[i] = 0;
    }
    for (int i = 0; i <= last; i++) {
        long left = 0, right = 0;
        for (long k = 0; k < line->count[i]; k++) {
            double u = rng_uniform(&line->rng);
            left += u < line->hop / 2;
            right += u >= 1 - line->hop / 2;
        }
        if (i == 0) {
            left = 0; /* the ends are closed */
        }
        if (i == last) {
            right = 0;
        }
        line->next[i] += line->count[i] - left - right;
        if (i > 0) {
            line->next[i - 1] += left;
            line->crossed[i - 1] -= left;
        }
        if (i < last) {
            line->next[i + 1] += right;
            line->crossed[i] += right;
        }
    }
    long *old = line->count;
    line->count = line->next;
    line->next = old;
    if (line->held) {
        line->count[0] = line->left;
        line->count[last] = line->right;
    }
}

/* S21 */
double dye_diffusion(double hop, double spacing, double dt)
{
    return hop * spacing * spacing / (2 * dt);
}

/* S21 */
double dye_point_source(double x, double diffusion, double t)
{
    return exp(-x * x / (4 * diffusion * t)) / sqrt(4 * acos(-1.0) * diffusion * t);
}

/* S23 */
double dye_front(double x, double diffusion, double t)
{
    return erfc(x / sqrt(4 * diffusion * t)) / 2;
}

/* S23 */
double dye_front_amount(double diffusion, double t)
{
    return sqrt(diffusion * t / acos(-1.0));
}
