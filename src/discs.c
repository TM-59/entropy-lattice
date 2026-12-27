/* The hard-disc gas and the Maxwell-Boltzmann distribution. Theory:
 * docs/theory/02-maxwell-boltzmann.md. */
#include "discs.h"
#include "rng.h"

#include <math.h>
#include <stdlib.h>

enum { LEFT = -1, RIGHT = -2, BOTTOM = -3, TOP = -4 };

/* Time from now until a coordinate with velocity v reaches the wall it moves towards. */
static double to_wall(double at, double v, double lo, double hi)
{
    return v > 0 ? fmax(0, (hi - at) / v) : v < 0 ? fmax(0, (lo - at) / v) : INFINITY;
}

/* S06: time from now until discs i and j touch: |dr + dv t| = 2 radius with the discs closing in. */
static double to_disc(const Discs *g, int i, int j)
{
    double dx = g->x[j] - g->x[i], dy = g->y[j] - g->y[i];
    double ux = g->vx[j] - g->vx[i], uy = g->vy[j] - g->vy[i];
    double b = dx * ux + dy * uy;
    if (b >= 0) {
        return INFINITY;
    }
    double a = ux * ux + uy * uy, c = dx * dx + dy * dy - 4 * g->radius * g->radius;
    double disc = b * b - a * c;
    return disc < 0 ? INFINITY : fmax(0, c / (-b + sqrt(disc)));
}

/* Find the next collision of disc i. */
static void predict(Discs *g, int i)
{
    double lo = g->radius, hi = g->side - g->radius;
    double tx = to_wall(g->x[i], g->vx[i], lo, hi), ty = to_wall(g->y[i], g->vy[i], lo, hi);
    double best = fmin(tx, ty);
    int with = tx < ty ? (g->vx[i] < 0 ? LEFT : RIGHT) : (g->vy[i] < 0 ? BOTTOM : TOP);
    for (int j = 0; j < g->n; j++) {
        double t = j == i ? INFINITY : to_disc(g, i, j);
        if (t < best) {
            best = t;
            with = j;
        }
    }
    g->when[i] = g->time + best;
    g->with[i] = with;
}

int discs_init(Discs *g, int n, double side, double radius, double speed, uint64_t seed)
{
    int row = (int)ceil(sqrt(n));
    double step = side / (row > 0 ? row : 1);
    *g = (Discs){.n = n, .side = side, .radius = radius};
    if (n < 1 || !(radius > 0) || step <= 2 * radius) {
        return -1;
    }
    size_t bytes = (size_t)n * sizeof(double);
    g->x = malloc(bytes);
    g->y = malloc(bytes);
    g->vx = malloc(bytes);
    g->vy = malloc(bytes);
    g->when = malloc(bytes);
    g->with = malloc((size_t)n * sizeof(int));
    if (!g->x || !g->y || !g->vx || !g->vy || !g->when || !g->with) {
        discs_free(g);
        return -1;
    }
    for (int i = 0; i < n; i++) {
        double angle = 2 * acos(-1.0) * rng_uniform(&seed);
        g->x[i] = (i % row + 0.5) * step;
        g->y[i] = (i / row + 0.5) * step;
        g->vx[i] = speed * cos(angle);
        g->vy[i] = speed * sin(angle);
    }
    for (int i = 0; i < n; i++) {
        predict(g, i);
    }
    return 0;
}

void discs_free(Discs *g)
{
    free(g->x);
    free(g->y);
    free(g->vx);
    free(g->vy);
    free(g->when);
    free(g->with);
    g->x = g->y = g->vx = g->vy = g->when = NULL;
    g->with = NULL;
}

/* S06: equal masses exchange the components of their velocities along the line of centres. */
static void collide(Discs *g, int i, int j)
{
    double dx = g->x[j] - g->x[i], dy = g->y[j] - g->y[i], r2 = dx * dx + dy * dy;
    double k = ((g->vx[j] - g->vx[i]) * dx + (g->vy[j] - g->vy[i]) * dy) / r2;
    g->vx[i] += k * dx;
    g->vy[i] += k * dy;
    g->vx[j] -= k * dx;
    g->vy[j] -= k * dy;
}

/* S06 */
void discs_run(Discs *g, long hits)
{
    for (long done = 0; done < hits;) {
        int i = 0;
        for (int k = 1; k < g->n; k++) {
            if (g->when[k] < g->when[i]) {
                i = k;
            }
        }
        double dt = g->when[i] - g->time;
        int j = g->with[i];
        for (int k = 0; k < g->n; k++) {
            g->x[k] += dt * g->vx[k];
            g->y[k] += dt * g->vy[k];
        }
        g->time = g->when[i];
        if (j >= 0) {
            collide(g, i, j);
            g->hits++;
            done++;
        } else {
            double *v = j == LEFT || j == RIGHT ? &g->vx[i] : &g->vy[i];
            g->impulse += 2 * fabs(*v);
            *v = -*v;
        }
        /* Predict again for the discs whose velocity changed and for those that expected them. */
        for (int k = 0; k < g->n; k++) {
            if (k == i || k == j || g->with[k] == i || (j >= 0 && g->with[k] == j)) {
                predict(g, k);
            }
        }
    }
}

/* S06 */
double discs_energy(const Discs *g)
{
    double sum = 0;
    for (int i = 0; i < g->n; i++) {
        sum += 0.5 * (g->vx[i] * g->vx[i] + g->vy[i] * g->vy[i]);
    }
    return sum;
}

/* S07 */
double discs_temperature(const Discs *g)
{
    return discs_energy(g) / g->n;
}

void discs_reset_counters(Discs *g)
{
    g->impulse = 0;
    g->since = g->time;
}

/* S08 */
double discs_compressibility(const Discs *g)
{
    double inner = g->side - 2 * g->radius;
    double pressure = g->impulse / (4 * inner * (g->time - g->since));
    return pressure * inner * inner / discs_energy(g);
}

/* S07 */
double maxwell_speed_density(double v, double temperature)
{
    return v / temperature * exp(-v * v / (2 * temperature));
}

/* S07 */
double maxwell_speed_cdf(double v, double temperature)
{
    return -expm1(-v * v / (2 * temperature));
}

/* S07 */
double maxwell_chi_squared(const double *speed, long n, double temperature, int bins)
{
    long *count = calloc((size_t)bins, sizeof(long));
    if (!count) {
        return NAN;
    }
    for (long i = 0; i < n; i++) {
        int b = (int)(bins * maxwell_speed_cdf(speed[i], temperature));
        count[b < bins ? b : bins - 1]++;
    }
    double expected = (double)n / bins, sum = 0;
    for (int b = 0; b < bins; b++) {
        sum += (count[b] - expected) * (count[b] - expected) / expected;
    }
    free(count);
    return sum;
}
