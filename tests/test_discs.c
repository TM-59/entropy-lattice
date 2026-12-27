/* The hard-disc gas against theory: docs/theory/02-maxwell-boltzmann.md (S06-S08). The energy, the
 * overlaps and the distribution are computed here again from the positions and velocities. */
#include "../src/discs.h"
#include "check.h"

#include <math.h>

enum { N = 400, SNAPSHOTS = 50, BINS = 20 };

/* 400 discs covering 1 % of a unit box, all with speed sqrt 2, so T = 1. */
static const double RADIUS = 0.0028209479177387815; /* sqrt(0.01 / (400 pi)) */

static double energy(const Discs *g)
{
    double sum = 0;
    for (int i = 0; i < g->n; i++) {
        sum += 0.5 * (g->vx[i] * g->vx[i] + g->vy[i] * g->vy[i]);
    }
    return sum;
}

/* S06: after 40 000 collisions the energy is unchanged and no disc overlaps another or a wall. */
static void test_discs_conserve_energy_and_do_not_overlap(void)
{
    Discs g;
    double gap = INFINITY, drift = INFINITY;
    if (discs_init(&g, N, 1, RADIUS, sqrt(2), 11) == 0) {
        discs_run(&g, 40000);
        drift = fabs(energy(&g) - N) / N;
        for (int i = 0; i < N; i++) {
            double wall = fmin(fmin(g.x[i], 1 - g.x[i]), fmin(g.y[i], 1 - g.y[i]));
            gap = fmin(gap, wall / RADIUS - 1);
            for (int j = 0; j < i; j++) {
                gap = fmin(gap, hypot(g.x[i] - g.x[j], g.y[i] - g.y[j]) / (2 * RADIUS) - 1);
            }
        }
        CHECK(g.hits == 40000);
        discs_free(&g);
    } else {
        CHECK(!"the gas could not be set up");
    }
    CHECK_LE(drift, 1e-10);
    CHECK_LE(gap == INFINITY ? INFINITY : -gap, 1e-9);
}

/* Bin the speeds here by the closed form of the quantiles, v_k = sqrt(-2 T ln(1 - k / bins)). */
static double chi_squared(const double *speed, int n, double temperature)
{
    double sum = 0, expected = (double)n / BINS;
    for (int b = 0; b < BINS; b++) {
        double lo = sqrt(-2 * temperature * log(1 - (double)b / BINS));
        double hi = b == BINS - 1 ? INFINITY
                                  : sqrt(-2 * temperature * log(1 - (b + 1.0) / BINS));
        int count = 0;
        for (int i = 0; i < n; i++) {
            count += speed[i] >= lo && speed[i] < hi;
        }
        sum += (count - expected) * (count - expected) / expected;
    }
    return sum;
}

/* S07: from equal speeds, far from Maxwell-Boltzmann, collisions produce the distribution: the
 * chi-squared of 20 000 speeds in 20 bins stays below the 99.9 % point for 19 degrees of freedom.
 * S08: over the same run the walls feel the ideal-gas pressure. */
static void test_discs_relax_to_maxwell_boltzmann(void)
{
    static double speed[N * SNAPSHOTS];
    Discs g;
    double start = NAN, relaxed = NAN, z = NAN, fourth = 0, second = 0, model = NAN;
    if (discs_init(&g, N, 1, RADIUS, sqrt(2), 12) == 0) {
        for (int i = 0; i < N; i++) {
            speed[i] = hypot(g.vx[i], g.vy[i]);
        }
        start = chi_squared(speed, N, 1);
        discs_run(&g, 20L * N / 2);
        discs_reset_counters(&g);
        for (int k = 0; k < SNAPSHOTS; k++) {
            discs_run(&g, 10L * N / 2);
            for (int i = 0; i < N; i++) {
                double v2 = g.vx[i] * g.vx[i] + g.vy[i] * g.vy[i];
                speed[k * N + i] = sqrt(v2);
                second += v2 / (N * SNAPSHOTS);
                fourth += v2 * v2 / (N * SNAPSHOTS);
            }
        }
        relaxed = chi_squared(speed, N * SNAPSHOTS, 1);
        model = maxwell_chi_squared(speed, N * SNAPSHOTS, discs_temperature(&g), BINS);
        z = discs_compressibility(&g);
        discs_free(&g);
    }
    printf("  chi-squared at the start %.1f\n", start);
    CHECK(start > 1000);
    CHECK_LE(relaxed, 43.82);
    CHECK_REL(model, relaxed, 1e-6);
    CHECK_REL(fourth / (second * second), 2.0 * N / (N + 1), 0.03);
    CHECK_REL(z, 1 + 2 * 0.01, 0.03);
}

/* S07: the density is the derivative of the distribution function and has the mean sqrt(pi T / 2)
 * and the mean square 2T. */
static void test_maxwell_density_and_moments(void)
{
    double temperature = 1.7, mean = 0, square = 0, dv = 1e-3;
    for (int i = 0; i < 20000; i++) {
        double v = (i + 0.5) * dv, f = maxwell_speed_density(v, temperature);
        mean += v * f * dv;
        square += v * v * f * dv;
    }
    CHECK_REL(mean, sqrt(acos(-1.0) * temperature / 2), 1e-6);
    CHECK_REL(square, 2 * temperature, 1e-6);
    double slope = (maxwell_speed_cdf(1.3 + 1e-5, temperature) -
                    maxwell_speed_cdf(1.3 - 1e-5, temperature)) / 2e-5;
    CHECK_REL(slope, maxwell_speed_density(1.3, temperature), 1e-8);
}

int main(void)
{
    RUN(test_discs_conserve_energy_and_do_not_overlap);
    RUN(test_discs_relax_to_maxwell_boltzmann);
    RUN(test_maxwell_density_and_moments);
    CHECK_DONE();
}
