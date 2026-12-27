/* Random walks and Fick's law against theory: docs/theory/08-fick.md (S21, S22, S23). */
#include "../src/diffusion.h"
#include "check.h"

#include <math.h>

/* S21: 100 000 walkers from one site: <x^2> = 2 D t, and the fourth moment of a normal law. */
static void test_walk_spreads_as_2dt(void)
{
    enum { HALF = 200, WALKERS = 100000, STEPS = 400 };
    const double hops[2] = {0.5, 1.0};
    for (int h = 0; h < 2; h++) {
        DyeLine line;
        double x2 = NAN, x4 = NAN, d = dye_diffusion(hops[h], 1, 1);
        if (dye_init(&line, 2 * HALF + 1, hops[h], 81 + (uint64_t)h) == 0) {
            line.count[HALF] = WALKERS;
            for (int i = 0; i < STEPS; i++) {
                dye_step(&line);
            }
            x2 = x4 = 0;
            for (int i = 0; i < line.sites; i++) {
                double x = i - HALF;
                x2 += x * x * (double)line.count[i] / WALKERS;
                x4 += x * x * x * x * (double)line.count[i] / WALKERS;
            }
        }
        dye_free(&line);
        CHECK_REL(d, hops[h] / 2, 1e-15);
        CHECK_REL(x2, 2 * d * STEPS, 0.018);
        CHECK_REL(x4 / (x2 * x2), 3.0, 0.021);
    }
    CHECK_REL(dye_diffusion(1, 1e-3, 0.5), 1e-6, 1e-15);
}

/* S21: the walkers of 81 sites and the two tails against the normal density. */
static void test_walk_ends_in_a_normal_distribution(void)
{
    enum { HALF = 200, WALKERS = 100000, STEPS = 400, NEAR = 40 };
    DyeLine line;
    double chi2 = INFINITY;
    if (dye_init(&line, 2 * HALF + 1, 0.5, 83) == 0) {
        double seen_near = 0, want_near = 0;
        line.count[HALF] = WALKERS;
        for (int i = 0; i < STEPS; i++) {
            dye_step(&line);
        }
        chi2 = 0;
        for (int x = -NEAR; x <= NEAR; x++) {
            double seen = (double)line.count[HALF + x];
            double want = WALKERS * dye_point_source(x, 0.25, STEPS);
            chi2 += (seen - want) * (seen - want) / want;
            seen_near += seen;
            want_near += want;
        }
        for (int side = -1; side <= 1; side += 2) {
            double seen = 0, want = (WALKERS - want_near) / 2;
            for (int x = NEAR + 1; x <= HALF; x++) {
                seen += (double)line.count[HALF + side * x];
            }
            chi2 += (seen - want) * (seen - want) / want;
            seen_near += seen;
        }
        CHECK(seen_near == WALKERS);
    }
    dye_free(&line);
    CHECK_LE(chi2, 127.32);
}

/* S22: between a full and an empty vessel 20 sites apart the concentration falls evenly, and the
 * walkers that cross are D times the gradient. */
static void test_fick_flux_is_d_times_the_gradient(void)
{
    enum { L = 20, FULL = 1000, STEPS = 20000 };
    const double hops[2] = {0.5, 0.25};
    for (int h = 0; h < 2; h++) {
        DyeLine line;
        double mean[L + 1] = {0}, crossed = NAN, worst = INFINITY;
        if (dye_init(&line, L + 1, hops[h], 84 + (uint64_t)h) == 0) {
            dye_hold(&line, FULL, 0);
            for (int i = 0; i < 4000; i++) {
                dye_step(&line);
            }
            for (int i = 0; i < L; i++) {
                line.crossed[i] = 0;
            }
            for (int s = 0; s < STEPS; s++) {
                dye_step(&line);
                for (int i = 0; i <= L; i++) {
                    mean[i] += (double)line.count[i] / STEPS;
                }
            }
            crossed = worst = 0;
            for (int i = 0; i < L; i++) {
                crossed += (double)line.crossed[i] / L;
                worst = fmax(worst, fabs(mean[i] / FULL - (1 - (double)i / L)));
            }
        }
        dye_free(&line);
        CHECK_REL(crossed / STEPS, dye_diffusion(hops[h], 1, 1) * FULL / L, h == 0 ? 0.008 : 0.0115);
        CHECK_LE(worst, h == 0 ? 0.012 : 0.017);
    }
}

/* S23: a dye that fills the left half: profile and amount after t and 4 t. */
static void test_dye_front_matches_the_error_function(void)
{
    enum { HALF = 120, FULL = 16000 };
    const int until[2] = {100, 400};
    const double tolerance[2] = {0.032, 0.023};
    DyeLine line;
    double worst[2] = {INFINITY, INFINITY}, amount[2] = {NAN, NAN};
    int t = 0, ready = dye_init(&line, 2 * HALF, 0.5, 86) == 0;
    for (int i = 0; ready && i < HALF; i++) {
        line.count[i] = FULL;
    }
    for (int k = 0; k < 2; k++) {
        if (ready) {
            for (; t < until[k]; t++) {
                dye_step(&line);
            }
            worst[k] = 0;
            for (int i = 0; i < line.sites; i++) {
                double want = dye_front(i - HALF + 0.5, 0.25, t);
                worst[k] = fmax(worst[k], fabs((double)line.count[i] / FULL - want));
            }
            amount[k] = (double)line.crossed[HALF - 1] / FULL;
        }
        CHECK_LE(worst[k], 0.032);
        CHECK_REL(amount[k], sqrt(0.25 * until[k] / acos(-1.0)), tolerance[k]);
        CHECK_REL(dye_front_amount(0.25, until[k]), sqrt(0.25 * until[k] / acos(-1.0)), 1e-14);
    }
    CHECK_REL(amount[1] / amount[0], 2.0, 0.04);
    dye_free(&line);
}

/* S21 and S23: the closed forms obey c_t = D c_xx, and the front is the sum of point sources. */
static void test_dye_solutions_obey_fick(void)
{
    const double d = 0.7, t = 3, x = 1.3, h = 1e-3;
    double c_t = (dye_front(x, d, t + h) - dye_front(x, d, t - h)) / (2 * h);
    double c_xx = (dye_front(x + h, d, t) - 2 * dye_front(x, d, t) + dye_front(x - h, d, t)) / (h * h);
    double c_x = (dye_front(x + h, d, t) - dye_front(x - h, d, t)) / (2 * h);
    CHECK_REL(c_t, d * c_xx, 1e-6);
    CHECK_REL(-c_x, dye_point_source(x, d, t), 1e-6);
    CHECK_REL(dye_front(0, d, t), 0.5, 1e-15);
}

int main(void)
{
    RUN(test_walk_spreads_as_2dt);
    RUN(test_walk_ends_in_a_normal_distribution);
    RUN(test_fick_flux_is_d_times_the_gradient);
    RUN(test_dye_front_matches_the_error_function);
    RUN(test_dye_solutions_obey_fick);
    CHECK_DONE();
}
