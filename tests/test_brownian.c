/* Brownian motion against theory: docs/theory/05-brownian-motion.md (S13-S15). A polystyrene
 * sphere of 1 um diameter in water at 25 C; the expected values are computed here from the SI
 * constants, not by the model. */
#include "../src/brownian.h"
#include "../src/rng.h"
#include "check.h"

#include <math.h>

enum { WALKERS = 100000 };

static const Colloid SPHERE = {0.5e-6, 1050, 0.890e-3, 298.15};
static const double KT = 1.380649e-23 * 298.15;

static double friction(void)
{
    return 6 * acos(-1.0) * 0.890e-3 * 0.5e-6;
}

static double mass(void)
{
    return 4.0 / 3 * acos(-1.0) * 0.125e-18 * 1050;
}

typedef struct {
    double x, x2, x4, v2, vv; /* means of x, x^2, x^4, v^2 and v(0) v(t) */
} Means;

/* Walk every sphere from x = 0 with a thermal velocity and average at two numbers of steps. */
static void walk(double force, double dt, const int at[2], uint64_t seed, Means out[2])
{
    out[0] = out[1] = (Means){0};
    for (int w = 0; w < WALKERS; w++) {
        double x = 0, v = brownian_thermal_velocity(&SPHERE, &seed), v0 = v;
        for (int i = 1; i <= at[1]; i++) {
            brownian_step(&SPHERE, force, dt, &x, &v, &seed);
            for (int k = 0; k < 2; k++) {
                if (i == at[k]) {
                    out[k].x += x / WALKERS;
                    out[k].x2 += x * x / WALKERS;
                    out[k].x4 += x * x * x * x / WALKERS;
                    out[k].v2 += v * v / WALKERS;
                    out[k].vv += v0 * v / WALKERS;
                }
            }
        }
    }
}

/* The normal numbers that drive the walk: mean 0, variance 1, fourth moment 3. */
static void test_rng_normal_moments(void)
{
    enum { N = 1000000 };
    uint64_t state = 5;
    double m1 = 0, m2 = 0, m4 = 0;
    for (int i = 0; i < N; i++) {
        double z = rng_normal(&state);
        m1 += z / N;
        m2 += z * z / N;
        m4 += z * z * z * z / N;
    }
    CHECK_LE(fabs(m1), 0.004);
    CHECK_REL(m2, 1.0, 0.006);
    CHECK_REL(m4, 3.0, 0.014);
}

/* S13: equipartition holds and the velocity is forgotten as exp(-t / tau). */
static void test_brownian_velocity(void)
{
    const int at[2] = {10, 20};
    double tau = mass() / friction();
    Means m[2];
    walk(0, tau / 10, at, 51, m);
    CHECK_REL(m[1].v2, KT / mass(), 0.02);
    CHECK_LE(fabs(m[0].vv / (KT / mass()) - exp(-1)), 0.015);
    CHECK_LE(fabs(m[1].vv / (KT / mass()) - exp(-2)), 0.015);
    CHECK_REL(brownian_relaxation_time(&SPHERE), tau, 1e-14);
}

/* S14: from ballistic to diffusive, with small steps and with one large step. */
static void test_brownian_msd_does_not_depend_on_the_step(void)
{
    const int fine[2] = {2, 50}, once[2] = {1, 1};
    double tau = mass() / friction(), d = KT / friction();
    Means m[2];
    walk(0, tau / 10, fine, 52, m);
    double early = 2 * d * (0.2 * tau - tau * (1 - exp(-0.2)));
    double late = 2 * d * (5 * tau - tau * (1 - exp(-5)));
    CHECK_REL(m[0].x2, early, 0.02);
    CHECK_REL(m[1].x2, late, 0.02);
    walk(0, 5 * tau, once, 53, m);
    CHECK_REL(m[1].x2, late, 0.02);
    CHECK_REL(brownian_msd(&SPHERE, 0.2 * tau), early, 1e-12);
    CHECK_REL(brownian_msd(&SPHERE, 5 * tau), late, 1e-12);
}

/* S14 and S15: at late times the mean-square displacement grows with the slope 2D, D = k_B T /
 * (6 pi eta a), and the displacements are normal. */
static void test_brownian_msd_slope_is_2d(void)
{
    const int at[2] = {40, 200};
    double tau = mass() / friction(), dt = tau / 2, d = KT / friction();
    Means m[2];
    walk(0, dt, at, 54, m);
    CHECK_REL((m[1].x2 - m[0].x2) / (160 * dt), 2 * d, 0.022);
    CHECK_REL(m[1].x4 / (m[1].x2 * m[1].x2), 3.0, 0.021);
    CHECK_REL(brownian_diffusion(&SPHERE), d, 1e-14);
}

/* S15: the mobility measured with a force and the diffusion measured without one give
 * D / mobility = k_B T. */
static void test_einstein_relation(void)
{
    const int at[2] = {40, 200};
    double tau = mass() / friction(), dt = tau / 2, span = 160 * dt;
    double force = 50 * KT / sqrt(2 * KT / friction() * 200 * dt);
    Means pushed[2], left[2];
    walk(force, dt, at, 55, pushed);
    walk(0, dt, at, 56, left);
    double mobility = (pushed[1].x - pushed[0].x) / span / force;
    double diffusion = (left[1].x2 - left[0].x2) / span / 2;
    CHECK_REL(mobility, 1 / friction(), 0.001);
    CHECK_REL(diffusion / mobility, KT, 0.022);
}

int main(void)
{
    RUN(test_rng_normal_moments);
    RUN(test_brownian_velocity);
    RUN(test_brownian_msd_does_not_depend_on_the_step);
    RUN(test_brownian_msd_slope_is_2d);
    RUN(test_einstein_relation);
    CHECK_DONE();
}
