/* Heat conduction against theory: docs/theory/04-heat-equation.md (S11, S12). Copper-like units:
 * a rod of 0.5 m with the diffusivity 1.17e-4 m^2/s, times in seconds. */
#include "../src/heat.h"
#include "check.h"

#include <math.h>

static const double LENGTH = 0.5, ALPHA = 1.17e-4;

/* Amplitude of `mode` after `steps` steps at the grid ratio r, starting from 1. */
static double amplitude_after(int n, int mode, double r, long steps)
{
    HeatRod rod;
    double a = NAN;
    if (heat_init(&rod, n, LENGTH, ALPHA) == 0) {
        double dx = LENGTH / n;
        heat_add_mode(&rod, mode, 1);
        for (long i = 0; i < steps; i++) {
            heat_step(&rod, r * dx * dx / ALPHA);
        }
        a = heat_mode_amplitude(&rod, mode);
    }
    heat_free(&rod);
    return a;
}

/* S11: modes 1, 2 and 3 fall to 1 / e in the time 1 / (alpha k^2). */
static void test_heat_sine_modes_decay(void)
{
    const double r = 0.25;
    for (int mode = 1; mode <= 3; mode++) {
        double k = mode * acos(-1.0) / LENGTH, dx = LENGTH / 100;
        long steps = lround(1 / (k * k * r * dx * dx));
        double t = steps * r * dx * dx / ALPHA, want = exp(-ALPHA * k * k * t);
        CHECK_REL(amplitude_after(100, mode, r, steps), want, 1e-3);
        CHECK_REL(heat_decay(ALPHA, k, t), want, 1e-14);
    }
}

/* S11: modes do not mix: the whole profile of a sum of two modes is the sum of their decays. */
static void test_heat_modes_add_up(void)
{
    HeatRod rod;
    double worst = INFINITY, k = acos(-1.0) / LENGTH, dx = LENGTH / 100, dt = 0.25 * dx * dx / ALPHA;
    if (heat_init(&rod, 100, LENGTH, ALPHA) == 0) {
        heat_add_mode(&rod, 1, 40);
        heat_add_mode(&rod, 3, -15);
        for (int i = 0; i < 1000; i++) {
            heat_step(&rod, dt);
        }
        worst = 0;
        for (int i = 0; i <= 100; i++) {
            double x = i * dx, t = 1000 * dt;
            double want = 40 * exp(-ALPHA * k * k * t) * sin(k * x) -
                          15 * exp(-ALPHA * 9 * k * k * t) * sin(3 * k * x);
            worst = fmax(worst, fabs(rod.u[i] - want));
        }
    }
    heat_free(&rod);
    CHECK_LE(worst, 0.04);
}

/* S12: each step multiplies a mode by exactly 1 - 4 r sin^2(m pi / 2n). */
static void test_heat_step_factor(void)
{
    const int modes[3] = {1, 7, 19};
    for (int k = 0; k < 3; k++) {
        double s = sin(modes[k] * acos(-1.0) / 40), factor = 1 - 4 * 0.4 * s * s;
        CHECK_REL(amplitude_after(20, modes[k], 0.4, 10), pow(factor, 10), 1e-10);
        CHECK_REL(heat_step_factor(20, modes[k], 0.4), factor, 1e-13);
    }
}

/* S12: at fixed r the error falls as dx^2. */
static void test_heat_error_falls_as_dx_squared(void)
{
    double want = exp(-acos(-1.0) * acos(-1.0) * 0.1);
    double coarse = amplitude_after(20, 1, 0.25, 160) - want;
    double fine = amplitude_after(40, 1, 0.25, 640) - want;
    CHECK_REL(log2(coarse / fine), 2.0, 0.02);
}

/* S12: r = 1/2 is the limit: just below it the shortest mode dies away, just above it grows. */
static void test_heat_stability_limit(void)
{
    HeatRod rod;
    CHECK(fabs(amplitude_after(20, 19, 0.499, 1000)) < 1);
    CHECK(fabs(amplitude_after(20, 19, 0.51, 1000)) > 1e3);
    CHECK(heat_init(&rod, 20, LENGTH, ALPHA) == 0);
    CHECK_REL(heat_stable_step(&rod), 0.5 * 0.025 * 0.025 / ALPHA, 1e-14);
    heat_free(&rod);
}

int main(void)
{
    RUN(test_heat_sine_modes_decay);
    RUN(test_heat_modes_add_up);
    RUN(test_heat_step_factor);
    RUN(test_heat_error_falls_as_dx_squared);
    RUN(test_heat_stability_limit);
    CHECK_DONE();
}
