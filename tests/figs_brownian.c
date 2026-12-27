/* Figures and measured values of docs/theory/05-brownian-motion.md. */
#include "../src/brownian.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>

static const Colloid SPHERE = {0.5e-6, 1050, 0.890e-3, 298.15};

/* S13: <v(0) v(t)> in units of k_B T / m. */
static int velocity(void)
{
    enum { WALKERS = 100000, K = 20, M = 100 };
    static double x[K + 1], c[K + 1], lx[M + 1], ly[M + 1];
    double tau = brownian_relaxation_time(&SPHERE);
    double heat = BOLTZMANN * SPHERE.temperature / brownian_mass(&SPHERE);
    uint64_t seed = 61;
    for (int w = 0; w < WALKERS; w++) {
        double at = 0, v = brownian_thermal_velocity(&SPHERE, &seed), v0 = v;
        for (int j = 0; j <= K; j++) {
            c[j] += v0 * v / heat / WALKERS;
            brownian_step(&SPHERE, 0, tau / 4, &at, &v, &seed);
        }
    }
    fprintf(values, "| brownian velocity | sphere of 1 um in water | tau = %.4e s, D = %.4e m^2/s |\n",
            tau, brownian_diffusion(&SPHERE));
    for (int j = 0; j <= K; j++) {
        x[j] = 0.25 * j;
        if (j % 4 == 0) {
            fprintf(values, "| brownian velocity | t = %.0f tau | correlation %.4f (theory %.4f) |\n",
                    x[j], c[j], exp(-x[j]));
        }
    }
    for (int j = 0; j <= M; j++) {
        lx[j] = 0.05 * j;
        ly[j] = exp(-lx[j]);
    }
    Series s[2] = {{"exp(-t / tau)", lx, ly, M + 1, "#555555", SVG_LINE},
                   {"100 000 simulated spheres", x, c, K + 1, "#d62728", SVG_DOTS}};
    Chart chart = {"How the velocity is forgotten", "time t / tau", "<v(0) v(t)> m / kT",
                   0, 5, 0, 1.25, NULL, 0, 5};
    return svg_plot(fig_path("brownian-velocity.svg"), &chart, s, 2);
}

/* S14: mean-square displacement on logarithmic axes, in units of tau and D tau. */
static int displacement(void)
{
    enum { WALKERS = 100000, K = 14, M = 120 };
    static double x[K], y[K], lx[M + 1], ly[M + 1];
    double at[K], square[K] = {0}, dx[2] = {-2, 3}, dy[2];
    double tau = brownian_relaxation_time(&SPHERE), unit = brownian_diffusion(&SPHERE) * tau;
    uint64_t seed = 62;
    for (int j = 0; j < K; j++) {
        at[j] = 0.05 * pow(2, j);
    }
    for (int w = 0; w < WALKERS; w++) {
        double pos = 0, v = brownian_thermal_velocity(&SPHERE, &seed);
        for (int j = 0; j < K; j++) {
            brownian_step(&SPHERE, 0, (at[j] - (j > 0 ? at[j - 1] : 0)) * tau, &pos, &v, &seed);
            square[j] += pos * pos / WALKERS;
        }
    }
    for (int j = 0; j < K; j++) {
        x[j] = log10(at[j]);
        y[j] = log10(square[j] / unit);
        fprintf(values, "| brownian msd | t = %.2f tau | <x^2> = %.4e m^2 (theory %.4e, 2 D t = "
                        "%.4e) |\n", at[j], square[j], brownian_msd(&SPHERE, at[j] * tau),
                2 * unit * at[j]);
    }
    for (int j = 0; j <= M; j++) {
        lx[j] = -2 + 5.0 * j / M;
        ly[j] = log10(brownian_msd(&SPHERE, pow(10, lx[j]) * tau) / unit);
    }
    dy[0] = log10(2) + dx[0];
    dy[1] = log10(2) + dx[1];
    Series s[3] = {{"2 D t", dx, dy, 2, "#bdbdbd", SVG_LINE},
                   {"theory", lx, ly, M + 1, "#555555", SVG_LINE},
                   {"100 000 simulated spheres", x, y, K, "#d62728", SVG_DOTS}};
    Chart c = {"From free flight to diffusion", "log10 of t / tau", "log10 of <x^2> / (D tau)",
               -2, 3, -4, 6, NULL, 0, 5};
    return svg_plot(fig_path("brownian-msd.svg"), &c, s, 3);
}

/* S14: five paths with the spread +-sqrt(2 D t). */
static int paths(void)
{
    enum { WALKERS = 5, STEPS = 400 };
    const char *names[WALKERS] = {"sphere 1", "sphere 2", "sphere 3", "sphere 4", "sphere 5"};
    const char *colors[WALKERS] = {"#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff9f4a"};
    static double t[STEPS + 1], y[WALKERS][STEPS + 1], up[STEPS + 1], down[STEPS + 1];
    double tau = brownian_relaxation_time(&SPHERE), d = brownian_diffusion(&SPHERE);
    uint64_t seed = 63;
    Series s[WALKERS + 2];
    for (int w = 0; w < WALKERS; w++) {
        double x = 0, v = brownian_thermal_velocity(&SPHERE, &seed);
        for (int i = 0; i <= STEPS; i++) {
            t[i] = i;
            y[w][i] = x * 1e9;
            brownian_step(&SPHERE, 0, tau, &x, &v, &seed);
        }
        s[2 + w] = (Series){names[w], t, y[w], STEPS + 1, colors[w], SVG_LINE};
    }
    for (int i = 0; i <= STEPS; i++) {
        up[i] = sqrt(2 * d * i * tau) * 1e9;
        down[i] = -up[i];
    }
    fprintf(values, "| brownian paths | t = %d tau = %.3e s | sqrt(2 D t) = %.3f nm |\n", STEPS,
            STEPS * tau, up[STEPS]);
    s[0] = (Series){"+sqrt(2 D t)", t, up, STEPS + 1, "#9a9a9a", SVG_LINE};
    s[1] = (Series){"-sqrt(2 D t)", t, down, STEPS + 1, "#9a9a9a", SVG_LINE};
    Chart c = {"Paths of five spheres", "time t / tau", "position x (nm)", 0, STEPS, -16, 24,
               NULL, 0, 5};
    return svg_plot(fig_path("brownian-paths.svg"), &c, s, WALKERS + 2);
}

/* S15: D measured from the slope for five radii. */
static int radius(void)
{
    enum { WALKERS = 20000, K = 5 };
    const double a[K] = {0.1e-6, 0.125e-6, 0.2e-6, 0.3e-6, 0.5e-6};
    double x[K], y[K], lx[2] = {0, 12}, ly[2] = {0, 0};
    for (int k = 0; k < K; k++) {
        Colloid c = SPHERE;
        c.radius = a[k];
        double tau = brownian_relaxation_time(&c), early = 0, late = 0;
        uint64_t seed = 70 + (uint64_t)k;
        for (int w = 0; w < WALKERS; w++) {
            double pos = 0, v = brownian_thermal_velocity(&c, &seed);
            brownian_step(&c, 0, 20 * tau, &pos, &v, &seed);
            early += pos * pos / WALKERS;
            brownian_step(&c, 0, 980 * tau, &pos, &v, &seed);
            late += pos * pos / WALKERS;
        }
        x[k] = 1e-6 / a[k];
        y[k] = (late - early) / (980 * tau) / 2 * 1e12;
        fprintf(values, "| brownian radius | a = %.3f um | D = %.4f um^2/s (theory %.4f) |\n",
                a[k] * 1e6, y[k], brownian_diffusion(&c) * 1e12);
        ly[1] = brownian_diffusion(&c) * 1e12 * a[k] * 1e6 * lx[1];
    }
    Series s[2] = {{"kT / (6 pi eta a)", lx, ly, 2, "#555555", SVG_LINE},
                   {"half the slope of <x^2>", x, y, K, "#d62728", SVG_DOTS}};
    Chart c = {"Diffusion of spheres in water at 25 C", "1 / a (1/um)", "D (um^2/s)", 0, 12, 0, 4,
               NULL, 0, 4};
    return svg_plot(fig_path("brownian-radius.svg"), &c, s, 2);
}

int figs_brownian(void)
{
    return velocity() | displacement() | paths() | radius();
}
