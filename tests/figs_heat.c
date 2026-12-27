/* Figures and measured values of docs/theory/04-heat-equation.md. */
#include "../src/heat.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>

static const double LENGTH = 0.5, ALPHA = 1.17e-4;

static double wave_number(int mode)
{
    return mode * acos(-1.0) / LENGTH;
}

/* S11: amplitudes of three modes, each in its own rod of 100 intervals, r = 1/4. */
static int decay(void)
{
    enum { DOTS = 17, M = 160 };
    const char *names[6] = {"mode 1, theory", "mode 2, theory", "mode 3, theory",
                            "mode 1, simulated", "mode 2, simulated", "mode 3, simulated"};
    const char *colors[3] = {"#1f77b4", "#d62728", "#2ca02c"};
    static double x[3][DOTS], y[3][DOTS], lx[3][M + 1], ly[3][M + 1];
    Series s[6];
    for (int m = 0; m < 3; m++) {
        HeatRod rod;
        if (heat_init(&rod, 100, LENGTH, ALPHA) != 0) {
            return -1;
        }
        double k = wave_number(m + 1), dt = heat_stable_step(&rod) / 2, t = 0;
        heat_add_mode(&rod, m + 1, 1);
        for (int j = 0; j < DOTS; j++) {
            for (; t < 25.0 * j; t += dt) {
                heat_step(&rod, dt);
            }
            x[m][j] = t;
            y[m][j] = heat_mode_amplitude(&rod, m + 1);
            if (j % 4 == 0) {
                fprintf(values, "| heat decay | mode %d, t = %.2f s | amplitude %.6f (theory %.6f) |\n",
                        m + 1, t, y[m][j], heat_decay(ALPHA, k, t));
            }
        }
        for (int j = 0; j <= M; j++) {
            lx[m][j] = 2.5 * j;
            ly[m][j] = heat_decay(ALPHA, k, lx[m][j]);
        }
        s[m] = (Series){names[m], lx[m], ly[m], M + 1, colors[m], SVG_LINE};
        s[3 + m] = (Series){names[3 + m], x[m], y[m], DOTS, colors[m], SVG_DOTS};
        heat_free(&rod);
    }
    Chart c = {"Decay of sine modes in a rod of 0.5 m", "time t (s)", "amplitude", 0, 400, 0, 1.2,
               NULL, 0, 4};
    return svg_plot(fig_path("heat-decay.svg"), &c, s, 6);
}

/* S11: profiles of 40 sin k1 x - 15 sin k3 x. */
static int profiles(void)
{
    enum { TIMES = 4, N = 100, SHOW = 26 };
    const double at[TIMES] = {0, 20, 80, 240};
    const char *names[2 * TIMES] = {"t = 0 s, simulated", "t = 20 s, simulated",
                                    "t = 80 s, simulated", "t = 240 s, simulated",
                                    "t = 0 s, theory", "t = 20 s, theory", "t = 80 s, theory",
                                    "t = 240 s, theory"};
    const char *colors[TIMES] = {"#555555", "#d62728", "#ff9f4a", "#1f77b4"};
    static double x[SHOW], y[TIMES][SHOW], lx[N + 1], ly[TIMES][N + 1];
    double k1 = wave_number(1), k3 = wave_number(3), t = 0;
    Series s[2 * TIMES];
    HeatRod rod;
    if (heat_init(&rod, N, LENGTH, ALPHA) != 0) {
        return -1;
    }
    double dt = heat_stable_step(&rod) / 2;
    heat_add_mode(&rod, 1, 40);
    heat_add_mode(&rod, 3, -15);
    for (int j = 0; j < TIMES; j++) {
        double worst = 0;
        for (; t < at[j]; t += dt) {
            heat_step(&rod, dt);
        }
        for (int i = 0; i <= N; i++) {
            lx[i] = LENGTH * i / N;
            ly[j][i] = 40 * heat_decay(ALPHA, k1, t) * sin(k1 * lx[i]) -
                       15 * heat_decay(ALPHA, k3, t) * sin(k3 * lx[i]);
            worst = fmax(worst, fabs(rod.u[i] - ly[j][i]));
            if (i % 4 == 0) {
                x[i / 4] = lx[i];
                y[j][i / 4] = rod.u[i];
            }
        }
        fprintf(values, "| heat profiles | t = %.2f s | middle %.4f, largest difference from theory "
                        "%.2e |\n", t, rod.u[N / 2], worst);
        s[j] = (Series){names[j], x, y[j], SHOW, colors[j], SVG_DOTS};
        s[TIMES + j] = (Series){names[TIMES + j], lx, ly[j], N + 1, colors[j], SVG_LINE};
    }
    heat_free(&rod);
    Chart c = {"Temperature along the rod", "position x (m)", "temperature above the ends (K)",
               0, LENGTH, -25, 100, NULL, 0, 5};
    return svg_plot(fig_path("heat-profiles.svg"), &c, s, 2 * TIMES);
}

/* S12: relative error of mode 1 at alpha k^2 t = pi^2 / 10, r = 1/4. */
static int convergence(void)
{
    enum { K = 5 };
    double x[K], y[K], lx[2], ly[2], want = exp(-acos(-1.0) * acos(-1.0) / 10);
    for (int j = 0; j < K; j++) {
        int n = 10 << j;
        HeatRod rod;
        if (heat_init(&rod, n, LENGTH, ALPHA) != 0) {
            return -1;
        }
        heat_add_mode(&rod, 1, 1);
        for (int i = 0; i < 40 << (2 * j); i++) {
            heat_step(&rod, heat_stable_step(&rod) / 2);
        }
        double error = fabs(heat_mode_amplitude(&rod, 1) / want - 1);
        x[j] = log2(n);
        y[j] = log10(error);
        fprintf(values, "| heat convergence | %d intervals | relative error %.3e |\n", n, error);
        heat_free(&rod);
    }
    lx[0] = 3;
    lx[1] = 8;
    for (int i = 0; i < 2; i++) {
        ly[i] = y[K - 1] - 2 * (lx[i] - x[K - 1]) * log10(2);
    }
    Series s[2] = {{"slope 2", lx, ly, 2, "#555555", SVG_LINE},
                   {"simulated mode 1", x, y, K, "#d62728", SVG_DOTS}};
    Chart c = {"Error of the explicit scheme at r = 1/4", "log2 of the number of intervals",
               "log10 of the relative error", 3, 8, -5, 0, NULL, 0, 5};
    return svg_plot(fig_path("heat-convergence.svg"), &c, s, 2);
}

/* S12: mode 19 of 20 intervals on both sides of r = 1/2. */
static int stability(void)
{
    enum { STEPS = 60, SHOW = 21 };
    const double ratio[2] = {0.51, 0.49};
    const char *names[4] = {"r = 0.51, |g|^j", "r = 0.49, |g|^j", "r = 0.51, simulated",
                            "r = 0.49, simulated"};
    const char *colors[2] = {"#d62728", "#1f77b4"};
    static double x[SHOW], y[2][SHOW], lx[STEPS + 1], ly[2][STEPS + 1];
    Series s[4];
    for (int k = 0; k < 2; k++) {
        HeatRod rod;
        double g = fabs(heat_step_factor(20, 19, ratio[k]));
        if (heat_init(&rod, 20, LENGTH, ALPHA) != 0) {
            return -1;
        }
        double dt = 2 * ratio[k] * heat_stable_step(&rod);
        heat_add_mode(&rod, 19, 1);
        for (int j = 0; j <= STEPS; j++) {
            if (j % 3 == 0) {
                x[j / 3] = j;
                y[k][j / 3] = fabs(heat_mode_amplitude(&rod, 19));
            }
            lx[j] = j;
            ly[k][j] = pow(g, j);
            heat_step(&rod, dt);
        }
        heat_free(&rod);
        fprintf(values, "| heat stability | r = %.2f, %d steps | amplitude %.6f (|g|^j = %.6f) |\n",
                ratio[k], STEPS, y[k][SHOW - 1], ly[k][STEPS]);
        s[k] = (Series){names[k], lx, ly[k], STEPS + 1, colors[k], SVG_LINE};
        s[2 + k] = (Series){names[2 + k], x, y[k], SHOW, colors[k], SVG_DOTS};
    }
    Chart c = {"The shortest wave on 20 intervals", "step j", "amplitude of mode 19",
               0, STEPS, 0, 8, NULL, 0, 4};
    return svg_plot(fig_path("heat-stability.svg"), &c, s, 4);
}

int figs_heat(void)
{
    return decay() | profiles() | convergence() | stability();
}
