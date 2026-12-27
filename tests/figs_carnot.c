/* Figures and measured values of docs/theory/03-carnot.md. */
#include "../src/carnot.h"
#include "../src/svg.h"
#include "figs.h"

#include <stddef.h>
#include <stdio.h>

/* S09: the slow cycle and one at a finite rate in the p, V plane. */
static int cycle(void)
{
    enum { STEPS = 1000, SHOW = 401 };
    static double v[4 * STEPS + 1], p[4 * STEPS + 1], sv[2][SHOW], sp[2][SHOW];
    const double lag[2] = {0, 0.1};
    const char *names[2] = {"infinitely slow", "finite rate, x = 0.1"};
    const char *colors[2] = {"#1f77b4", "#ff9f4a"};
    Series s[2];
    for (int k = 0; k < 2; k++) {
        CarnotEngine e = {500, 300, 5.0 / 3, 2, lag[k]};
        CarnotCycle c;
        if (carnot_run(&e, STEPS, &c, v, p) != 0) {
            return -1;
        }
        for (int j = 0; j < SHOW; j++) {
            sv[k][j] = v[10 * j];
            sp[k][j] = p[10 * j];
        }
        fprintf(values, "| carnot cycle | x = %.1f | Qh %.6f, Qc %.6f, W %.6f, efficiency %.9f "
                        "(theory %.9f, Carnot %.9f), Qh / Th + Qc / Tc = %.3e |\n",
                lag[k], c.heat_hot, c.heat_cold, c.work, c.efficiency, carnot_lagged_efficiency(&e),
                carnot_efficiency(e.hot, e.cold), c.clausius);
        s[k] = (Series){names[k], sv[k], sp[k], SHOW, colors[k], SVG_LINE};
    }
    Chart c = {"Simulated Carnot cycle, 500 and 300, gamma = 5/3", "volume V / V1",
               "pressure p (n R = 1, V1 = 1)", 0, 5, 0, 600, NULL, 0, 5};
    return svg_plot(fig_path("carnot-cycle.svg"), &c, s, 2);
}

/* S10: efficiency against the rate. */
static int rate(void)
{
    enum { N = 11, M = 100 };
    const double lag[N] = {0.001, 0.01, 0.025, 0.05, 0.075, 0.1, 0.125, 0.15, 0.175, 0.2, 0.225};
    static double x[N], y[N], lx[M + 1], ly[M + 1];
    double cx[2] = {0, 0.25}, cy[2] = {carnot_efficiency(500, 300), carnot_efficiency(500, 300)};
    for (int k = 0; k < N; k++) {
        CarnotEngine e = {500, 300, 5.0 / 3, 2, lag[k]};
        CarnotCycle c;
        if (carnot_run(&e, 4000, &c, NULL, NULL) != 0) {
            return -1;
        }
        x[k] = lag[k];
        y[k] = c.efficiency;
        fprintf(values, "| carnot rate | x = %.3f | efficiency %.9f (theory %.9f) |\n", lag[k], y[k],
                carnot_lagged_efficiency(&e));
    }
    for (int j = 0; j <= M; j++) {
        CarnotEngine e = {500, 300, 5.0 / 3, 2, 0.0025 * j};
        lx[j] = e.lag;
        ly[j] = carnot_lagged_efficiency(&e);
    }
    Series s[3] = {{"Carnot: 1 - Tc / Th", cx, cy, 2, "#bdbdbd", SVG_LINE},
                   {"theory at the rate x", lx, ly, M + 1, "#555555", SVG_LINE},
                   {"simulated engine", x, y, N, "#d62728", SVG_DOTS}};
    Chart c = {"Efficiency of an engine at a finite rate", "x = n R nu / kappa", "efficiency W / Qh",
               0, 0.25, 0, 0.6, NULL, 0, 5};
    return svg_plot(fig_path("carnot-rate.svg"), &c, s, 3);
}

int figs_carnot(void)
{
    return cycle() | rate();
}
