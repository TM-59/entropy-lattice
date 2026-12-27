/* Figures and measured values of docs/theory/06-van-der-waals.md. */
#include "../src/svg.h"
#include "../src/vdw.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>

static const Vdw CO2 = {0.3657, 4.284e-5};

/* S16: isotherms of carbon dioxide in bar and cm^3/mol. */
static int isotherms(void)
{
    enum { K = 5, M = 300 };
    const double t[K] = {260, 280, 304.206, 330, 360};
    const char *names[K + 1] = {"260 K", "280 K", "304.2 K, critical", "330 K", "360 K",
                                "critical point found"};
    const char *colors[K] = {"#1f77b4", "#6baed6", "#555555", "#ff9f4a", "#d62728"};
    static double x[M + 1], y[K][M + 1];
    Series s[K + 1];
    VdwCritical c = vdw_critical(&CO2);
    double cx = c.volume * 1e6, cy = c.pressure * 1e-5;
    for (int k = 0; k < K; k++) {
        for (int j = 0; j <= M; j++) {
            x[j] = 58 + 442.0 * j / M;
            y[k][j] = vdw_pressure(&CO2, x[j] * 1e-6, t[k]) * 1e-5;
        }
        s[k] = (Series){names[k], x, y[k], M + 1, colors[k], SVG_LINE};
    }
    s[K] = (Series){names[K], &cx, &cy, 1, "#000000", SVG_DOTS};
    fprintf(values, "| vdw isotherms | critical point found, a = 0.3657, b = 4.284e-5 | T %.4f K, V "
                    "%.4f cm^3/mol, p %.4f bar (8a/27Rb %.4f, 3b %.4f, a/27b^2 %.4f) |\n",
            c.temperature, cx, cy, 8 * CO2.a / (27 * GAS_CONSTANT * CO2.b), 3 * CO2.b * 1e6,
            CO2.a / (27 * CO2.b * CO2.b) * 1e-5);
    Chart chart = {"Van der Waals isotherms of carbon dioxide", "molar volume (cm^3/mol)",
                   "pressure (bar)", 0, 500, 0, 200, NULL, 0, 5};
    return svg_plot(fig_path("vdw-isotherms.svg"), &chart, s, K + 1);
}

/* S17: the largest slope of the isotherm, by a scan over V, against the temperature. */
static int critical(void)
{
    enum { K = 13 };
    double x[K], y[K];
    VdwCritical c = vdw_critical(&CO2);
    for (int k = 0; k < K; k++) {
        double best = -INFINITY;
        x[k] = 0.94 + 0.01 * k;
        for (int j = 1; j < 20000; j++) {
            double v = CO2.b * (1.5 + 2.5 * j / 20000);
            best = fmax(best, vdw_slope(&CO2, v, x[k] * c.temperature));
        }
        y[k] = best * c.volume / c.pressure;
        fprintf(values, "| vdw critical | T = %.2f Tc | largest slope %.5f pc / Vc |\n", x[k], y[k]);
    }
    Series s[1] = {{"largest dp/dV on the isotherm", x, y, K, "#d62728", SVG_DOTS}};
    Chart chart = {"The rising part of the isotherm ends at Tc", "T / Tc", "dp/dV (pc / Vc)",
                   0.93, 1.08, -0.6, 0.6, "Tc", 1, 5};
    return svg_plot(fig_path("vdw-critical.svg"), &chart, s, 1);
}

/* S18: binodal and spinodal with published points. */
static int coexistence(void)
{
    enum { M = 200, P = 4 };
    /* T / Tc, V of the liquid, V of the gas: Johnston 2014, Table IV */
    const double table[P][3] = {{0.80, 0.5174, 4.172}, {0.90, 0.6034, 2.349},
                                {0.95, 0.6841, 1.727}, {0.99, 0.8309, 1.243}};
    static double bx[2 * M + 1], by[2 * M + 1], sx[2 * M + 1], sy[2 * M + 1];
    double px[2 * P], py[2 * P];
    VdwCritical c = vdw_critical(&CO2);
    bx[M] = sx[M] = 1;
    by[M] = sy[M] = 1;
    for (int j = 0; j < M; j++) {
        /* denser near the top, where the curves are flat */
        double t = 1 - 0.25 * pow((M - j) / (double)M, 2), vl, vg;
        VdwCoexistence e;
        if (vdw_coexistence(&CO2, t * c.temperature, &e) != 0 ||
            vdw_spinodal(&CO2, t * c.temperature, &vl, &vg) != 0) {
            return -1;
        }
        bx[j] = e.liquid / c.volume;
        bx[2 * M - j] = e.gas / c.volume;
        sx[j] = vl / c.volume;
        sx[2 * M - j] = vg / c.volume;
        by[j] = by[2 * M - j] = sy[j] = sy[2 * M - j] = t;
    }
    for (int k = 0; k < P; k++) {
        VdwCoexistence e;
        if (vdw_coexistence(&CO2, table[k][0] * c.temperature, &e) != 0) {
            return -1;
        }
        px[2 * k] = table[k][1];
        py[2 * k] = table[k][0];
        px[2 * k + 1] = table[k][2];
        py[2 * k + 1] = table[k][0];
        fprintf(values, "| vdw coexistence | T = %.2f Tc | p %.5f pc, liquid %.5f Vc (table %.4f), gas "
                        "%.5f Vc (table %.3f) |\n", table[k][0], e.pressure / c.pressure,
                e.liquid / c.volume, table[k][1], e.gas / c.volume, table[k][2]);
    }
    Series s[3] = {{"limits of the unstable part", sx, sy, 2 * M + 1, "#bdbdbd", SVG_LINE},
                   {"liquid and gas, equal areas", bx, by, 2 * M + 1, "#1f77b4", SVG_LINE},
                   {"Johnston 2014, Table IV", px, py, 2 * P, "#d62728", SVG_DOTS}};
    Chart chart = {"Liquid and gas below the critical point", "volume V / Vc", "temperature T / Tc",
                   0, 5, 0.75, 1.1, NULL, 0, 5};
    return svg_plot(fig_path("vdw-coexistence.svg"), &chart, s, 3);
}

/* S18: the density difference against the distance from the critical point. */
static int density_gap(void)
{
    enum { K = 11 };
    double x[K], y[K], lx[2] = {-5, 0}, ly[2];
    VdwCritical c = vdw_critical(&CO2);
    for (int k = 0; k < K; k++) {
        VdwCoexistence e;
        double below = pow(10, -5 + 0.4 * k);
        if (vdw_coexistence(&CO2, (1 - below) * c.temperature, &e) != 0) {
            return -1;
        }
        double gap = c.volume / e.liquid - c.volume / e.gas;
        x[k] = log10(below);
        y[k] = log10(gap);
        fprintf(values, "| vdw density gap | 1 - T / Tc = %.3e | (nl - ng) / nc = %.6f, over the "
                        "square root %.5f |\n", below, gap, gap / sqrt(below));
    }
    for (int i = 0; i < 2; i++) {
        ly[i] = log10(4) + 0.5 * lx[i];
    }
    Series s[2] = {{"4 (1 - T / Tc)^(1/2)", lx, ly, 2, "#555555", SVG_LINE},
                   {"from equal areas", x, y, K, "#d62728", SVG_DOTS}};
    Chart chart = {"Density difference of liquid and gas", "log10 of 1 - T / Tc",
                   "log10 of (nl - ng) / nc", -5, 0, -2, 2, NULL, 0, 5};
    return svg_plot(fig_path("vdw-density-gap.svg"), &chart, s, 2);
}

int figs_vdw(void)
{
    return isotherms() | critical() | coexistence() | density_gap();
}
