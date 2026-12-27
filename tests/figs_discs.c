/* Figures and measured values of docs/theory/02-maxwell-boltzmann.md. */
#include "../src/discs.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>

enum { N = 400 };

/* A gas at T = 1 whose discs cover the share eta of the unit box. */
static int gas(Discs *g, double eta, uint64_t seed)
{
    return discs_init(g, N, 1, sqrt(eta / (N * acos(-1.0))), sqrt(2), seed);
}

/* S06: the discs after 20 collisions each, with their paths over the next 0.02 time units. */
static int box(void)
{
    const double side = 460, at = 20;
    Discs g;
    FILE *fp = fopen(fig_path("discs-box.svg"), "w");
    if (!fp || gas(&g, 0.01, 21) != 0) {
        return -1;
    }
    discs_run(&g, 20L * N / 2);
    fprintf(fp, "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 500 500\" width=\"500\" "
                "height=\"500\">\n<rect width=\"500\" height=\"500\" fill=\"#ffffff\"/>\n"
                "<rect x=\"%.0f\" y=\"%.0f\" width=\"%.0f\" height=\"%.0f\" fill=\"#f4f1e8\" "
                "stroke=\"#888\"/>\n", at, at, side, side);
    for (int i = 0; i < N; i++) {
        double x = at + side * g.x[i], y = at + side * g.y[i];
        fprintf(fp, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"#d62728\" "
                    "stroke-width=\"0.8\"/>\n<circle cx=\"%.1f\" cy=\"%.1f\" r=\"%.2f\" "
                    "fill=\"#1d2a3a\"/>\n",
                x, y, x + side * 0.02 * g.vx[i], y + side * 0.02 * g.vy[i], x, y, side * g.radius);
    }
    fprintf(values, "| discs box | %ld collisions | energy %.12f (start %d) |\n", g.hits,
            discs_energy(&g), N);
    discs_free(&g);
    fprintf(fp, "</svg>\n");
    return fclose(fp) == 0 ? 0 : -1;
}

/* S07: histogram of 20 000 speeds with the density. */
static int speeds(void)
{
    enum { SNAP = 50, BINS = 20, M = 200 };
    const double width = 0.25;
    static double speed[N * SNAP], bx[BINS], by[BINS], lx[M + 1], ly[M + 1];
    Discs g;
    if (gas(&g, 0.01, 22) != 0) {
        return -1;
    }
    discs_run(&g, 20L * N / 2);
    for (int k = 0; k < SNAP; k++) {
        discs_run(&g, 10L * N / 2);
        for (int i = 0; i < N; i++) {
            speed[k * N + i] = hypot(g.vx[i], g.vy[i]);
        }
    }
    discs_free(&g);
    for (int b = 0; b < BINS; b++) {
        int count = 0;
        for (int i = 0; i < N * SNAP; i++) {
            count += speed[i] >= b * width && speed[i] < (b + 1) * width;
        }
        bx[b] = (b + 0.5) * width;
        by[b] = count / (N * SNAP * width);
        fprintf(values, "| discs speeds | %.2f <= v < %.2f | %d of %d (theory %.1f) |\n", b * width,
                (b + 1) * width, count, N * SNAP,
                N * SNAP * (maxwell_speed_cdf((b + 1) * width, 1) - maxwell_speed_cdf(b * width, 1)));
    }
    for (int j = 0; j <= M; j++) {
        lx[j] = 0.025 * j;
        ly[j] = maxwell_speed_density(lx[j], 1);
    }
    fprintf(values, "| discs speeds | 20 bins of equal probability | chi-squared %.2f (19 degrees of "
                    "freedom, 99.9 %% point 43.82) |\n",
            maxwell_chi_squared(speed, N * SNAP, 1, 20));
    Series s[2] = {{"Maxwell-Boltzmann, T = 1", lx, ly, M + 1, "#d62728", SVG_LINE},
                   {"20 000 speeds of the gas", bx, by, BINS, "#1f77b4", SVG_DOTS}};
    Chart c = {"Speeds of the relaxed hard-disc gas", "speed v", "probability density",
               0, 5, 0, 0.8, "all speeds at the start", sqrt(2), 5};
    return svg_plot(fig_path("discs-speeds.svg"), &c, s, 2);
}

/* S07: <v^4> / <v^2>^2 against collisions per disc, averaged over 20 gases. */
static int relaxation(void)
{
    enum { GASES = 20, M = 32 };
    static double x[M + 1], y[M + 1];
    double lx[2] = {0, 16}, ly[2] = {2.0 * N / (N + 1), 2.0 * N / (N + 1)};
    for (int k = 0; k < GASES; k++) {
        Discs g;
        if (gas(&g, 0.01, 30 + (uint64_t)k) != 0) {
            return -1;
        }
        for (int j = 0; j <= M; j++) {
            double fourth = 0, second = 2 * discs_energy(&g) / N;
            for (int i = 0; i < N; i++) {
                fourth += pow(g.vx[i] * g.vx[i] + g.vy[i] * g.vy[i], 2) / N;
            }
            x[j] = 0.5 * j;
            y[j] += fourth / (second * second) / GASES;
            discs_run(&g, N / 4);
        }
        discs_free(&g);
    }
    for (int j = 0; j <= M; j += 4) {
        fprintf(values, "| discs relaxation | %.0f collisions per disc | <v^4> / <v^2>^2 = %.4f "
                        "(relaxed %.4f) |\n", x[j], y[j], ly[0]);
    }
    Series s[2] = {{"relaxed: 2N / (N + 1)", lx, ly, 2, "#555555", SVG_LINE},
                   {"mean of 20 gases", x, y, M + 1, "#1f77b4", SVG_DOTS}};
    Chart c = {"Relaxation of the speeds", "collisions per disc", "<v^4> / <v^2>^2", 0, 16, 0.8, 2.8,
               NULL, 0, 4};
    return svg_plot(fig_path("discs-relaxation.svg"), &c, s, 2);
}

/* S08: pA / NT against the covered share eta. */
static int pressure(void)
{
    enum { K = 7, M = 60 };
    const double eta[K] = {0.01, 0.025, 0.05, 0.1, 0.15, 0.2, 0.25};
    static double x[K], z[K], lx[M + 1], lz[M + 1];
    double ix[2] = {0, 0.3}, iz[2] = {1, 1};
    for (int k = 0; k < K; k++) {
        Discs g;
        if (gas(&g, eta[k], 41 + (uint64_t)k) != 0) {
            return -1;
        }
        discs_run(&g, 20L * N / 2);
        discs_reset_counters(&g);
        discs_run(&g, 600L * N / 2);
        double inner = 1 - 2 * g.radius;
        x[k] = eta[k] / (inner * inner);
        z[k] = discs_compressibility(&g);
        fprintf(values, "| discs pressure | eta = %.4f | pA / NT = %.4f (1 + 2 eta = %.4f, Henderson "
                        "%.4f) |\n", x[k], z[k], 1 + 2 * x[k],
                (1 + x[k] * x[k] / 8) / pow(1 - x[k], 2));
        discs_free(&g);
    }
    for (int j = 0; j <= M; j++) {
        lx[j] = 0.005 * j;
        lz[j] = (1 + lx[j] * lx[j] / 8) / pow(1 - lx[j], 2);
    }
    Series s[3] = {{"ideal gas", ix, iz, 2, "#bdbdbd", SVG_LINE},
                   {"Henderson 1975", lx, lz, M + 1, "#555555", SVG_LINE},
                   {"measured at the walls", x, z, K, "#d62728", SVG_DOTS}};
    Chart c = {"Pressure of the hard-disc gas", "covered share eta", "pA / NT", 0, 0.3, 0.8, 2.8,
               NULL, 0, 5};
    return svg_plot(fig_path("discs-pressure.svg"), &c, s, 3);
}

int figs_discs(void)
{
    return box() | speeds() | relaxation() | pressure();
}
