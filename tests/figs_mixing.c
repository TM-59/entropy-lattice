/* Figures and measured values of docs/theory/07-entropy-of-mixing.md. */
#include "../src/mixing.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>

/* S19: ln W / N against the composition of two kinds. */
static int composition(void)
{
    enum { M = 200, SHOW = 21 };
    const int sites[3] = {10, 40, 1000};
    const char *names[3] = {"counted, 10 sites", "counted, 40 sites", "counted, 1000 sites"};
    const char *colors[3] = {"#ff9f4a", "#2ca02c", "#1f77b4"};
    static double lx[M + 1], ly[M + 1], x[3][SHOW], y[3][SHOW], row[1001];
    Series s[4];
    for (int i = 0; i <= M; i++) {
        double pair[2] = {(double)i / M, 1 - (double)i / M};
        lx[i] = pair[0];
        ly[i] = mixing_entropy(2, pair);
    }
    s[0] = (Series){"-x ln x - (1 - x) ln(1 - x)", lx, ly, M + 1, "#d62728", SVG_LINE};
    for (int j = 0; j < 3; j++) {
        int dots = sites[j] < SHOW ? sites[j] + 1 : SHOW;
        mixing_log_binomials(sites[j], row);
        for (int i = 0; i < dots; i++) {
            int k = i * (sites[j] / (dots - 1));
            x[j][i] = (double)k / sites[j];
            y[j][i] = row[k] / sites[j];
        }
        fprintf(values, "| mixing composition | %d sites, x = 0.5 | ln W / N = %.6f (ln 2 = %.6f) |\n",
                sites[j], row[sites[j] / 2] / sites[j], log(2));
        s[1 + j] = (Series){names[j], x[j], y[j], dots, colors[j], SVG_DOTS};
    }
    Chart c = {"Entropy of mixing two kinds", "fraction x of the first kind",
               "entropy per particle (k_B)", 0, 1, 0, 0.8, NULL, 0, 4};
    return svg_plot(fig_path("mixing-composition.svg"), &c, s, 4);
}

/* S19: what the count of N sites falls short of the formula. */
static int finite_size(void)
{
    enum { K = 9, M = 100 };
    static double x[2][K], y[2][K], lx[M + 1], ly[2][M + 1];
    const char *names[4] = {"two kinds, counted", "three kinds, counted", "two kinds, correction",
                            "three kinds, correction"};
    const char *colors[2] = {"#1f77b4", "#d62728"};
    Series s[4];
    for (int j = 0; j < 2; j++) {
        int kinds = 2 + j;
        for (int i = 0; i < K; i++) {
            int each = 3 << i, count[3] = {each, each, each}, n = kinds * each;
            double ideal = n * log(kinds), counted = mixing_log_states(kinds, count);
            x[j][i] = log10(n);
            y[j][i] = log10(1 - counted / ideal);
            fprintf(values, "| mixing finite size | %d kinds, N = %d | ln W = %.4f, formula %.4f, "
                            "short by %.3f %% |\n", kinds, n, counted, ideal,
                    100 * (1 - counted / ideal));
        }
        for (int i = 0; i <= M; i++) {
            double n = pow(10, 0.5 + 3.0 * i / M);
            double correction = ((kinds - 1) * log(2 * acos(-1.0) * n) - kinds * log(kinds)) / 2;
            lx[i] = log10(n);
            ly[j][i] = log10(correction / (n * log(kinds)));
        }
        s[j] = (Series){names[j], x[j], y[j], K, colors[j], SVG_DOTS};
        s[2 + j] = (Series){names[2 + j], lx, ly[j], M + 1, colors[j], SVG_LINE};
    }
    Chart c = {"What the count falls short of the formula", "log10 of the number of particles N",
               "log10 of the missing part", 0.5, 3.5, -3, 0, NULL, 0, 6};
    return svg_plot(fig_path("mixing-finite-size.svg"), &c, s, 4);
}

/* The fraction of kind 1 at the position x (in columns of `length`) that spread for the time t with
 * the diffusion coefficient d from the left half between closed walls. */
static double spread(double x, double length, double d, double t)
{
    double sum = 0.5, sign = 1;
    for (int k = 1; k < 200; k += 2, sign = -sign) {
        double q = k * acos(-1.0) / length;
        sum += 2 * sign / (k * acos(-1.0)) * cos(q * x) * exp(-d * q * q * t);
    }
    return fmin(1, fmax(0, sum));
}

/* The expected entropy of a column of `rows` sites that hold kind 1 with the probability p. */
static double column_entropy(const double *log_ways, int rows, double p)
{
    double s = 0;
    for (int a = 1; a < rows; a++) {
        s += exp(log_ways[a] + a * log(p) + (rows - a) * log(1 - p)) * log_ways[a];
    }
    return p > 1e-12 && p < 1 - 1e-12 ? s : 0;
}

/* S20: the entropy of one box of 64 x 64 sites from the unmixed start. */
static int rise(void)
{
    enum { L = 64, DOTS = 26, EVERY = 200 };
    static double x[DOTS], y[DOTS], ly[DOTS * 10], lx[DOTS * 10], ex[2], ey[2];
    MixingBox box;
    int sites = L * L, m = 0;
    if (mixing_init(&box, L, L, 73) != 0) {
        return -1;
    }
    ex[0] = 0;
    ex[1] = (DOTS - 1) * EVERY / 1000.0;
    ey[0] = ey[1] = mixing_box_equilibrium(&box) / sites;
    for (; m <= (DOTS - 1) * 10; m++) {
        double s = 0;
        double t = m * EVERY / 10.0;
        lx[m] = t / 1000;
        for (int c = 0; c < L; c++) {
            s += column_entropy(box.log_ways, L, spread(c + 0.5, L, 0.5, t));
        }
        ly[m] = m == 0 ? 0 : s / sites;
    }
    for (int i = 0; i < DOTS; i++) {
        x[i] = i * EVERY / 1000.0;
        y[i] = mixing_box_entropy(&box) / sites;
        if (i % 5 == 0) {
            fprintf(values, "| mixing rise | %d sweeps | S / N = %.5f (from Fick's law %.5f, "
                            "equilibrium %.5f, ln 2 = %.5f) |\n", i * EVERY, y[i], ly[10 * i], ey[0],
                    log(2));
        }
        for (int j = 0; j < EVERY; j++) {
            mixing_sweep(&box);
        }
    }
    mixing_free(&box);
    Series s[3] = {{"average over all arrangements", ex, ey, 2, "#555555", SVG_LINE},
                   {"from Fick's law with D = 1/2", lx, ly, m, "#d62728", SVG_LINE},
                   {"one box, simulated", x, y, DOTS, "#1f77b4", SVG_DOTS}};
    Chart c = {"Entropy of a box of 64 x 64 sites while it mixes", "time (thousands of sweeps)",
               "entropy per particle (k_B)", 0, 5, 0, 0.8, NULL, 0, 5};
    return svg_plot(fig_path("mixing-rise.svg"), &c, s, 3);
}

int figs_mixing(void)
{
    return composition() | finite_size() | rise();
}
