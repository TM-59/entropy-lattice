/* Figures and measured values of docs/theory/08-fick.md. */
#include "../src/diffusion.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>

enum { TIMES = 3, M = 200 };
static const int AT[TIMES] = {25, 100, 400};
static const char *COLORS[TIMES] = {"#ff9f4a", "#2ca02c", "#1f77b4"};

/* Dots of the simulated line and the curve `theory` at the three times. The site i lies at
 * x = i - origin; every second site between -shown and shown is drawn. */
static int three_times(DyeLine *line, double origin, int shown, double scale,
                       double (*theory)(double, double, double), const char *label, const Chart *c,
                       const char *file)
{
    static double x[TIMES][M], y[TIMES][M], lx[M + 1], ly[TIMES][M + 1];
    const char *dots[TIMES] = {"25 steps, simulated", "100 steps, simulated", "400 steps, simulated"};
    const char *lines[TIMES] = {"25 steps, theory", "100 steps, theory", "400 steps, theory"};
    double d = dye_diffusion(line->hop, 1, 1);
    Series s[2 * TIMES];
    for (int k = 0, t = 0; k < TIMES; k++) {
        double worst = 0;
        int n = 0;
        for (; t < AT[k]; t++) {
            dye_step(line);
        }
        for (int i = 0; i < line->sites; i++) {
            double at = i - origin, c_i = (double)line->count[i] / scale;
            worst = fmax(worst, fabs(c_i - theory(at, d, t)));
            if (fabs(at) <= shown && i % 2 == 0) {
                x[k][n] = at;
                y[k][n++] = c_i;
            }
        }
        for (int i = 0; i <= M; i++) {
            lx[i] = shown * (2.0 * i / M - 1);
            ly[k][i] = theory(lx[i], d, t);
        }
        fprintf(values, "| %s | %d steps | largest difference from theory %.5f |\n", label, t, worst);
        s[2 * k] = (Series){dots[k], x[k], y[k], n, COLORS[k], SVG_DOTS};
        s[2 * k + 1] = (Series){lines[k], lx, ly[k], M + 1, COLORS[k], SVG_LINE};
    }
    return svg_plot(fig_path(file), c, s, 2 * TIMES);
}

/* S21 */
static int spread(void)
{
    enum { HALF = 200, WALKERS = 100000 };
    DyeLine line;
    if (dye_init(&line, 2 * HALF + 1, 0.5, 91) != 0) {
        return -1;
    }
    line.count[HALF] = WALKERS;
    Chart c = {"100 000 random walkers from one site", "position x (sites)",
               "fraction of the walkers per site", -50, 50, 0, 0.12, NULL, 0, 4};
    int rc = three_times(&line, HALF, 50, WALKERS, dye_point_source, "walk spread", &c,
                         "walk-spread.svg");
    dye_free(&line);
    return rc;
}

/* S22: crossings per step between two vessels for five concentrations and two values of D. */
static int flux(void)
{
    enum { L = 20, K = 5, STEPS = 4000 };
    const double hops[2] = {0.5, 0.25};
    const char *names[4] = {"D = 1/4, simulated", "D = 1/8, simulated", "D = 1/4, theory",
                            "D = 1/8, theory"};
    const char *colors[2] = {"#1f77b4", "#d62728"};
    static double x[2][K], y[2][K], lx[2] = {0, 60}, ly[2][2];
    Series s[4];
    for (int h = 0; h < 2; h++) {
        double d = dye_diffusion(hops[h], 1, 1);
        for (int k = 0; k < K; k++) {
            DyeLine line;
            long before = 0, after = 0;
            if (dye_init(&line, L + 1, hops[h], 92 + (uint64_t)(K * h + k)) != 0) {
                return -1;
            }
            dye_hold(&line, 200L * (k + 1), 0);
            for (int i = 0; i < 2000 + STEPS; i++) {
                if (i == 2000) {
                    for (int j = 0; j < L; j++) {
                        before += line.crossed[j];
                    }
                }
                dye_step(&line);
            }
            for (int j = 0; j < L; j++) {
                after += line.crossed[j];
            }
            x[h][k] = 200.0 * (k + 1) / L;
            y[h][k] = (double)(after - before) / L / STEPS;
            fprintf(values, "| fick flux | D = %.3f, gradient %.0f per site | %.4f per step (theory "
                            "%.4f) |\n", d, x[h][k], y[h][k], d * x[h][k]);
            dye_free(&line);
        }
        ly[h][0] = 0;
        ly[h][1] = d * lx[1];
        s[h] = (Series){names[h], x[h], y[h], K, colors[h], SVG_DOTS};
        s[2 + h] = (Series){names[2 + h], lx, ly[h], 2, colors[h], SVG_LINE};
    }
    Chart c = {"Flux between a full and an empty vessel", "gradient (walkers per site, per site)",
               "net crossings per step", 0, 60, 0, 16, NULL, 0, 4};
    return svg_plot(fig_path("fick-flux.svg"), &c, s, 4);
}

/* A line of 240 sites whose left half is filled with 4000 walkers per site. */
static int fill_left_half(DyeLine *line, uint64_t seed)
{
    if (dye_init(line, 240, 0.5, seed) != 0) {
        return -1;
    }
    for (int i = 0; i < 120; i++) {
        line->count[i] = 4000;
    }
    return 0;
}

/* S23 */
static int front(void)
{
    DyeLine line;
    if (fill_left_half(&line, 111) != 0) {
        return -1;
    }
    Chart c = {"Spreading of a dye front", "position x (sites)", "concentration (c / c0)", -50, 50,
               0, 1.2, NULL, 0, 4};
    int rc = three_times(&line, 119.5, 50, 4000, dye_front, "dye front", &c, "dye-front.svg");
    dye_free(&line);
    return rc;
}

/* S23: the amount beyond the starting line against the square root of the time. */
static int amount(void)
{
    enum { K = 20 };
    static double x[K + 1], y[K + 1], lx[2] = {0, K}, ly[2];
    DyeLine line;
    if (fill_left_half(&line, 112) != 0) {
        return -1;
    }
    for (int k = 0, t = 0; k <= K; k++) {
        for (; t < k * k; t++) {
            dye_step(&line);
        }
        x[k] = k;
        y[k] = (double)line.crossed[119] / 4000;
        if (k > 0 && k % 5 == 0) {
            fprintf(values, "| dye amount | %d steps | %.4f sites (theory %.4f) |\n", t, y[k],
                    dye_front_amount(0.25, t));
        }
    }
    dye_free(&line);
    ly[1] = dye_front_amount(0.25, K * K);
    Series s[2] = {{"sqrt(D t / pi)", lx, ly, 2, "#d62728", SVG_LINE},
                   {"simulated", x, y, K + 1, "#1f77b4", SVG_DOTS}};
    Chart c = {"Dye beyond the starting line", "square root of the time (steps)",
               "amount / c0 (sites)", 0, K, 0, 6, NULL, 0, 4};
    return svg_plot(fig_path("dye-amount.svg"), &c, s, 2);
}

int figs_diffusion(void)
{
    return spread() | flux() | front() | amount();
}
