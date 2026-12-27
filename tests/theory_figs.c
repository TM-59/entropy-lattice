/* Regenerates the figures of docs/theory and the measured values quoted there:
 *   ./theory_figs docs/theory/figures
 * The Ising figures are here; each further model has its own tests/figs_<model>.c. Every curve is
 * computed by the models in src; nothing is drawn by hand. */
#include "../src/ising.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

enum { MAXP = 64 };

static char dir[512];
FILE *values;

const char *fig_path(const char *name)
{
    static char buf[600];
    snprintf(buf, sizeof buf, "%s/%s", dir, name);
    return buf;
}

static IsingResult sample(int L, double T, uint64_t seed, int equilibrate, int sweeps)
{
    Ising model;
    IsingResult r = {0, 0, 0, 0};
    if (ising_init(&model, L, T, seed, T < ising_critical_temperature()) == 0) {
        r = ising_run(&model, equilibrate, sweeps);
        ising_free(&model);
    }
    return r;
}

/* Three 64 x 64 samples side by side, black squares for up spins. */
static int snapshots(void)
{
    const int L = 64, cell = 3, gap = 24;
    const double factor[3] = {0.8, 1.0, 1.25};
    const char *label[3] = {"T = 0.8 Tc", "T = Tc", "T = 1.25 Tc"};
    double tc = ising_critical_temperature();
    FILE *fp = fopen(fig_path("snapshots.svg"), "w");
    if (!fp) {
        return -1;
    }
    int width = 3 * L * cell + 4 * gap, height = L * cell + 2 * gap + 16;
    fprintf(fp,
            "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 %d %d\" width=\"%d\" "
            "height=\"%d\" font-family=\"sans-serif\" font-size=\"14\">\n"
            "<rect width=\"%d\" height=\"%d\" fill=\"#ffffff\"/>\n<g fill=\"#1d2a3a\">\n",
            width, height, width, height, width, height);
    for (int p = 0; p < 3; p++) {
        Ising model;
        if (ising_init(&model, L, factor[p] * tc, 101 + (uint64_t)p, factor[p] < 1) != 0) {
            fclose(fp);
            return -1;
        }
        for (int i = 0; i < 3000; i++) {
            ising_sweep(&model);
        }
        int ox = gap + p * (L * cell + gap), oy = gap + 16;
        fprintf(fp, "<text x=\"%d\" y=\"%d\" text-anchor=\"middle\" fill=\"#222\">%s</text>\n",
                ox + L * cell / 2, gap + 4, label[p]);
        fprintf(fp, "<rect x=\"%d\" y=\"%d\" width=\"%d\" height=\"%d\" fill=\"#f4f1e8\" "
                    "stroke=\"#888\"/>\n",
                ox, oy, L * cell, L * cell);
        /* One rectangle per run of up spins along a row keeps the file small. */
        for (int y = 0; y < L; y++) {
            for (int x = 0; x < L;) {
                int run = 0;
                while (x + run < L && model.spin[y * L + x + run] > 0) {
                    run++;
                }
                if (run > 0) {
                    fprintf(fp, "<rect x=\"%d\" y=\"%d\" width=\"%d\" height=\"%d\"/>\n",
                            ox + x * cell, oy + y * cell, run * cell, cell);
                }
                x += run > 0 ? run : 1;
            }
        }
        fprintf(values, "| snapshot | T = %.4f | M / N = %.4f, e = %.4f |\n", factor[p] * tc,
                (double)model.magnetisation / model.n, (double)model.energy / model.n);
        ising_free(&model);
    }
    fprintf(fp, "</g>\n</svg>\n");
    return fclose(fp) == 0 ? 0 : -1;
}

static int acceptance(void)
{
    const double temps[3] = {1.5, ising_critical_temperature(), 3.5};
    const char *colors[3] = {"#1f77b4", "#d62728", "#2ca02c"};
    static double lx[3][81], ly[3][81], dx[3][5], dy[3][5];
    static char names[6][64];
    Series s[6];
    for (int k = 0; k < 3; k++) {
        for (int i = 0; i <= 80; i++) {
            lx[k][i] = -8 + 0.2 * i;
            ly[k][i] = fmin(1, exp(-lx[k][i] / temps[k]));
        }
        Ising model;
        if (ising_init(&model, 32, temps[k], 201 + (uint64_t)k, 0) != 0) {
            return -1;
        }
        ising_run(&model, 2000, 20000);
        int used = 0;
        for (int b = 0; b < 5; b++) {
            if (model.proposed[b] > 0) {
                dx[k][used] = 4.0 * (b - 2);
                dy[k][used] = (double)model.accepted[b] / model.proposed[b];
                fprintf(values, "| acceptance | T = %.4f, dE = %+d | measured %.5f, theory %.5f |\n",
                        temps[k], 4 * (b - 2), dy[k][used], fmin(1, exp(-dx[k][used] / temps[k])));
                used++;
            }
        }
        ising_free(&model);
        snprintf(names[k], sizeof names[k], "min(1, exp(-dE/T)), T = %.2f", temps[k]);
        snprintf(names[3 + k], sizeof names[3 + k], "sampled, T = %.2f", temps[k]);
        s[k] = (Series){names[k], lx[k], ly[k], 81, colors[k], SVG_LINE};
        s[3 + k] = (Series){names[3 + k], dx[k], dy[k], used, colors[k], SVG_DOTS};
    }
    Chart c = {"Metropolis acceptance probability", "energy change dE (J)", "acceptance",
               -8, 8, 0, 1.2, NULL, 0, 4};
    return svg_plot(fig_path("acceptance.svg"), &c, s, 6);
}

static int energy(void)
{
    static double lt[151], le[151], mt[MAXP], me[MAXP];
    for (int i = 0; i <= 150; i++) {
        lt[i] = 1.0 + 0.02 * i;
        le[i] = ising_onsager_energy(lt[i]);
    }
    int n = 0;
    for (double T = 1.0; T < 4.001; T += 0.2) {
        mt[n] = T;
        me[n] = sample(32, T, 301 + (uint64_t)n, 3000, 20000).energy;
        fprintf(values, "| energy, 32 x 32 | T = %.2f | sampled %.5f, Onsager %.5f |\n", T, me[n],
                ising_onsager_energy(T));
        n++;
    }
    Series s[2] = {{"Onsager e(T)", lt, le, 151, "#d62728", SVG_LINE},
                   {"sampled, 32 x 32", mt, me, n, "#1f77b4", SVG_DOTS}};
    Chart c = {"Energy per spin", "temperature T (J / k_B)", "e = <H> / N",
               1, 4, -2.4, 0, "Tc", ising_critical_temperature(), 6};
    return svg_plot(fig_path("energy.svg"), &c, s, 2);
}

static int magnetisation(void)
{
    static double lt[251], lm[251], mt[MAXP], m16[MAXP], m32[MAXP];
    for (int i = 0; i <= 250; i++) {
        lt[i] = 1.0 + 0.01 * i;
        lm[i] = ising_yang_magnetisation(lt[i]);
    }
    int n = 0;
    for (double T = 1.0; T < 3.501; T += 0.1) {
        mt[n] = T;
        m16[n] = sample(16, T, 401 + (uint64_t)n, 3000, 40000).abs_magnetisation;
        m32[n] = sample(32, T, 451 + (uint64_t)n, 3000, 40000).abs_magnetisation;
        fprintf(values, "| magnetisation | T = %.2f | 16 x 16 %.5f, 32 x 32 %.5f, Yang %.5f |\n", T,
                m16[n], m32[n], ising_yang_magnetisation(T));
        n++;
    }
    Series s[3] = {{"Yang m(T)", lt, lm, 251, "#d62728", SVG_LINE},
                   {"sampled, 16 x 16", mt, m16, n, "#2ca02c", SVG_DOTS},
                   {"sampled, 32 x 32", mt, m32, n, "#1f77b4", SVG_DOTS}};
    Chart c = {"Magnetisation per spin", "temperature T (J / k_B)", "<|M|> / N",
               1, 3.5, 0, 1.0, "Tc", ising_critical_temperature(), 5};
    return svg_plot(fig_path("magnetisation.svg"), &c, s, 3);
}

static int binder(void)
{
    static double t[MAXP], u8[MAXP], u16[MAXP];
    int n = 0;
    for (double T = 2.0; T < 2.601; T += 0.025) {
        t[n] = T;
        u8[n] = sample(8, T, 501 + (uint64_t)n, 3000, 100000).binder;
        u16[n] = sample(16, T, 551 + (uint64_t)n, 3000, 100000).binder;
        fprintf(values, "| Binder cumulant | T = %.3f | 8 x 8 %.5f, 16 x 16 %.5f |\n", T, u8[n],
                u16[n]);
        n++;
    }
    Series s[2] = {{"U, 8 x 8", t, u8, n, "#2ca02c", SVG_LINE_DOTS},
                   {"U, 16 x 16", t, u16, n, "#1f77b4", SVG_LINE_DOTS}};
    Chart c = {"Binder cumulant", "temperature T (J / k_B)", "U = 1 - <M^4> / (3 <M^2>^2)",
               2, 2.6, 0, 0.72, "Tc", ising_critical_temperature(), 6};
    return svg_plot(fig_path("binder.svg"), &c, s, 2);
}

static int specific_heat(void)
{
    static double t[MAXP], c16[MAXP], c32[MAXP];
    int n = 0, top16 = 0, top32 = 0;
    for (double T = 1.8; T < 3.001; T += 0.05) {
        t[n] = T;
        c16[n] = sample(16, T, 601 + (uint64_t)n, 5000, 60000).specific_heat;
        c32[n] = sample(32, T, 651 + (uint64_t)n, 5000, 60000).specific_heat;
        top16 = c16[n] > c16[top16] ? n : top16;
        top32 = c32[n] > c32[top32] ? n : top32;
        fprintf(values, "| specific heat | T = %.2f | 16 x 16 %.4f, 32 x 32 %.4f |\n", T, c16[n],
                c32[n]);
        n++;
    }
    fprintf(values, "| specific heat | largest sampled | 16 x 16 at T = %.2f, 32 x 32 at T = %.2f |\n",
            t[top16], t[top32]);
    Series s[2] = {{"sampled, 16 x 16", t, c16, n, "#2ca02c", SVG_LINE_DOTS},
                   {"sampled, 32 x 32", t, c32, n, "#1f77b4", SVG_LINE_DOTS}};
    Chart c = {"Specific heat per spin", "temperature T (J / k_B)", "c = Var(H) / (N T^2)",
               1.8, 3, 0, 2.4, "Tc", ising_critical_temperature(), 6};
    return svg_plot(fig_path("specific-heat.svg"), &c, s, 2);
}

int main(int argc, char **argv)
{
    if (argc != 2) {
        fprintf(stderr, "usage: %s <figure directory>\n", argv[0]);
        return 2;
    }
    snprintf(dir, sizeof dir, "%s", argv[1]);
    values = fopen(fig_path("values.md"), "w");
    if (!values) {
        return 1;
    }
    fprintf(values, "# Measured values\n\nWritten by `make theory-figs` (tests/theory_figs.c); "
                    "do not edit by hand.\n\nIsing: Tc = 2 / ln(1 + sqrt 2) = %.6f.\n\n"
                    "| Figure | Point | Value |\n|---|---|---|\n",
            ising_critical_temperature());
    int rc = snapshots() | acceptance() | energy() | magnetisation() | binder() | specific_heat() |
             figs_discs() | figs_carnot() | figs_heat() | figs_brownian() |
             figs_vdw() | figs_mixing() | figs_diffusion();
    fclose(values);
    if (rc != 0) {
        fprintf(stderr, "theory_figs: could not write a figure\n");
        return 1;
    }
    return 0;
}
