/* The Ising model against theory: exact enumeration, Onsager, Yang, the Binder crossing and the
 * specific-heat peak. Tolerances are those of docs/theory/README.md. */
#include "../src/ising.h"
#include "check.h"

#include <stdlib.h>

/* Exact Boltzmann averages of a periodic L x L lattice by summing over all 2^(L*L) states.
 * Written independently of src/ising.c: spins are bits of the state index. */
static IsingResult exact_enumeration(int L, double T)
{
    int n = L * L;
    double z = 0, se = 0, se2 = 0, sm = 0, sm2 = 0, sm4 = 0;
    for (unsigned long state = 0; state < (1UL << n); state++) {
        int h = 0, mag = 0;
        for (int y = 0; y < L; y++) {
            for (int x = 0; x < L; x++) {
                int s = (state >> (y * L + x) & 1) ? 1 : -1;
                int right = (state >> (y * L + (x + 1) % L) & 1) ? 1 : -1;
                int down = (state >> (((y + 1) % L) * L + x) & 1) ? 1 : -1;
                h -= s * (right + down);
                mag += s;
            }
        }
        double w = exp(-h / T);
        double am = abs(mag);
        z += w;
        se += w * h;
        se2 += w * h * h;
        sm += w * am;
        sm2 += w * am * am;
        sm4 += w * am * am * am * am;
    }
    IsingResult r;
    r.energy = se / z / n;
    r.abs_magnetisation = sm / z / n;
    r.specific_heat = (se2 / z - (se / z) * (se / z)) / (n * T * T);
    r.binder = 1 - (sm4 / z) / (3 * (sm2 / z) * (sm2 / z));
    return r;
}

static IsingResult sample(int L, double T, uint64_t seed, int equilibrate, int sweeps)
{
    Ising model;
    IsingResult r = {0, 0, 0, 0};
    if (ising_init(&model, L, T, seed, T < ising_critical_temperature()) != 0) {
        CHECK(!"ising_init failed");
        return r;
    }
    r = ising_run(&model, equilibrate, sweeps);
    ising_free(&model);
    return r;
}

static void test_metropolis_matches_exact_enumeration(void)
{
    const double temperatures[] = {2.0, 3.0};
    for (int k = 0; k < 2; k++) {
        double T = temperatures[k];
        IsingResult exact = exact_enumeration(4, T);
        IsingResult mc = sample(4, T, 11 + (uint64_t)k, 2000, 400000);
        printf("  T = %.1f, 4 x 4\n", T);
        CHECK_REL(mc.energy, exact.energy, 0.01);
        CHECK_REL(mc.abs_magnetisation, exact.abs_magnetisation, 0.01);
        CHECK_REL(mc.specific_heat, exact.specific_heat, 0.02);
    }
}

static void test_running_totals_match_a_recount(void)
{
    Ising model;
    CHECK(ising_init(&model, 12, 2.3, 7, 0) == 0);
    CHECK(model.energy == ising_energy(&model));
    CHECK(model.magnetisation == ising_magnetisation(&model));
    long accepted = 0;
    for (int i = 0; i < 500; i++) {
        accepted += ising_sweep(&model);
    }
    CHECK(accepted > 0);
    CHECK(model.energy == ising_energy(&model));
    CHECK(model.magnetisation == ising_magnetisation(&model));
    ising_free(&model);
}

static void test_energy_matches_onsager(void)
{
    const double temperatures[] = {1.8, 3.0};
    for (int k = 0; k < 2; k++) {
        double T = temperatures[k];
        IsingResult mc = sample(32, T, 21 + (uint64_t)k, 5000, 50000);
        printf("  T = %.1f, 32 x 32\n", T);
        CHECK_REL(mc.energy, ising_onsager_energy(T), 0.01);
    }
}

static void test_magnetisation_matches_yang(void)
{
    const double temperatures[] = {1.8, 2.0, 2.1};
    for (int k = 0; k < 3; k++) {
        double T = temperatures[k];
        IsingResult mc = sample(32, T, 31 + (uint64_t)k, 5000, 50000);
        printf("  T = %.1f, 32 x 32\n", T);
        CHECK_REL(mc.abs_magnetisation, ising_yang_magnetisation(T), 0.02);
    }
}

/* Temperature where U(T) of L = 8 and L = 16 cross, by linear interpolation of the difference
 * between the last grid points where it changes sign (from U16 > U8 below T_c to U16 < U8). */
static void test_binder_crossing_is_near_tc(void)
{
    enum { POINTS = 13 };
    double t[POINTS], diff[POINTS];
    for (int i = 0; i < POINTS; i++) {
        t[i] = 2.15 + 0.02 * i;
        IsingResult small = sample(8, t[i], 41 + (uint64_t)i, 5000, 200000);
        IsingResult large = sample(16, t[i], 61 + (uint64_t)i, 5000, 200000);
        diff[i] = large.binder - small.binder;
    }
    double crossing = NAN;
    for (int i = 0; i + 1 < POINTS; i++) {
        if (diff[i] > 0 && diff[i + 1] <= 0) {
            crossing = t[i] + 0.02 * diff[i] / (diff[i] - diff[i + 1]);
        }
    }
    CHECK(!isnan(crossing));
    CHECK_REL(crossing, ising_critical_temperature(), 0.02);
}

/* Peak of c(T) for L = 32: least-squares parabola through the five grid points around the
 * largest sampled value. */
static void test_specific_heat_peaks_near_tc(void)
{
    enum { POINTS = 13 };
    double t[POINTS], c[POINTS];
    int top = 0;
    for (int i = 0; i < POINTS; i++) {
        t[i] = 2.15 + 0.025 * i;
        c[i] = sample(32, t[i], 81 + (uint64_t)i, 10000, 100000).specific_heat;
        if (c[i] > c[top]) {
            top = i;
        }
    }
    int lo = top - 2 < 0 ? 0 : top - 2;
    if (lo + 5 > POINTS) {
        lo = POINTS - 5;
    }
    /* Normal equations of c = a + b u + q u^2, with u = t - t[top]. */
    double s[5] = {0, 0, 0, 0, 0}, r[3] = {0, 0, 0};
    for (int i = lo; i < lo + 5; i++) {
        double u = t[i] - t[top], p = 1;
        for (int k = 0; k < 5; k++) {
            s[k] += p;
            if (k < 3) {
                r[k] += p * c[i];
            }
            p *= u;
        }
    }
    /* Solve [[s0 s1 s2][s1 s2 s3][s2 s3 s4]] (a b q) = r by Cramer's rule. */
    double det = s[0] * (s[2] * s[4] - s[3] * s[3]) - s[1] * (s[1] * s[4] - s[3] * s[2]) +
                 s[2] * (s[1] * s[3] - s[2] * s[2]);
    double b = (s[0] * (r[1] * s[4] - s[3] * r[2]) - r[0] * (s[1] * s[4] - s[3] * s[2]) +
                s[2] * (s[1] * r[2] - r[1] * s[2])) /
               det;
    double q = (s[0] * (s[2] * r[2] - r[1] * s[3]) - s[1] * (s[1] * r[2] - r[1] * s[2]) +
                r[0] * (s[1] * s[3] - s[2] * s[2])) /
               det;
    double peak = q < 0 ? t[top] - b / (2 * q) : t[top];
    printf("  largest sampled c = %.4f at T = %.3f\n", c[top], t[top]);
    CHECK(q < 0);
    CHECK_REL(peak, ising_critical_temperature(), 0.02);
}

int main(void)
{
    CHECK_REL(ising_critical_temperature(), 2.0 / log(1.0 + sqrt(2.0)), 1e-15);
    RUN(test_running_totals_match_a_recount);
    RUN(test_metropolis_matches_exact_enumeration);
    RUN(test_energy_matches_onsager);
    RUN(test_magnetisation_matches_yang);
    RUN(test_binder_crossing_is_near_tc);
    RUN(test_specific_heat_peaks_near_tc);
    CHECK_DONE();
}
