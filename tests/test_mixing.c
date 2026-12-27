/* The entropy of mixing against theory: docs/theory/07-entropy-of-mixing.md (S19, S20). */
#include "../src/mixing.h"
#include "check.h"

#include <math.h>

/* S19: every arrangement is visited, and the count is N! / (n_1! n_2! ...). */
static void test_mixing_lists_every_arrangement(void)
{
    const struct {
        int kinds, count[4];
        double ways; /* the quotient of factorials */
    } cases[5] = {{2, {4, 4}, 70},
                  {2, {10, 10}, 184756},
                  {3, {3, 3, 3}, 1680},
                  {3, {2, 3, 5}, 2520},
                  {4, {2, 2, 2, 2}, 2520}};
    for (int i = 0; i < 5; i++) {
        CHECK_REL((double)mixing_list_states(cases[i].kinds, cases[i].count), cases[i].ways, 0);
        CHECK_REL(exp(mixing_log_states(cases[i].kinds, cases[i].count)), cases[i].ways, 1e-12);
    }
}

/* S19: the counted ln W of 1200 particles against -N sum x ln x, and against the same with the
 * first correction of Stirling's formula. */
static void test_mixing_entropy_matches_the_formula(void)
{
    const int kinds[4] = {2, 2, 3, 4};
    const int count[4][4] = {{600, 600}, {120, 1080}, {120, 240, 840}, {300, 300, 300, 300}};
    for (int i = 0; i < 4; i++) {
        double n = 1200, x[4], ideal = 0, logs = 0;
        for (int k = 0; k < kinds[i]; k++) {
            x[k] = count[i][k] / n;
            ideal -= n * x[k] * log(x[k]);
            logs += log(x[k]);
        }
        double correction = ((kinds[i] - 1) * log(2 * acos(-1.0) * n) + logs) / 2;
        CHECK_REL(n * mixing_entropy(kinds[i], x), ideal, 1e-13);
        CHECK_REL(mixing_log_states(kinds[i], count[i]), ideal, 0.01);
        CHECK_REL(mixing_log_states(kinds[i], count[i]), ideal - correction, 2e-6);
    }
}

/* S19: joining two volumes of the same gas mixes nothing. */
static void test_mixing_like_particles_have_no_entropy(void)
{
    const double pure[2] = {1, 0};
    const int count[2] = {100, 0};
    CHECK(mixing_entropy(2, pure) == 0);
    CHECK_LE(fabs(mixing_log_states(2, count)), 0);
}

/* S20: 4 + 4 particles visit all 70 arrangements equally often, so the unmixed one is seen in the
 * fraction exp(-S) of the samples. */
static void test_mixing_visits_every_arrangement_equally(void)
{
    enum { SAMPLES = 1000000 };
    static long seen[256];
    MixingBox box;
    int states = 0, start = 0;
    double chi2 = INFINITY, unmixed = NAN;
    if (mixing_init(&box, 4, 2, 71) == 0) {
        for (int i = 0; i < 8; i++) {
            start |= box.kind[i] << i;
        }
        for (int s = 0; s < SAMPLES; s++) {
            int state = 0;
            for (int j = 0; j < 16; j++) {
                mixing_sweep(&box);
            }
            for (int i = 0; i < 8; i++) {
                state |= box.kind[i] << i;
            }
            seen[state]++;
        }
        chi2 = 0;
        for (int state = 0; state < 256; state++) {
            double want = SAMPLES / 70.0, d = (double)seen[state] - want;
            if (seen[state] > 0) {
                states++;
                chi2 += d * d / want;
            }
        }
        unmixed = (double)seen[start] / SAMPLES;
    }
    mixing_free(&box);
    CHECK(states == 70);
    CHECK_LE(chi2, 111.06);
    CHECK_REL(-log(unmixed), log(70), 0.008);
}

/* S20: a larger box starts without entropy and settles at the average over all arrangements. */
static void test_mixing_box_reaches_equilibrium(void)
{
    enum { L = 32, SAMPLES = 100 };
    MixingBox box;
    double start = NAN, late = NAN, equilibrium = NAN;
    if (mixing_init(&box, L, L, 72) == 0) {
        start = mixing_box_entropy(&box);
        equilibrium = mixing_box_equilibrium(&box);
        for (int j = 0; j < 2000; j++) {
            mixing_sweep(&box);
        }
        late = 0;
        for (int s = 0; s < SAMPLES; s++) {
            for (int j = 0; j < 200; j++) {
                mixing_sweep(&box);
            }
            late += mixing_box_entropy(&box) / SAMPLES;
        }
    }
    mixing_free(&box);
    CHECK_LE(fabs(start), 0);
    CHECK_REL(late, equilibrium, 3e-3);
    CHECK(late < L * L * log(2));
}

int main(void)
{
    RUN(test_mixing_lists_every_arrangement);
    RUN(test_mixing_entropy_matches_the_formula);
    RUN(test_mixing_like_particles_have_no_entropy);
    RUN(test_mixing_visits_every_arrangement_equally);
    RUN(test_mixing_box_reaches_equilibrium);
    CHECK_DONE();
}
