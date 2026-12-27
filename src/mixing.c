/* Entropy of mixing. Theory: docs/theory/07-entropy-of-mixing.md. */
#include "mixing.h"

#include "rng.h"

#include <math.h>
#include <stdlib.h>

/* S19 */
double mixing_entropy(int kinds, const double *fraction)
{
    double s = 0;
    for (int i = 0; i < kinds; i++) {
        if (fraction[i] > 0) {
            s -= fraction[i] * log(fraction[i]);
        }
    }
    return s;
}

/* Fill the remaining sites in every possible way, one site per level of the recursion. */
static uint64_t fill(int kinds, int *left, int sites)
{
    uint64_t ways = 0;
    if (sites == 0) {
        return 1;
    }
    for (int i = 0; i < kinds; i++) {
        if (left[i] > 0) {
            left[i]--;
            ways += fill(kinds, left, sites - 1);
            left[i]++;
        }
    }
    return ways;
}

/* S19 */
uint64_t mixing_list_states(int kinds, const int *count)
{
    int sites = 0, *left = malloc((size_t)kinds * sizeof(int));
    if (!left) {
        return 0;
    }
    for (int i = 0; i < kinds; i++) {
        left[i] = count[i];
        sites += count[i];
    }
    uint64_t ways = fill(kinds, left, sites);
    free(left);
    return ways;
}

/* S19: C(n, k) = C(n - 1, k - 1) + C(n - 1, k), in logarithms to avoid overflow. */
void mixing_log_binomials(int sites, double *out)
{
    out[0] = 0;
    for (int n = 1; n <= sites; n++) {
        out[n] = 0;
        for (int k = n - 1; k > 0; k--) {
            double big = fmax(out[k], out[k - 1]), small = fmin(out[k], out[k - 1]);
            out[k] = big + log1p(exp(small - big));
        }
    }
}

/* S19: place the kinds one after the other among those already placed. */
double mixing_log_states(int kinds, const int *count)
{
    int sites = 0;
    double total = 0;
    for (int i = 0; i < kinds; i++) {
        sites += count[i];
        double *row = malloc(((size_t)sites + 1) * sizeof(double));
        if (!row) {
            return NAN;
        }
        mixing_log_binomials(sites, row);
        total += row[count[i]];
        free(row);
    }
    return total;
}

/* S20 */
int mixing_init(MixingBox *box, int columns, int rows, uint64_t seed)
{
    *box = (MixingBox){columns, rows, NULL, NULL, seed};
    if (columns < 2 || columns % 2 != 0 || rows < 1) {
        return -1;
    }
    box->kind = malloc((size_t)columns * (size_t)rows);
    box->log_ways = malloc(((size_t)rows + 1) * sizeof(double));
    if (!box->kind || !box->log_ways) {
        mixing_free(box);
        return -1;
    }
    for (int i = 0; i < columns * rows; i++) {
        box->kind[i] = i < columns * rows / 2;
    }
    mixing_log_binomials(rows, box->log_ways);
    return 0;
}

void mixing_free(MixingBox *box)
{
    free(box->kind);
    free(box->log_ways);
    box->kind = NULL;
    box->log_ways = NULL;
}

/* S20: a random site changes places with a random neighbour; the end walls reflect. */
void mixing_sweep(MixingBox *box)
{
    int rows = box->rows, sites = box->columns * rows;
    for (int j = 0; j < sites; j++) {
        int pick = (int)(rng_uniform(&box->rng) * 4 * sites), i = pick / 4, x = i / rows, other;
        if (pick % 4 == 0) {
            other = x > 0 ? i - rows : i;
        } else if (pick % 4 == 1) {
            other = x < box->columns - 1 ? i + rows : i;
        } else {
            other = x * rows + (i % rows + (pick % 4 == 2 ? 1 : rows - 1)) % rows;
        }
        unsigned char held = box->kind[i];
        box->kind[i] = box->kind[other];
        box->kind[other] = held;
    }
}

/* S20 */
double mixing_box_entropy(const MixingBox *box)
{
    double s = 0;
    for (int x = 0; x < box->columns; x++) {
        int ones = 0;
        for (int y = 0; y < box->rows; y++) {
            ones += box->kind[x * box->rows + y];
        }
        s += box->log_ways[ones];
    }
    return s;
}

/* S20: the composition of one column of a random arrangement is hypergeometric. */
double mixing_box_equilibrium(const MixingBox *box)
{
    int rows = box->rows, sites = box->columns * rows, ones = sites / 2, rest = sites - rows;
    double average = 0, *others = malloc(((size_t)sites + 1) * sizeof(double));
    if (!others) {
        return NAN;
    }
    mixing_log_binomials(sites, others);
    double all = others[ones];
    mixing_log_binomials(rest, others);
    for (int a = 0; a <= rows; a++) {
        if (a <= ones && ones - a <= rest) {
            average += exp(box->log_ways[a] + others[ones - a] - all) * box->log_ways[a];
        }
    }
    free(others);
    return box->columns * average;
}
