/* The two-dimensional Ising model with Metropolis sampling. Theory: docs/theory/01-ising.md. */
#include "ising.h"

#include <math.h>
#include <stdlib.h>

static const double PI = 3.14159265358979323846;

/* SplitMix64 (Steele, Lea and Flood 2014): a full-period 64-bit generator. */
static uint64_t next(uint64_t *state)
{
    uint64_t z = (*state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

double ising_uniform(Ising *model)
{
    return (double)(next(&model->rng) >> 11) * 0x1.0p-53;
}

/* Sum of the four neighbours of site (x, y) on the periodic lattice. */
static int neighbours(const Ising *model, int x, int y)
{
    int L = model->L;
    const signed char *s = model->spin;
    int left = x == 0 ? L - 1 : x - 1, right = x == L - 1 ? 0 : x + 1;
    int up = y == 0 ? L - 1 : y - 1, down = y == L - 1 ? 0 : y + 1;
    return s[y * L + left] + s[y * L + right] + s[up * L + x] + s[down * L + x];
}

int ising_energy(const Ising *model)
{
    int L = model->L, h = 0;
    for (int y = 0; y < L; y++) {
        for (int x = 0; x < L; x++) {
            int right = x == L - 1 ? 0 : x + 1, down = y == L - 1 ? 0 : y + 1;
            const signed char *s = model->spin;
            h -= s[y * L + x] * (s[y * L + right] + s[down * L + x]);
        }
    }
    return h;
}

int ising_magnetisation(const Ising *model)
{
    int m = 0;
    for (int i = 0; i < model->n; i++) {
        m += model->spin[i];
    }
    return m;
}

void ising_set_temperature(Ising *model, double temperature)
{
    model->temperature = temperature;
    model->accept[0] = exp(-4.0 / temperature);
    model->accept[1] = exp(-8.0 / temperature);
}

int ising_init(Ising *model, int L, double temperature, uint64_t seed, int cold)
{
    if (L < 2 || temperature <= 0) {
        return -1;
    }
    model->L = L;
    model->n = L * L;
    model->spin = malloc((size_t)model->n);
    if (!model->spin) {
        return -1;
    }
    model->rng = seed;
    for (int i = 0; i < model->n; i++) {
        model->spin[i] = (signed char)(cold || ising_uniform(model) < 0.5 ? 1 : -1);
    }
    for (int k = 0; k < 5; k++) {
        model->proposed[k] = model->accepted[k] = 0;
    }
    ising_set_temperature(model, temperature);
    model->energy = ising_energy(model);
    model->magnetisation = ising_magnetisation(model);
    return 0;
}

void ising_free(Ising *model)
{
    free(model->spin);
    model->spin = NULL;
}

long ising_sweep(Ising *model)
{
    long accepted = 0;
    int n = model->n, L = model->L;
    for (int attempt = 0; attempt < n; attempt++) {
        uint64_t r = next(&model->rng);
        int site = (int)(((r >> 32) * (uint64_t)n) >> 32); /* uniform in [0, n) */
        int x = site % L, y = site / L;
        int s = model->spin[site];
        int dE = 2 * s * neighbours(model, x, y); /* -8, -4, 0, 4 or 8 */
        int bin = dE / 4 + 2;
        model->proposed[bin]++;
        if (dE <= 0 || ising_uniform(model) < model->accept[dE / 4 - 1]) {
            model->spin[site] = (signed char)-s;
            model->energy += dE;
            model->magnetisation -= 2 * s;
            model->accepted[bin]++;
            accepted++;
        }
    }
    return accepted;
}

IsingResult ising_run(Ising *model, int equilibrate, int sweeps)
{
    for (int i = 0; i < equilibrate; i++) {
        ising_sweep(model);
    }
    double se = 0, se2 = 0, sm = 0, sm2 = 0, sm4 = 0;
    for (int i = 0; i < sweeps; i++) {
        ising_sweep(model);
        double h = model->energy, m = abs(model->magnetisation);
        se += h;
        se2 += h * h;
        sm += m;
        sm2 += m * m;
        sm4 += m * m * m * m;
    }
    double n = model->n, T = model->temperature;
    se /= sweeps;
    se2 /= sweeps;
    sm /= sweeps;
    sm2 /= sweeps;
    sm4 /= sweeps;
    IsingResult r;
    r.energy = se / n;
    r.abs_magnetisation = sm / n;
    r.specific_heat = (se2 - se * se) / (n * T * T);
    r.binder = sm2 > 0 ? 1 - sm4 / (3 * sm2 * sm2) : 0;
    return r;
}

double ising_critical_temperature(void)
{
    return 2.0 / log(1.0 + sqrt(2.0));
}

/* Complete elliptic integral of the first kind, K(k) = pi / (2 AGM(1, sqrt(1 - k^2))). */
static double elliptic_k(double k)
{
    double a = 1, b = sqrt(1 - k * k);
    for (int i = 0; i < 40 && fabs(a - b) > 1e-16 * a; i++) {
        double mean = 0.5 * (a + b);
        b = sqrt(a * b);
        a = mean;
    }
    return PI / (2 * a);
}

double ising_onsager_energy(double temperature)
{
    double beta2 = 2.0 / temperature;
    double kappa = 2 * sinh(beta2) / (cosh(beta2) * cosh(beta2));
    double t = tanh(beta2);
    if (kappa > 1) {
        kappa = 1; /* rounding at T_c, where the bracket's second term is 0 anyway */
    }
    double factor = 2 * t * t - 1;
    double k = factor == 0 ? 0 : elliptic_k(kappa);
    return -(1 / t) * (1 + (2 / PI) * factor * k);
}

double ising_yang_magnetisation(double temperature)
{
    if (temperature >= ising_critical_temperature()) {
        return 0;
    }
    double s = sinh(2.0 / temperature);
    return pow(1 - 1 / (s * s * s * s), 0.125);
}
