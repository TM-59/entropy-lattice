/* The van der Waals gas against theory: docs/theory/06-van-der-waals.md (S16-S18). The closed
 * forms of the critical point and the published coexistence values are written here, not in the
 * model. */
#include "../src/vdw.h"
#include "check.h"

#include <math.h>

static const double R = 8.31446261815324;

/* Carbon dioxide, a gas with a weak attraction, and round numbers. */
static const Vdw GASES[3] = {{0.3657, 4.284e-5}, {0.00346, 2.38e-5}, {1.0, 1e-4}};

/* S16: the isotherm solves (p + a / V^2)(V - b) = R T, approaches the ideal gas, and its slope is
 * the derivative of the pressure. */
static void test_vdw_isotherm(void)
{
    const Vdw *g = &GASES[0];
    const double volume[4] = {6e-5, 1.3e-4, 1e-3, 0.1};
    for (int k = 0; k < 4; k++) {
        double v = volume[k], p = vdw_pressure(g, v, 320), h = 1e-5 * v;
        CHECK_REL((p + g->a / (v * v)) * (v - g->b), R * 320, 1e-13);
        double slope = (vdw_pressure(g, v + h, 320) - vdw_pressure(g, v - h, 320)) / (2 * h);
        CHECK_REL(vdw_slope(g, v, 320), slope, 1e-6);
    }
    /* p V / R T = 1 + (b - a / R T) / V + ... */
    double v = 0.1, z = vdw_pressure(g, v, 320) * v / (R * 320);
    CHECK_REL((z - 1) * v, g->b - g->a / (R * 320), 1e-3);
}

/* S17: the critical point found on the isotherms against the closed forms in a and b. */
static void test_vdw_critical_point(void)
{
    for (int k = 0; k < 3; k++) {
        const Vdw *g = &GASES[k];
        VdwCritical c = vdw_critical(g);
        CHECK_REL(c.temperature, 8 * g->a / (27 * R * g->b), 1e-10);
        CHECK_REL(c.volume, 3 * g->b, 1e-6);
        CHECK_REL(c.pressure, g->a / (27 * g->b * g->b), 1e-10);
        CHECK_REL(c.pressure * c.volume / (R * c.temperature), 0.375, 1e-6);
    }
}

/* S17: in units of the critical point every gas has the isotherm 8 t / (3 v - 1) - 3 / v^2. */
static void test_vdw_corresponding_states(void)
{
    const double t[3] = {0.85, 1.0, 1.3}, v[3] = {0.6, 1.4, 5};
    for (int k = 0; k < 3; k++) {
        VdwCritical c = vdw_critical(&GASES[k]);
        double p = vdw_pressure(&GASES[k], v[k] * c.volume, t[k] * c.temperature) / c.pressure;
        CHECK_REL(p, 8 * t[k] / (3 * v[k] - 1) - 3 / (v[k] * v[k]), 1e-5);
    }
}

/* S18: coexistence and spinodal in units of the critical point against Table IV of Johnston. */
static void test_vdw_coexistence_against_published_values(void)
{
    const Vdw *g = &GASES[0];
    /* T, p, V of the liquid and the gas, V of the two ends of the unstable part */
    const double table[3][6] = {{0.80, 0.3834, 0.5174, 4.172, 0.6352, 1.921},
                                {0.90, 0.6470, 0.6034, 2.349, 0.7186, 1.529},
                                {0.95, 0.8119, 0.6841, 1.727, 0.7870, 1.330}};
    double tc = 8 * g->a / (27 * R * g->b), pc = g->a / (27 * g->b * g->b), vc = 3 * g->b;
    for (int k = 0; k < 3; k++) {
        VdwCoexistence c = {NAN, NAN, NAN};
        double vl = NAN, vg = NAN;
        CHECK(vdw_coexistence(g, table[k][0] * tc, &c) == 0);
        CHECK(vdw_spinodal(g, table[k][0] * tc, &vl, &vg) == 0);
        CHECK_REL(c.pressure / pc, table[k][1], 4e-4);
        CHECK_REL(c.liquid / vc, table[k][2], 4e-4);
        CHECK_REL(c.gas / vc, table[k][3], 4e-4);
        CHECK_REL(vl / vc, table[k][4], 4e-4);
        CHECK_REL(vg / vc, table[k][5], 4e-4);
    }
}

/* S18: the two areas between the isotherm and the coexistence pressure, summed here by Simpson's
 * rule, are equal, and both states are at that pressure. */
static void test_vdw_equal_areas(void)
{
    enum { N = 20000 };
    const Vdw *g = &GASES[2];
    double t = 0.9 * 8 * g->a / (27 * R * g->b), sum = 0, size = 0;
    VdwCoexistence c = {NAN, NAN, NAN};
    CHECK(vdw_coexistence(g, t, &c) == 0);
    double h = (c.gas - c.liquid) / N;
    for (int i = 0; i <= N; i++) {
        double y = vdw_pressure(g, c.liquid + i * h, t) - c.pressure;
        double w = (i == 0 || i == N ? 1 : i % 2 ? 4 : 2) * h / 3;
        sum += w * y;
        size += w * fabs(y);
    }
    CHECK_LE(fabs(sum) / size, 1e-8);
    CHECK_REL(vdw_pressure(g, c.liquid, t), c.pressure, 1e-10);
    CHECK_REL(vdw_pressure(g, c.gas, t), c.pressure, 1e-10);
}

/* S18: near the critical point the density difference is 4 (1 - T / Tc)^(1/2) of the critical
 * density; at and above it there is nothing to separate. */
static void test_vdw_density_difference_near_tc(void)
{
    const Vdw *g = &GASES[0];
    double tc = 8 * g->a / (27 * R * g->b), vc = 3 * g->b, gap[2] = {NAN, NAN}, vl, vg;
    const double below[2] = {1e-3, 1e-4};
    VdwCoexistence c;
    for (int k = 0; k < 2; k++) {
        if (vdw_coexistence(g, (1 - below[k]) * tc, &c) == 0) {
            gap[k] = vc / c.liquid - vc / c.gas;
        }
    }
    CHECK_REL(gap[1] / sqrt(below[1]), 4.0, 1e-3);
    CHECK_REL(log(gap[0] / gap[1]) / log(10), 0.5, 1e-3);
    CHECK(vdw_coexistence(g, 1.001 * tc, &c) == -1);
    CHECK(vdw_spinodal(g, 2 * tc, &vl, &vg) == -1);
}

int main(void)
{
    RUN(test_vdw_isotherm);
    RUN(test_vdw_critical_point);
    RUN(test_vdw_corresponding_states);
    RUN(test_vdw_coexistence_against_published_values);
    RUN(test_vdw_equal_areas);
    RUN(test_vdw_density_difference_near_tc);
    CHECK_DONE();
}
