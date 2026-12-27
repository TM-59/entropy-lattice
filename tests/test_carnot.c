/* The simulated Carnot engine against theory: docs/theory/03-carnot.md (S09, S10). */
#include "../src/carnot.h"
#include "check.h"

#include <math.h>

/* S09: the infinitely slow engine has the efficiency 1 - cold / hot whatever the gas, the stroke
 * and the temperatures; its cycle closes, its books balance and it makes no entropy. */
static void test_carnot_efficiency_of_the_slow_engine(void)
{
    const CarnotEngine engine[4] = {{500, 300, 5.0 / 3, 2, 0},
                                    {500, 300, 1.4, 3, 0},
                                    {900, 280, 5.0 / 3, 1.5, 0},
                                    {310, 300, 1.4, 2, 0}};
    for (int k = 0; k < 4; k++) {
        const CarnotEngine *e = &engine[k];
        CarnotCycle c;
        CHECK(carnot_run(e, 1000, &c, NULL, NULL) == 0);
        CHECK_REL(c.efficiency, 1 - e->cold / e->hot, 1e-8);
        CHECK_REL(c.heat_hot, e->hot * log(e->stretch), 1e-10);
        CHECK_LE(fabs(c.work - c.heat_hot - c.heat_cold) / c.work, 1e-10);
        CHECK_LE(fabs(c.clausius) / log(e->stretch), 1e-10);
        CHECK_REL(carnot_efficiency(e->hot, e->cold), 1 - e->cold / e->hot, 1e-15);
    }
}

/* S10: at a finite rate the engine settles to 1 - (cold / hot) (1 + x) / (1 - x), below Carnot, and
 * makes entropy. */
static void test_carnot_efficiency_at_a_finite_rate(void)
{
    const double lag[4] = {0.01, 0.05, 0.1, 0.2};
    double last = 1 - 300.0 / 500;
    for (int k = 0; k < 4; k++) {
        CarnotEngine e = {500, 300, 5.0 / 3, 2, lag[k]};
        CarnotCycle c;
        CHECK(carnot_run(&e, 4000, &c, NULL, NULL) == 0);
        double want = 1 - 0.6 * (1 + lag[k]) / (1 - lag[k]);
        CHECK_REL(c.efficiency, want, 1e-8);
        CHECK_REL(carnot_lagged_efficiency(&e), want, 1e-14);
        CHECK(c.efficiency < last);
        CHECK(c.clausius < 0);
        last = c.efficiency;
    }
}

/* S10: the loss against Carnot vanishes in proportion to the rate. */
static void test_carnot_is_the_limit_of_slow_engines(void)
{
    CarnotEngine e = {500, 300, 5.0 / 3, 2, 0.001};
    CarnotCycle c;
    CHECK(carnot_run(&e, 4000, &c, NULL, NULL) == 0);
    CHECK_REL((0.4 - c.efficiency) / e.lag, 2 * 0.6, 0.002);
}

int main(void)
{
    RUN(test_carnot_efficiency_of_the_slow_engine);
    RUN(test_carnot_efficiency_at_a_finite_rate);
    RUN(test_carnot_is_the_limit_of_slow_engines);
    CHECK_DONE();
}
