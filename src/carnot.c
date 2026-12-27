/* The Carnot engine. Theory: docs/theory/03-carnot.md. */
#include "carnot.h"

#include <math.h>
#include <stddef.h>

/* S09 */
double carnot_efficiency(double hot, double cold)
{
    return 1 - cold / hot;
}

/* S10 */
double carnot_lagged_efficiency(const CarnotEngine *e)
{
    return 1 - e->cold / e->hot * (1 + e->lag) / (1 - e->lag);
}

/* One stroke of the gas: contact with a bath (bath > 0) or none (bath = 0). dir is +1 for expansion
 * and -1 for compression; the state is y = (T, work, heat) and s = ln V moves at the unit rate. */
typedef struct {
    double gamma, lag, bath, dir;
} Stroke;

/* S09 and S10: p dV = T ds because n R = 1; the first law gives C_v dT = heat - p dV. */
static void derivative(const Stroke *k, const double y[3], double dy[3])
{
    double work = k->dir * y[0], heat = 0;
    if (k->bath > 0) {
        /* Infinitely slow: the bath replaces the work at once and T stays as it is. */
        heat = k->lag > 0 ? (k->bath - y[0]) / k->lag : work;
    }
    dy[0] = (k->gamma - 1) * (heat - work);
    dy[1] = work;
    dy[2] = heat;
}

static void rk4(const Stroke *k, double y[3], double h)
{
    double a[3], b[3], c[3], d[3], w[3];
    derivative(k, y, a);
    for (int i = 0; i < 3; i++) {
        w[i] = y[i] + 0.5 * h * a[i];
    }
    derivative(k, w, b);
    for (int i = 0; i < 3; i++) {
        w[i] = y[i] + 0.5 * h * b[i];
    }
    derivative(k, w, c);
    for (int i = 0; i < 3; i++) {
        w[i] = y[i] + h * c[i];
    }
    derivative(k, w, d);
    for (int i = 0; i < 3; i++) {
        y[i] += h / 6 * (a[i] + 2 * b[i] + 2 * c[i] + d[i]);
    }
}

/* S09 and S10 */
int carnot_run(const CarnotEngine *e, int steps, CarnotCycle *out, double *v, double *p)
{
    if (!e || !out || steps < 1 || !(e->cold > 0) || !(e->hot > e->cold) || !(e->gamma > 1) ||
        !(e->stretch > 1) || !(e->lag >= 0) || !(e->lag < 1) || !(carnot_lagged_efficiency(e) > 0)) {
        return -1;
    }
    /* The gas is at hot / (1 + lag) at the end of the hot stroke and at cold / (1 - lag) at the end
     * of the cold one; the strokes without a bath join these temperatures. */
    double between = log(e->hot / (1 + e->lag) * (1 - e->lag) / e->cold) / (e->gamma - 1);
    const double length[4] = {log(e->stretch), between, log(e->stretch), between};
    const double bath[4] = {e->hot, 0, e->cold, 0};
    double t = e->hot;
    for (int cycle = 0; cycle < 200; cycle++) {
        double begin = t, s = 0;
        int n = 0;
        *out = (CarnotCycle){0};
        for (int k = 0; k < 4; k++) {
            Stroke stroke = {e->gamma, e->lag, bath[k], k < 2 ? 1 : -1};
            double y[3] = {t, 0, 0}, h = length[k] / steps;
            for (int i = 0; i < steps; i++) {
                if (v != NULL && p != NULL) {
                    v[n] = exp(s);
                    p[n] = y[0] / v[n];
                }
                n++;
                rk4(&stroke, y, h);
                s += stroke.dir * h;
            }
            t = y[0];
            out->work += y[1];
            if (k == 0) {
                out->heat_hot = y[2];
            } else if (k == 2) {
                out->heat_cold = y[2];
            }
        }
        if (v != NULL && p != NULL) {
            v[n] = exp(s);
            p[n] = t / v[n];
        }
        out->efficiency = out->work / out->heat_hot;
        out->clausius = out->heat_hot / e->hot + out->heat_cold / e->cold;
        out->closure = fabs(t - begin) / begin;
        if (out->closure < 1e-10) {
            return 0;
        }
    }
    return -1;
}
