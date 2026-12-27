/* A Carnot engine run as a simulation: an ideal gas with n R = 1 goes through two strokes
 * in contact with a bath and two without, and the heat and work are added up on the way.
 * Theory: docs/theory/03-carnot.md. */
#ifndef CARNOT_H
#define CARNOT_H

typedef struct {
    double hot, cold; /* bath temperatures */
    double gamma;     /* ratio of the heat capacities, above 1 */
    double stretch;   /* volume ratio of the stroke in contact with the hot bath, above 1 */
    double lag;       /* n R times the rate of ln V over the heat conductance; 0 for infinitely slow */
} CarnotEngine;

/* One cycle; heats are positive when they enter the gas. */
typedef struct {
    double heat_hot, heat_cold;
    double work;       /* integral of p dV */
    double efficiency; /* work / heat_hot */
    double clausius;   /* heat_hot / hot + heat_cold / cold */
    double closure;    /* relative difference of the gas temperature after and before the cycle */
} CarnotCycle;

/* Carnot's efficiency 1 - cold / hot. */
double carnot_efficiency(double hot, double cold);

/* The efficiency at a finite rate: 1 - (cold / hot) (1 + lag) / (1 - lag). */
double carnot_lagged_efficiency(const CarnotEngine *e);

/* Run cycles until they repeat (at most 200) with `steps` Runge-Kutta steps per stroke and report
 * the last one. The volume starts at 1. When v and p are not NULL they receive the 4 steps + 1
 * points of that cycle. Returns 0, or -1 when an argument is out of range, the engine does no work
 * or the cycles do not settle. */
int carnot_run(const CarnotEngine *e, int steps, CarnotCycle *out, double *v, double *p);

#endif
