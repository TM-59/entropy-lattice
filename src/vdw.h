/* The van der Waals gas (p + a / V^2)(V - b) = R T: isotherms, critical point and the coexistence
 * of liquid and gas. V is the molar volume; SI units.
 * Theory: docs/theory/06-van-der-waals.md. */
#ifndef VDW_H
#define VDW_H

/* The molar gas constant in J/(mol K), exact in the SI since 2019. */
extern const double GAS_CONSTANT;

typedef struct {
    double a; /* attraction, Pa m^6 / mol^2 */
    double b; /* excluded volume, m^3 / mol */
} Vdw;

typedef struct {
    double temperature, volume, pressure;
} VdwCritical;

typedef struct {
    double liquid, gas; /* molar volumes */
    double pressure;
} VdwCoexistence;

double vdw_pressure(const Vdw *g, double volume, double temperature);

/* dp / dV at constant temperature. */
double vdw_slope(const Vdw *g, double volume, double temperature);

/* The critical point, searched on the isotherms: the temperature at which the largest slope
 * dp / dV reaches zero. */
VdwCritical vdw_critical(const Vdw *g);

/* The two volumes between which dp / dV > 0. Returns -1 at and above the critical temperature. */
int vdw_spinodal(const Vdw *g, double temperature, double *liquid, double *gas);

/* The liquid and the gas that coexist, by Maxwell's equal areas. Returns -1 at and above the
 * critical temperature. */
int vdw_coexistence(const Vdw *g, double temperature, VdwCoexistence *out);

#endif
