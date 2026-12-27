/* Shared by the figure generators (tests/theory_figs.c and tests/figs_*.c). */
#ifndef FIGS_H
#define FIGS_H

#include <stdio.h>

/* docs/theory/figures/values.md, open while the figures are written. */
extern FILE *values;

/* The path of a file in the figure directory; valid until the next call. */
const char *fig_path(const char *name);

/* One generator per model; each returns 0 on success. */
int figs_discs(void);
int figs_carnot(void);
int figs_heat(void);
int figs_brownian(void);
int figs_vdw(void);
int figs_mixing(void);
int figs_diffusion(void);

#endif
