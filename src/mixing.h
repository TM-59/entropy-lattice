/* The entropy of mixing: arrangements of particles on sites are counted, and a box of two kinds of
 * particles is mixed by random exchanges. Theory: docs/theory/07-entropy-of-mixing.md. */
#ifndef MIXING_H
#define MIXING_H

#include <stdint.h>

/* The ideal entropy of mixing per particle in units of k_B, -sum x_i ln x_i. */
double mixing_entropy(int kinds, const double *fraction);

/* The number of different arrangements of count[i] particles of each kind on as many sites, found by
 * visiting every one of them. Meant for some 20 sites. */
uint64_t mixing_list_states(int kinds, const int *count);

/* ln C(sites, k) for k = 0 .. sites, counted site by site (Pascal's rule). */
void mixing_log_binomials(int sites, double *out);

/* ln W for any number of kinds, from the counts above. Returns NAN when out of memory. */
double mixing_log_states(int kinds, const int *count);

/* A box of columns x rows sites, periodic along the columns and closed at the left and the right.
 * Kind 1 fills the left half at the start, kind 0 the right half. */
typedef struct {
    int columns, rows;
    unsigned char *kind; /* columns * rows entries; site (x, y) is x * rows + y */
    double *log_ways;    /* rows + 1 values of ln C(rows, k) */
    uint64_t rng;
} MixingBox;

/* `columns` must be even. Returns 0 on success. */
int mixing_init(MixingBox *box, int columns, int rows, uint64_t seed);
void mixing_free(MixingBox *box);

/* One sweep: as many exchanges of random neighbours as there are sites. */
void mixing_sweep(MixingBox *box);

/* ln of the number of arrangements that have the present composition of every column. */
double mixing_box_entropy(const MixingBox *box);

/* The average of mixing_box_entropy over all arrangements of the box. */
double mixing_box_equilibrium(const MixingBox *box);

#endif
