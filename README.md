# entropy-lattice

Thermodynamics and statistical mechanics in C11: an Ising lattice, a hard-disc gas, a Carnot engine and diffusion, each checked against theory.

Plain C11 with only `libm`. Every model is checked against theory: each law or equation the code relies on is stated in the theory handbook ([docs/theory](docs/theory/README.md)) with a figure, the function that implements it and the test that checks it.

## Models

### Ising model with Metropolis sampling

A periodic $L \times L$ lattice of spins $s_i = \pm 1$ with energy $H = -J \sum_{\langle ij \rangle} s_i s_j$, sampled with single-spin Metropolis moves ([src/ising.c](src/ising.c), theory in [docs/theory/01-ising.md](docs/theory/01-ising.md)).

![Snapshots below, at and above T_c](docs/theory/figures/snapshots.svg)

![Magnetisation against Yang's exact result](docs/theory/figures/magnetisation.svg)

What `make test` compares with theory (measured on the current code):

| Check | Measured | Theory | Difference | Tolerance |
|---|---|---|---|---|
| Specific-heat peak, 32 × 32 (fitted) | $T = 2.3013$ | $T_c = 2/\ln(1+\sqrt 2) = 2.2692$ | 1.42 % | 2 % |
| Binder-cumulant crossing, 8 × 8 and 16 × 16 | $T = 2.2593$ | $T_c = 2.2692$ | 0.44 % | 2 % |
| Magnetisation, 32 × 32, $T = 2.1$ | 0.86868 | Yang 0.86875 | 0.01 % | 2 % |
| Energy per spin, 32 × 32, $T = 3.0$ | −0.81640 | Onsager −0.81731 | 0.11 % | 1 % |
| Specific heat, 4 × 4, $T = 2.0$ | 0.61057 | exact enumeration 0.60553 | 0.83 % | 2 % |

The specific-heat peak of a finite lattice sits above $T_c$ by an amount that shrinks as $1/L$; the figure in the handbook shows it moving towards $T_c$ from 16 × 16 to 32 × 32.

## Running

```sh
make            # build the tests and the figure generator
make test       # the models against theory (about 30 s)
make check      # build, tests and the theory handbook check
make theory-figs   # regenerate docs/theory/figures and values.md (about 1 min)
make theory-check  # docs/theory against the code
```

Needs a C11 compiler and `make`; the handbook check needs Python 3 (standard library only).

## Planned models

Thermodynamics and statistical mechanics: Maxwell–Boltzmann gas, Carnot cycle, heat equation, Brownian motion, van der Waals gas, entropy of mixing and Fick's law.

## License

MIT, see [LICENSE](LICENSE).
