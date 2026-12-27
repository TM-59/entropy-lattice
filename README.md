# entropy-lattice

Thermodynamics and statistical mechanics in C11: an Ising lattice, a hard-disc gas, a Carnot engine, diffusion and mixing, each checked against theory.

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

### Hard-disc gas and the Maxwell–Boltzmann distribution

400 hard discs in a box, all started with the same speed and moved exactly from collision to collision ([src/discs.c](src/discs.c), theory in [docs/theory/02-maxwell-boltzmann.md](docs/theory/02-maxwell-boltzmann.md)).

![Speed histogram of the relaxed gas on the Maxwell-Boltzmann density](docs/theory/figures/discs-speeds.svg)

| Check (400 discs covering 1 % of the box, $T = E/N = 1$) | Measured | Theory | Difference | Tolerance |
|---|---|---|---|---|
| $\chi^2$ of 20 000 speeds in 20 equiprobable bins (7600 for the 400 speeds at the start) | 17.3 | 19 on average | — | below 43.82, the 99.9 % point |
| $\langle v^4 \rangle / \langle v^2 \rangle^2$ | 2.0045 | $2N/(N + 1) = 1.9950$ | 0.48 % | 3 % |
| Pressure on the walls, $pA/NT$ | 1.0203 | $1 + 2\eta = 1.02$ | 0.03 % | 3 % |
| Change of the energy over 40 000 collisions | $2.8 \times 10^{-16}$ | constant | — | $1 \times 10^{-10}$ |

### Carnot cycle

An ideal-gas engine between two baths whose heat and work are integrated along the four strokes, infinitely slow or at a finite rate ([src/carnot.c](src/carnot.c), theory in [docs/theory/03-carnot.md](docs/theory/03-carnot.md)).

![Efficiency of the simulated engine against its rate, with Carnot's limit](docs/theory/figures/carnot-rate.svg)

| Efficiency for $T_h = 500$, $T_c = 300$ | Measured | Theory | Relative difference | Tolerance |
|---|---|---|---|---|
| Infinitely slow, $1 - T_c/T_h$ | 0.400000000 | 0.400000000 | $5.6 \times 10^{-14}$ | $1 \times 10^{-8}$ |
| Finite rate $x = 0.01$, $1 - (T_c/T_h)(1 + x)/(1 - x)$ | 0.387878788 | 0.387878788 | $5.3 \times 10^{-13}$ | $1 \times 10^{-8}$ |
| Finite rate $x = 0.1$ | 0.266666667 | 0.266666667 | $6.7 \times 10^{-13}$ | $1 \times 10^{-8}$ |
| Loss divided by $x$ at $x = 0.001$, against $2T_c/T_h$ | 1.2012 | 1.2 | 0.10 % | 0.2 % |

### Heat equation

A rod with its ends kept at zero, stepped explicitly on a grid ([src/heat.c](src/heat.c), theory in [docs/theory/04-heat-equation.md](docs/theory/04-heat-equation.md)).

![Decay of three sine modes, simulated and in theory](docs/theory/figures/heat-decay.svg)

| Check (rod of 0.5 m, $\alpha = 1.17 \times 10^{-4}$ m²/s) | Measured | Theory | Relative difference | Tolerance |
|---|---|---|---|---|
| Mode 1 after $1/\alpha k^2$, 100 intervals | 0.367850 | $e^{-\alpha k^2 t}$ = 0.367866 | $4.1 \times 10^{-5}$ | $1 \times 10^{-3}$ |
| Mode 3 after $1/\alpha k^2$, 100 intervals | 0.368002 | $e^{-\alpha k^2 t}$ = 0.368138 | $3.7 \times 10^{-4}$ | $1 \times 10^{-3}$ |
| Order in the grid spacing | 2.0012 | 2 | 0.06 % | 2 % |
| Mode 19 of 20 intervals after 10 steps, $r = 0.4$ | 0.005124235 | $(1 - 4r\sin^2(19\pi/40))^{10}$ | $2.9 \times 10^{-15}$ | $1 \times 10^{-10}$ |

### Brownian motion and the Einstein relation

Spheres in water pushed about by thermal noise, stepped with the exact distribution of the Langevin equation ([src/brownian.c](src/brownian.c), theory in [docs/theory/05-brownian-motion.md](docs/theory/05-brownian-motion.md)).

![Mean-square displacement from free flight to diffusion](docs/theory/figures/brownian-msd.svg)

| Check (100 000 spheres of 1 µm diameter, 25 °C) | Measured | Theory | Relative difference | Tolerance |
|---|---|---|---|---|
| Late slope of $\langle x^2 \rangle$ (m²/s) | $9.876 \times 10^{-13}$ | $2D = 2k_BT/6\pi\eta a = 9.815 \times 10^{-13}$ | 0.62 % | 2.2 % |
| $D/\mu$ with the mobility $\mu$ measured under a force (J) | $4.133 \times 10^{-21}$ | $k_BT = 4.116 \times 10^{-21}$ | 0.41 % | 2.2 % |
| Mobility (s/kg) | $1.19210 \times 10^{8}$ | $1/6\pi\eta a = 1.19217 \times 10^{8}$ | 0.006 % | 0.1 % |
| $\langle v^2 \rangle$ (m²/s²) | $7.484 \times 10^{-6}$ | $k_BT/m = 7.487 \times 10^{-6}$ | 0.05 % | 2 % |

### Van der Waals gas and the critical point

Isotherms of a gas with attraction $a$ and excluded volume $b$; the critical point is searched on them, and liquid and gas are found by equal areas ([src/vdw.c](src/vdw.c), theory in [docs/theory/06-van-der-waals.md](docs/theory/06-van-der-waals.md)).

![Van der Waals isotherms of carbon dioxide with the critical point](docs/theory/figures/vdw-isotherms.svg)

| Check ($a = 0.3657$ Pa m⁶/mol², $b = 4.284 \times 10^{-5}$ m³/mol) | Measured | Theory | Relative difference | Tolerance |
|---|---|---|---|---|
| Critical temperature (K) | 304.205832 | $8a/27Rb$ = 304.205832 | below $10^{-15}$ | $1 \times 10^{-10}$ |
| Critical pressure (Pa) | 7380100.43 | $a/27b^2$ = 7380100.43 | below $10^{-15}$ | $1 \times 10^{-10}$ |
| Coexistence pressure at $0.9\,T_c$ over $p_c$ | 0.646998 | 0.6470 (Johnston 2014) | $2.6 \times 10^{-6}$ | $4 \times 10^{-4}$ |
| Volume of the gas at $0.9\,T_c$ over $V_c$ | 2.34884 | 2.349 (Johnston 2014) | $6.7 \times 10^{-5}$ | $4 \times 10^{-4}$ |
| $(n_l - n_g)/n_c$ over $(1 - T/T_c)^{1/2}$ at $1 - T/T_c = 10^{-4}$ | 3.99990 | 4 | $2.6 \times 10^{-5}$ | $1 \times 10^{-3}$ |

### Entropy of mixing

Arrangements of several kinds of particles are counted one by one and site by site, and a box of two kinds is mixed by random exchanges of neighbours ([src/mixing.c](src/mixing.c), theory in [docs/theory/07-entropy-of-mixing.md](docs/theory/07-entropy-of-mixing.md)).

![Entropy of mixing counted on 10, 40 and 1000 sites with the formula](docs/theory/figures/mixing-composition.svg)

| Check | Measured | Theory | Relative difference | Tolerance |
|---|---|---|---|---|
| Entropy of 600 + 600 particles by counting ($k_B$) | 828.0056 | $-N\sum x_i\ln x_i$ = 831.7766 | 0.45 % | 1 % |
| The same with the first correction for finite $N$ | 828.0056 | 828.0058 | $2.5 \times 10^{-7}$ | $2 \times 10^{-6}$ |
| $-\ln$ of the fraction of time a box of 4 + 4 is found unmixed | 4.2603 | $\ln 70$ = 4.2485 | 0.28 % | 0.8 % |
| Entropy of a mixed box of 32 × 32 sites ($k_B$) | 631.709 | average over all arrangements 631.593 | 0.018 % | 0.3 % |

### Fick's law and random walks

A dye made of independent random walkers on a line of sites, whose crossings are counted ([src/diffusion.c](src/diffusion.c), theory in [docs/theory/08-fick.md](docs/theory/08-fick.md)).

![Dye front after 25, 100 and 400 steps with the error function](docs/theory/figures/dye-front.svg)

| Check (walkers that hop in half of the steps, $D = 1/4$) | Measured | Theory | Relative difference | Tolerance |
|---|---|---|---|---|
| $\langle x^2 \rangle$ of 100 000 walkers after 400 steps | 201.76 | $2Dt$ = 200 | 0.88 % | 1.8 % |
| Crossings per step between two vessels, gradient 50 | 12.482 | $D c_0/L$ = 12.5 | 0.15 % | 0.8 % |
| Largest deviation of the dye front after 400 steps, over $c_0$ | 0.020 | $\tfrac12\mathrm{erfc}(x/\sqrt{4Dt})$ | — | 0.032 |
| Dye beyond the starting line after 400 steps, over $c_0$ | 5.6429 | $\sqrt{Dt/\pi}$ = 5.6419 | 0.02 % | 2.3 % |

## Running

```sh
make            # build the tests and the figure generator
make test       # the models against theory (about 1 min)
make check      # build, tests and the theory handbook check
make theory-figs   # regenerate docs/theory/figures and values.md (about 2 min)
make theory-check  # docs/theory against the code
```

Needs a C11 compiler and `make`; the handbook check needs Python 3 (standard library only).

## License

MIT, see [LICENSE](LICENSE).
