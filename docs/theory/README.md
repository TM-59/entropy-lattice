# Theory handbook

Why the program is correct, from the repository alone: every law, theorem and numerical rule the code relies on, each stated in Markdown **with a figure**, the place in the code that implements it, and the test that checks it against theory within a stated tolerance.

- Units: $J = 1$, $k_B = 1$; energies and temperatures are pure numbers; quantities are per spin unless stated.
- Figures and the numbers quoted in the text are produced by the code itself: `make theory-figs` rewrites [figures/](figures/) and [figures/values.md](figures/values.md).
- `make theory-check` fails when a statement has no figure, a link or figure is broken, a referenced function or test no longer exists, or a public function is missing from the tables below.

## Pages

1. [The Ising model with Metropolis sampling](01-ising.md) — energy and the Boltzmann distribution, the Metropolis rule, Onsager's $T_c$ and energy, Yang's magnetisation, the specific-heat peak

## How the pieces depend on each other

```mermaid
flowchart TD
    S01["S01 energy, magnetisation, Boltzmann distribution"] --> S02["S02 Metropolis rule, detailed balance"]
    S01 --> S03["S03 Onsager: T_c and e(T)"]
    S02 --> S03
    S03 --> S04["S04 Yang m(T), Binder crossing"]
    S02 --> S04
    S03 --> S05["S05 specific-heat peak at T_c"]
    S02 --> S05
```

## Coverage: statement → page → figure → code → test

| ID | Statement | Page | Figure | Code | Test |
|---|---|---|---|---|---|
| S01 | Energy $H = -J\sum s_i s_j$, magnetisation and the Boltzmann averages | [1](01-ising.md) | `figures/snapshots.svg` | `src/ising.c#ising_init`, `src/ising.c#ising_energy`, `src/ising.c#ising_magnetisation`, `src/ising.c#ising_run` | `tests/test_ising.c#test_metropolis_matches_exact_enumeration` |
| S02 | Metropolis acceptance $\min(1, e^{-\Delta E/T})$ satisfies detailed balance | [1](01-ising.md) | `figures/acceptance.svg` | `src/ising.c#ising_sweep`, `src/ising.c#ising_set_temperature` | `tests/test_ising.c#test_metropolis_matches_exact_enumeration`, `tests/test_ising.c#test_running_totals_match_a_recount` |
| S03 | Onsager: $T_c = 2/\ln(1+\sqrt 2)$ and the exact energy $e(T)$ | [1](01-ising.md) | `figures/energy.svg` | `src/ising.c#ising_critical_temperature`, `src/ising.c#ising_onsager_energy` | `tests/test_ising.c#test_energy_matches_onsager` |
| S04 | Yang's spontaneous magnetisation; the Binder cumulants cross at $T_c$ | [1](01-ising.md) | `figures/magnetisation.svg`, `figures/binder.svg` | `src/ising.c#ising_yang_magnetisation`, `src/ising.c#ising_run` | `tests/test_ising.c#test_magnetisation_matches_yang`, `tests/test_ising.c#test_binder_crossing_is_near_tc` |
| S05 | The specific heat peaks at $T_c$ (within $O(1/L)$) | [1](01-ising.md) | `figures/specific-heat.svg` | `src/ising.c#ising_run` | `tests/test_ising.c#test_specific_heat_peaks_near_tc` |

## Checks and tolerances

| Test | What is compared | Tolerance |
|---|---|---|
| `test_metropolis_matches_exact_enumeration` | 4 × 4 lattice, $T = 2.0, 3.0$: sampled $e$, $m$, $c$ against exact sums over all $2^{16}$ states | 1 % ($e$, $m$), 2 % ($c$) |
| `test_running_totals_match_a_recount` | $H$ and $M$ kept by the sweep against a fresh count | exact |
| `test_energy_matches_onsager` | 32 × 32, $T = 1.8, 3.0$: sampled $e$ against Onsager's $e(T)$ | 1 % |
| `test_magnetisation_matches_yang` | 32 × 32, $T = 1.8, 2.0, 2.1$: sampled $\langle\lvert M\rvert\rangle/N$ against Yang's $m(T)$ | 2 % |
| `test_binder_crossing_is_near_tc` | crossing of $U(T)$ for $L = 8$ and $L = 16$ against $T_c$ | 2 % |
| `test_specific_heat_peaks_near_tc` | 32 × 32: fitted peak temperature of $c(T)$ against $T_c$ | 2 % |

## Public functions that state no law

These are plumbing; they appear here so that the check can tell "not a law" from "forgotten".

| Function | What it is |
|---|---|
| `src/ising.c#ising_free` | releases the spin array |
| `src/ising.c#ising_uniform` | the SplitMix64 random number generator, uniform on $[0, 1)$ |
| `src/svg.c#svg_plot` | writes the line and point charts of this handbook (`make theory-figs`) |
