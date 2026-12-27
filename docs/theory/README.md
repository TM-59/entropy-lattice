# Theory handbook

Why the program is correct, from the repository alone: every law, theorem and numerical rule the code relies on, each stated in Markdown **with a figure**, the place in the code that implements it, and the test that checks it against theory within a stated tolerance.

- Units: each page states its own; most set $k_B = 1$ and make energies and temperatures pure numbers.
- Figures and the numbers quoted in the text are produced by the code itself: `make theory-figs` rewrites [figures/](figures/) and [figures/values.md](figures/values.md).
- `make theory-check` fails when a statement has no figure, a link or figure is broken, a referenced function or test no longer exists, or a public function is missing from the tables below.

## Pages

1. [The Ising model with Metropolis sampling](01-ising.md) — energy and the Boltzmann distribution, the Metropolis rule, Onsager's $T_c$ and energy, Yang's magnetisation, the specific-heat peak
2. [The hard-disc gas and the Maxwell–Boltzmann distribution](02-maxwell-boltzmann.md) — motion from collision to collision, the relaxed speeds, the pressure of a dilute gas
3. [The Carnot cycle](03-carnot.md) — the efficiency of a reversible engine, an engine at a finite rate
4. [The heat equation](04-heat-equation.md) — decay of sine modes, the explicit scheme and its limit
5. [Brownian motion and the Einstein relation](05-brownian-motion.md) — the Langevin equation, from ballistic to diffusive motion, diffusion and mobility
6. [The van der Waals gas and the critical point](06-van-der-waals.md) — isotherms, the critical point, liquid and gas in equilibrium
7. [The entropy of mixing](07-entropy-of-mixing.md) — counting arrangements, a box mixed by random exchanges
8. [Fick's law and random walks](08-fick.md) — the spreading of a random walk, the flux along a gradient, a dye front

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
    S06["S06 hard discs, collision to collision"] --> S07["S07 Maxwell-Boltzmann speeds"]
    S06 --> S08["S08 pressure of a dilute gas"]
    S07 --> S08
    S09["S09 Carnot efficiency"] --> S10["S10 engine at a finite rate"]
    S11["S11 decay of sine modes"] --> S12["S12 explicit scheme: factor, order, stability"]
    S13["S13 Langevin equation"] --> S14["S14 mean-square displacement"]
    S14 --> S15["S15 Einstein relation"]
    S13 --> S15
    S16["S16 van der Waals equation"] --> S17["S17 critical point"]
    S16 --> S18["S18 coexistence"]
    S17 --> S18
    S19["S19 entropy of mixing by counting"] --> S20["S20 a box mixed by exchanges"]
    S21["S21 random walk"] --> S22["S22 Fick's first law"]
    S21 --> S23["S23 dye front"]
    S22 --> S23
    S22 --> S20
```

## Coverage: statement → page → figure → code → test

| ID | Statement | Page | Figure | Code | Test |
|---|---|---|---|---|---|
| S01 | Energy $H = -J\sum s_i s_j$, magnetisation and the Boltzmann averages | [1](01-ising.md) | `figures/snapshots.svg` | `src/ising.c#ising_init`, `src/ising.c#ising_energy`, `src/ising.c#ising_magnetisation`, `src/ising.c#ising_run` | `tests/test_ising.c#test_metropolis_matches_exact_enumeration` |
| S02 | Metropolis acceptance $\min(1, e^{-\Delta E/T})$ satisfies detailed balance | [1](01-ising.md) | `figures/acceptance.svg` | `src/ising.c#ising_sweep`, `src/ising.c#ising_set_temperature` | `tests/test_ising.c#test_metropolis_matches_exact_enumeration`, `tests/test_ising.c#test_running_totals_match_a_recount` |
| S03 | Onsager: $T_c = 2/\ln(1+\sqrt 2)$ and the exact energy $e(T)$ | [1](01-ising.md) | `figures/energy.svg` | `src/ising.c#ising_critical_temperature`, `src/ising.c#ising_onsager_energy` | `tests/test_ising.c#test_energy_matches_onsager` |
| S04 | Yang's spontaneous magnetisation; the Binder cumulants cross at $T_c$ | [1](01-ising.md) | `figures/magnetisation.svg`, `figures/binder.svg` | `src/ising.c#ising_yang_magnetisation`, `src/ising.c#ising_run` | `tests/test_ising.c#test_magnetisation_matches_yang`, `tests/test_ising.c#test_binder_crossing_is_near_tc` |
| S05 | The specific heat peaks at $T_c$ (within $O(1/L)$) | [1](01-ising.md) | `figures/specific-heat.svg` | `src/ising.c#ising_run` | `tests/test_ising.c#test_specific_heat_peaks_near_tc` |
| S06 | Hard discs move freely until they touch and then exchange the velocity components along the line of centres, which conserves the energy | [2](02-maxwell-boltzmann.md) | `figures/discs-box.svg` | `src/discs.c#discs_init`, `src/discs.c#discs_run`, `src/discs.c#discs_energy` | `tests/test_discs.c#test_discs_conserve_energy_and_do_not_overlap` |
| S07 | The speeds relax to $f(v) = (v/T)\,e^{-v^2/2T}$ with $T = E/N$ | [2](02-maxwell-boltzmann.md) | `figures/discs-speeds.svg`, `figures/discs-relaxation.svg` | `src/discs.c#maxwell_speed_density`, `src/discs.c#maxwell_speed_cdf`, `src/discs.c#maxwell_chi_squared`, `src/discs.c#discs_temperature` | `tests/test_discs.c#test_discs_relax_to_maxwell_boltzmann`, `tests/test_discs.c#test_maxwell_density_and_moments` |
| S08 | A dilute gas of discs has the pressure $pA = NT(1 + 2\eta)$ | [2](02-maxwell-boltzmann.md) | `figures/discs-pressure.svg` | `src/discs.c#discs_compressibility`, `src/discs.c#discs_reset_counters` | `tests/test_discs.c#test_discs_relax_to_maxwell_boltzmann` |
| S09 | A reversible engine between $T_h$ and $T_c$ has the efficiency $1 - T_c/T_h$ | [3](03-carnot.md) | `figures/carnot-cycle.svg` | `src/carnot.c#carnot_efficiency`, `src/carnot.c#carnot_run` | `tests/test_carnot.c#test_carnot_efficiency_of_the_slow_engine` |
| S10 | At the finite rate $x$ the efficiency is $1 - (T_c/T_h)(1 + x)/(1 - x)$, which tends to Carnot's as $x \to 0$ | [3](03-carnot.md) | `figures/carnot-rate.svg` | `src/carnot.c#carnot_lagged_efficiency`, `src/carnot.c#carnot_run` | `tests/test_carnot.c#test_carnot_efficiency_at_a_finite_rate`, `tests/test_carnot.c#test_carnot_is_the_limit_of_slow_engines` |
| S11 | A sine mode of the heat equation decays as $e^{-\alpha k^2 t}$, and modes add | [4](04-heat-equation.md) | `figures/heat-decay.svg`, `figures/heat-profiles.svg` | `src/heat.c#heat_decay`, `src/heat.c#heat_add_mode`, `src/heat.c#heat_step`, `src/heat.c#heat_mode_amplitude` | `tests/test_heat.c#test_heat_sine_modes_decay`, `tests/test_heat.c#test_heat_modes_add_up` |
| S12 | An explicit step multiplies mode $m$ by $1 - 4r\sin^2(m\pi/2n)$; the order is 2 and the limit $r \le 1/2$ | [4](04-heat-equation.md) | `figures/heat-convergence.svg`, `figures/heat-stability.svg` | `src/heat.c#heat_step_factor`, `src/heat.c#heat_step`, `src/heat.c#heat_stable_step` | `tests/test_heat.c#test_heat_step_factor`, `tests/test_heat.c#test_heat_error_falls_as_dx_squared`, `tests/test_heat.c#test_heat_stability_limit` |
| S13 | A sphere under friction and thermal noise has $\langle v^2 \rangle = k_BT/m$ and forgets its velocity as $e^{-t/\tau}$, $\tau = m/\gamma$ | [5](05-brownian-motion.md) | `figures/brownian-velocity.svg` | `src/brownian.c#brownian_step`, `src/brownian.c#brownian_thermal_velocity`, `src/brownian.c#brownian_mass`, `src/brownian.c#brownian_friction`, `src/brownian.c#brownian_relaxation_time`, `src/rng.c#rng_normal` | `tests/test_brownian.c#test_brownian_velocity`, `tests/test_brownian.c#test_rng_normal_moments` |
| S14 | $\langle x^2 \rangle = 2D[t - \tau(1 - e^{-t/\tau})]$: ballistic at first, of slope $2D$ later | [5](05-brownian-motion.md) | `figures/brownian-msd.svg`, `figures/brownian-paths.svg` | `src/brownian.c#brownian_msd` | `tests/test_brownian.c#test_brownian_msd_does_not_depend_on_the_step`, `tests/test_brownian.c#test_brownian_msd_slope_is_2d` |
| S15 | Diffusion and mobility obey $D = \mu k_BT = k_BT/6\pi\eta a$ | [5](05-brownian-motion.md) | `figures/brownian-radius.svg` | `src/brownian.c#brownian_diffusion` | `tests/test_brownian.c#test_einstein_relation`, `tests/test_brownian.c#test_brownian_msd_slope_is_2d` |
| S16 | $(p + a/V^2)(V - b) = RT$, ideal when dilute | [6](06-van-der-waals.md) | `figures/vdw-isotherms.svg` | `src/vdw.c#vdw_pressure`, `src/vdw.c#vdw_slope` | `tests/test_vdw.c#test_vdw_isotherm` |
| S17 | The critical point is $V_c = 3b$, $T_c = 8a/27Rb$, $p_c = a/27b^2$, and all gases agree in its units | [6](06-van-der-waals.md) | `figures/vdw-critical.svg` | `src/vdw.c#vdw_critical` | `tests/test_vdw.c#test_vdw_critical_point`, `tests/test_vdw.c#test_vdw_corresponding_states` |
| S18 | Liquid and gas coexist at the pressure of equal areas; their density difference vanishes as $4(1 - T/T_c)^{1/2}$ | [6](06-van-der-waals.md) | `figures/vdw-coexistence.svg`, `figures/vdw-density-gap.svg` | `src/vdw.c#vdw_coexistence`, `src/vdw.c#vdw_spinodal` | `tests/test_vdw.c#test_vdw_coexistence_against_published_values`, `tests/test_vdw.c#test_vdw_equal_areas`, `tests/test_vdw.c#test_vdw_density_difference_near_tc` |
| S19 | Mixing has the entropy $k_B\ln(N!/n_1!\,n_2!\cdots) \to -Nk_B\sum x_i\ln x_i$ | [7](07-entropy-of-mixing.md) | `figures/mixing-composition.svg`, `figures/mixing-finite-size.svg` | `src/mixing.c#mixing_list_states`, `src/mixing.c#mixing_log_binomials`, `src/mixing.c#mixing_log_states`, `src/mixing.c#mixing_entropy` | `tests/test_mixing.c#test_mixing_lists_every_arrangement`, `tests/test_mixing.c#test_mixing_entropy_matches_the_formula`, `tests/test_mixing.c#test_mixing_like_particles_have_no_entropy` |
| S20 | Random exchanges make all $W$ arrangements equally likely: a box is found unmixed in the fraction $e^{-\Delta S/k_B}$, and its entropy rises to the average over all arrangements | [7](07-entropy-of-mixing.md) | `figures/mixing-rise.svg` | `src/mixing.c#mixing_init`, `src/mixing.c#mixing_sweep`, `src/mixing.c#mixing_box_entropy`, `src/mixing.c#mixing_box_equilibrium` | `tests/test_mixing.c#test_mixing_visits_every_arrangement_equally`, `tests/test_mixing.c#test_mixing_box_reaches_equilibrium` |
| S21 | A random walk has $\langle x^2 \rangle = 2Dt$ with $D = pa^2/2\Delta t$ and ends in a normal distribution | [8](08-fick.md) | `figures/walk-spread.svg` | `src/diffusion.c#dye_step`, `src/diffusion.c#dye_diffusion`, `src/diffusion.c#dye_point_source` | `tests/test_diffusion.c#test_walk_spreads_as_2dt`, `tests/test_diffusion.c#test_walk_ends_in_a_normal_distribution` |
| S22 | Fick's first law $J = -D\,\partial_x c$ | [8](08-fick.md) | `figures/fick-flux.svg` | `src/diffusion.c#dye_step`, `src/diffusion.c#dye_hold` | `tests/test_diffusion.c#test_fick_flux_is_d_times_the_gradient` |
| S23 | A dye front spreads as $\tfrac12\mathrm{erfc}(x/\sqrt{4Dt})$, and $\sqrt{Dt/\pi}$ of it crosses the start | [8](08-fick.md) | `figures/dye-front.svg`, `figures/dye-amount.svg` | `src/diffusion.c#dye_front`, `src/diffusion.c#dye_front_amount`, `src/diffusion.c#dye_step` | `tests/test_diffusion.c#test_dye_front_matches_the_error_function`, `tests/test_diffusion.c#test_dye_solutions_obey_fick` |

## Checks and tolerances

### Ising model

| Test | What is compared | Tolerance |
|---|---|---|
| `test_metropolis_matches_exact_enumeration` | 4 × 4 lattice, $T = 2.0, 3.0$: sampled $e$, $m$, $c$ against exact sums over all $2^{16}$ states | 1 % ($e$, $m$), 2 % ($c$) |
| `test_running_totals_match_a_recount` | $H$ and $M$ kept by the sweep against a fresh count | exact |
| `test_energy_matches_onsager` | 32 × 32, $T = 1.8, 3.0$: sampled $e$ against Onsager's $e(T)$ | 1 % |
| `test_magnetisation_matches_yang` | 32 × 32, $T = 1.8, 2.0, 2.1$: sampled $\langle\lvert M\rvert\rangle/N$ against Yang's $m(T)$ | 2 % |
| `test_binder_crossing_is_near_tc` | crossing of $U(T)$ for $L = 8$ and $L = 16$ against $T_c$ | 2 % |
| `test_specific_heat_peaks_near_tc` | 32 × 32: fitted peak temperature of $c(T)$ against $T_c$ | 2 % |

### Hard-disc gas

All runs use 400 discs covering 1 % of a unit box, started with the speed $\sqrt 2$ ($T = 1$), and fixed seeds.

| Test | What is compared | Tolerance | Why this tolerance |
|---|---|---|---|
| `test_discs_conserve_energy_and_do_not_overlap` | 40 000 collisions: relative change of the energy; deepest overlap of a pair or with a wall, relative to contact | $1 \times 10^{-10}$; $1 \times 10^{-9}$ | rounding only: some $10^5$ events of $10^{-16}$ each, divided by a radius of 0.003 |
| `test_discs_relax_to_maxwell_boltzmann` | $\chi^2$ in 20 equiprobable bins: 400 initial speeds; 20 000 speeds from 50 snapshots, 10 collisions per disc apart, after 20 collisions per disc | above 1000; below 43.82 | the 99.9 % point of $\chi^2$ with 19 degrees of freedom: a correct gas fails once in 1000 seeds |
| — | the same speeds: $\langle v^4 \rangle / \langle v^2 \rangle^2$ against $2N/(N + 1)$ | 3 % | 4 standard errors of 20 000 samples at fixed energy are 2.8 % |
| — | $pA/NT$ against $1 + 2\eta$ | 3 % | some 40 000 wall collisions give a standard error of 0.6 % |
| `test_maxwell_density_and_moments` | $f$ against the slope of $F$; mean and mean square of $f$ against $\sqrt{\pi T/2}$ and $2T$ | $1 \times 10^{-8}$; $1 \times 10^{-6}$ (relative) | errors of the difference quotient and of the midpoint sum |

### Carnot cycle

$nR = 1$, 1000 Runge–Kutta steps per stroke for the slow engine and 4000 at a finite rate.

| Test | What is compared | Tolerance | Why this tolerance |
|---|---|---|---|
| `test_carnot_efficiency_of_the_slow_engine` | $(T_h, T_c, \gamma, V_2/V_1)$ = (500, 300, 5/3, 2), (500, 300, 1.4, 3), (900, 280, 5/3, 1.5), (310, 300, 1.4, 2): simulated $W/Q_h$ against $1 - T_c/T_h$ | $1 \times 10^{-8}$ (relative) | the Runge–Kutta error of a stroke is about $10^{-12}$; the last engine turns only 3 % into work, which magnifies it |
| — | $Q_h$ against $T_h\ln(V_2/V_1)$; $W - Q_h - Q_c$; $Q_h/T_h + Q_c/T_c$ | $1 \times 10^{-10}$ (relative) | the same error without the magnification |
| `test_carnot_efficiency_at_a_finite_rate` | $x = 0.01, 0.05, 0.1, 0.2$: efficiency against $\eta(x)$; order; sign of $Q_h/T_h + Q_c/T_c$ | $1 \times 10^{-8}$ (relative); strictly falling; negative | the cycles are repeated until they close within $10^{-10}$ |
| `test_carnot_is_the_limit_of_slow_engines` | $x = 0.001$: (Carnot's efficiency − simulated)/$x$ against $2T_c/T_h$ | 0.2 % | the next term of $\eta(x)$ is $x$ = 0.1 % of the first |

### Heat equation

A rod of 0.5 m with $\alpha = 1.17 \times 10^{-4}$ m²/s.

| Test | What is compared | Tolerance | Why this tolerance |
|---|---|---|---|
| `test_heat_sine_modes_decay` | 100 intervals, $r = 1/4$: amplitudes of modes 1–3 after $1/\alpha k_m^2$ against $e^{-\alpha k_m^2 t}$ | $1 \times 10^{-3}$ (relative) | S12 predicts an error of $k_m^2\Delta x^2/24$, at most $3.7 \times 10^{-4}$ |
| `test_heat_modes_add_up` | the whole profile of $40\sin k_1x - 15\sin k_3x$ after 1000 steps | 0.04 | one thousandth of the largest amplitude, by the same estimate |
| `test_heat_step_factor` | 20 intervals, $r = 0.4$: modes 1, 7, 19 after 10 steps against $g_m^{10}$ | $1 \times 10^{-10}$ (relative) | exact up to rounding, which grows by the ratio of the largest $g$ to $g_m$ |
| `test_heat_error_falls_as_dx_squared` | order from 20 and 40 intervals at the same time and $r = 1/4$ | 2 % of 2 | the next term of the error is of the relative size $k^2\Delta x^2 = 2.5$ % on the coarse grid |
| `test_heat_stability_limit` | mode 19 of 20 after 1000 steps | below 1 at $r = 0.499$; above $10^3$ at $r = 0.51$ | $\lvert g_{19} \rvert^{1000}$ is $7 \times 10^{-8}$ and $6 \times 10^{11}$ |

### Brownian motion

100 000 independent spheres of 1 µm diameter in water at 25 °C, fixed seeds. The statistical tolerances are 4 standard errors, rounded up: a correct model fails such a check about once in 16 000 seeds.

| Test | What is compared | Tolerance | Why this tolerance |
|---|---|---|---|
| `test_rng_normal_moments` | mean, variance and fourth moment of $10^6$ normal numbers against 0, 1, 3 | 0.004; 0.6 %; 1.4 % | standard errors 0.001, 0.14 % and 0.33 % |
| `test_brownian_velocity` | $\langle v^2 \rangle$ against $k_BT/m$; correlation at $\tau$ and $2\tau$ against $e^{-1}$ and $e^{-2}$ | 2 %; 0.015 (absolute) | standard errors 0.45 % and 0.0034 |
| `test_brownian_msd_does_not_depend_on_the_step` | $\langle x^2 \rangle$ at $0.2\tau$ and $5\tau$ with steps of $\tau/10$, at $5\tau$ with one step, against S14 | 2 % | standard error 0.45 % |
| `test_brownian_msd_slope_is_2d` | slope of $\langle x^2 \rangle$ from $20\tau$ to $100\tau$ against $2D$; $\langle x^4 \rangle/\langle x^2 \rangle^2$ against 3 | 2.2 %; 2.1 % | standard errors 0.55 % and 0.52 % |
| `test_einstein_relation` | drift per force against $1/6\pi\eta a$; slope/2 over the measured mobility against $k_BT$ | 0.1 %; 2.2 % | standard errors 0.014 % (the force carries the spheres 25 times as far as they spread) and 0.55 % |

### Van der Waals gas

| Test | What is compared | Tolerance | Why this tolerance |
|---|---|---|---|
| `test_vdw_isotherm` | the equation at four volumes; slope against a difference quotient; first correction to the ideal gas at 0.1 m³/mol | $1 \times 10^{-13}$; $1 \times 10^{-6}$; $1 \times 10^{-3}$ (relative) | rounding; error of the quotient; the next term is $b/V$ = 0.04 % of $b$ |
| `test_vdw_critical_point` | three pairs $a, b$: $T_c$ and $p_c$ found on the isotherms against the formulas; $V_c$ and $p_cV_c/RT_c$ | $1 \times 10^{-10}$; $1 \times 10^{-6}$ (relative) | bisected to rounding; the slope is flat in $V$ at the critical point, so $V_c$ is found less sharply |
| `test_vdw_corresponding_states` | $p/p_c$ at three states against $8t/(3v - 1) - 3/v^2$ | $1 \times 10^{-5}$ (relative) | the error of $V_c$, magnified on the steep liquid side |
| `test_vdw_coexistence_against_published_values` | $p_s$, $V_l$, $V_g$ and the two limits of the unstable part at $T/T_c = 0.80, 0.90, 0.95$ against Table IV of Johnston | $4 \times 10^{-4}$ (relative) | the table has four digits; half a unit of the last is at most $3.8 \times 10^{-4}$ |
| `test_vdw_equal_areas` | sum of the two areas over their total size, Simpson's rule with 20 000 intervals; pressure of both states | $1 \times 10^{-8}$; $1 \times 10^{-10}$ (relative) | error of Simpson's rule; rounding |
| `test_vdw_density_difference_near_tc` | $(n_l - n_g)/n_c$ over $(1 - T/T_c)^{1/2}$ at $1 - T/T_c = 10^{-4}$ against 4; exponent from $10^{-3}$ and $10^{-4}$ against 1/2; no coexistence above $T_c$ | $1 \times 10^{-3}$ (relative) | the next term is of the relative size $1 - T/T_c$ |

### Entropy of mixing

| Test | What is compared | Tolerance | Why this tolerance |
|---|---|---|---|
| `test_mixing_lists_every_arrangement` | 4 + 4, 10 + 10, 3 + 3 + 3, 2 + 3 + 5 and 2 + 2 + 2 + 2 particles: arrangements visited, and those counted site by site, against $N!/\prod n_i!$ | exact; $1 \times 10^{-12}$ (relative) | integers; rounding of the logarithms |
| `test_mixing_entropy_matches_the_formula` | 1200 particles in the parts 1:1, 1:9, 1:2:7 and 1:1:1:1: counted $\ln W$ against $-N\sum x_i\ln x_i$, and against the same with the correction of S19 | 1 %; $2 \times 10^{-6}$ (relative) | the correction is at most 0.84 %; the next term of Stirling's formula at most $1.8 \times 10^{-6}$ |
| `test_mixing_like_particles_have_no_entropy` | one kind only: formula and count | exactly 0 | a single arrangement |
| `test_mixing_visits_every_arrangement_equally` | $10^6$ samples, 16 sweeps apart, of 4 + 4 particles: arrangements seen; $\chi^2$ against equal frequencies; $-\ln$ of the unmixed fraction against $\ln 70$ | 70; below 111.06; 0.8 % | the 99.9 % point of $\chi^2$ with 69 degrees of freedom; 4 standard errors of 0.2 % |
| `test_mixing_box_reaches_equilibrium` | 32 × 32 sites: entropy at the start; average of 100 samples, 200 sweeps apart, after 2000 sweeps against the average over all arrangements; the bound $N\ln 2$ | exactly 0; 0.3 %; below | 4 standard errors of 0.07 % (32 columns, each spread by about $\sqrt{1/2}$) |

### Fick's law and random walks

Independent walkers with fixed seeds. The statistical tolerances are 4 standard errors, rounded up.

| Test | What is compared | Tolerance | Why this tolerance |
|---|---|---|---|
| `test_walk_spreads_as_2dt` | 100 000 walkers, 400 steps, $p = 1/2$ and 1: $\langle x^2 \rangle$ against $2Dt$; $\langle x^4 \rangle/\langle x^2 \rangle^2$ against 3 | 1.8 %; 2.1 % | standard errors 0.45 % and 0.52 %; the walk itself is off by at most 0.17 % in the fourth moment |
| `test_walk_ends_in_a_normal_distribution` | $\chi^2$ of the counts at 81 sites and in two tails against the normal density | below 127.32 | the 99.9 % point of $\chi^2$ with 82 degrees of freedom |
| `test_fick_flux_is_d_times_the_gradient` | 20 sites, $c_0 = 1000$, 20 000 steps, $p = 1/2$ and $1/4$: crossings per step against $Dc_0/L$; largest deviation of the mean profile from a straight line | 0.8 % and 1.15 %; 0.012 and 0.017 $c_0$ | 250 000 and 125 000 crossings; the profile is renewed in about 160 and 320 steps |
| `test_dye_front_matches_the_error_function` | $c_0 = 16\,000$, after 100 and 400 steps: largest deviation at a site from the error function; amount beyond $x = 0$ against $\sqrt{Dt/\pi}$; ratio of the two amounts against 2 | 0.032 $c_0$; 3.2 % and 2.3 %; 4 % | the count at a site where $c = c_0$ is spread like a Poisson number, a standard error of 0.0079 $c_0$; the amounts are known to 0.40 %, 0.28 % and 0.49 %, twice as well as the tolerance needs |
| `test_dye_solutions_obey_fick` | $\partial_t c$ against $D\,\partial_x^2 c$ and $-\partial_x c$ against the point source, by difference quotients | $1 \times 10^{-6}$ (relative) | the error of the quotients, about $h^2 = 10^{-6}$ times a factor below 1 |

## Public functions that state no law

These are plumbing; they appear here so that the check can tell "not a law" from "forgotten".

| Function | What it is |
|---|---|
| `src/ising.c#ising_free` | releases the spin array |
| `src/ising.c#ising_uniform` | the SplitMix64 random number generator, uniform on $[0, 1)$ |
| `src/discs.c#discs_free` | releases the arrays of the gas |
| `src/heat.c#heat_init`, `src/heat.c#heat_free` | allocate a rod at zero, release it |
| `src/rng.c#rng_uniform` | the SplitMix64 generator for the models after the first, uniform on $[0, 1)$ |
| `src/mixing.c#mixing_free` | releases the box |
| `src/diffusion.c#dye_init`, `src/diffusion.c#dye_free` | allocate an empty line of sites, release it |
| `src/svg.c#svg_plot` | writes the line and point charts of this handbook (`make theory-figs`) |
