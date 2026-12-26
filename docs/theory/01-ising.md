# 1. The Ising model with Metropolis sampling

Units throughout: the coupling $J = 1$ and Boltzmann's constant $k_B = 1$, so energies and temperatures are pure numbers; $N = L^2$ spins $s_i = \pm 1$ sit on an $L \times L$ square lattice with periodic edges. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S01 — Energy, magnetisation and the Boltzmann distribution

**Statement.** A configuration $s$ has energy and magnetisation

$$H(s) = -J \sum_{\langle ij \rangle} s_i s_j , \qquad M(s) = \sum_i s_i ,$$

where the sum runs over the $2N$ nearest-neighbour bonds. In equilibrium at temperature $T$ a configuration occurs with the Boltzmann probability $P(s) = e^{-H(s)/T} / Z$, $Z = \sum_s e^{-H(s)/T}$. The quantities the program reports are averages over $P$, per spin:

$$e = \frac{\langle H \rangle}{N}, \quad m = \frac{\langle |M| \rangle}{N}, \quad c = \frac{\langle H^2 \rangle - \langle H \rangle^2}{N T^2}, \quad U = 1 - \frac{\langle M^4 \rangle}{3 \langle M^2 \rangle^2} .$$

![Snapshots below, at and above T_c](figures/snapshots.svg)

*Figure: one sample of a 64 × 64 lattice after equilibration at $T = 0.8\,T_c$, $T_c$ and $1.25\,T_c$ (black = up). Below $T_c$ one sign wins; at $T_c$ there are clusters of every size; above it the spins are nearly independent.*

**Assumptions and where they break.** No external field; periodic edges, so every spin has four neighbours and there is no surface. The averages are exact only over the full distribution; the program estimates them from a finite chain of samples (S02), so each number has a statistical error.

**Derivation.** $c$ is the fluctuation form of $\partial e / \partial T$: with $\beta = 1/T$, $\langle H \rangle = -\partial_\beta \ln Z$ and $\partial_\beta \langle H \rangle = -(\langle H^2 \rangle - \langle H \rangle^2)$, so $\partial_T \langle H \rangle = (\langle H^2 \rangle - \langle H \rangle^2)/T^2$. $|M|$ is used instead of $M$ because on a finite lattice the two signs are equally likely and $\langle M \rangle = 0$ at every temperature.

**Code.** `ising_init` in `src/ising.c` lays out the lattice and the running totals; `ising_energy` and `ising_magnetisation` recount $H$ and $M$ from the spins; `ising_run` accumulates the averages above.

**Tests.** `test_metropolis_matches_exact_enumeration` sums $e^{-H/T}$ over all $2^{16}$ configurations of a 4 × 4 lattice (independently of the model code) and requires the sampled $e$ and $m$ within 1 % and $c$ within 2 % at $T = 2.0$ and $T = 3.0$.

## S02 — The Metropolis rule satisfies detailed balance

**Statement.** Pick a spin $i$ uniformly at random and propose to flip it. The energy change is

$$\Delta E = 2 J s_i \sum_{j \in \text{nn}(i)} s_j \in \{-8, -4, 0, 4, 8\} ,$$

and the flip is accepted with probability $A = \min(1, e^{-\Delta E / T})$. A sweep is $N$ such attempts. The chain of configurations has the Boltzmann distribution of S01 as its stationary distribution.

![Acceptance probability](figures/acceptance.svg)

*Figure: the acceptance probability $\min(1, e^{-\Delta E/T})$ for the five possible $\Delta E$ at three temperatures (lines) and the fraction of proposals actually accepted by the sampler (dots).*

**Assumptions and where they break.** The random numbers are uniform and independent (a 64-bit SplitMix generator). The chain reaches equilibrium only after a number of sweeps that grows near $T_c$ as $L^{z}$ with $z \approx 2.17$ (critical slowing down), so runs near $T_c$ need more sweeps and their samples are correlated; the statistical errors are larger there.

**Derivation.** The proposal is symmetric ($g(s \to s') = g(s' \to s) = 1/N$). For $\Delta E > 0$, $P(s)\,g\,A(s \to s') = P(s)\,g\,e^{-\Delta E/T} = P(s')\,g = P(s')\,g\,A(s' \to s)$, because $P(s')/P(s) = e^{-\Delta E/T}$; the case $\Delta E \le 0$ is the same equation read backwards. Detailed balance and the fact that every configuration can reach every other one make $P$ the unique stationary distribution.

**Code.** `ising_sweep` in `src/ising.c` performs the $N$ attempts and keeps $H$ and $M$ up to date; `ising_set_temperature` stores the two acceptance probabilities $e^{-4/T}$ and $e^{-8/T}$ that are not 1.

**Tests.** `test_metropolis_matches_exact_enumeration` (the stationary averages are the Boltzmann averages); `test_running_totals_match_a_recount` checks that the totals kept by `ising_sweep` equal a fresh count after many sweeps.

## S03 — Onsager's critical temperature and internal energy

**Statement.** On the infinite square lattice the model orders below

$$T_c = \frac{2J}{\ln(1 + \sqrt 2)} \approx 2.269185 ,$$

and the energy per spin is (Onsager, 1944)

$$e(T) = -J \coth(2\beta J) \Big[ 1 + \frac{2}{\pi} \big( 2 \tanh^2(2\beta J) - 1 \big) K(\kappa) \Big], \qquad \kappa = \frac{2 \sinh(2\beta J)}{\cosh^2(2\beta J)} ,$$

with $K$ the complete elliptic integral of the first kind.

![Energy per spin](figures/energy.svg)

*Figure: Onsager's $e(T)$ (line) and the sampled energy per spin of a 32 × 32 lattice (dots). The vertical line is $T_c$.*

**Assumptions and where they break.** Infinite lattice, zero field. On an $L \times L$ lattice the energy differs from $e(T)$ by terms that shrink like $e^{-L/\xi}$ away from $T_c$ ($\xi$ the correlation length), but that become large near $T_c$ where $\xi$ grows past $L$; the test therefore compares away from $T_c$.

**Derivation.** Kramers–Wannier duality maps the high-temperature expansion onto the low-temperature one with $\sinh(2\beta J)\sinh(2\beta^* J) = 1$; a single transition must sit at the self-dual point $\sinh(2\beta_c J) = 1$, i.e. $\beta_c J = \tfrac12 \ln(1 + \sqrt 2)$. Onsager's transfer-matrix solution gives the free energy, and $e = \partial(\beta f)/\partial \beta$ is the formula above. The program evaluates $K(\kappa) = \pi / [2\,\mathrm{AGM}(1, \sqrt{1 - \kappa^2})]$ with the arithmetic–geometric mean.

**Code.** `ising_critical_temperature` and `ising_onsager_energy` in `src/ising.c`.

**Tests.** `test_energy_matches_onsager`: a 32 × 32 lattice at $T = 1.8$ and $T = 3.0$ must match $e(T)$ within 1 %.

## S04 — Spontaneous magnetisation and the Binder crossing

**Statement.** Below $T_c$ the infinite lattice has the spontaneous magnetisation (Yang, 1952)

$$m(T) = \Big[ 1 - \sinh^{-4}(2\beta J) \Big]^{1/8}, \qquad m(T) = 0 \text{ for } T \ge T_c .$$

On finite lattices the Binder cumulant $U$ of S01 is $2/3$ deep in the ordered phase and tends to $0$ in the disordered phase; at $T_c$ it takes a value that does not depend on $L$, so the curves $U(T)$ of two sizes cross near $T_c$.

![Magnetisation per spin](figures/magnetisation.svg)

*Figure: Yang's $m(T)$ (line) and the sampled $\langle |M| \rangle / N$ on 16 × 16 and 32 × 32 lattices (dots). Near and above $T_c$ the finite lattices keep a magnetisation that shrinks as $L$ grows.*

![Binder cumulant](figures/binder.svg)

*Figure: $U(T)$ on 8 × 8 and 16 × 16 lattices; the curves cross near the vertical line $T_c$.*

**Assumptions and where they break.** Yang's formula is for the infinite lattice. On a finite lattice $\langle |M| \rangle / N$ approaches it from above below $T_c$, with a deviation that becomes large within a few per cent of $T_c$; the test stays at $T \le 2.1 \approx 0.93\,T_c$. The crossing of $U$ has corrections that shrink as the sizes grow.

**Derivation.** Yang computed the long-range order from the spin–spin correlation of Onsager's transfer matrix; the exponent $1/8$ is the critical exponent $\beta$ of the 2D Ising class. $U$ is a ratio of moments of $M$ and, by finite-size scaling, a function of $L/\xi$ alone; at $T_c$, $\xi = \infty$ and the ratio is the same for every $L$.

**Code.** `ising_yang_magnetisation` in `src/ising.c`; the sampled moments come from `ising_run`.

**Tests.** `test_magnetisation_matches_yang`: a 32 × 32 lattice at $T = 1.8$, $2.0$ and $2.1$ must match $m(T)$ within 2 %. `test_binder_crossing_is_near_tc`: the crossing of $U$ for $L = 8$ and $L = 16$ must lie within 2 % of $T_c$.

## S05 — The specific heat peaks at T_c

**Statement.** The specific heat $c = (\langle H^2 \rangle - \langle H \rangle^2)/(N T^2)$ of the infinite lattice diverges logarithmically at $T_c$, $c \approx -\tfrac{8}{\pi}\big(\tfrac{J}{T_c}\big)^2 \ln|1 - T/T_c|$. On an $L \times L$ lattice it has a finite peak at a temperature $T_c(L)$ that approaches $T_c$ as $1/L$.

![Specific heat](figures/specific-heat.svg)

*Figure: the sampled specific heat of 16 × 16 and 32 × 32 lattices. The peak rises like $\ln L$ and moves towards the vertical line $T_c$.*

**Assumptions and where they break.** The fluctuation formula needs samples from equilibrium; near $T_c$ the Metropolis chain is slow (S02) and the variance is the noisiest of the reported quantities. The peak is located by a least-squares parabola through the sampled points around the largest one, which averages out part of the noise.

**Derivation.** The fluctuation formula is S01's derivative $\partial e/\partial T$. Differentiating Onsager's $e(T)$ near $T_c$, $K(\kappa) \approx \ln(4/\sqrt{1-\kappa^2})$ with $1 - \kappa^2 \propto (T - T_c)^2$, gives the logarithm. Finite-size scaling replaces $|1 - T/T_c|$ by a function of $L/\xi$, so the peak sits where $\xi \sim L$, i.e. at $T_c(L) - T_c \propto 1/L$ (the correlation length exponent is $\nu = 1$).

**Code.** `ising_run` in `src/ising.c` accumulates $\langle H \rangle$ and $\langle H^2 \rangle$.

**Tests.** `test_specific_heat_peaks_near_tc`: on a 32 × 32 lattice the fitted peak must lie within 2 % of $T_c$.
