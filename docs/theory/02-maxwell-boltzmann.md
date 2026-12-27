# 2. The hard-disc gas and the Maxwell–Boltzmann distribution

$N$ hard discs of radius $\rho$ move in a square box with elastic walls. Units: the mass of a disc is 1, $k_B = 1$ and the side of the box is 1. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S06 — Motion from collision to collision

**Statement.** Between collisions the discs move in straight lines. Discs $i$ and $j$ at the separation $\mathbf r$ with the relative velocity $\mathbf u$ touch after the time

$$t = \frac{-b - \sqrt{b^2 - u^2\,(r^2 - 4\rho^2)}}{u^2}, \qquad b = \mathbf r \cdot \mathbf u ,$$

if $b < 0$ and the root is real. They then exchange the components of their velocities along the line of centres; a wall reverses the component normal to it. Every collision conserves the energy $E = \tfrac12 \sum_i v_i^2$.

![Discs in the box](figures/discs-box.svg)

*Figure: 400 discs covering 1 % of the box after 20 collisions per disc, with lines showing where each will be after 0.02 time units if it meets nothing.*

**Assumptions and where they break.** Collisions are instantaneous and elastic and only two discs meet at a time. The discs do not rotate and do not attract each other, so there is no condensation.

**Derivation.** The touching time is the smaller root of $\lvert \mathbf r + \mathbf u t \rvert^2 = 4\rho^2$. For equal masses, conserving momentum and energy with a force along $\mathbf r$ exchanges the components along $\mathbf r$. The next event of the whole gas is the earliest predicted one, and only the discs whose velocity or partner changed need a new prediction (Alder and Wainwright 1959). The program evaluates the root as $(r^2 - 4\rho^2)/(-b + \sqrt{\cdot})$, which does not cancel digits.

**Code.** `discs_init` in `src/discs.c` sets the discs on a grid, `discs_run` moves the gas from event to event and `discs_energy` sums the energy.

**Tests.** `test_discs_conserve_energy_and_do_not_overlap`: after 40 000 collisions the energy has changed by at most a relative $1 \times 10^{-10}$ and no pair and no wall is closer than contact by more than a relative $1 \times 10^{-9}$.

## S07 — Speeds relax to the Maxwell–Boltzmann distribution

**Statement.** Whatever the initial velocities, collisions carry the speeds to the distribution

$$f(v) = \frac{v}{T}\, e^{-v^2 / 2T}, \qquad F(v) = 1 - e^{-v^2 / 2T}, \qquad T = \frac{E}{N} .$$

![Speed histogram before and after](figures/discs-speeds.svg)

*Figure: histogram of 20 000 speeds from 50 snapshots after relaxation (dots) and $f(v)$ (line). At the start every disc has the speed $\sqrt 2$ (dashed line).*

![Relaxation of the fourth moment](figures/discs-relaxation.svg)

*Figure: $\langle v^4 \rangle / \langle v^2 \rangle^2$ against the number of collisions per disc, averaged over 20 gases. It rises from 1 (equal speeds) to $2N/(N + 1)$ (line) within some ten collisions per disc.*

**Assumptions and where they break.** The gas explores its energy surface evenly. With a finite number of discs at fixed total energy the exact law of one disc is $(1 - v^2/2E)^{N - 2}$ instead of the exponential, a difference of relative order $1/N$ that the sample here cannot resolve.

**Derivation.** All velocities with $\sum v_i^2 = 2E$ are equally likely, a uniform distribution on a sphere in $2N$ dimensions. Its projection on the two components of one disc tends to the Gaussian $e^{-(v_x^2 + v_y^2)/2T}/2\pi T$ for large $N$; the ring $2\pi v\,\mathrm{d}v$ gives $f(v)$ (Reif 1965, chapter 7, in three dimensions). $E/N = T$ because each disc has two quadratic degrees of freedom. The projected sphere also gives $\langle v^4 \rangle / \langle v^2 \rangle^2 = 2N/(N + 1)$.

**Code.** `maxwell_speed_density`, `maxwell_speed_cdf` and `maxwell_chi_squared` in `src/discs.c`; `discs_temperature` evaluates $E/N$.

**Tests.** `test_discs_relax_to_maxwell_boltzmann`: with 20 bins of equal probability Pearson's $\chi^2$ of the initial speeds is above 1000, and that of 20 000 speeds after relaxation is below 43.82, the 99.9 % point for 19 degrees of freedom; the fourth-moment ratio is within 3 % of $2N/(N + 1)$. `test_maxwell_density_and_moments` checks $f$ against $F$ and against the moments $\langle v \rangle = \sqrt{\pi T/2}$, $\langle v^2 \rangle = 2T$.

## S08 — The pressure of a dilute gas

**Statement.** The momentum the walls receive per unit time and length is the ideal-gas pressure

$$p A = N T\,(1 + 2\eta + O(\eta^2)) ,$$

with $\eta = N \pi \rho^2 / A$ the share of the area covered by discs. For $\eta \to 0$ this is $p A = N k_B T$.

![Compressibility against the covered area](figures/discs-pressure.svg)

*Figure: measured $pA/NT$ (dots) against $\eta$ with the ideal gas (light line) and Henderson's equation of state $(1 + \eta^2/8)/(1 - \eta)^2$ (dark line).*

**Assumptions and where they break.** $A$ is the area the centres can reach, $(1 - 2\rho)^2$. At higher densities the walls also change the density next to them, an effect of the finite box that the formula leaves out.

**Derivation.** The virial theorem gives $pA = NT(1 + B_2 N/A + \dots)$; for hard discs $B_2$ is half the area $\pi (2\rho)^2$ that one centre excludes for another, so $B_2 N/A = 2\eta$. Henderson (1975) sums the higher terms approximately.

**Code.** `discs_compressibility` in `src/discs.c` evaluates $pA/NT$ from the momentum given to the walls since `discs_reset_counters`.

**Tests.** `test_discs_relax_to_maxwell_boltzmann`: at $\eta = 0.01$ the measured $pA/NT$ is within 3 % of 1.02.

## References

- B. J. Alder and T. E. Wainwright, "Studies in molecular dynamics. I. General method", *Journal of Chemical Physics* 31 (1959) 459–466.
- F. Reif, *Fundamentals of Statistical and Thermal Physics*, McGraw-Hill, 1965.
- D. Henderson, "A simple equation of state for hard discs", *Molecular Physics* 30 (1975) 971–972.
