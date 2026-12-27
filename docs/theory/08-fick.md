# 8. Fick's law and random walks

A dye is made of walkers that do not notice each other. They live on a line of sites; lengths are counted in the site spacing $a$ and times in steps $\Delta t$. In each step a walker moves one site to the left or to the right with the probability $p/2$ each, or stays. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S21 — A random walk spreads as $\sqrt{2Dt}$

**Statement.** Walkers that start together at $x = 0$ have

$$\langle x^2 \rangle = 2Dt, \qquad D = \frac{p\,a^2}{2\,\Delta t} ,$$

and after many steps the density

$$c(x, t) = \frac{1}{\sqrt{4\pi Dt}}\, e^{-x^2/4Dt} .$$

![Walkers from one site after three times](figures/walk-spread.svg)

*Figure: 100 000 walkers with $p = 1/2$ after 25, 100 and 400 steps (dots) and the density above (lines).*

**Assumptions and where they break.** The steps are independent of each other and of the other walkers. On a length of a few sites the lattice shows: nothing is found beyond $x = a\,t/\Delta t$, while the density above is positive everywhere.

**Derivation.** One step has the mean 0 and the variance $p a^2$, and variances of independent steps add: $\langle x^2 \rangle = p a^2 t/\Delta t$. The central limit theorem gives the normal law; its fourth moment $3\langle x^2 \rangle^2$ is approached as $1/t$ (Einstein 1905; Chandrasekhar 1943).

**Code.** `dye_step` in `src/diffusion.c` moves every walker with one random number, `dye_diffusion` evaluates $D$ and `dye_point_source` the density.

**Tests.** `test_walk_spreads_as_2dt` ($p = 1/2$ and 1, 100 000 walkers, 400 steps: $\langle x^2 \rangle$ within 1.8 % of $2Dt$, $\langle x^4 \rangle/\langle x^2 \rangle^2$ within 2.1 % of 3) and `test_walk_ends_in_a_normal_distribution` ($\chi^2$ of 81 sites and two tails below the 99.9 % point).

## S22 — Fick's first law: the flux is $D$ times the gradient

**Statement.** More walkers leave a crowded site than an empty one, which is all it takes for a net flux

$$J = -D\,\frac{\partial c}{\partial x} .$$

Between a vessel kept at the concentration $c_0$ and an empty one at the distance $L$ the concentration settles to a straight line and the flux to $J = D c_0/L$.

![Flux against the gradient](figures/fick-flux.svg)

*Figure: walkers that cross per step between two vessels 20 sites apart, for five concentrations and two values of $D$ (dots), and $D c_0/L$ (lines).*

**Assumptions and where they break.** The walkers are independent, so $D$ does not depend on the concentration. No force pulls them; a force adds a drift to $J$. The gradient must change little over one step.

**Derivation.** Of $n_i$ walkers at the site $i$ on average $\tfrac{p}{2} n_i$ step to $i + 1$, and $\tfrac{p}{2} n_{i+1}$ come back. The difference is $J = -\tfrac{p}{2}(n_{i+1} - n_i)$ per step, which is $-D\,\partial_x c$ with $D$ of S21. No approximation enters on the lattice. In the steady state $J$ is the same everywhere, so the profile is straight (Fick 1855).

**Code.** In `src/diffusion.c`, `dye_hold` keeps the two end sites filled and empty, and `dye_step` counts in `crossed` the net number of walkers over every pair of sites.

**Tests.** `test_fick_flux_is_d_times_the_gradient` ($p = 1/2$ and $1/4$, 1000 walkers per site in the full vessel, 20 000 steps: crossings within 0.8 % and 1.15 % of $D c_0/L$, mean profile within 0.012 and 0.017 $c_0$ of the line).

## S23 — A dye front spreads as an error function

**Statement.** With the conservation of the walkers, Fick's law gives $\partial_t c = D\,\partial_x^2 c$. A dye that fills $x < 0$ with the concentration $c_0$ at $t = 0$ spreads as

$$c(x, t) = \frac{c_0}{2}\,\mathrm{erfc}\frac{x}{\sqrt{4Dt}}, \qquad \int_0^\infty c\,dx = c_0\sqrt{\frac{Dt}{\pi}} .$$

The concentration at $x = 0$ stays at $c_0/2$, and four times the time carries the dye twice as far.

![Dye front at three times](figures/dye-front.svg)

*Figure: concentration of 4000 walkers per site that filled the left half, after 25, 100 and 400 steps (dots), and the error function (lines).*

![Amount of dye beyond the starting line](figures/dye-amount.svg)

*Figure: walkers that have crossed $x = 0$ per $c_0$ (dots) and $\sqrt{Dt/\pi}$ (line) against the square root of the time.*

**Assumptions and where they break.** The dye has not reached the ends of the line, and $D$ is the same everywhere. In a real glass of water convection usually wins over diffusion.

**Derivation.** Every point $x' < 0$ is a point source of S21, and the sum $\int_{-\infty}^0 c_0\, e^{-(x - x')^2/4Dt}/\sqrt{4\pi Dt}\;dx'$ is the error function. Its integral over $x > 0$ is $c_0\langle x\rangle_{x>0}$ of the normal law, $c_0\sqrt{2Dt/2\pi}$ (Crank 1975, section 2.2).

**Code.** `dye_front` in `src/diffusion.c` evaluates the profile per $c_0$ and `dye_front_amount` the amount beyond $x = 0$; the simulated dye is the walk of `dye_step`.

**Tests.** `test_dye_front_matches_the_error_function` (16 000 walkers per site on 120 sites: after 100 and 400 steps every site within 0.032 $c_0$ of the error function, the amount within 3.2 % and 2.3 % of $\sqrt{Dt/\pi}$, their ratio within 4 % of 2) and `test_dye_solutions_obey_fick` (the closed forms against $\partial_t c = D\,\partial_x^2 c$ by difference quotients, relative $1 \times 10^{-6}$).

## References

- A. Fick, "Ueber Diffusion", *Annalen der Physik* 170 (1855) 59–86.
- A. Einstein, "Über die von der molekularkinetischen Theorie der Wärme geforderte Bewegung von in ruhenden Flüssigkeiten suspendierten Teilchen", *Annalen der Physik* 322 (1905) 549–560.
- S. Chandrasekhar, "Stochastic Problems in Physics and Astronomy", *Reviews of Modern Physics* 15 (1943) 1–89.
- J. Crank, *The Mathematics of Diffusion*, 2nd ed., Oxford University Press, 1975.
