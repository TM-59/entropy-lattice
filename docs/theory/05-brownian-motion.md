# 5. Brownian motion and the Einstein relation

A sphere of radius $a$ and mass $m$ in a liquid of viscosity $\eta$ at the temperature $T$, followed in one dimension. Quantities are in SI units. The example throughout is a polystyrene sphere of 1 µm diameter ($\rho = 1050$ kg/m³) in water at 25 °C ($\eta = 0.890$ mPa s). Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S13 — The Langevin equation

**Statement.** Friction and thermal noise act on the sphere:

$$m\,\dot v = F - \gamma v + \sqrt{2\gamma k_B T}\;\xi(t), \qquad \dot x = v, \qquad \gamma = 6\pi\eta a ,$$

with white noise $\langle \xi(t)\,\xi(t') \rangle = \delta(t - t')$. Without a force the velocity has the variance $\langle v^2 \rangle = k_B T/m$ and is forgotten in the time $\tau = m/\gamma$:

$$\langle v(0)\,v(t) \rangle = \frac{k_B T}{m}\, e^{-t/\tau} .$$

![Velocity autocorrelation](figures/brownian-velocity.svg)

*Figure: $\langle v(0)\,v(t) \rangle$ of 100 000 simulated spheres in units of $k_B T/m$ (dots) and $e^{-t/\tau}$ (line).*

**Assumptions and where they break.** The liquid answers at once, so friction depends only on the present velocity. In a real liquid the flow set up by the sphere decays slowly and the correlation has a tail $\propto t^{-3/2}$. Stokes's friction needs a small Reynolds number and a sphere much larger than the molecules.

**Derivation.** Multiplying by $e^{t/\tau}$ and integrating gives $v(t) = v(0)\,e^{-t/\tau} + \text{noise}$, and the noise of strength $2\gamma k_B T$ is the one that makes $\langle v^2 \rangle = k_B T/m$ stationary (Langevin 1908; Uhlenbeck and Ornstein 1930). Over a step $h = \Delta t/\tau$ the changes of $v$ and $x$ are jointly normal with

$$\sigma_v^2 = \tfrac{k_B T}{m}(1 - e^{-2h}), \quad \sigma_x^2 = \tfrac{k_B T}{m}\tau^2\,(2h - 3 + 4e^{-h} - e^{-2h}), \quad \sigma_{xv} = \tfrac{k_B T}{m}\tau\,(1 - e^{-h})^2 ,$$

so the program draws each step without an error of the step length (Gillespie 1996).

**Code.** `brownian_step` in `src/brownian.c` draws a step, `brownian_thermal_velocity` a velocity in equilibrium; `brownian_mass`, `brownian_friction` and `brownian_relaxation_time` evaluate $m$, $\gamma$ and $\tau$; `rng_normal` in `src/rng.c` draws normal numbers.

**Tests.** `test_brownian_velocity`: over 100 000 spheres $\langle v^2 \rangle$ is within 2 % of $k_B T/m$, and the correlation at $\tau$ and $2\tau$ is within 0.015 of $e^{-1}$ and $e^{-2}$. `test_rng_normal_moments` checks the normal numbers.

## S14 — From ballistic to diffusive motion

**Statement.** The mean-square displacement is

$$\langle x^2 \rangle = 2D\,\bigl[t - \tau\,(1 - e^{-t/\tau})\bigr], \qquad D = \frac{k_B T}{\gamma} .$$

For $t \ll \tau$ it is $(k_B T/m)\,t^2$, free flight; for $t \gg \tau$ its slope is $2D$ and the displacement is normally distributed.

![Mean-square displacement](figures/brownian-msd.svg)

*Figure: $\langle x^2 \rangle$ of 100 000 spheres (dots) from $0.05\,\tau$ to $400\,\tau$ on logarithmic axes, the formula (dark line) and $2Dt$ (light line).*

![Paths of five spheres](figures/brownian-paths.svg)

*Figure: positions of five of the simulated spheres over $400\,\tau$, with $\pm\sqrt{2Dt}$ (grey lines).*

**Assumptions and where they break.** As in S13. For this sphere $\tau$ is some 66 ns, so an ordinary microscope sees only the diffusive part.

**Derivation.** $\langle x^2 \rangle = \int_0^t\!\!\int_0^t \langle v(s)\,v(s') \rangle\,\mathrm{d}s\,\mathrm{d}s'$ with the correlation of S13 (Uhlenbeck and Ornstein 1930; the formula of Ornstein and Fürth).

**Code.** `brownian_msd` in `src/brownian.c` evaluates the formula.

**Tests.** `test_brownian_msd_does_not_depend_on_the_step`: at $0.2\,\tau$ and $5\,\tau$ the measured value is within 2 % of the formula with steps of $\tau/10$, and also with a single step of $5\,\tau$. `test_brownian_msd_slope_is_2d`: between $20\,\tau$ and $100\,\tau$ the slope is within 2.2 % of $2D$ and $\langle x^4 \rangle/\langle x^2 \rangle^2$ within 2.1 % of 3.

## S15 — The Einstein relation

**Statement.** The diffusion coefficient without a force and the mobility $\mu = v_{\text{drift}}/F$ with one are tied by the temperature alone:

$$D = \mu\,k_B T = \frac{k_B T}{6\pi\eta a} .$$

For the sphere of the example $D = 4.91 \times 10^{-13}$ m²/s.

![Diffusion coefficient against the radius](figures/brownian-radius.svg)

*Figure: half the slope of $\langle x^2 \rangle$ for spheres of five radii, 20 000 spheres each (dots), against $1/a$ and $k_B T/6\pi\eta a$ (line).*

**Assumptions and where they break.** Dilute spheres that do not feel each other or a wall. The relation $D = \mu k_B T$ holds beyond Stokes's law; the last form needs it.

**Derivation.** In a force field $F$ the drift $\mu F n$ and the diffusion current $-D\,\partial_x n$ cancel in equilibrium, where $n \propto e^{Fx/k_B T}$; this gives $D = \mu k_B T$ for any $F$ (Einstein 1905).

**Code.** `brownian_diffusion` in `src/brownian.c` evaluates $D$.

**Tests.** `test_einstein_relation`: the drift under a force gives $\mu$ within 0.1 % of $1/6\pi\eta a$, and the slope of $\langle x^2 \rangle$ without a force divided by this measured mobility is within 2.2 % of $k_B T$. `test_brownian_msd_slope_is_2d` compares the slope with $k_B T/6\pi\eta a$.

## References

- A. Einstein, "Über die von der molekularkinetischen Theorie der Wärme geforderte Bewegung von in ruhenden Flüssigkeiten suspendierten Teilchen", *Annalen der Physik* 322 (1905) 549–560.
- P. Langevin, "Sur la théorie du mouvement brownien", *Comptes rendus de l'Académie des sciences* 146 (1908) 530–533.
- G. E. Uhlenbeck and L. S. Ornstein, "On the theory of the Brownian motion", *Physical Review* 36 (1930) 823–841.
- D. T. Gillespie, "Exact numerical simulation of the Ornstein–Uhlenbeck process and its integral", *Physical Review E* 54 (1996) 2084–2091.
