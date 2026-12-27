# 4. The heat equation

A rod of length $L$ with the thermal diffusivity $\alpha$ has its two ends kept at the temperature 0. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S11 — Each sine mode decays exponentially

**Statement.** The temperature $u(x, t)$ obeys

$$\frac{\partial u}{\partial t} = \alpha\,\frac{\partial^2 u}{\partial x^2}, \qquad u(0, t) = u(L, t) = 0 ,$$

and a sum of sine modes stays one, each mode with its own rate:

$$u(x, t) = \sum_m b_m\, e^{-\alpha k_m^2 t} \sin k_m x, \qquad k_m = \frac{m\pi}{L} .$$

![Decay of three modes](figures/heat-decay.svg)

*Figure: amplitudes of the modes 1, 2 and 3 in the simulated rod (dots) and $e^{-\alpha k_m^2 t}$ (lines) for a rod of 0.5 m with $\alpha = 1.17 \times 10^{-4}$ m²/s, a value typical of copper.*

![Profiles of a sum of two modes](figures/heat-profiles.svg)

*Figure: temperature along the rod at four times (dots) and the sum of the two decaying modes (lines), started from $40 \sin k_1 x - 15 \sin k_3 x$. The short wave disappears first.*

**Assumptions and where they break.** $\alpha$ does not depend on the temperature, no heat leaves through the side of the rod, and heat follows the temperature gradient without delay, which lets a disturbance be felt everywhere at once.

**Derivation.** Fourier's law $q = -\lambda\,\partial_x u$ and conservation of energy give the equation with $\alpha = \lambda/\rho c$. Inserting $a(t) \sin k x$ gives $\dot a = -\alpha k^2 a$; the ends allow only $k = m\pi/L$. The equation is linear, so modes add (Fourier 1822; Carslaw and Jaeger 1959).

**Code.** `heat_decay` in `src/heat.c` evaluates $e^{-\alpha k^2 t}$. `heat_add_mode` sets a mode, `heat_step` advances the rod and `heat_mode_amplitude` projects the temperatures on a sine.

**Tests.** `test_heat_sine_modes_decay`: with 100 intervals the amplitudes of the modes 1, 2 and 3 after the time $1/\alpha k_m^2$ are within a relative $1 \times 10^{-3}$ of $e^{-\alpha k_m^2 t}$. `test_heat_modes_add_up`: the whole profile of the second figure after 1000 steps is within 0.04 of the sum, one thousandth of the largest amplitude.

## S12 — The explicit scheme: exact factor, order and limit of the step

**Statement.** On a grid of spacing $\Delta x = L/n$ the program steps

$$u_i^{j+1} = u_i^j + r\,(u_{i-1}^j - 2u_i^j + u_{i+1}^j), \qquad r = \frac{\alpha\,\Delta t}{\Delta x^2} .$$

Each step multiplies mode $m$ by exactly

$$g_m = 1 - 4r \sin^2\frac{m\pi}{2n} .$$

At fixed $r$ the error falls as $\Delta x^2$. The scheme is stable only for $r \le \tfrac12$, that is $\Delta t \le \Delta x^2/2\alpha$.

![Error against the grid spacing](figures/heat-convergence.svg)

*Figure: relative error of the amplitude of mode 1 at $\alpha k_1^2 t = \pi^2/10$ for $r = 1/4$ (dots) and the line of slope 2 through the finest grid.*

![Growth above the stability limit](figures/heat-stability.svg)

*Figure: amplitude of the shortest mode on 20 intervals for $r = 0.49$ and $r = 0.51$ (dots) with $\lvert g_{19} \rvert^j$ (lines).*

**Assumptions and where they break.** Fixed ends and a uniform grid. At $r = 1/6$ the leading errors of time and space cancel and the order is higher.

**Derivation.** $\sin k x_{i-1} + \sin k x_{i+1} = 2 \cos(k\Delta x) \sin k x_i$, so a mode is multiplied by $1 - 2r(1 - \cos k\Delta x) = g_m$. Expanding $\ln g_m/\Delta t$ gives $-\alpha k^2\,[1 - (1 - 6r)\,k^2\Delta x^2/12 + \dots]$, the second order. The largest $m$ has $\sin^2 \to 1$, and $\lvert 1 - 4r \rvert \le 1$ needs $r \le \tfrac12$ (Courant, Friedrichs and Lewy 1928; Richtmyer and Morton 1967).

**Code.** `heat_step_factor` in `src/heat.c` evaluates $g_m$, `heat_stable_step` the longest stable step and `heat_step` performs the step.

**Tests.** `test_heat_step_factor` (modes 1, 7 and 19 after 10 steps against $g_m^{10}$, relative $1 \times 10^{-10}$), `test_heat_error_falls_as_dx_squared` (halving $\Delta x$ divides the error by $2^p$ with $p$ within 2 % of 2) and `test_heat_stability_limit` (mode 19 shrinks at $r = 0.499$ and grows more than a thousandfold in 1000 steps at $r = 0.51$).

## References

- J. Fourier, *Théorie analytique de la chaleur*, Firmin Didot, 1822.
- R. Courant, K. Friedrichs and H. Lewy, "Über die partiellen Differenzengleichungen der mathematischen Physik", *Mathematische Annalen* 100 (1928) 32–74.
- H. S. Carslaw and J. C. Jaeger, *Conduction of Heat in Solids*, 2nd ed., Oxford University Press, 1959.
- R. D. Richtmyer and K. W. Morton, *Difference Methods for Initial-Value Problems*, 2nd ed., Interscience, 1967.
