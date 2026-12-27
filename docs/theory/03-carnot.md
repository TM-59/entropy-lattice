# 3. The Carnot cycle

An ideal gas with $nR = 1$ is taken through a cycle between a bath at $T_h$ and one at $T_c < T_h$. The program does not use the formulas for the work or the heat of a stroke: it integrates them in small steps of the volume. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S09 — The efficiency of a reversible engine

**Statement.** The gas expands from $V_1$ to $V_2$ in contact with the hot bath, expands further without a bath until it is at $T_c$, is compressed by the same ratio in contact with the cold bath and then without a bath back to $V_1$. Along the way

$$\mathrm{d}W = p\,\mathrm{d}V, \qquad p V = T, \qquad C_v\,\mathrm{d}T = \mathrm{d}Q - \mathrm{d}W, \qquad C_v = \frac{1}{\gamma - 1} .$$

When the engine runs infinitely slowly it turns the share

$$\eta = \frac{W}{Q_h} = 1 - \frac{T_c}{T_h}$$

of the heat $Q_h = T_h \ln(V_2/V_1)$ into work, whatever $\gamma$ and $V_2/V_1$, and $Q_h/T_h + Q_c/T_c = 0$.

![The cycle in the p, V plane](figures/carnot-cycle.svg)

*Figure: the simulated cycle for $T_h = 500$, $T_c = 300$, $\gamma = 5/3$ and $V_2/V_1 = 2$, infinitely slow (blue) and at the finite rate $x = 0.1$ of S10 (orange). The area inside is the work.*

**Assumptions and where they break.** The gas is ideal, there is no friction and the gas is at the temperature of the bath during contact. The last point needs an infinitely slow engine, which delivers no power (S10).

**Derivation.** Without a bath $C_v\,\mathrm{d}T = -T\,\mathrm{d}V/V$, so $T V^{\gamma - 1}$ is constant and both strokes without a bath have the same volume ratio $(T_h/T_c)^{1/(\gamma - 1)}$; their work cancels. In contact $T$ is constant, so $Q_h = T_h \ln(V_2/V_1)$ and $Q_c = -T_c \ln(V_2/V_1)$. Hence $W = Q_h + Q_c = (1 - T_c/T_h)\,Q_h$ (Callen 1985, section 4-7). By the second law no engine between the same baths does better.

**Code.** `carnot_efficiency` in `src/carnot.c` evaluates $\eta$; `carnot_run` integrates the cycle.

**Tests.** `test_carnot_efficiency_of_the_slow_engine`: for four engines with different temperatures, $\gamma$ and stroke the simulated $W/Q_h$ equals $\eta$ within a relative $1 \times 10^{-8}$; $W = Q_h + Q_c$, $Q_h$ and the entropy balance hold within $1 \times 10^{-10}$.

## S10 — An engine that runs at a finite rate

**Statement.** Let heat pass at the rate $\kappa\,(T_{\text{bath}} - T)$ and let the volume change at the constant rate $\lvert \mathrm{d}\ln V/\mathrm{d}t \rvert = \nu$. With $x = nR\nu/\kappa$ the gas settles at $T_h/(1 + x)$ while it takes up heat and at $T_c/(1 - x)$ while it gives it off, and

$$\eta(x) = 1 - \frac{T_c}{T_h}\,\frac{1 + x}{1 - x} < 1 - \frac{T_c}{T_h} .$$

The loss vanishes as $2x\,T_c/T_h$ for $x \to 0$: Carnot's efficiency is the limit of slow engines. In each cycle $Q_h/T_h + Q_c/T_c < 0$: the baths gain entropy.

![Efficiency against the rate](figures/carnot-rate.svg)

*Figure: efficiency of the simulated engine (dots) against $x$, the formula (line) and Carnot's efficiency (light line) for $T_h = 500$ and $T_c = 300$.*

**Assumptions and where they break.** Newton's law of heat transfer, the same conductance for both baths, and strokes without a bath that are fast but free of friction. The engine does work only while $\eta(x) > 0$.

**Derivation.** In contact $C_v\,\dot T = \kappa(T_{\text{bath}} - T) \mp nR\,T\nu$ (upper sign for expansion), whose stationary solutions are the two temperatures above; a deviation from them dies out within the stroke. The gas itself then runs a reversible cycle between $T_h/(1 + x)$ and $T_c/(1 - x)$, and S09 gives $\eta(x)$. Engines of this kind, reversible except for the heat flow, were analysed by Curzon and Ahlborn (1975).

**Code.** `carnot_lagged_efficiency` in `src/carnot.c` evaluates $\eta(x)$; `carnot_run` starts the gas at $T_h$ and repeats the cycle until it closes.

**Tests.** `test_carnot_efficiency_at_a_finite_rate` ($x = 0.01, 0.05, 0.1, 0.2$: the simulated efficiency equals $\eta(x)$ within a relative $1 \times 10^{-8}$, falls with $x$ and stays below Carnot's, and $Q_h/T_h + Q_c/T_c < 0$) and `test_carnot_is_the_limit_of_slow_engines` (at $x = 0.001$ the loss divided by $x$ is within 0.2 % of $2\,T_c/T_h$).

## References

- S. Carnot, *Réflexions sur la puissance motrice du feu*, Bachelier, 1824.
- H. B. Callen, *Thermodynamics and an Introduction to Thermostatistics*, 2nd ed., Wiley, 1985.
- F. L. Curzon and B. Ahlborn, "Efficiency of a Carnot engine at maximum power output", *American Journal of Physics* 43 (1975) 22–24.
