# 6. The van der Waals gas and the critical point

One mole of a gas whose molecules exclude the volume $b$ and attract each other with the strength $a$. Quantities are in SI units. The example is carbon dioxide with $a = 0.3657$ Pa m⁶/mol² and $b = 4.284 \times 10^{-5}$ m³/mol, chosen so that S17 gives the measured $T_c = 304.18$ K and $p_c = 73.80$ bar (Suehiro et al. 1996). Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S16 — The equation of state

**Statement.**

$$\Bigl(p + \frac{a}{V^2}\Bigr)(V - b) = R T .$$

Dilute gases follow $pV/RT = 1 + (b - a/RT)/V + \dots$ and become ideal for $V \to \infty$. Below a critical temperature the isotherm has a part where $p$ rises with $V$.

![Isotherms of carbon dioxide](figures/vdw-isotherms.svg)

*Figure: isotherms at five temperatures and the critical point found by the program (dot).*

**Assumptions and where they break.** Each molecule feels the average attraction of all others. Real carbon dioxide keeps closer to its measured isotherms only when it is dilute: the equation gives $p_cV_c/RT_c = 0.375$ for every gas, while the measured critical density of 10.6 mol/l gives 0.275.

**Derivation.** The free volume is $V - b$, and the attraction lowers the energy by $a/V$ and with it the pressure by $a/V^2$ (van der Waals 1873; Reif 1965, section 5-8).

**Code.** `vdw_pressure` and `vdw_slope` in `src/vdw.c` evaluate $p$ and $\partial p/\partial V$.

**Tests.** `test_vdw_isotherm`: the pressure solves the equation to a relative $1 \times 10^{-13}$, the slope agrees with a difference quotient and the first correction to the ideal gas is $b - a/RT$ within 0.1 %.

## S17 — The critical point

**Statement.** The rising part of the isotherm shrinks to a point at

$$V_c = 3b, \qquad T_c = \frac{8a}{27Rb}, \qquad p_c = \frac{a}{27b^2}, \qquad \frac{p_cV_c}{RT_c} = \frac38 .$$

In units of these values all gases have the same isotherms, $p = 8t/(3v - 1) - 3/v^2$.

![Largest slope of the isotherm against temperature](figures/vdw-critical.svg)

*Figure: largest $\partial p/\partial V$ on the isotherm, in units of $p_c/V_c$, against $T/T_c$ (dots). It crosses zero at the critical temperature (dashed line).*

**Assumptions and where they break.** As in S16. Fluctuations, which the average attraction leaves out, are largest here.

**Derivation.** At the critical point the maximum and the minimum of the isotherm meet, so $\partial p/\partial V = \partial^2 p/\partial V^2 = 0$. The two equations $RT/(V - b)^2 = 2a/V^3$ and $2RT/(V - b)^3 = 6a/V^4$ divide to $V - b = \tfrac23 V$.

**Code.** `vdw_critical` in `src/vdw.c` does not use these formulas: it finds the largest slope on each isotherm and bisects for the temperature at which it is zero.

**Tests.** `test_vdw_critical_point`: for three pairs $a, b$ the temperature and the pressure found agree with the formulas within a relative $1 \times 10^{-10}$ and the volume within $1 \times 10^{-6}$. `test_vdw_corresponding_states` compares isotherms in units of the critical point.

## S18 — Liquid and gas in equilibrium

**Statement.** Below $T_c$ liquid and gas coexist at the pressure $p_s$ for which the isotherm encloses equal areas above and below the line $p = p_s$:

$$\int_{V_l}^{V_g} p\,\mathrm{d}V = p_s\,(V_g - V_l), \qquad p(V_l) = p(V_g) = p_s .$$

Between the two volumes at which $\partial p/\partial V = 0$ a single phase is unstable. Near the critical point the densities differ by

$$\frac{n_l - n_g}{n_c} \to 4\,\Bigl(1 - \frac{T}{T_c}\Bigr)^{1/2} .$$

![Coexistence and unstable region](figures/vdw-coexistence.svg)

*Figure: volumes of the coexisting liquid and gas (dark line), the limits of the unstable part (light line) and values of Johnston (2014), Table IV (dots).*

![Density difference below the critical point](figures/vdw-density-gap.svg)

*Figure: $(n_l - n_g)/n_c$ against $1 - T/T_c$ on logarithmic axes (dots) and $4(1 - T/T_c)^{1/2}$ (line).*

**Assumptions and where they break.** The two phases touch along a surface whose energy is negligible. Real fluids have the exponent 0.326 instead of 1/2, that of the three-dimensional Ising model, because of the fluctuations left out in S16.

**Derivation.** Both phases have the same temperature, pressure and Gibbs energy; $\mathrm{d}G = V\,\mathrm{d}p$ along the isotherm turns the last condition into Maxwell's equal areas (Maxwell 1875). Expanding $p$ in $t = T/T_c - 1$ and $\phi = n/n_c - 1$ gives $p/p_c - 1 = 4t + 6t\phi + \tfrac32\phi^3 + \dots$, whose equal solutions are $\phi = \pm 2\sqrt{-t}$.

**Code.** `vdw_coexistence` in `src/vdw.c` bisects for $p_s$ and `vdw_spinodal` for the ends of the unstable part.

**Tests.** `test_vdw_coexistence_against_published_values` (Table IV of Johnston at $T/T_c = 0.80, 0.90, 0.95$: five quantities each, relative $4 \times 10^{-4}$), `test_vdw_equal_areas` (the areas summed by Simpson's rule cancel within a relative $1 \times 10^{-8}$) and `test_vdw_density_difference_near_tc` (amplitude 4 and exponent 1/2 within 0.1 %).

## References

- J. D. van der Waals, *Over de continuiteit van den gas- en vloeistoftoestand*, thesis, Leiden, 1873.
- J. C. Maxwell, "On the dynamical evidence of the molecular constitution of bodies", *Nature* 11 (1875) 357–359, 374–377.
- F. Reif, *Fundamentals of Statistical and Thermal Physics*, McGraw-Hill, 1965.
- D. C. Johnston, "Thermodynamic Properties of the van der Waals Fluid", arXiv:1402.1205 (2014).
- Critical point of carbon dioxide: Suehiro, Nakajima et al., 1996, as listed in the [NIST Chemistry WebBook](https://webbook.nist.gov/cgi/cbook.cgi?ID=C124389&Mask=4).
