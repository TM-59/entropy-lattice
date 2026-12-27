# 7. The entropy of mixing

$N$ particles of several kinds on $N$ sites, $n_i = x_i N$ of kind $i$. The particles do not interact, so every arrangement has the same energy, and $k_B = 1$. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S19 — Counting arrangements gives $-N k_B \sum x_i \ln x_i$

**Statement.** Kept apart, the kinds can be arranged in one way. Mixed, they have

$$W = \frac{N!}{n_1!\,n_2!\cdots}, \qquad \Delta S = k_B \ln W \;\longrightarrow\; -N k_B \sum_i x_i \ln x_i ,$$

with a correction for finite $N$ that grows only as $\ln N$. For $c$ kinds it is

$$\ln W = -N\sum_i x_i \ln x_i - \tfrac12\Big[(c - 1)\ln 2\pi N + \sum_i \ln x_i\Big] + O(1/N) .$$

![Entropy of mixing against the composition](figures/mixing-composition.svg)

*Figure: $\ln W/N$ of two kinds counted on 10, 40 and 1000 sites (dots) and $-x\ln x - (1 - x)\ln(1 - x)$ (line).*

![Difference between the count and the formula](figures/mixing-finite-size.svg)

*Figure: the part of $-N\sum x_i \ln x_i$ that the count of $N$ sites falls short of, for equal amounts of two kinds and of three (dots), and the correction above (lines).*

**Assumptions and where they break.** Particles of one kind cannot be told apart, and all arrangements are equally likely. With an energy of mixing the kinds may separate again at a low temperature, and the entropy is then smaller. Two volumes of the same gas have $x = 1$ and mix without entropy, as they must (Gibbs's paradox).

**Derivation.** Of the $N!$ orders of the particles, those that only permute particles of one kind are the same arrangement, which gives $W$. Stirling's formula $\ln n! = n\ln n - n + \tfrac12 \ln 2\pi n + 1/12n - \dots$ gives the rest (Gibbs 1876; Callen 1985, section 3-4).

**Code.** In `src/mixing.c`, `mixing_list_states` visits every arrangement of a small system. `mixing_log_states` counts those of a large one site by site: the last site holds the kind or it does not, so $C(n, k) = C(n - 1, k - 1) + C(n - 1, k)$ (`mixing_log_binomials`), and the kinds are placed one after the other. Neither uses a factorial or Stirling's formula. `mixing_entropy` evaluates $-\sum x_i\ln x_i$.

**Tests.** `test_mixing_lists_every_arrangement` (five small systems of two to four kinds against the quotient of factorials: exact when listed, relative $1 \times 10^{-12}$ when counted), `test_mixing_entropy_matches_the_formula` (four compositions of 1200 particles: within 1 % of the formula, and within $2 \times 10^{-6}$ with the correction) and `test_mixing_like_particles_have_no_entropy`.

## S20 — Random exchanges mix a box, and it stays mixed

**Statement.** Let random neighbours change places. After a long time all $W$ arrangements are equally likely, so the unmixed one is seen in the fraction

$$\frac{1}{W} = e^{-\Delta S/k_B}$$

of the time. In a box of columns with $m$ sites each, $a_j$ of them of kind 1, the entropy of the composition

$$S = k_B \sum_j \ln \binom{m}{a_j}$$

starts at zero and rises to the average over all arrangements, just below $N k_B \ln 2$ for equal amounts.

![Entropy of a box while it mixes](figures/mixing-rise.svg)

*Figure: $S/N$ of one box of 64 × 64 sites (dots), the same from the composition that Fick's law gives with the diffusion coefficient 1/2 (line), and the average over all arrangements (dashes at the right end of the line).*

**Assumptions and where they break.** The exchange must reach every arrangement and be as likely as its reverse. $S$ is defined by the columns the observer distinguishes: the exchanges themselves can be reversed, and a small box does return to the unmixed state. For 70 arrangements that happens in one sample of 70; for the box in the figure in one of about $e^{2800}$.

**Derivation.** An exchange and its reverse have the same probability, so the uniform distribution is stationary (detailed balance), and it is the only one because exchanges of neighbours connect all arrangements. The composition of a column of a random arrangement has the hypergeometric probability $\binom{m}{a}\binom{N - m}{n_1 - a}/\binom{N}{n_1}$, which gives the average of $S$. Each site exchanges with its left and its right neighbour once in two sweeps on average, a random walk with $D = 1/2$ in sites² per sweep (Kawasaki 1966).

**Code.** In `src/mixing.c`, `mixing_init` sets up the unmixed box, `mixing_sweep` performs the exchanges, `mixing_box_entropy` evaluates $S$ and `mixing_box_equilibrium` its average.

**Tests.** `test_mixing_visits_every_arrangement_equally` (4 + 4 particles, $10^6$ samples: all 70 arrangements seen, $\chi^2$ below the 99.9 % point, $-\ln$ of the unmixed fraction within 0.8 % of $\ln 70$) and `test_mixing_box_reaches_equilibrium` (32 × 32 sites: $S$ starts at 0 and its late average is within 0.3 % of the average over all arrangements).

## References

- J. W. Gibbs, "On the Equilibrium of Heterogeneous Substances", *Transactions of the Connecticut Academy of Arts and Sciences* 3 (1876–1878) 108–248, 343–524.
- K. Kawasaki, "Diffusion Constants near the Critical Point for Time-Dependent Ising Models. I", *Physical Review* 145 (1966) 224–230.
- H. B. Callen, *Thermodynamics and an Introduction to Thermostatistics*, 2nd ed., Wiley, 1985.
