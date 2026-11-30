# 4. Methods

## 4.1 Model

Each city $i$ carries a population $N_i(t)$ and a carrying capacity $K_i(t)$ —
the population it can support given housing, services, employment and
infrastructure. Their ratio $\phi_i = N_i/K_i$ is the city's relative occupancy,
below one when the city has room and above one when it is over capacity.

Population changes through local growth and migration. Growth is logistic in
current capacity, $r_i N_i(1-\phi_i)$, so a city fills while $\phi_i < 1$ and
loses population while $\phi_i > 1$; this second branch is the only term that
removes population, and we interpret it as crowding-related mortality.

Migration is gravity-weighted and driven by occupancy gradients. The weight on
the edge between cities $i$ and $j$ takes the classical gravity form, rescaled so
that the strongest edge in the network carries weight $m_0$:

$$\tilde{W}_{ij} = \frac{K_i^{\alpha} K_j^{\beta}}{d_{ij}^{\,\gamma}}, \qquad W_{ij} = m_0\,\frac{\tilde{W}_{ij}}{\max_{k \neq l} \tilde{W}_{kl}}.$$

Here $\alpha$ and $\beta$ scale emission and attraction with city size and
$\gamma$ sets how sharply distance suppresses exchange; all three are global
constants rather than city-specific, so variation between cities enters through
the capacities themselves. The rescaling makes migration rates comparable across
networks of different size and leaves the coupling strength $m_0$ as the single
parameter governing how quickly the network moves people. Flow runs only down the
gradient, $F_{i\to j} = W_{ij} N_i (\phi_i - \phi_j)_+$, giving

$$\frac{dN_i}{dt} = r_i N_i\left(1 - \phi_i\right) + \sum_{j \neq i}\left(F_{j\to i} - F_{i\to j}\right).$$

Each flow enters with opposite sign at its two endpoints, so migration conserves
people rather than creating or destroying them.

## 4.2 Disaster and response

A disaster is an instantaneous loss of capacity in the struck city $s$ at time
$t_s$, with $K_s(t_s^+) = (1-\delta)K_s(t_s^-)$. Population cannot adjust
instantaneously, so $\phi_s$ jumps above one and out-migration begins. The struck
city's capacity stays reduced, while host cities expand theirs after an optional
delay $\tau$,

$$\frac{dK_i}{dt} = u_i\left(1 - \frac{K_i}{K_i^{\max}}\right),$$

which separates how fast a host can add capacity ($u_i$) from how much it can
ultimately add ($K_i^{\max}$).

Because migration conserves population and only the logistic term changes the
total, the response decomposes cleanly: integrating outward flow from the struck
city gives the displaced population, integrating losses where cities exceed
capacity gives crowding-related deaths, and we report their ratio as a normalised
measure of severity.

---

## Notes

- ~340 words, two subsections (the earlier four read as an outline rather than
  prose at this length).
- Dropped from the first draft: "Model Overview" (previewed what follows),
  "Interpretation of the Model" (restated the dynamics verbatim), and three of
  the six "Model Outputs" (trajectories and flow patterns are the solution, not
  separate outputs).

### Deliberate departures from the slide-deck equation

1. **Conserving migration term.** The deck's symmetric form,
   $\sum_j W_{ij} N_j(\phi_j - \phi_i)$, does not conserve people: the paired
   terms sum to $(\phi_j-\phi_i)[W_{ij}N_j - W_{ji}N_i]$, which vanishes only when
   $N_i = N_j$. The code uses the directed positive-part form, which conserves
   exactly. Conservation is what makes the deaths/displaced decomposition valid.
2. **Static $W$, not $K(t)$.** The deck writes $K_i(t)^{\alpha}K_j(t)^{\beta}$,
   but the code computes $W$ once from baseline capacities and holds it fixed.
   This is the defensible choice and worth stating: $W$ represents durable
   transport and route capacity, which does not vanish when a hurricane lands. If
   $W$ tracked $K(t)$, a struck city would become *less* connected at exactly the
   moment people need to leave.
3. **One coupling parameter, not two.** The deck carries a prefactor $m$ *and* the
   normalisation to $m_0$. These are not independent — the normalisation fixes
   $m = m_0 / \max_{kl}(K_k^{\alpha}K_l^{\beta}/d_{kl}^{\,\gamma})$. Stating $W$ by
   proportionality plus normalisation removes the phantom second knob.
4. **$\alpha$, $\beta$ rather than $a_1$, $a_2$**, so the subscripts cannot be
   misread as city indices.

### Terminology

- Keep **deaths**, **mortality**, **excess mortality**, **crowding-related
  mortality**, **mortality burden** — these are the standard demographic and
  public-health terms, and their plainness is what makes them respectful.
  Euphemism distances the reader from what happened.
- Avoid language that treats people as material: *sheds*, *dumps*, *flushes*,
  *population stock*, *units*. ("Absorb" is fine for host cities — IOM and UNHCR
  use *absorption capacity* as a term of art.)
- **Do not use "refugees."** Katrina evacuees were internally displaced persons;
  refugees cross international borders, so the term is factually wrong for
  domestic displacement. It is also specifically loaded here: in September 2005
  there was substantial public objection, from the NAACP among others, to calling
  predominantly Black American citizens "refugees," on the grounds that it
  implied they were foreign or stateless. Use **displaced residents**,
  **evacuees**, or **displaced population**.
  - Still to fix: `cross_network_absorption_gini.png` carries the title
    "High connectivity concentrates refugees into dominant hubs."

### Not included — add if needed

- Time-unit calibration (one model unit ≈ 11 days), required if any rate values
  for $r$ or $u$ are quoted.
- $\alpha$ is unidentifiable from a single-origin shock, since $K_s^{\alpha}$ is
  common to every outbound edge and cancels from the relative shares. Belongs in
  Results or Discussion beside the fit, not here.
