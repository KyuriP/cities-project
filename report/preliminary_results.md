# Preliminary results

We simulated the model on five regional US city networks — the Gulf /
Southeast, the Northeast Corridor, California, the Texas Triangle and Tornado
Alley (Figure 1) — shocking each city in turn, and then on a larger set of 52 US
metropolitan areas placed at their true geographic positions with populations
taken from the census. Hurricane Katrina provides the worked example: a sudden
loss of carrying capacity in New Orleans raises its relative occupancy above
one, out-migration begins, and the surrounding host cities absorb the displaced
population above their pre-disaster baselines over the following years
(Figure 2). Throughout, we report severity as crowding-related deaths per
resident of the struck city.

Severity depends on all three of the factors named above (Figure 3). Increasing
the coupling strength $m_0$ lowers severity, but by very different amounts
depending on the network it is applied to, and the curves cross: a network that
is the most severe at weak coupling need not be at strong coupling. Connectivity
also stops helping at some point — every network flattens onto a floor that
further coupling does not lower, and the Northeast Corridor is close to that
floor from the start. Increasing host-city build effort $u$ lowers severity
everywhere, and unlike coupling it keeps working. Shock severity $\delta$ acts
with a threshold: below roughly $\delta = 0.3$ almost no one is lost, because the
hosts between them have enough spare capacity to absorb everyone displaced;
above it severity climbs steeply, earliest in the networks with least room.

Across the 52 metropolitan areas, a single quantity summarises a city's position
in the network and predicts how badly it fares when struck (Figure 4). Severity
falls as roughly the $-0.73$ power of the weighted out-degree centrality
$S_i = \sum_j W_{ij}$. By the flow equation in §4.1, this is the rate at which a
city can move people out, per resident. Cities with few and distant neighbours, such as Spokane and El Paso, lose more
than an order of magnitude more residents than similarly sized cities embedded
in dense corridors, such as Baltimore and Philadelphia. Size is not the
explanation: larger cities fare better only because they are better connected.

Taken together these results suggest a preliminary answer to the policy
questions in §2: a city's exposure is a property of its position in the network
as much as of the city itself, and connectivity alone has limits — past a
point, further coupling does not lower severity, and only added host capacity
does.

---

**Figure 1.** The five city networks used, drawn at true geographic positions.
Point size is carrying capacity; the shocked city in each network is circled.

**Figure 2.** Hurricane Katrina as a carrying-capacity shock. Left: New Orleans
population and post-shock capacity. Right: population gained by each host city
above its pre-disaster baseline. Memphis and Baton Rouge peak within the first
year and then decline as the larger hosts take over the load.

**Figure 3.** Severity against network coupling strength $m_0$ (left, log axes),
host-city build effort $u$ (centre) and shock severity $\delta$ (right), for each
of the five networks.

**Figure 4.** Severity against weighted out-degree centrality
$S_i = \sum_j W_{ij}$ for 52 US metropolitan areas, each shocked in turn. Colour
denotes region; dashed line is a fit with slope $-0.73$ ($R^2 = 0.93$). Inset:
the fitted slope against coupling strength, with the value used here marked.

---

## Notes (not for the document)

- Figures: `us_structures_map.png`, `katrina_timeseries.png`,
  `cross_network_sweeps_combined.png`, `real_city_absorption_scatter.png`.
  Figure 3 is a single side-by-side figure from `combined_sweep_figure()`.

### Severity is now deaths per resident, not deaths per displaced person

- Same result, slightly better behaved: at the calibrated $m_0 = 0.4$ the slope
  is $-0.733$ with $R^2 = 0.934$, and population carries no extra explanatory
  power.
- The two agree because displaced is proportional to city size almost exactly
  ($K^{0.999}$, $R^2 = 0.9998$) — it carries no network information, so dividing
  by it was effectively dividing by $K_s$ anyway.
- It is also the honest label: the deaths include residents who never moved, so
  "per displaced person" invited a wrong reading.
- **Absolute deaths have no scaling law** ($R^2 = 0.01$ against $S_i$). Larger
  cities have more deaths but fewer per resident, and the two cancel
  (jointly $S^{-0.70} K^{+1.02}$). Per-resident is the measure that works.

### The exponent no longer tends to −1

- Under deaths-per-resident the slope peaks near $-0.785$ at $m_0 \approx 0.1$,
  is $-0.733$ at the calibrated $m_0 = 0.4$, and weakens to $-0.40$ by
  $m_0 = 10$. It does **not** approach $-1$.
- It falls away at **both** ends, and that is mechanical: as $m_0 \to 0$ nobody
  can leave, so every city suffers the same per-resident mortality set by
  $\delta$ and $r$ alone (spread across the 52 cities drops to 2.2$\times$ at
  $m_0 = 0.002$); as $m_0 \to \infty$ everyone escapes and deaths vanish
  everywhere. Network position matters most when escape is partially effective.
  Worth a sentence in the paper rather than leaving the inset unexplained.
- The earlier $-0.99$ limit was an artefact of dividing by the displaced count,
  which itself depends on $S_i$ at weak coupling. Do not repeat that claim.
- Read positively, this is the better robustness statement: the exponent barely
  moves across more than a decade of coupling strength, and only weakens where
  movement stops being the limiting step.
- Sensitivity to distance decay, at $m_0 = 0.4$: $-0.733$ at $\gamma = 1.5$,
  $-0.687$ at 2, $-0.603$ at 2.5, $-0.494$ at 3 ($R^2$ 0.934 to 0.851). State
  this band rather than the single number if $\gamma$ is questioned — and note
  that $\gamma$ matters *more* at the calibrated coupling than it did at 0.8.

### Dropped

- The capacity-floor figure (`slack_transition.png`) is left out at the authors'
  request. Its content is partly covered by the flattening of the Figure 3
  curves, which is now visible under the per-resident metric. The full result —
  a threshold at host slack $\sigma = 1$ — is in `report_outline.md` §1.2 and
  should go in the paper.
- **Cut $\tau$ from Methods §4.2.** It is zero in every simulation behind these
  results. Change "while host cities expand theirs after an optional delay
  $\tau$" to "while host cities expand theirs".
- The Katrina host-share fit, the influential-point analysis and the retraction
  of the earlier Houston result all stay in `report_outline.md`.

### Coupling strength is now calibrated, not defaulted

- $m_0 = 0.4$ (constant `M0_DEFAULT`), replacing the library default of 0.8.
- **The reason is timing, not fit.** $m_0$ sets only how fast people leave: final
  population loss is 0.555 at every value from 0.1 to 60. The model reaches 90%
  of New Orleans' loss at 10.2 months with $m_0 = 0.4$, against an observed 9-12
  month decline; $m_0 = 0.8$ gets there in 6.7 months, about twice too fast.
- **Say this in Methods.** $R^2$ rises monotonically as $m_0$ falls across this
  range and peaks around $m_0 \approx 0.05$-$0.1$, so if fit were the criterion
  the right answer would be 0.1, not 0.4. The calibrated value is deliberately
  not the fit-maximising one; that is the defence against a fishing charge, and
  it only works if the timing argument is on the page.
- Caveats: "reached its minimum" and "90% of modelled loss" are not the same
  benchmark, and the model has no return migration. An order-of-magnitude anchor,
  not a fit.

### Framing caveat worth knowing

The graph is complete — every city connects to every other, with no adjacency
cutoff — so there is no topology here in the network-science sense, only
geometry. Weighted degree is the only centrality that means anything on a
complete graph, which is why $S_i$ is the right measure and also why
betweenness, eigenvector centrality and cascading-failure analysis need a
sparser network first. The working title "network topology drives disaster
mortality" claims more than this setup can show.
