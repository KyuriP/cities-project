# Network topology drives disaster mortality

**Ella [SURNAME], Brendon McGuinness, Kyuri [SURNAME], Greg [SURNAME], Anna [SURNAME]**

*CSSS SFI 2026 — working title: "Ecology of Urban Systems"*

**Figure:** `network/figures/real_city_absorption_scatter.png`

---

When a disaster destroys part of a city, the people it displaces survive or die
depending on where they can go. We treat this as an ecological problem: cities
are patches in a metapopulation, each growing logistically toward a carrying
capacity and coupled by gravity-weighted migration, with people moving down
gradients of relative occupancy. A disaster is an instantaneous loss of carrying
capacity in one city; host cities rebuild capacity at a chosen effort; deaths are
the people who cannot be kept under capacity in time. We calibrate overcrowding
mortality and host slack to Hurricane Katrina's observed ratio of deaths to
displaced persons, then ask how the surrounding network structure sets that
ratio.

We find three things. Mortality relocates rather than simply falling as
connectivity rises: deaths in New Orleans drop steeply while deaths in small
relay cities such as Baton Rouge peak at intermediate coupling, before larger
hubs take over the load. Across 52 US metropolitan areas, a single scalar — a
city's gravity-weighted outflow capacity, summed over every route out of it —
predicts its mortality burden, with deaths per displaced person falling as
roughly the $-0.7$ power of that capacity ($R^2 = 0.90$). This is not a
restatement of city size: population earns no independent coefficient once
outflow capacity is in the model. Isolated cities such as Spokane and El Paso
carry more than an order of magnitude more mortality than comparable cities
embedded in dense corridors such as Baltimore and Philadelphia. This scaling
holds only while evacuation is
the limiting step: once a struck city's displaced population exceeds the spare
capacity of its whole neighbourhood, mortality saturates at a floor that
connectivity cannot lower, and only added host capacity helps.

The policy reading is specific. Corridors leading out of a struck city save
lives; corridors between host cities save almost none; and the value of any
single corridor is capped by the receiving city's spare capacity. Resilience is
a property of a city's position in a network, not of the city alone.

---

## Submission notes

- **Word count of abstract body: ≈337** (limit 350). Counted on the Markdown
  source, so `$R^2 = 0.90$` counts as three words; verify in the submission
  form, which may count it as one. The distance-decay robustness clause was cut
  to make room — it lives in the report body instead.
- **Submit as a text document, not PDF** (per guide).
- **Surnames needed** for Ella, Kyuri, Greg, Anna.
- **Embargo?** The guide asks you to flag it if you need one. If you intend to
  submit this as a paper, consider whether a public abstract on SFI's site is a
  problem — for most venues it is not, but worth a group decision.
- **Figure caption** (suggested, if one is wanted):
  *Deaths per displaced person against gravity-weighted outflow capacity
  $S_i = \sum_j W_{ij}$ for 52 US metropolitan areas, each shocked in turn.
  Colour denotes region; dashed line is a power-law fit with slope −0.69
  ($R^2 = 0.90$).*
- The in-figure title has been stripped, per the usual convention (axis labels,
  legends and data labels only); the caption now carries it.
