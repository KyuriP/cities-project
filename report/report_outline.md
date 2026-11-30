# CSSS 2026 Project Report — Option 2

**Title:** Network topology drives disaster mortality
**Working title (used at CSSS):** Ecology of Urban Systems
**Group members:** Ella [SURNAME], Brendon McGuinness, Kyuri [SURNAME], Greg [SURNAME], Anna [SURNAME]

*Submitted under Option 2: outline for a future paper and next steps.*

---

## 1. Developments since the in-person portion

Four results were obtained after CSSS that are not in the final talk. They
change the project from a demonstration that network structure matters into a
quantitative claim about how much, and where it stops mattering.

1. **A scaling law on real cities.** The absorption-capacity analysis shown at
   CSSS used 27 shock scenarios across five stylised regional networks. It now
   runs on 52 real US metropolitan areas with census populations and true
   geographic positions, each shocked in turn. Deaths per displaced person fall
   as roughly the −0.7 power of a city's gravity-weighted outflow capacity
   $S_i = \sum_j W_{ij}$ (slope −0.686, $R^2 = 0.90$, over a 119× range in
   $S_i$).

   Two checks make this defensible rather than suggestive, and both postdate
   CSSS:

   - **It is not city size in disguise.** Regressing on $\log S_i$ and
     $\log K_i$ jointly puts the population coefficient at $+0.03$ ($t = 0.3$)
     — no independent effect. Partial correlation of $\log S_i$ with the
     outcome, controlling for $\log K_i$, is $-0.82$.
   - **It does not depend on the contested parameter.** Refitting across
     $\gamma \in [1.5, 3]$ (the literature range, up to ≈2.7 in Lenormand et
     al. 2016) moves the exponent only from −0.686 to −0.725, $R^2$ 0.90→0.84.
     → `scaling_robustness()` in `network/katrina_slide.py`
   - **It does, however, depend on coupling strength — and that is the better
     story.** The exponent is not universal: it runs from −0.99 ($R^2$ 0.97) at
     $m_0 = 0.05$ to −0.51 ($R^2$ 0.79) at $m_0 = 10$, passing through −0.686 at
     the operating point $m_0 = 0.8$. State the law as *deaths/displaced
     $\propto S_i^{-1}$ when evacuation limits, relaxing toward $S_i^{0}$ as
     coupling saturates* rather than quoting a bare exponent — reported bare it
     is the first thing a referee will break.

     The $-1$ limit is what the mechanism predicts: outflow $\propto S_i$, so
     time above capacity $\propto 1/S_i$, so deaths $\propto 1/S_i$. This also
     explains why the five network curves in the CSSS coupling sweep *cross* —
     networks leave the evacuation-limited regime at different $m_0$ — which
     ties §1.1, §1.2 and the CSSS slide into one story instead of three. It
     also retrospectively explains the CSSS exponent of −1.02: right limit,
     wrong metric.
     → inset panel of `real_city_absorption_scatter.png`,
       `_exponent_vs_m0()` in `network/katrina_slide.py`

   *Correction to the CSSS version:* the metric presented at CSSS was outflow
   capacity **per capita**, $A_i = S_i/K_i$, with an apparent exponent of −1.02.
   That form silently constrains the coefficient on $\log K_i$ to $+1$, which
   the data do not support; it also costs half the explanatory power
   ($R^2 = 0.49$ against 0.90), and is outperformed by city size alone
   ($R^2 = 0.69$). The raw capacity $S_i$ is the correct predictor. The −0.7
   exponent is the less quotable number but the defensible one.

   **Influential points, and why they stay in.** New York (+0.85) and Los
   Angeles (+0.99) are the largest residuals and the only genuinely influential
   observations (Cook's $D$ = 0.89 and 1.09). Excluding them gives slope −0.781,
   $R^2 = 0.97$; we report −0.686 on all 52 because it is the more conservative
   claim and because no principled criterion excludes the two largest US metros.

   They are explicable rather than anomalous, and not by the capacity floor —
   their host slack is 5.4 and 8.2, nowhere near starved. The cause is *local*
   saturation: Los Angeles sends 63% of its outflow conductance to Riverside, a
   metro 0.36 times its size, and 28% of all deaths from an LA shock occur in
   Riverside rather than LA; New York sends 47% to Philadelphia and exports 55%
   of its mortality. These are the same relocation dynamics as §1.1's relay
   cities, seen at the top of the size distribution instead of the bottom. Only
   12 of 52 metros export any mortality at all; the rest retain ≥99% at home.

   *Not claimed:* that the residual measures exported mortality in general. The
   rank correlation between the two is ≈0 — the apparent Pearson correlation of
   0.61 is carried entirely by these two cities.
   → `network/figures/real_city_absorption_scatter.png`

2. **A capacity floor with a sharp threshold.** Connectivity stops helping
   once a struck city's displaced population exceeds the spare capacity of its
   whole neighbourhood. Define host slack per displaced person
   $\sigma = (e-1)\,\Sigma K_{\rm hosts} / (\delta K_{\rm shock})$. Sweeping
   build ceiling $e$ from 1.02 to 2.0 across all 27 stylised shock scenarios,
   mortality collapses onto a single curve in $\sigma$ with a **knee exactly at
   the predicted $\sigma = 1$**: below it the ratio plateaus near $5\times10^{-2}$
   regardless of build effort, above it it falls steeply. The threshold is a
   parameter-free prediction of the model, and it lands.
   → `network/figures/slack_transition.png`

   Note that the 52-metro set does *not* reach this regime: its lowest slack is
   5.4 (New York), so no metro there is capacity-starved, and §1.1's scaling law
   is entirely within the evacuation-limited regime. Do not conflate the two
   settings.

   *Status of `collapse_test.png`:* this was the CSSS version of the same claim,
   rescaling the coupling sweep by $m_0 A_i$. **It should not be described as a
   collapse.** Measured, the mean across-curve scatter of $\log$(deaths/displaced)
   is 1.234 unrescaled and 1.140 in $m_0 A_i$ — an 8% reduction. ($m_0 S_i$ is
   worse still at 1.291, and the best member of the family
   $S_i (\Sigma K_{\rm hosts}/K_i)^\theta$ sits at $\theta \approx 1.75$ and 0.992.)
   `slack_transition.png` makes the same point properly and should replace it.

3. **Which corridors actually save lives.** Adding capacity to each network edge
   in turn and measuring the change in deaths gives a per-corridor intervention
   value. Only corridors leading out of the struck city matter; host-to-host
   corridors save essentially none. The value of a corridor is capped by the
   receiving city's spare capacity — the New Orleans–Baton Rouge link is worth
   roughly half of the links to larger hosts, despite Baton Rouge being closest.
   → `network/figures/edge_value_map.png`

4. **Katrina host-share validation.** Fitting the gravity exponents to the
   observed 2006 diaspora reproduces the distribution closely: SSE 0.0051
   against 0.0627 at literature-standard exponents, with every host within
   0.06 of its observed share.

   | host | observed 2006 | fitted | literature ($\beta$=1, $\gamma$=2) |
   |---|---|---|---|
   | Baton Rouge | 0.403 | 0.346 | 0.190 |
   | Atlanta | 0.271 | 0.310 | 0.370 |
   | Houston | 0.217 | 0.220 | 0.256 |
   | Dallas | 0.108 | 0.124 | 0.185 |

   **Retraction of the earlier "Houston anomaly".** An earlier version of this
   section reported that no exponent pair could reproduce a 5.5:1
   Houston/Dallas ratio, and read that as evidence for a city-specific
   reception term (the Astrodome, state reception policy, the I-10 corridor).
   That was an artefact of the target data, not a finding. The CSSS slide-15
   share vector mixed reference years: its "Houston 38%" is Fussell's **2019**
   share, placed alongside Atlanta and Dallas values from **2006**. On a
   consistent 2006 basis Houston is 11.7%, and Baton Rouge — not Houston — is
   the largest single destination at 21.7%. With the years aligned the
   inversion disappears and no reception term is needed. Do not repeat the
   earlier claim.

   **What the corrected fit does and does not support.** Two limits, both
   symptoms of fitting two parameters to four destinations:

   - The optimum runs to the lower boundary of the attraction exponent
     ($\beta \approx 0$–0.4, against a literature range of 0.7–1.2) with
     $\gamma \approx 2.5$–3.5. Read as: the 2006 distribution is explained
     almost entirely by distance, with destination size doing little work.
     Given $n = 4$, treat this as a description of the data, not an estimate of
     the exponents.
   - The **magnitude is now the weaker half.** The model predicts 0.50 of New
     Orleans residents not returning against Fussell's observed 0.33 — it
     over-predicts permanent displacement. (The previous apparent agreement was
     against 0.53, which is city-proper population decline, a different
     quantity from the metro-scale not-returned share the model produces.)

   Memphis is excluded from the fit — no sourced 2006 share was found — rather
   than assigned an invented value. It remains a node in the network.
   → `network/figures/katrina_transient_fit.png`, `network/katrina_fit.py`

*(Also completed since CSSS: recalibration of the overcrowding mortality rate to
a realistic ~1%/yr, raising host capacity slack to 30%, and the city-level
decomposition showing relay-city deaths peaking at intermediate coupling —
`network/figures/katrina_city_level_sweep.png`.)*

---

## 2. Model (one page)

State per city: population `N_i`, carrying capacity `K_i`, occupancy
`φ_i = N_i/K_i`.

- **Growth:** logistic toward current capacity; the negative branch (`φ > 1`) is
  read as crowding mortality and is the only term that removes people.
- **Migration:** gravity-weighted, down the occupancy gradient. Conserves people.
- **Shock:** instantaneous fractional loss `δ` of the struck city's capacity.
- **Rebuilding:** host cities recover capacity toward a ceiling at effort `u`.

Full specification in `MODEL.md`. Readouts: displacement (integrated cross-edge
flow), crowding deaths (integrated negative growth), population dip.

Calibration: the deaths-to-displaced ratio is matched to Hurricane Katrina's
observed value (≈0.0018).

---

## 3. Outline for a future paper

**Working framing:** resilience is a property of a city's position in a network,
not of the city itself — and that position is summarised by a single computable
scalar with a scaling law attached.

1. **Introduction.** Disaster displacement is studied city-by-city; the network
   is usually absent. Metapopulation ecology already has the machinery
   (source–sink dynamics, dispersal-limited rescue). Connect to the persistent
   demographic change in post-Katrina New Orleans as the motivating stake.
2. **Model.** As above. Emphasise that deaths arise endogenously from capacity
   overshoot rather than being imposed.
3. **Calibration and validation.** Katrina: the aggregate mortality ratio, the
   aggregate population loss (0.532 predicted vs 0.530 observed), and the
   distribution of evacuees across host cities — including the Houston residual
   that gravity cannot account for, which motivates a reception term.
4. **Result 1 — mortality relocates.** Connectivity moves deaths from the struck
   city into relay cities before larger hubs absorb them; relay mortality is
   non-monotone in coupling.
5. **Result 2 — the scaling law.** Outflow capacity predicts mortality across 52
   real metros, as roughly its −0.7 power. Carry the two robustness checks
   (population adds nothing; exponent stable in $\gamma$) in the main text, not
   a supplement — they are what distinguish this from a size correlation.
6. **Result 3 — the capacity floor.** The threshold at host slack $\sigma = 1$,
   and the two regimes it separates: evacuation-limited (where §1.1's scaling
   law applies) vs absorption-limited (where only added host capacity helps).
7. **Intervention.** Per-corridor value map; the asymmetry between outbound and
   host-to-host links; the capacity cap on corridor value.
8. **Discussion.** What a planner should measure; limits of the model (single
   shock, no behavioural heterogeneity, no economic feedback, no return
   migration beyond capacity recovery).

**Candidate venues:** *Nature Cities*, *PNAS Nexus*, *npj Urban Sustainability*.
The metapopulation framing is a genuine hook rather than a leftover from CSSS.

---

## 4. Next steps, in priority order

**(a) More destinations for the Katrina fit.** *Highest value, and now the
binding constraint.* The target shares are now sourced (Fussell 2006), but the
fit rests on four destination cities against two free parameters — so $\beta$ and $\gamma$ are only weakly identified (the SSE
surface is a diagonal ridge) and one near-exact match sits on an invented
number. **IRS SOI county-to-county migration data** (filing years 2004→2006) is
public and gives Orleans Parish outflows to hundreds of destination counties.
That would break the $\beta$–$\gamma$ ridge, pull $\beta$ off its boundary, give
Memphis a sourced share, and let the over-predicted displacement magnitude be
diagnosed against many destinations rather than four. Alternatives if IRS proves
awkward: the Census Bureau's October 2005 Gulf Coast special population survey,
or FEMA individual-assistance registrations by destination ZIP.

No further work on the migration-weight normalisation is needed. The
production-constrained (row-normalised) variant was explored and is not
required: max normalisation reproduces the aggregate magnitude at
literature-standard exponents and fits the shares slightly better, while row
normalisation would force $\sum_j W_{ij} = m_0$ for every city and so collapse
the outflow-capacity metric to $m_0/K_i$, destroying the §1.1 result. Note for
the Methods: $m_0$ is only weakly identified from these data — New Orleans loss
saturates at ≈0.54 for $m_0$ anywhere from 0.8 to 500, because at a one-year
horizon the loss is capacity-limited rather than rate-limited.

**(b) ~~Robustness of the scaling exponent to distance decay.~~** *Done — see
§1.1.* Exponent moves −0.686 → −0.725 across $\gamma \in [1.5, 3]$.

**(c) ~~Complete the capacity-floor phase diagram.~~** *Done — see §1.2.* The
transition appears at $\sigma = 1$ as predicted.

**(d) Second disaster context.** Türkiye 2023 earthquake flows (≈2.7M displaced,
11 provinces) as an independent test of the fitted exponents.

**Deferred:** multi-city correlated shocks (hurricanes damage the absorbers too,
which the current capacity metric would overstate); recursive / eigenvector
absorbance accounting for the fact that a host's own support matters; behavioural
heterogeneity in evacuation ability.

---

## 5. Figure inventory

| Figure | Content |
|---|---|
| `real_city_absorption_scatter.png` | Scaling law, 52 US metros (slope −0.69, R² 0.90) |
| `katrina_transient_fit.png` | Host-share fit; Houston residual |
| `slack_transition.png` | Capacity floor; threshold at host slack $\sigma=1$ |
| `collapse_test.png` | *(superseded by the above — see §1.2)* |
| `edge_value_map.png` | Per-corridor lives saved, Gulf network |
| `katrina_timeseries.png` | New Orleans shock and host absorption |
| `katrina_city_level_sweep.png` | Relay-city mortality, non-monotone in coupling |
| `cross_network_deaths_ratio.png` | Mortality vs coupling, five networks |
| `cross_network_build_effort.png` | Mortality vs host rebuild effort |
| `cross_network_shock_severity.png` | Mortality vs shock severity |
| `us_structures_map.png` | The five stylised networks |
| `us_flow_anim_gulf.gif` | Animated migration flows, Gulf network |

Code: `network/` (model in `us_structures.py`, analyses in `katrina_slide.py`,
Katrina host-share fit in `katrina_fit.py`), model specification in `MODEL.md`.
