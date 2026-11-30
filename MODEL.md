# The model

A metapopulation model of population displacement and mortality after a
disaster, on a network of cities coupled by a **gravity model** of migration.
It started as a two-patch New Orleans ↔ Atlanta model (`src/`) and generalizes
to arbitrary city networks (`network/`).

## 1. State

For a set of $n$ cities $i = 1,\dots,n$, each has two time-varying states:

- $N_i(t)$ — population
- $K_i(t)$ — carrying capacity (how many people the city can support)

The key derived quantity is **occupancy**:

$$\phi_i = \frac{N_i}{K_i}$$

$\phi_i < 1$ = room to spare, $\phi_i = 1$ = full, $\phi_i > 1$ = over capacity.

The dynamics are three forces: local growth, migration, and capacity change.

## 2. Local growth (logistic)

Each city grows logistically toward its current capacity:

$$\text{growth}_i = r_i N_i\left(1 - \frac{N_i}{K_i}\right) = r_i N_i (1 - \phi_i)$$

- $\phi_i < 1$: positive (net births, the city fills up).
- $\phi_i > 1$: **negative** — net loss of people. This is the only term that
  removes people, and we read it as **crowding mortality**. $r_i$ sets the rate.

## 3. The network: gravity weights

Cities are coupled by a weighted graph. The weight $W_{ij}$ (how strongly $i$
and $j$ exchange people) follows the classical **gravity model**:

$$W_{ij} = \text{scale} \cdot \frac{(K_i K_j)^{a}}{d_{ij}^{\,\gamma}}$$

- $K_i K_j$ — bigger cities couple more strongly (the "masses").
- $d_{ij}$ — geographic distance; $\gamma$ is the **distance-decay** exponent
  (default $\approx 2$). Larger $\gamma$ → more *local* migration.
- $a$ (`mass_exp`, default 1) — size-scaling exponent.
- `scale` is normalized so the strongest edge has weight $m_0$, making coupling
  comparable across networks of different size.

$W$ is a **rate coefficient** (edge conductance), not the flow itself.

## 4. Migration (gravity-weighted, gradient-driven)

People move **down the occupancy gradient** — out of the more-crowded city,
toward the one with room — at a rate set by the gravity weight. Directed flow:

$$\text{flow}_{i \to j} = W_{ij}\, N_i\, (\phi_i - \phi_j)_+$$

where $(\cdot)_+$ is the positive part (flow leaves only the crowded end). Net
migration into city $i$, summed over neighbours:

$$\text{migr}_i = \sum_j W_{ij}\left[\underbrace{N_j(\phi_j - \phi_i)_+}_{\text{in}} - \underbrace{N_i(\phi_i - \phi_j)_+}_{\text{out}}\right]$$

Each edge appears with opposite sign at its two endpoints, so **migration
conserves people** — it relocates, never creates or destroys.

## 5. Capacity dynamics (shock + rebuilding)

Capacity is constant until the disaster. The **shock** at $t_s$ is an
instantaneous drop in the struck city(ies):

$$K_i \longrightarrow (1 - \delta)\,K_i \quad \text{at } t = t_s$$

with severity $\delta \in (0, 1]$. After the shock, host cities **rebuild** with
effort $u_i$, starting after an optional response delay $\tau$:

$$\frac{dK_i}{dt} = u_i\left(1 - \frac{K_i}{K_i^{\max}}\right) \quad \text{for } t \ge t_s + \tau$$

The struck city stays diminished ($u_i = 0$). $u_i$ is the build *rate*;
$K_i^{\max}$ the *ceiling*.

## 6. Full system

For each city $i$:

$$\frac{dN_i}{dt} = r_i N_i (1 - \phi_i) + \sum_j W_{ij}\big[N_j(\phi_j - \phi_i)_+ - N_i(\phi_i - \phi_j)_+\big]$$

$$\frac{dK_i}{dt} = u_i\left(1 - \frac{K_i}{K_i^{\max}}\right)\mathbf{1}[t \ge t_s + \tau], \qquad \phi_i = \frac{N_i}{K_i}$$

with the shock applied as a discrete reset of the struck city's $K$ at $t_s$.

## 7. Reading out the response

Migration conserves people and only the logistic term changes the total, so the
response metrics decompose cleanly:

- **Displacement** = $\int (\text{cross-edge flow})_+\,dt$ — survived by moving.
- **Crowding deaths** = $\int \sum_i \big({-}r_i N_i(1 - \phi_i)\big)_+\,dt$ —
  losses while over capacity.
- **Population dip** = $T_0 - \min_t T(t)$ — depth of the total-population trough.

See the full battery in the "metrics of the response to shock" discussion:
magnitude (deaths, dip, displaced), distribution (per-city, inequality, transit
mortality), timing (peak flux, recovery), and intervention (lives saved per unit
effort, optimal allocation, critical permeability).

## 8. Two-city special case

With $n = 2$ and one edge of weight $m$, the migration sum collapses to a single
net flux $F = m\, N_{\text{src}} (\phi_K - \phi_A)$, recovering the New Orleans ↔
Atlanta model:

$$\dot N_K = r_K N_K (1 - \phi_K) - F, \qquad \dot N_A = r_A N_A (1 - \phi_A) + F.$$

The network model is just this summed over gravity-weighted edges of a graph.

## Parameters

| Symbol | Meaning |
|---|---|
| $r_i$ | growth / mortality timescale |
| $W_{ij}$ | gravity coupling $(K_i K_j)^a / d_{ij}^\gamma$ |
| $\gamma$ | distance decay (migration locality) |
| $\delta$ | shock severity |
| $t_s,\ \tau$ | shock time, rebuild delay |
| $u_i,\ K_i^{\max}$ | rebuild rate and ceiling per city |

**In one sentence:** each city grows logistically toward a capacity that a
disaster can suddenly cut and effort can slowly rebuild, while people flow down
occupancy gradients along a gravity-weighted network — and deaths are exactly
the people the model can't keep under capacity in time.
