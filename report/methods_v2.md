# 4. Method

## 4.1 Model

Each city $i$ has a population $N_i(t)$ and a carrying capacity $K_i(t)$, the
population it can support given housing, services, employment and
infrastructure. Their ratio $\phi_i = N_i/K_i$ is the city's relative occupancy,
below one when the city has room and above one when it is over capacity. Every
city begins at capacity, $N_i(0) = K_i(0)$, so the system is balanced until the
disaster.

Population changes through local growth and migration. Growth is logistic in
current capacity, $r_i N_i(1-\phi_i)$, so a city fills while $\phi_i < 1$, and
loses population while $\phi_i > 1$ (this is the only term that removes
population, which we interpret as crowding-related mortality). Migration is
gravity-weighted and driven by occupancy gradients. The weight on the edge
between cities $i$ and $j$ takes the classical gravity form, rescaled so that
the strongest edge in the network carries weight $m_0$:

$$\tilde{w}_{ij} = \frac{K_i(0)^{\alpha} K_j(0)^{\beta}}{d_{ij}^{\,\gamma}},
\qquad
W_{ij} = m_0\,\frac{\tilde{w}_{ij}}{\max_{k \neq l} \tilde{w}_{kl}}.$$

Here $\alpha$ and $\beta$ scale emission and attraction with city size and
$\gamma$ sets how sharply distance suppresses exchange. We normalise $W$ so its
largest entry equals $m_0$, making coupling comparable across networks of
different sizes, and leaving $m_0$ as the only free parameter governing how
quickly the network moves people. The weights are computed once from baseline
capacities and held fixed, since $W$ represents durable transport and route
capacity that a disaster does not erase; were it to track $K_i(t)$, a struck
city would become less connected at exactly the moment its residents need to
leave. Distance suppresses exchange but never severs it, so every city is
connected to every other and no adjacency threshold is imposed. We write
$S_i = \sum_{j \neq i} W_{ij}$ for the total weight on all edges leading out of
city $i$, its weighted out-degree centrality.

Flow runs only down the gradient, $F_{i \to j} = W_{ij} N_i (\phi_i - \phi_j)_+$,
giving

$$\frac{dN_i}{dt} = r_i N_i\left(1 - \phi_i\right)
+ \sum_{j \neq i}\left(F_{j \to i} - F_{i \to j}\right).$$

Each flow enters with opposite signs at its two endpoints, so migration
conserves the population rather than adding or losing population.

## 4.2 Disaster and response

A disaster is an instantaneous loss of capacity in the struck city $s$ at time
$t_s$, with $K_s(t_s^+) = (1-\delta)K_s(t_s^-)$. Population cannot adjust
instantaneously, so $\phi_s$ jumps above one and out-migration begins. The
struck city's capacity stays reduced, while host cities expand theirs,

$$\frac{dK_i}{dt} = u_i\left(1 - \frac{K_i}{K_i^{\max}}\right),$$

which separates how fast a host can add capacity ($u_i$) from how much it can
ultimately add ($K_i^{\max}$): $K_i(t)$ is the capacity a city has at time $t$
and $K_i^{\max}$ the ceiling it builds toward, so $K_i^{\max} - K_i$ is the room
it has yet to create. The struck city does not rebuild, $u_s = 0$. Since
migration conserves population and only the logistic term changes the total, the
response decomposes cleanly. Integrating outward flow from the struck city gives
the displaced population, integrating losses where cities exceed capacity gives
crowding-related deaths, and we report the latter per resident of the struck
city as a normalised measure of severity.

One model time unit is 11 days. Unless a figure sweeps a parameter, we use
$\alpha = \beta = 1$, $\gamma = 1.5$, $m_0 = 0.4$, $\delta = 0.45$,
$r_i = 3 \times 10^{-4}$ (about 1% per year), $u_i = 4.0$ for hosts, and
$K_i^{\max} = 1.3\,K_i(0)$, a 30% expansion. The coupling strength is calibrated
against the timing of the Katrina displacement rather than its size: varying
$m_0$ changes only how fast the struck city empties, not how far it falls, and
the long-run population loss is 0.555 at every value from 0.1 to 60. New Orleans
reached its post-Katrina minimum roughly nine to twelve months after landfall,
and the model reaches 90% of its population loss at 10.2 months with
$m_0 = 0.4$, against 6.7 months at $m_0 = 0.8$. This is not the value that
maximises the fit of any result we report, which would be $m_0 \approx 0.1$, and
"reached its minimum" and "90% of modelled loss" are not identical benchmarks,
so we treat the calibration as an order-of-magnitude anchor rather than an
estimate.
