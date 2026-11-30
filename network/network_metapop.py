"""
Network metapopulation model: many cities on a graph respond to a shock.

This generalizes the two-patch New Orleans <-> Atlanta model to n cities.
Each city i grows logistically toward its own (time-varying) carrying capacity
K_i. People migrate along the edges of a weighted graph, flowing down the
occupancy gradient phi = N/K (from more-crowded to less-crowded cities). A shock
is a sharp drop in one city's capacity; chosen cities can rebuild capacity with
effort u_i.

For city i:

    dN_i/dt = r_i N_i (1 - N_i/K_i)
              + sum_j W_ij [ N_j (phi_j - phi_i)_+  -  N_i (phi_i - phi_j)_+ ]
    dK_i/dt = u_i (1 - K_i / K_i_max)   for t >= t_s + tau   (else 0)

The migration term conserves people on every edge (out of the crowded end,
into the other), so only the logistic term changes the total population --
the same accounting as the two-city model (see ../src). With n = 2 and a single
edge of weight m, this reduces exactly to the gradient-mode two-patch model.

Toy network: six Gulf / Southeast US metros, fully connected with gravity-model
weights W_ij ~ 1 / distance^gamma. The shock hits New Orleans.
"""

import os
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
import networkx as nx

FIG_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")
os.makedirs(FIG_DIR, exist_ok=True)


# ----------------------------------------------------------------------
# Toy network: six metros (approx lon/lat; capacities ~ metro pop / 100k)
# ----------------------------------------------------------------------
CITIES = {
    "New Orleans": dict(pos=(-90.07, 29.95), K=12.0),
    "Baton Rouge": dict(pos=(-91.19, 30.45), K=8.0),
    "Houston":     dict(pos=(-95.37, 29.76), K=70.0),
    "Atlanta":     dict(pos=(-84.39, 33.75), K=60.0),
    "Dallas":      dict(pos=(-96.80, 32.78), K=75.0),
    "Memphis":     dict(pos=(-90.05, 35.15), K=13.0),
}
NAMES = list(CITIES)
N_CITIES = len(NAMES)


def gravity_weights(gamma=2.0, scale=8.0):
    """Symmetric migration-ease matrix W_ij ~ scale / distance^gamma."""
    pos = np.array([CITIES[c]["pos"] for c in NAMES])
    W = np.zeros((N_CITIES, N_CITIES))
    for i in range(N_CITIES):
        for j in range(N_CITIES):
            if i != j:
                d = np.linalg.norm(pos[i] - pos[j])
                W[i, j] = scale / d ** gamma
    return W


def default_params():
    K0 = np.array([CITIES[c]["K"] for c in NAMES])
    u = np.zeros(N_CITIES)
    u[NAMES.index("Atlanta")] = 4.0          # Atlanta rebuilds/absorbs
    u[NAMES.index("Houston")] = 4.0          # Houston too (the other big hub)
    return dict(
        r=np.full(N_CITIES, 0.5),            # growth rates
        W=gravity_weights(),                 # migration-ease graph
        K0=K0,                               # baseline capacities
        K_max=K0 * 1.4,                      # ceiling when building
        u=u,                                 # per-city build effort
        shock_city="New Orleans",
        delta=0.6,                           # 60% capacity loss
        t_s=20.0, tau=0.0,                   # shock time, response delay
        N0=K0.copy(),                        # start at carrying capacity
    )


# ----------------------------------------------------------------------
# Model
# ----------------------------------------------------------------------
def rhs(t, y, p):
    N = y[:N_CITIES]
    K = y[N_CITIES:]
    phi = N / K

    D = phi[:, None] - phi[None, :]          # D_ij = phi_i - phi_j
    out = p["W"] * N[:, None] * np.maximum(D, 0.0)   # flow i -> j (i crowded)
    dN_migr = out.sum(axis=0) - out.sum(axis=1)      # inflow - outflow

    dN = p["r"] * N * (1 - phi) + dN_migr

    building = t >= p["t_s"] + p["tau"]
    dK = p["u"] * (1 - K / p["K_max"]) if building else np.zeros(N_CITIES)
    return np.concatenate([dN, dK])


def simulate(p, T=120.0, n=2000):
    y0 = np.concatenate([p["N0"], p["K0"]])
    t1 = np.linspace(0.0, p["t_s"], int(n * p["t_s"] / T) + 2)
    s1 = solve_ivp(rhs, (0.0, p["t_s"]), y0, t_eval=t1, args=(p,),
                   method="LSODA", rtol=1e-8, atol=1e-10)

    y_shock = s1.y[:, -1].copy()
    si = NAMES.index(p["shock_city"])
    y_shock[N_CITIES + si] = (1 - p["delta"]) * p["K0"][si]   # drop shocked city's K

    t2 = np.linspace(p["t_s"], T, int(n * (T - p["t_s"]) / T) + 2)
    s2 = solve_ivp(rhs, (p["t_s"], T), y_shock, t_eval=t2, args=(p,),
                   method="LSODA", rtol=1e-8, atol=1e-10)

    t = np.concatenate([s1.t, s2.t])
    Y = np.concatenate([s1.y, s2.y], axis=1)
    return t, Y


def split(Y):
    return Y[:N_CITIES], Y[N_CITIES:]        # N(t), K(t)  each (n_cities, n_t)


# ----------------------------------------------------------------------
# Plots
# ----------------------------------------------------------------------
def plot_timeseries(p):
    t, Y = simulate(p)
    N, K = split(Y)
    phi = N / K
    ts = p["t_s"]
    colors = plt.cm.tab10(np.arange(N_CITIES))

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
    for i, name in enumerate(NAMES):
        ax[0].plot(t, N[i], color=colors[i], label=name)
        ax[1].plot(t, phi[i], color=colors[i], label=name)
    ax[2].plot(t, N.sum(axis=0), color="0.3")

    ax[0].set_title("Populations"); ax[0].set_ylabel("population $N$")
    ax[1].set_title(r"Occupancy $\phi = N/K$"); ax[1].set_ylabel(r"$\phi$")
    ax[1].axhline(1.0, color="0.7", lw=0.8)
    ax[2].set_title("Total population (deaths = the dip)"); ax[2].set_ylabel("total $N$")
    for a in ax:
        a.axvline(ts, color="k", ls=":", lw=1); a.set_xlabel("time")
    ax[0].legend(fontsize=8)
    fig.suptitle("Network response to a shock at New Orleans")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "network_timeseries.png"), dpi=130)
    print("saved network_timeseries.png")


def plot_network_snapshots(p):
    """Node size = population, color = occupancy, at three times."""
    t, Y = simulate(p)
    N, K = split(Y)
    phi = N / K

    G = nx.Graph()
    for name in NAMES:
        G.add_node(name, pos=CITIES[name]["pos"])
    for i in range(N_CITIES):
        for j in range(i + 1, N_CITIES):
            if p["W"][i, j] > 0:
                G.add_edge(NAMES[i], NAMES[j], w=p["W"][i, j])
    pos = nx.get_node_attributes(G, "pos")
    wmax = max(d["w"] for *_, d in G.edges(data=True))

    # three snapshots: just before shock, peak overshoot, final
    pre = np.searchsorted(t, p["t_s"]) - 1
    peak = pre + int(np.argmax(phi[NAMES.index(p["shock_city"]), pre:]))
    idxs = [pre, peak, len(t) - 1]
    titles = ["pre-shock", "peak overshoot", "final"]

    fig, axes = plt.subplots(1, 3, figsize=(16, 5.2))
    for ax, k, title in zip(axes, idxs, titles):
        sizes = 30 + 60 * N[:, k]
        node_phi = phi[:, k]
        for (a, b, d) in G.edges(data=True):
            xa, ya = pos[a]; xb, yb = pos[b]
            ax.plot([xa, xb], [ya, yb], "-", color="0.8",
                    lw=0.5 + 2.5 * d["w"] / wmax, zorder=1)
        sc = ax.scatter([pos[c][0] for c in NAMES], [pos[c][1] for c in NAMES],
                        s=sizes, c=node_phi, cmap="coolwarm", vmin=0.7, vmax=1.6,
                        edgecolors="k", zorder=2)
        for c in NAMES:
            ax.annotate(c, pos[c], fontsize=7, ha="center", va="bottom")
        ax.set_title(f"{title}  (t = {t[k]:.0f})")
        ax.set_xticks([]); ax.set_yticks([])
    fig.colorbar(sc, ax=axes, label=r"occupancy $\phi = N/K$",
                 fraction=0.025, pad=0.02)
    fig.suptitle("Shock propagation across the network (node size = population)")
    fig.savefig(os.path.join(FIG_DIR, "network_snapshots.png"), dpi=130)
    print("saved network_snapshots.png")


def deaths_by_city(p, n=2000):
    """Crowding deaths per city: integral of the negative logistic excursion
    (city over capacity) after the shock. Same accounting as the 2-city model."""
    t, Y = simulate(p, n=n)
    N, K = split(Y)
    post = t >= p["t_s"]
    G = p["r"][:, None] * N * (1 - N / K)
    return -np.trapezoid(np.clip(G[:, post], None, 0), t[post], axis=1)


def shock_distances():
    """Graph distance (gravity-edge length) from the shocked city to each city."""
    base = default_params()
    si = NAMES.index(base["shock_city"])
    pos = np.array([CITIES[c]["pos"] for c in NAMES])
    return np.linalg.norm(pos - pos[si], axis=1)


def transit_mortality_experiment():
    """Line topology  New Orleans -> Baton Rouge -> Houston: sweep the migration
    coupling along the only escape route and watch where people die.

    Non-obvious result: the network TOTAL falls monotonically (faster evacuation
    helps), but the bystander relay (Baton Rouge) peaks at INTERMEDIATE coupling,
    and mortality migrates downstream onto the sink (Houston) as the route
    strengthens. Connectivity relocates death rather than only removing it.
    """
    iN, iB, iH = (NAMES.index(c) for c in ("New Orleans", "Baton Rouge", "Houston"))

    def line_params(scale):
        p = default_params()
        W = np.zeros((N_CITIES, N_CITIES))
        W[iN, iB] = W[iB, iN] = scale     # New Orleans <-> Baton Rouge (only exit)
        W[iB, iH] = W[iH, iB] = scale     # Baton Rouge <-> Houston (the big sink)
        p["W"] = W
        u = np.zeros(N_CITIES); u[iH] = 4.0   # only Houston builds
        p["u"] = u
        return p

    scales = np.geomspace(0.02, 5.0, 40)
    D = np.array([deaths_by_city(line_params(s)) for s in scales])

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(scales, D.sum(1), "k--", lw=2, label="network total")
    ax.plot(scales, D[:, iN], color="C0", label="New Orleans (shocked source)")
    ax.plot(scales, D[:, iB], color="C3", lw=2.5, label="Baton Rouge (relay bystander)")
    ax.plot(scales, D[:, iH], color="C2", label="Houston (sink hub)")
    ax.set_xscale("log")
    ax.set_xlabel("migration coupling along escape route")
    ax.set_ylabel("crowding deaths")
    ax.set_title("Connectivity relocates death: relay peaks at intermediate coupling")
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "network_transit_mortality.png"), dpi=130)
    print("saved network_transit_mortality.png")


def _gini(x):
    """Inequality of the final population distribution (0 = equal)."""
    x = np.sort(np.asarray(x, float)); n = len(x)
    return (2 * np.arange(1, n + 1) - n - 1).dot(x) / (n * x.sum())


def build_allocation_experiment(U_total=18.0, expand=1.6):
    """Idea 1: does building capacity in proportion to a city's ORIGINAL size
    (big metros rebuild more easily) change the outcome vs. spreading the same
    total build effort uniformly?

    Both schemes get the SAME total build rate U_total (shared among all cities
    except the shocked one); only the allocation differs. Ceilings scale with
    baseline size in both. We compare network deaths and where people end up.
    """
    base = default_params()
    si = NAMES.index(base["shock_city"])
    others = [i for i in range(N_CITIES) if i != si]
    K0 = base["K0"]

    def make(scheme):
        p = default_params()
        p["K_max"] = expand * K0
        u = np.zeros(N_CITIES)
        if scheme == "uniform":
            u[others] = U_total / len(others)
        else:  # proportional to original size
            w = K0[others] / K0[others].sum()
            u[others] = U_total * w
        p["u"] = u
        return p

    schemes = {"uniform": make("uniform"), "size-proportional": make("size")}
    results = {name: (deaths_by_city(p), simulate(p)) for name, p in schemes.items()}

    fig, ax = plt.subplots(1, 2, figsize=(13, 5))
    width = 0.38
    xs = np.arange(N_CITIES)
    for k, (name, p) in enumerate(schemes.items()):
        d, (t, Y) = results[name]
        N, _ = split(Y)
        ax[0].bar(xs + (k - 0.5) * width, N[:, -1], width, label=name)
    ax[0].set_xticks(xs); ax[0].set_xticklabels(NAMES, rotation=30, ha="right", fontsize=8)
    ax[0].set_ylabel("final population $N$")
    ax[0].set_title("Where people end up")
    ax[0].legend()

    names = list(schemes)
    tot_deaths = [results[n][0].sum() for n in names]
    ginis = [_gini(split(results[n][1][1])[0][:, -1]) for n in names]
    ax[1].bar(names, tot_deaths, color=["C0", "C1"])
    ax[1].set_ylabel("total network crowding deaths")
    ax[1].set_title("Efficiency vs equity")
    for i, (dth, g) in enumerate(zip(tot_deaths, ginis)):
        ax[1].annotate(f"deaths={dth:.2f}\nGini={g:.3f}", (i, dth),
                       ha="center", va="bottom", fontsize=9)
    ax[1].margins(y=0.2)

    fig.suptitle(f"Build capacity uniformly vs. proportional to size "
                 f"(same total effort U={U_total:g})")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "network_build_allocation.png"), dpi=130)
    print("saved network_build_allocation.png")
    for n, dth, g in zip(names, tot_deaths, ginis):
        print(f"  {n:18s} deaths={dth:6.3f}  final-pop Gini={g:.3f}")


def optimal_allocation_experiment(U_total=18.0, expand=1.6):
    """Option 1 refinement: distribute a fixed total build effort across the
    non-shocked cities to MINIMIZE total network deaths, and compare against the
    uniform and size-proportional heuristics. Tests whether the optimal effort
    tracks distance-from-shock (build near the disaster) rather than city size.
    """
    from scipy.optimize import minimize

    base = default_params()
    si = NAMES.index(base["shock_city"])
    others = np.array([i for i in range(N_CITIES) if i != si])
    K0 = base["K0"]
    dist = shock_distances()

    def params_from_alloc(u_others):
        p = default_params()
        p["K_max"] = expand * K0
        u = np.zeros(N_CITIES); u[others] = u_others
        p["u"] = u
        return p

    def total_deaths(u_others):
        return deaths_by_city(params_from_alloc(np.clip(u_others, 0, None)), n=700).sum()

    # heuristic allocations for comparison
    alloc = {}
    alloc["uniform"] = np.full(len(others), U_total / len(others))
    alloc["size-proportional"] = U_total * K0[others] / K0[others].sum()

    # optimize on the simplex sum(u)=U_total, u>=0
    cons = {"type": "eq", "fun": lambda x: x.sum() - U_total}
    bnds = [(0, U_total)] * len(others)
    res = minimize(total_deaths, alloc["uniform"], method="SLSQP",
                   bounds=bnds, constraints=cons,
                   options={"ftol": 1e-6, "maxiter": 120})
    alloc["optimal"] = np.clip(res.x, 0, None)

    deaths = {k: deaths_by_city(params_from_alloc(v)).sum() for k, v in alloc.items()}

    # ---- figure ----
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
    width = 0.26
    xs = np.arange(len(others))
    for k, name in enumerate(alloc):
        ax[0].bar(xs + (k - 1) * width, alloc[name], width, label=name)
    ax[0].set_xticks(xs)
    ax[0].set_xticklabels([NAMES[i] for i in others], rotation=30, ha="right", fontsize=8)
    ax[0].set_ylabel("build effort $u_i$"); ax[0].set_title("Allocation by city")
    ax[0].legend()

    ax[1].bar(list(deaths), list(deaths.values()), color=["C0", "C1", "C2"])
    ax[1].set_ylabel("total network crowding deaths"); ax[1].set_title("Deaths by scheme")
    for i, v in enumerate(deaths.values()):
        ax[1].annotate(f"{v:.2f}", (i, v), ha="center", va="bottom", fontsize=9)
    ax[1].margins(y=0.2)

    # what predicts the optimal effort: distance-from-shock vs size?
    ax[2].scatter(dist[others], alloc["optimal"], c="C2", s=80)
    for i, idx in enumerate(others):
        ax[2].annotate(NAMES[idx], (dist[idx], alloc["optimal"][i]), fontsize=7,
                       ha="left", va="bottom")
    ax[2].set_xlabel("distance from shocked city")
    ax[2].set_ylabel("optimal build effort $u_i^\\star$")
    ax[2].set_title("Optimal effort vs distance (not size)")

    fig.suptitle(f"Optimal build allocation after a shock at {base['shock_city']} "
                 f"(total effort U={U_total:g})")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "network_optimal_allocation.png"), dpi=130)
    print("saved network_optimal_allocation.png")
    for name in alloc:
        a = {NAMES[others[j]]: round(alloc[name][j], 2) for j in range(len(others))}
        print(f"  {name:18s} deaths={deaths[name]:6.3f}  {a}")


def report(p):
    t, Y = simulate(p)
    N, K = split(Y)
    total = N.sum(axis=0)
    pre = total[t < p["t_s"]][-1]
    print(f"pre-shock total = {pre:.2f}   final total = {total[-1]:.2f}   "
          f"min total = {total.min():.2f}")
    print("final populations:")
    for i, name in enumerate(NAMES):
        print(f"  {name:13s} N0={p['N0'][i]:6.2f}  N_final={N[i,-1]:6.2f}  "
              f"phi_final={N[i,-1]/K[i,-1]:.3f}")


def main():
    p = default_params()
    plot_timeseries(p)
    plot_network_snapshots(p)
    transit_mortality_experiment()
    build_allocation_experiment()
    optimal_allocation_experiment()
    report(p)


if __name__ == "__main__":
    main()
