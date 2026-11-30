"""
Modular network metapopulation: Syrian displacement across borders.

Stylized (illustrative, NOT fitted) model of displacement out of Syria into
first-asylum neighbours (Turkey, Lebanon, Jordan) and onward to the EU, on a
network whose edges are gated by BORDERS. Cities are grouped into modules
("countries"). Migration weight on an edge is the ordinary gravity weight
w_ij ~ 1/d^gamma if the two cities are in the same country, and beta * w_ij if
the edge crosses a border:

        W_ij = w_ij                (internal move)
        W_ij = beta * w_ij         (cross-border move),   beta in [0, 1]

beta is BORDER PERMEABILITY: beta = 1 -> borders invisible, beta = 0 -> sealed.

The war shock drops the carrying capacity of every Syrian city at t_s. Host
countries can build capacity (camps / resettlement) with effort u; Syria cannot
(war ongoing). Migration follows the occupancy gradient phi = N/K, conserves
people per edge, and over-capacity (phi > 1) produces crowding deaths -- the
same accounting as the two-city and Gulf-network models.

Core question: as beta falls, displaced Syrians cannot discharge across the
border, pile up at phi > 1, and die rather than relocate -- is there a critical
permeability below which displacement converts into mortality?
"""

import os
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt

FIG_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")
os.makedirs(FIG_DIR, exist_ok=True)


# ----------------------------------------------------------------------
# Stylized Syria network: real lon/lat, prewar capacities ~ pop / 100k
# ----------------------------------------------------------------------
CITIES = {
    # origin (Syria)
    "Aleppo":     dict(pos=(37.16, 36.20), K=23.0, module="Syria"),
    "Damascus":   dict(pos=(36.29, 33.51), K=25.0, module="Syria"),
    "Homs":       dict(pos=(36.72, 34.73), K=15.0, module="Syria"),
    "Idlib":      dict(pos=(36.63, 35.93), K=10.0, module="Syria"),
    # first asylum
    "Gaziantep":  dict(pos=(37.38, 37.07), K=20.0, module="Turkey"),
    "Istanbul":   dict(pos=(28.98, 41.01), K=150.0, module="Turkey"),
    "Beirut":     dict(pos=(35.50, 33.89), K=22.0, module="Lebanon"),
    "Amman":      dict(pos=(35.93, 31.95), K=25.0, module="Jordan"),
    # distant destination (EU), behind a visa wall
    "Athens":     dict(pos=(23.73, 37.98), K=35.0, module="EU"),
    "Berlin":     dict(pos=(13.40, 52.52), K=40.0, module="EU"),
}
NAMES = list(CITIES)
N = len(NAMES)
MODULE = np.array([CITIES[c]["module"] for c in NAMES])
POS = np.array([CITIES[c]["pos"] for c in NAMES])
MODULES = list(dict.fromkeys(MODULE))         # preserves order

# cities that can build capacity (host countries: everyone except Syria)
HOSTS = np.array([i for i in range(N) if MODULE[i] != "Syria"])


def build_W(beta, gamma=2.0, scale=8.0):
    """Gravity weights with cross-border edges scaled by permeability beta."""
    W = np.zeros((N, N))
    for i in range(N):
        for j in range(N):
            if i != j:
                w = scale / np.linalg.norm(POS[i] - POS[j]) ** gamma
                if MODULE[i] != MODULE[j]:
                    w *= beta
                W[i, j] = w
    return W


def default_params(beta=0.2):
    K0 = np.array([CITIES[c]["K"] for c in NAMES])
    u = np.zeros(N)
    u[HOSTS] = 3.0                              # host build effort
    K_max = K0.copy()
    K_max[HOSTS] = 1.5 * K0[HOSTS]              # hosts can expand 50%
    return dict(
        r=np.full(N, 0.5),
        W=build_W(beta), beta=beta,
        K0=K0, K_max=K_max, u=u,
        shock_module="Syria", delta=0.5,        # war destroys half of Syria's K
        t_s=20.0, tau=0.0,
        N0=K0.copy(),
    )


# ----------------------------------------------------------------------
# Generic engine (n inferred from state; conserves people per edge)
# ----------------------------------------------------------------------
def rhs(t, y, p):
    n = len(y) // 2
    Np, K = y[:n], y[n:]
    phi = Np / K
    D = phi[:, None] - phi[None, :]
    out = p["W"] * Np[:, None] * np.maximum(D, 0.0)   # flow i -> j (i crowded)
    dN = p["r"] * Np * (1 - phi) + out.sum(axis=0) - out.sum(axis=1)
    building = t >= p["t_s"] + p["tau"]
    dK = p["u"] * (1 - K / p["K_max"]) if building else np.zeros(n)
    return np.concatenate([dN, dK])


def simulate(p, T=140.0, n=2400):
    y0 = np.concatenate([p["N0"], p["K0"]])
    t1 = np.linspace(0.0, p["t_s"], int(n * p["t_s"] / T) + 2)
    s1 = solve_ivp(rhs, (0.0, p["t_s"]), y0, t_eval=t1, args=(p,),
                   method="LSODA", rtol=1e-8, atol=1e-10)

    y_shock = s1.y[:, -1].copy()
    shock_idx = np.where(MODULE == p["shock_module"])[0]
    y_shock[N + shock_idx] *= (1 - p["delta"])        # drop all Syrian capacities

    t2 = np.linspace(p["t_s"], T, int(n * (T - p["t_s"]) / T) + 2)
    s2 = solve_ivp(rhs, (p["t_s"], T), y_shock, t_eval=t2, args=(p,),
                   method="LSODA", rtol=1e-8, atol=1e-10)
    return np.concatenate([s1.t, s2.t]), np.concatenate([s1.y, s2.y], axis=1)


def split(Y):
    return Y[:N], Y[N:]


def deaths_by_city(p, n=2400):
    t, Y = simulate(p, n=n)
    Np, K = split(Y)
    post = t >= p["t_s"]
    G = p["r"][:, None] * Np * (1 - Np / K)
    return -np.trapezoid(np.clip(G[:, post], None, 0), t[post], axis=1)


def by_module(vec):
    """Aggregate a per-city vector to per-module totals."""
    return {str(m): float(vec[MODULE == m].sum()) for m in MODULES}


def escaped_syria(p, n=900):
    """Cumulative number who escaped across Syria's borders (net cross-border
    outflow from the origin), integrated over the post-shock period. This is the
    displacement signal -- unlike final host population, it isn't swamped by
    hosts' own logistic growth."""
    t, Y = simulate(p, n=n)
    Np, K = split(Y)
    post = np.where(t >= p["t_s"])[0]
    syr = MODULE == "Syria"
    rate = []
    for k in post:
        phi = Np[:, k] / K[:, k]
        Dm = phi[:, None] - phi[None, :]
        out = p["W"] * Np[:, k][:, None] * np.maximum(Dm, 0.0)
        rate.append(out[np.ix_(syr, ~syr)].sum() - out[np.ix_(~syr, syr)].sum())
    return np.trapezoid(rate, t[post])


# ----------------------------------------------------------------------
# Plots
# ----------------------------------------------------------------------
def plot_module_timeseries(p):
    t, Y = simulate(p)
    Np, _ = split(Y)
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
    for m in MODULES:
        ax[0].plot(t, Np[MODULE == m].sum(axis=0), label=m, lw=2)
    ax[0].axvline(p["t_s"], color="k", ls=":", lw=1)
    ax[0].set_title(f"Population by country (beta = {p['beta']})")
    ax[0].set_xlabel("time"); ax[0].set_ylabel("population"); ax[0].legend()

    ax[1].plot(t, Np.sum(axis=0), color="0.3")
    ax[1].axvline(p["t_s"], color="k", ls=":", lw=1)
    ax[1].set_title("Total population (the dip = deaths)")
    ax[1].set_xlabel("time"); ax[1].set_ylabel("total population")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "syria_module_timeseries.png"), dpi=130)
    print("saved syria_module_timeseries.png")


def beta_sweep():
    """Critical permeability: deaths and where they fall, as beta -> 0."""
    betas = np.linspace(0.01, 1.0, 30)
    rows = [deaths_by_city(default_params(beta=b), n=900) for b in betas]
    D = np.array(rows)                       # (n_beta, n_city)
    syr = D[:, MODULE == "Syria"].sum(axis=1)
    host = D[:, MODULE != "Syria"].sum(axis=1)
    total = D.sum(axis=1)

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
    ax[0].plot(betas, total, "k-", lw=2, label="total")
    ax[0].plot(betas, syr, color="C3", label="died in Syria (trapped)")
    ax[0].plot(betas, host, color="C0", label="died in host countries")
    ax[0].set_xlabel(r"border permeability  $\beta$")
    ax[0].set_ylabel("crowding deaths")
    ax[0].set_title("Sealing the border converts displacement into death")
    ax[0].legend()

    # displacement signal: how many escaped Syria vs died trapped, across beta
    escaped = np.array([escaped_syria(default_params(beta=b)) for b in betas])
    ax[1].plot(betas, escaped, color="C0", lw=2, label="escaped across border")
    ax[1].plot(betas, syr, color="C3", lw=2, label="died trapped in Syria")
    ax[1].set_xlabel(r"border permeability  $\beta$")
    ax[1].set_ylabel("people")
    ax[1].set_title("Escape vs. die-trapped: the displacement/mortality split")
    ax[1].legend()
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "syria_beta_sweep.png"), dpi=130)
    print("saved syria_beta_sweep.png")


def report(p):
    d = deaths_by_city(p)
    print(f"beta = {p['beta']}  total deaths = {d.sum():.2f}")
    print("  deaths by country:", {k: round(v, 2) for k, v in by_module(d).items()})


def main():
    p = default_params()
    plot_module_timeseries(p)
    beta_sweep()
    report(p)


if __name__ == "__main__":
    main()
