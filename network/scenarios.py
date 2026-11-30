"""
Preliminary comparison of disaster scenarios across the US network structures.

Same shock (same severity delta), different network structure -> how do
displacement, crowding deaths, and the population dip compare? Plus a rebuild-
delay (tau) sweep and a distance-decay (gamma) sweep. Uses uniform host build
effort (no optimization) so everything is fast and comparable.

Reuses the engine and the network definitions from us_structures.py.
"""

import os
import numpy as np
import matplotlib.pyplot as plt
import us_structures as U

FIG_DIR = U.FIG_DIR


def response(net, gamma=1.5, tau=0.0, delta=0.45, u0=4.0, build=True, r=0.0007):
    """Displacement, crowding deaths, and population dip for one scenario."""
    names, pos, K, si = U.arrays(net)
    hosts = [i for i in range(len(K)) if i != si]
    u = np.zeros(len(K))
    if build:
        u[hosts] = u0
    p = U.make_params(net, u, gamma=gamma, delta=delta, r=r)
    p["tau"] = tau
    t, Y = U.simulate(p)
    n = len(K)
    N, Kt = Y[:n], Y[n:]
    post = np.where(t >= p["t_s"])[0]

    G = p["r"][:, None] * N * (1 - N / Kt)
    deaths = float(-np.trapezoid(np.clip(G[:, post], None, 0), t[post], axis=1).sum())

    total = N.sum(axis=0)
    T0 = total[t < p["t_s"]][-1]
    dip = float(T0 - total[post].min())

    # displacement = cumulative net outflow from the shocked city
    rate = []
    for k in post:
        phi = N[:, k] / Kt[:, k]
        D = phi[:, None] - phi[None, :]
        out = p["W"] * N[:, k][:, None] * np.maximum(D, 0.0)
        rate.append(out[si, :].sum() - out[:, si].sum())
    displaced = float(np.trapezoid(rate, t[post]))

    lost = delta * K[si]                       # people the shock displaces
    return dict(deaths=deaths, displaced=displaced, dip=dip, lost=lost)


def scenario_comparison(delta=0.45):
    """Same-severity shock across structures, normalized per displaced person."""
    labels = [n.splitlines()[0] for n in U.NETWORKS]
    disasters = [net["disaster"] for net in U.NETWORKS.values()]
    R = [response(net, delta=delta) for net in U.NETWORKS.values()]

    deaths = np.array([r["deaths"] / r["lost"] for r in R])
    disp = np.array([r["displaced"] / r["lost"] for r in R])
    dip = np.array([r["dip"] / r["lost"] for r in R])

    fig, ax = plt.subplots(1, 2, figsize=(15, 5.6))
    x = np.arange(len(labels)); w = 0.27
    ax[0].bar(x - w, deaths, w, label="crowding deaths", color="C3")
    ax[0].bar(x, dip, w, label="population dip", color="0.4")
    ax[0].bar(x + w, disp, w, label="displaced", color="C0")
    ax[0].set_xticks(x); ax[0].set_xticklabels(labels, fontsize=7)
    ax[0].set_ylabel("per person displaced by the shock")
    ax[0].set_title(f"Response by structure, same severity (delta={delta})")
    ax[0].legend()

    # death share of the displaced burden
    share = deaths / (deaths + disp)
    ax[1].bar(x, 100 * share, color="C3")
    ax[1].set_xticks(x); ax[1].set_xticklabels(labels, fontsize=7)
    ax[1].set_ylabel("deaths as % of (deaths + displaced)")
    ax[1].set_title("Fraction of the shock that becomes death")
    for i, d in enumerate(disasters):
        ax[1].annotate(d, (i, 100 * share[i]), ha="center", va="bottom", fontsize=6)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "scenario_comparison.png"), dpi=130)
    print("saved scenario_comparison.png")
    for lab, r in zip(labels, R):
        print(f"  {lab:22s} deaths={r['deaths']:6.2f} displaced={r['displaced']:6.2f} "
              f"dip={r['dip']:6.2f}  (lost={r['lost']:.1f})")


def delay_sweep(taus=np.linspace(0, 15, 13), delta=0.45):
    fig, ax = plt.subplots(1, 2, figsize=(14, 5.2))
    for name, net in U.NETWORKS.items():
        lab = name.splitlines()[0]
        d = np.array([response(net, tau=t, delta=delta)["deaths"] for t in taus])
        dp = np.array([response(net, tau=t, delta=delta)["dip"] for t in taus])
        ax[0].plot(taus, d / d[0], "o-", label=lab, ms=4)
        ax[1].plot(taus, dp / dp[0], "o-", label=lab, ms=4)
    ax[0].set_title("Crowding deaths vs rebuild delay")
    ax[0].set_ylabel("deaths (relative to no delay)")
    ax[1].set_title("Population dip vs rebuild delay")
    ax[1].set_ylabel("dip (relative to no delay)")
    for a in ax:
        a.set_xlabel(r"rebuild delay  $\tau$"); a.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "scenario_delay_sweep.png"), dpi=130)
    print("saved scenario_delay_sweep.png")


def decay_sweep(gammas=np.linspace(1.0, 5.0, 13), delta=0.45):
    fig, ax = plt.subplots(1, 2, figsize=(14, 5.2))
    for name, net in U.NETWORKS.items():
        lab = name.splitlines()[0]
        d = np.array([response(net, gamma=g, delta=delta)["deaths"] / response(
            net, gamma=g, delta=delta)["lost"] for g in gammas])
        dp = np.array([response(net, gamma=g, delta=delta)["displaced"] / response(
            net, gamma=g, delta=delta)["lost"] for g in gammas])
        ax[0].plot(gammas, d, "o-", label=lab, ms=4)
        ax[1].plot(gammas, dp, "o-", label=lab, ms=4)
    ax[0].set_title("Crowding deaths vs distance decay")
    ax[0].set_ylabel("deaths per person displaced")
    ax[1].set_title("Displacement vs distance decay")
    ax[1].set_ylabel("displaced per person displaced")
    for a in ax:
        a.set_xlabel(r"distance-decay exponent  $\gamma$ (higher = more local)")
        a.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "scenario_decay_sweep.png"), dpi=130)
    print("saved scenario_decay_sweep.png")


def main():
    scenario_comparison()
    delay_sweep()
    decay_sweep()


if __name__ == "__main__":
    main()
