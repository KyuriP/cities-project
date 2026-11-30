"""
Fit the gravity exponents to the observed Hurricane Katrina diaspora.

The model allocates evacuees among host cities through the outbound weights
W[NO, j] ~ K_NO^a1 * K_j^a2 / d^gamma.  The origin term K_NO^a1 is common to
every outbound edge, so it cancels from the RELATIVE shares: a single-origin
event identifies (a2, gamma) only.  a1 is held fixed here and is identifiable
only from shocks at several different origins.

Predicted share of host j = long-run population gain of j, as a fraction of the
total gain across all modelled hosts.  This is the quantity comparable to "share
of the diaspora that ended up in city j".
"""

import os
import numpy as np
import matplotlib.pyplot as plt
import us_structures as U

FIG_DIR = U.FIG_DIR
GULF = U.NETWORKS["Gulf / Southeast\n(dispersed, multi-hub)"]

R_DEFAULT      = 0.0003
EXPAND_DEFAULT = 1.3
A1_FIXED       = 1.0      # not identifiable from a single-origin shock


# ----------------------------------------------------------------------
# OBSERVED TARGET
# ----------------------------------------------------------------------
# Source: Elizabeth Fussell's census-linked tracking of New Orleans residents
# displaced by Katrina, as reported Aug 2025.  Shares are of residents who had
# NOT returned to the New Orleans metro as of 2006.  Baton Rouge is independently
# corroborated at ~22% one year after the storm.
#
# These REPLACE the CSSS slide-15 figures, which mixed reference years: the
# slide's "Houston 38%" is Fussell's 2019 share, set alongside Atlanta and Dallas
# values from 2006.  On a consistent 2006 basis Houston is 11.7%, not 38%, and
# Baton Rouge -- not Houston -- is the largest single destination.
#
# Memphis is deliberately None: no sourced 2006 share was found.  It remains a
# node in the network but is excluded from the fit rather than invented.
OBSERVED_SHARES = {
    "Baton Rouge": 0.217,  # Fussell, 2006; corroborated ~22% at 1 year
    "Atlanta":     0.146,  # Fussell, 2006 (fell to 7.7% by 2019)
    "Houston":     0.117,  # Fussell, 2006 (rose to ~38% by 2019)
    "Dallas":      0.058,  # Fussell, 2006 (rose to ~12% by 2019)
    "Memphis":     None,   # no sourced share -- excluded from the fit
}

# Hosts actually scored by the fit.
FITTED_HOSTS = [c for c, v in OBSERVED_SHARES.items() if v is not None]

# Diagnostic only (not fitted): share of New Orleans residents who had not
# returned to the metro as of 2006 (Fussell).  The model's New Orleans node is
# metro-scale, so this is the right comparison; the 0.53 used previously was
# city-proper population decline, a different quantity.
OBSERVED_NO_LOSS = 0.33


def gravity_W_asym(pos, K, a1=1.0, a2=1.0, gamma=1.5, m0=0.8):
    """Gravity weights with separate emission (a1) and attraction (a2)
    exponents.  W[i, j] is the rate coefficient for flow FROM i TO j, so it is
    asymmetric whenever a1 != a2.  Normalised so the strongest edge equals m0."""
    n = len(K)
    raw = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i != j:
                d = np.linalg.norm(pos[i] - pos[j])
                raw[i, j] = K[i] ** a1 * K[j] ** a2 / d ** gamma
    return m0 * raw / raw.max()


YEARS_PER_UNIT = 11.0 / 365.0

# Horizons at which the diaspora can be measured (model units after the shock).
HORIZONS = {
    "3 months": 0.25 / YEARS_PER_UNIT,
    "1 year":   1.00 / YEARS_PER_UNIT,
    "3 years":  3.00 / YEARS_PER_UNIT,
    "long run": None,          # integrate to T (equilibrium)
}


def gravity_W_rownorm(pos, K, a2=1.0, gamma=1.5, m0=0.8):
    """Production-constrained gravity weights: each origin's total outbound
    weight equals m0, so the exponents allocate flow among destinations without
    changing how much flow leaves.  The origin term K_i^a1 is a common factor
    within a row and cancels under this normalisation, so only a2 and gamma
    enter."""
    n = len(K)
    raw = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i != j:
                d = np.linalg.norm(pos[i] - pos[j])
                raw[i, j] = K[j] ** a2 / d ** gamma
    rs = raw.sum(axis=1, keepdims=True)
    return m0 * raw / np.where(rs > 0, rs, 1.0)


def predict_shares(a2, gamma, a1=A1_FIXED, m0=0.8, delta=0.45, u0=4.0,
                   horizon=None, norm="max", T=250, nt=4000):
    """Host population gains as shares of the total, measured `horizon` model
    units after the shock (None = long-run equilibrium).

    The long-run shares are capacity-proportional and independent of the gravity
    exponents; only a finite horizon retains any geometry.
    """
    names, pos, K, si = U.arrays(GULF)
    n = len(K)
    hosts = [i for i in range(n) if i != si]

    if norm == "row":
        W = gravity_W_rownorm(pos, K, a2=a2, gamma=gamma, m0=m0)
    else:
        W = gravity_W_asym(pos, K, a1=a1, a2=a2, gamma=gamma, m0=m0)
    u = np.zeros(n); u[hosts] = u0
    K_max = K.copy(); K_max[hosts] = EXPAND_DEFAULT * K[hosts]
    p = dict(r=np.full(n, R_DEFAULT), W=W, K0=K.copy(), K_max=K_max, u=u,
             shock_idx=si, delta=delta, t_s=20.0, tau=0.0, N0=K.copy())

    t, Y = U.simulate(p, T=T, nt=nt)
    N = Y[:n]
    k = -1 if horizon is None else int(np.searchsorted(t, p["t_s"] + horizon))
    k = min(k, N.shape[1] - 1)

    gains = np.array([max(N[i, k] - N[i, 0], 0.0) for i in hosts])
    total = gains.sum()
    shares = gains / total if total > 0 else np.full(len(hosts), np.nan)

    no_loss = (N[si, 0] - N[si, k]) / N[si, 0]
    return {names[i]: s for i, s in zip(hosts, shares)}, float(no_loss)


def target_vector(names_hosts):
    """Observed shares, renormalised over the modelled hosts."""
    v = np.array([OBSERVED_SHARES[c] for c in names_hosts])
    return v / v.sum()


def sse(a2, gamma, horizon=None, norm="max", m0=0.8):
    """Sum of squared share errors over the hosts with sourced shares.

    Both observed and predicted vectors are renormalised over FITTED_HOSTS, so
    Memphis (no sourced share) affects the dynamics but not the score.
    """
    pred, _ = predict_shares(a2, gamma, horizon=horizon, norm=norm, m0=m0)
    p = np.array([pred[c] for c in FITTED_HOSTS])
    if not np.all(np.isfinite(p)) or p.sum() <= 0:
        return np.inf
    p = p / p.sum()
    o = target_vector(FITTED_HOSTS)
    return float(np.sum((p - o) ** 2))


def fit_horizon(horizon, a2s, gammas, norm="max", m0=0.8):
    """Grid-scan (a2, gamma) at one measurement horizon."""
    Z = np.full((len(gammas), len(a2s)), np.nan)
    for gi, g in enumerate(gammas):
        for ai, a in enumerate(a2s):
            Z[gi, ai] = sse(a, g, horizon=horizon, norm=norm, m0=m0)
    gi, ai = np.unravel_index(np.nanargmin(Z), Z.shape)
    return Z, a2s[ai], gammas[gi], float(Z[gi, ai])


def fit_transient(a2s=None, gammas=None):
    """Fit the exponents at each horizon; figure of the best surface + shares."""
    if a2s is None:
        a2s = np.linspace(0.0, 3.0, 16)
    if gammas is None:
        gammas = np.linspace(0.5, 4.0, 15)

    names, pos, K, si = U.arrays(GULF)
    hosts = list(FITTED_HOSTS)
    obs = target_vector(hosts)

    results = {}
    for lab, h in HORIZONS.items():
        Z, a2h, gh, best = fit_horizon(h, a2s, gammas)
        results[lab] = (Z, a2h, gh, best)
        edge = (a2h in (a2s[0], a2s[-1])) or (gh in (gammas[0], gammas[-1]))
        print(f"  {lab:9s}  beta={a2h:4.1f}  gamma={gh:4.2f}  SSE={best:.5f}"
              f"{'   [grid edge]' if edge else ''}")

    best_lab = min((l for l in results if l != "long run"),
                   key=lambda l: results[l][3])
    Z, a2h, gh, best = results[best_lab]
    print(f"\nbest horizon: {best_lab}   beta={a2h:.2f}  gamma={gh:.2f}  SSE={best:.5f}")

    pred, no_loss = predict_shares(a2h, gh, horizon=HORIZONS[best_lab])
    print(f"\n{'city':14s}{'model':>8s}{'observed':>10s}")
    for c, o in zip(hosts, obs):
        print(f"  {c:12s}{pred[c]:8.3f}{o:10.3f}")
    print(f"  NO population loss: model {no_loss:.3f}  observed {OBSERVED_NO_LOSS:.3f}")

    # ---- figure ----
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    ax = axes[0]
    pc = ax.pcolormesh(a2s, gammas, np.log10(Z), shading="auto", cmap="viridis_r")
    ax.scatter([a2h], [gh], marker="*", s=300, color="#c0392b",
               edgecolors="white", linewidths=1.3, zorder=4)
    ax.scatter([1.0], [1.5], marker="o", s=95, color="white",
               edgecolors="black", linewidths=1.2, zorder=4)
    ax.set_xlabel(r"attraction exponent  $\beta$", fontsize=14)
    ax.set_ylabel(r"distance decay  $\gamma$", fontsize=14)
    ax.tick_params(labelsize=12)
    cb = fig.colorbar(pc, ax=ax)
    cb.set_label(r"$\log_{10}$ SSE", fontsize=12)

    ax = axes[1]
    x = np.arange(len(hosts)); w = 0.38
    ax.bar(x - w / 2, obs, w, label="observed", color="#2471a3")
    ax.bar(x + w / 2, [pred[c] for c in hosts], w, label="model (fitted)",
           color="#e07b39")
    ax.set_xticks(x)
    ax.set_xticklabels(hosts, rotation=30, ha="right", fontsize=12)
    ax.set_ylabel("share of displaced population", fontsize=14)
    ax.tick_params(axis="y", labelsize=12)
    ax.legend(fontsize=12)

    fig.tight_layout()
    out = os.path.join(FIG_DIR, "katrina_transient_fit.png")
    fig.savefig(out, dpi=160, bbox_inches="tight")
    print("\nsaved katrina_transient_fit.png")
    return results


def scan(a2s=None, gammas=None):
    """Grid scan of the (a2, gamma) surface; returns grid and best point."""
    if a2s is None:
        a2s = np.linspace(0.0, 2.0, 21)
    if gammas is None:
        gammas = np.linspace(0.5, 3.5, 21)

    Z = np.full((len(gammas), len(a2s)), np.nan)
    for gi, g in enumerate(gammas):
        for ai, a in enumerate(a2s):
            Z[gi, ai] = sse(a, g)
        print(f"  gamma={g:.2f}  best SSE in row: {np.nanmin(Z[gi]):.5f}")

    gi, ai = np.unravel_index(np.nanargmin(Z), Z.shape)
    return a2s, gammas, Z, (a2s[ai], gammas[gi])


def report():
    """Run the scan, print the fit, and save the surface + share comparison."""
    names, pos, K, si = U.arrays(GULF)
    hosts = list(FITTED_HOSTS)

    print("--- baseline (a2=1, gamma=1.5) ---")
    base_pred, base_loss = predict_shares(1.0, 1.5)
    obs = target_vector(hosts)
    for c, o in zip(hosts, obs):
        print(f"  {c:12s}  model {base_pred[c]:6.3f}   observed {o:6.3f}")
    print(f"  NO population loss: model {base_loss:.3f}  observed {OBSERVED_NO_LOSS:.3f}")
    print(f"  SSE = {sse(1.0, 1.5):.5f}")

    print("\n--- grid scan ---")
    a2s, gammas, Z, (a2_hat, g_hat) = scan()
    print(f"\nbest grid point:  a2 = {a2_hat:.2f}   gamma = {g_hat:.2f}"
          f"   SSE = {Z.min():.5f}")

    print("\n--- fitted ---")
    fit_pred, fit_loss = predict_shares(a2_hat, g_hat)
    for c, o in zip(hosts, obs):
        print(f"  {c:12s}  model {fit_pred[c]:6.3f}   observed {o:6.3f}")
    print(f"  NO population loss: model {fit_loss:.3f}  observed {OBSERVED_NO_LOSS:.3f}")

    # ---- figure: SSE surface + observed vs fitted shares ----
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    ax = axes[0]
    pc = ax.pcolormesh(a2s, gammas, np.log10(Z), shading="auto", cmap="viridis_r")
    ax.scatter([a2_hat], [g_hat], marker="*", s=260, color="#c0392b",
               edgecolors="white", linewidths=1.2, zorder=4)
    ax.scatter([1.0], [1.5], marker="o", s=90, color="white",
               edgecolors="black", linewidths=1.2, zorder=4)
    ax.set_xlabel(r"attraction exponent  $a_2$", fontsize=14)
    ax.set_ylabel(r"distance decay  $\gamma$", fontsize=14)
    ax.tick_params(labelsize=12)
    cb = fig.colorbar(pc, ax=ax)
    cb.set_label(r"$\log_{10}$ SSE", fontsize=12)

    ax = axes[1]
    x = np.arange(len(hosts)); w = 0.38
    ax.bar(x - w / 2, obs, w, label="observed", color="#2471a3")
    ax.bar(x + w / 2, [fit_pred[c] for c in hosts], w, label="model (fitted)",
           color="#e07b39")
    ax.set_xticks(x)
    ax.set_xticklabels(hosts, rotation=30, ha="right", fontsize=12)
    ax.set_ylabel("share of diaspora", fontsize=14)
    ax.tick_params(axis="y", labelsize=12)
    ax.legend(fontsize=12)

    fig.tight_layout()
    out = os.path.join(FIG_DIR, "katrina_gravity_fit.png")
    fig.savefig(out, dpi=160, bbox_inches="tight")
    print("\nsaved katrina_gravity_fit.png")

    return a2_hat, g_hat


def fit_figure(horizon_label="1 year", norm="max"):
    """SSE surface with the empirical range marked, plus share comparison."""
    import matplotlib.patches as mpatches

    a2s = np.linspace(0.0, 3.0, 16)
    gs  = np.linspace(0.5, 8.0, 16)
    h   = HORIZONS[horizon_label]

    names, pos, K, si = U.arrays(GULF)
    hosts = list(FITTED_HOSTS)
    obs = target_vector(hosts)

    def _renorm(pred):
        v = np.array([pred[c] for c in hosts])
        return v / v.sum() if v.sum() > 0 else v

    Z, b_hat, g_hat, best = fit_horizon(h, a2s, gs, norm=norm)
    print(f"fitted:  beta={b_hat:.2f}  gamma={g_hat:.2f}  SSE={best:.5f}")

    fit_pred, fit_loss = predict_shares(b_hat, g_hat, horizon=h, norm=norm)
    lit_pred, lit_loss = predict_shares(1.0, 2.0, horizon=h, norm=norm)
    print(f"literature-central (beta=1, gamma=2):  SSE={sse(1.0, 2.0, h, norm):.5f}")

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    ax = axes[0]
    pc = ax.pcolormesh(a2s, gs, np.log10(Z), shading="auto", cmap="viridis_r")
    ax.add_patch(mpatches.Rectangle((0.7, 1.5), 0.5, 1.5, fill=False,
                                    edgecolor="white", linewidth=2.2,
                                    label="empirical range (literature)"))
    ax.scatter([b_hat], [g_hat], marker="*", s=320, color="#c0392b",
               edgecolors="white", linewidths=1.3, zorder=4, label="fitted optimum")
    ax.set_xlabel(r"attraction exponent  $\beta$", fontsize=14)
    ax.set_ylabel(r"distance decay  $\gamma$", fontsize=14)
    ax.tick_params(labelsize=12)
    ax.legend(fontsize=11, loc="lower right")
    cb = fig.colorbar(pc, ax=ax)
    cb.set_label(r"$\log_{10}$ SSE", fontsize=12)

    ax = axes[1]
    x = np.arange(len(hosts)); w = 0.27
    ax.bar(x - w, obs, w, label="observed", color="#2471a3")
    ax.bar(x, _renorm(fit_pred), w,
           label=rf"fitted  $\beta$={b_hat:.1f}, $\gamma$={g_hat:.1f}", color="#e07b39")
    ax.bar(x + w, _renorm(lit_pred), w,
           label=r"literature  $\beta$=1, $\gamma$=2", color="#9aa6b2")
    ax.set_xticks(x)
    ax.set_xticklabels(hosts, rotation=30, ha="right", fontsize=12)
    ax.set_ylabel("share of displaced population", fontsize=14)
    ax.tick_params(axis="y", labelsize=12)
    ax.legend(fontsize=11)

    fig.tight_layout()
    out = os.path.join(FIG_DIR, "katrina_transient_fit.png")
    fig.savefig(out, dpi=160, bbox_inches="tight")
    print("saved katrina_transient_fit.png")

    print(f"\n{'city':14s}{'obs':>7s}{'fitted':>9s}{'lit':>8s}")
    for c, o, f_, l_ in zip(hosts, obs, _renorm(fit_pred), _renorm(lit_pred)):
        print(f"  {c:12s}{o:7.3f}{f_:9.3f}{l_:8.3f}")
    print(f"  NO loss:    {OBSERVED_NO_LOSS:7.3f}{fit_loss:9.3f}{lit_loss:8.3f}")


if __name__ == "__main__":
    report()
