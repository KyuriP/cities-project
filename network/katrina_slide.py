"""
Slide figures for the Katrina case study.

1. plot_timeseries()   — N and K for New Orleans + host cities filling up
2. animate_gulf()      — GIF of directed migration flows, edge width ∝ flow
3. connectivity_sweep()— deaths/displaced vs coupling strength m0, showing
                         where the calibrated model sits vs the real benchmark
"""

import os
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch
import us_structures as U

FIG_DIR = U.FIG_DIR
GULF = U.NETWORKS["Gulf / Southeast\n(dispersed, multi-hub)"]


DAYS_PER_UNIT  = 11.0
YEARS_PER_UNIT = DAYS_PER_UNIT / 365.0

R_DEFAULT      = 0.0003   # ≈ 1% per year overcrowding death rate
M0_DEFAULT     = 0.4      # calibrated: 90% of New Orleans' loss at ~10 months,
                          # against an observed 9-12 month decline
EXPAND_DEFAULT = 1.3      # host K_max = 1.3 × K₀

def _run_gulf(m0=M0_DEFAULT, gamma=1.5, delta=0.45, r=R_DEFAULT, u0=4.0,
              expand=EXPAND_DEFAULT, T=250, nt=2000):
    names, pos, K, si = U.arrays(GULF)
    hosts = [i for i in range(len(K)) if i != si]
    u = np.zeros(len(K)); u[hosts] = u0
    W = U.gravity_W(pos, K, gamma=gamma, m0=m0)
    p = U.make_params(GULF, u, gamma=gamma, delta=delta, r=r, expand=expand)
    p["W"] = W
    t, Y = U.simulate(p, T=T, nt=nt)
    n = len(K)
    return names, pos, K, si, p, t, Y[:n], Y[n:]


def plot_timeseries():
    names, pos, K, si, p, t, N, Kt = _run_gulf()
    hosts = [i for i in range(len(names)) if i != si]
    scale = 0.1                        # model units → millions of people
    tyrs = t * YEARS_PER_UNIT          # time in years
    ts_yr = p["t_s"] * YEARS_PER_UNIT

    fig, axes = plt.subplots(1, 2, figsize=(14, 5.4))
    colors_h = ["#e07b39", "#4a9fd4", "#5bbf7a", "#b566cc", "#d4a84b"]

    for ax in axes:
        ax.axvline(ts_yr, color="#c0392b", lw=1.4, ls="--", alpha=0.7)
        ax.set_xlabel("years since disaster", fontsize=14)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    # left: New Orleans N and K
    ax = axes[0]
    ax.plot(tyrs, N[si] * scale, color="#c0392b", lw=3.0,
            label=r"$N_{\rm NO}(t)$  population")
    ax.plot(tyrs, Kt[si] * scale, color="#e67e22", lw=2.5, ls="--",
            label=r"$K_{\rm NO}(t)$  capacity  (post-shock)")
    ax.fill_between(tyrs, N[si] * scale, Kt[si] * scale,
                    where=(N[si] > Kt[si]), alpha=0.20, color="#c0392b")
    ax.annotate("Katrina", xy=(ts_yr, N[si, np.searchsorted(t, p["t_s"])] * scale),
                xytext=(ts_yr + 3, N[si, 0] * scale * 0.97),
                arrowprops=dict(arrowstyle="->", color="#c0392b"), fontsize=13,
                color="#c0392b")
    ax.set_ylabel("population  (millions)", fontsize=14)
    ax.tick_params(labelsize=12)
    ax.legend(fontsize=13)

    # right: host cities — gain (ΔN) ranked by peak absorption
    ax = axes[1]
    gains = [(N[i] - N[i, 0]) * scale for i in hosts]
    order = np.argsort([g.max() for g in gains])[::-1]
    for rank, k in enumerate(order):
        i = hosts[k]
        ax.plot(tyrs, gains[k], color=colors_h[rank % len(colors_h)],
                lw=2.5, label=names[i])
    ax.axhline(0, color="0.7", lw=0.8, ls=":")
    ax.set_ylabel("population gain  (millions)", fontsize=14)
    ax.tick_params(labelsize=12)
    ax.legend(fontsize=13)

    # key stat box
    post = np.where(t >= p["t_s"])[0]
    G = p["r"][:, None] * N * (1 - N / Kt)
    deaths = float(-np.trapezoid(np.clip(G[:, post], None, 0), t[post], axis=1).sum())
    rate = []
    for k in post:
        phi = N[:, k] / Kt[:, k]
        D = phi[:, None] - phi[None, :]
        out = p["W"] * N[:, k][:, None] * np.maximum(D, 0.0)
        rate.append(out[si, :].sum() - out[:, si].sum())
    displaced = float(np.trapezoid(rate, t[post]))
    ratio = deaths / displaced

    # Figure carries no prose: the caption reports these.  (The old in-figure
    # footer hard-coded "K_max = 1.1 x K0" long after EXPAND_DEFAULT became 1.3.)
    print(f"  deaths/displaced = {ratio:.4f}   (Katrina benchmark ~ 0.0018)")
    print(f"  host K_max = {EXPAND_DEFAULT} x K0")

    fig.tight_layout()
    out = os.path.join(FIG_DIR, "katrina_timeseries.png")
    fig.savefig(out, dpi=160, bbox_inches="tight")
    print(f"saved katrina_timeseries.png  (deaths/displaced={ratio:.4f})")


def animate_gulf(frames=80, fps=14):
    """GIF of migration flows through the Gulf network, edge width ∝ flow."""
    U.animate_flows("Gulf / Southeast\n(dispersed, multi-hub)",
                    gamma=1.5, frames=frames, u0=4.0, fps=fps)


def connectivity_sweep(m0s=None):
    """Deaths/displaced vs coupling strength m0 — single strong panel."""
    if m0s is None:
        m0s = np.geomspace(0.05, 10.0, 32)

    ratios, deaths_arr, disps = [], [], []
    names, pos, K, si = U.arrays(GULF)
    hosts = [i for i in range(len(K)) if i != si]

    for m0 in m0s:
        u = np.zeros(len(K)); u[hosts] = 4.0
        W = U.gravity_W(pos, K, gamma=1.5, m0=m0)
        p = U.make_params(GULF, u, gamma=1.5, delta=0.45, r=R_DEFAULT, expand=EXPAND_DEFAULT)
        p["W"] = W
        t, Y = U.simulate(p, T=250, nt=2000)
        N, Kt = Y[:len(K)], Y[len(K):]
        post = np.where(t >= p["t_s"])[0]
        G = p["r"][:, None] * N * (1 - N / Kt)
        d = float(-np.trapezoid(np.clip(G[:, post], None, 0), t[post], axis=1).sum())
        rate = []
        for k in post:
            phi = N[:, k] / Kt[:, k]
            D = phi[:, None] - phi[None, :]
            out = W * N[:, k][:, None] * np.maximum(D, 0.0)
            rate.append(out[si, :].sum() - out[:, si].sum())
        disp = float(np.trapezoid(rate, t[post]))
        ratios.append(d / disp if disp > 0 else np.nan)
        deaths_arr.append(d * 0.1 * 1e6)   # convert to people
        disps.append(disp * 0.1 * 1e6)
        print(f"  m0={m0:.3f}  deaths/displaced={ratios[-1]:.4f}")

    ratios = np.array(ratios)
    deaths_arr = np.array(deaths_arr)
    disps = np.array(disps)

    # reference 1/m0 line scaled to pass through first point
    ref = ratios[0] * m0s[0] / m0s

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    for ax in axes:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    axes[0].plot(m0s, ratios, color="#2471a3", lw=3.0)
    axes[0].set_xlabel(r"network coupling strength  $m_0$", fontsize=14)
    axes[0].set_ylabel("deaths / displaced", fontsize=14)
    axes[0].set_title("Linear scale", fontsize=14, pad=8)
    axes[0].tick_params(labelsize=12)
    axes[0].set_ylim(0, ratios.max() * 1.08)

    axes[1].plot(m0s, ratios, color="#2471a3", lw=3.0, label="model")
    axes[1].plot(m0s, ref, color="#c0392b", lw=2.0, ls="--", label=r"$1/m_0$ reference")
    axes[1].set_xscale("log"); axes[1].set_yscale("log")
    axes[1].set_xlabel(r"network coupling strength  $m_0$", fontsize=14)
    axes[1].set_ylabel("deaths / displaced", fontsize=14)
    axes[1].set_title("Log-log scale", fontsize=14, pad=8)
    axes[1].tick_params(labelsize=12)
    axes[1].legend(fontsize=13)

    fig.suptitle("Pre-disaster connectivity is a life-saving intervention",
                 fontsize=15, y=1.01)
    fig.tight_layout()
    out = os.path.join(FIG_DIR, "katrina_connectivity_sweep.png")
    fig.savefig(out, dpi=160, bbox_inches="tight")
    print("saved katrina_connectivity_sweep.png")


def city_level_sweep(m0s=None):
    """City-level deaths and peak absorption vs m0, log x-axis line style."""
    if m0s is None:
        m0s = np.geomspace(0.05, 10.0, 32)

    names, pos, K, si = U.arrays(GULF)
    hosts = [i for i in range(len(K)) if i != si]
    n = len(K)

    deaths_by_city = np.zeros((len(m0s), n))
    peak_gain      = np.zeros((len(m0s), n))

    for mi, m0 in enumerate(m0s):
        u = np.zeros(n); u[hosts] = 4.0
        W = U.gravity_W(pos, K, gamma=1.5, m0=m0)
        p = U.make_params(GULF, u, gamma=1.5, delta=0.45, r=R_DEFAULT, expand=EXPAND_DEFAULT)
        p["W"] = W
        t, Y = U.simulate(p, T=250, nt=2000)
        N, Kt = Y[:n], Y[n:]
        post = np.where(t >= p["t_s"])[0]
        G = p["r"][:, None] * N * (1 - N / Kt)
        deaths_by_city[mi] = -np.trapezoid(np.clip(G[:, post], None, 0),
                                            t[post], axis=1)
        for i in range(n):
            peak_gain[mi, i] = (N[i, post] - N[i, 0]).max()
        print(f"  m0={m0:.3f}  NO={deaths_by_city[mi,si]:.3f}  "
              f"BR={deaths_by_city[mi,5]:.3f}  HOU={deaths_by_city[mi,1]:.3f}")

    scale = 0.1 * 1e6
    deaths_by_city *= scale
    peak_gain      *= 0.1 * 1e6
    total_deaths    = deaths_by_city.sum(axis=1)

    # descriptive role labels for the interesting cities
    roles = {
        si: (names[si] + " (shocked source)",  "#4a9fd4"),
        5:  ("Baton Rouge (relay bystander)",   "#c0392b"),
        1:  ("Houston (sink hub)",              "#5bbf7a"),
    }

    fig, axes = plt.subplots(1, 2, figsize=(15, 6))
    for ax in axes:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.set_xscale("log")
        ax.set_xlabel("migration coupling along escape route  $m_0$", fontsize=14)
        ax.tick_params(labelsize=12)

    # left: deaths by city — lines on log x
    ax = axes[0]
    ax.plot(m0s, total_deaths, color="black", lw=2.5, ls="--", label="network total")
    for i, (label, color) in roles.items():
        ax.plot(m0s, deaths_by_city[:, i], color=color, lw=2.5, label=label)
    ax.set_ylabel("crowding deaths", fontsize=14)
    ax.set_title("Connectivity relocates death: relay peaks at intermediate coupling",
                 fontsize=13, pad=8)
    ax.legend(fontsize=12, loc="upper right")

    # right: peak population gain per host city — lines on log x
    ax = axes[1]
    host_colors = ["#e07b39", "#4a9fd4", "#5bbf7a", "#c0392b", "#b566cc", "#d4a84b"]
    host_peak_order = np.argsort(peak_gain[:, hosts].max(axis=0))[::-1]
    for rank, hi in enumerate(host_peak_order):
        i = hosts[hi]
        role_label = roles.get(i, (names[i], host_colors[rank % len(host_colors)]))
        label  = role_label[0]
        color  = role_label[1]
        ax.plot(m0s, peak_gain[:, i], color=color, lw=2.5, label=label)
    ax.set_ylabel("peak population gain  (people)", fontsize=14)
    ax.set_title("Which cities absorb evacuees vs connectivity", fontsize=14, pad=8)
    ax.legend(fontsize=12)

    fig.tight_layout()
    out = os.path.join(FIG_DIR, "katrina_city_level_sweep.png")
    fig.savefig(out, dpi=160, bbox_inches="tight")
    print("saved katrina_city_level_sweep.png")


def _net_ratio(net, si, W, u, delta, r=R_DEFAULT, expand=EXPAND_DEFAULT, T=250,
               nt=2000, metric="per_resident"):
    """Severity for one network configuration.

    metric="per_resident"  -> deaths / K_struck, the fraction of the struck
        city's residents lost.  Fixed denominator, so a sweep shows how
        mortality itself responds.
    metric="per_displaced" -> deaths / displaced (the original readout).  Along
        an m0 sweep both numerator and denominator move, which confounds the
        curve; prefer per_resident for sweeps.
    """
    names, pos, K, _ = U.arrays(net)
    n = len(K)
    p = U.make_params(net, u, gamma=1.5, delta=delta, r=r, expand=expand)
    p["W"] = W
    t, Y = U.simulate(p, T=T, nt=nt)
    N, Kt = Y[:n], Y[n:]
    post = np.where(t >= p["t_s"])[0]
    G = p["r"][:, None] * N * (1 - N / Kt)
    d = float(-np.trapezoid(np.clip(G[:, post], None, 0), t[post], axis=1).sum())
    rate = []
    for k in post:
        phi = N[:, k] / Kt[:, k]
        D   = phi[:, None] - phi[None, :]
        out = W * N[:, k][:, None] * np.maximum(D, 0.0)
        rate.append(out[si, :].sum() - out[:, si].sum())
    disp = float(np.trapezoid(rate, t[post]))
    if metric == "per_resident":
        return d / K[si]
    return d / disp if disp > 0 else np.nan


def policy_sweeps():
    """Build effort and shock severity sweeps across all networks — two figures."""
    net_keys   = list(U.NETWORKS.keys())
    net_labels = [k.splitlines()[0] for k in net_keys]
    colors     = ["#2471a3", "#c0392b", "#27ae60", "#e07b39", "#8e44ad"]

    u_vals     = np.geomspace(0.01, 10.0, 60)
    delta_vals = np.linspace(0.05, 0.95, 24)

    u_ratios     = {lab: [] for lab in net_labels}
    delta_ratios = {lab: [] for lab in net_labels}

    for nk, label in zip(net_keys, net_labels):
        net = U.NETWORKS[nk]
        names, pos, K, si = U.arrays(net)
        hosts = [i for i in range(len(K)) if i != si]
        n = len(K)
        W = U.gravity_W(pos, K, gamma=1.5, m0=M0_DEFAULT)

        for u0 in u_vals:
            u = np.zeros(n); u[hosts] = u0
            u_ratios[label].append(_net_ratio(net, si, W, u, delta=0.45))

        for delta in delta_vals:
            u = np.zeros(n); u[hosts] = 4.0
            delta_ratios[label].append(_net_ratio(net, si, W, u, delta=delta))

        print(f"  done {label}")

    # ── figure 1: build effort ───────────────────────────────────────────────
    fig, ax = plt.subplots(figsize=(7, 7))
    for label, color in zip(net_labels, colors):
        ax.plot(u_vals, u_ratios[label], color=color, lw=2.5, label=label)
    ax.set_xscale("log")
    ax.set_xlabel("host city build effort  $u$", fontsize=14)
    ax.set_ylabel("deaths / displaced", fontsize=14)
    ax.set_title("Host rebuild effort reduces\nmortality burden", fontsize=14, pad=8)
    ax.legend(fontsize=12)
    ax.tick_params(labelsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "cross_network_build_effort.png"),
                dpi=160, bbox_inches="tight")
    print("saved cross_network_build_effort.png")
    plt.close(fig)

    # ── figure 2: shock severity ─────────────────────────────────────────────
    fig, ax = plt.subplots(figsize=(7, 7))
    for label, color in zip(net_labels, colors):
        ax.plot(delta_vals, delta_ratios[label], color=color, lw=2.5, label=label)
    ax.set_xlabel(r"shock severity  $\delta$", fontsize=14)
    ax.set_ylabel("deaths / displaced", fontsize=14)
    ax.set_title("Shock severity and network topology\ndetermine mortality", fontsize=14, pad=8)
    ax.legend(fontsize=12)
    ax.tick_params(labelsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "cross_network_shock_severity.png"),
                dpi=160, bbox_inches="tight")
    print("saved cross_network_shock_severity.png")
    plt.close(fig)


def capacity_ratio_plot():
    """Scatter: K_shock/sum(K_hosts) vs deaths/displaced — all city permutations."""
    net_keys   = list(U.NETWORKS.keys())
    net_labels = [k.splitlines()[0] for k in net_keys]
    net_colors = ["#2471a3", "#c0392b", "#27ae60", "#e07b39", "#8e44ad"]

    cap_ratios, ratios, pt_colors, pt_labels = [], [], [], []

    for nk, net_label, net_color in zip(net_keys, net_labels, net_colors):
        net = U.NETWORKS[nk]
        names, pos, K, _ = U.arrays(net)
        n = len(K)
        W = U.gravity_W(pos, K, gamma=1.5, m0=M0_DEFAULT)

        for si in range(n):
            hosts = [i for i in range(n) if i != si]
            cap_ratios.append(float(K[si] / K[hosts].sum()))

            u = np.zeros(n); u[hosts] = 4.0
            K_max = K.copy(); K_max[hosts] = EXPAND_DEFAULT * K[hosts]
            p = dict(r=np.full(n, R_DEFAULT), W=W, K0=K.copy(), K_max=K_max,
                     u=u, shock_idx=si, delta=0.45, t_s=20.0, tau=0.0, N0=K.copy())
            t, Y = U.simulate(p, T=250, nt=2000)
            N, Kt = Y[:n], Y[n:]
            post = np.where(t >= p["t_s"])[0]
            G = p["r"][:, None] * N * (1 - N / Kt)
            d = float(-np.trapezoid(np.clip(G[:, post], None, 0), t[post], axis=1).sum())
            rate = []
            for k in post:
                phi = N[:, k] / Kt[:, k]
                D   = phi[:, None] - phi[None, :]
                out = W * N[:, k][:, None] * np.maximum(D, 0.0)
                rate.append(out[si, :].sum() - out[:, si].sum())
            disp = float(np.trapezoid(rate, t[post]))
            ratios.append(d / disp if disp > 0 else np.nan)
            pt_colors.append(net_color)
            pt_labels.append(f"{names[si]}")
            print(f"  {net_label}/{names[si]}  cap={cap_ratios[-1]:.3f}  d/d={ratios[-1]:.5f}")

    # sort by deaths/displaced
    order = np.argsort(ratios)
    cap_ratios  = np.array(cap_ratios)[order]
    ratios      = np.array(ratios)[order]
    pt_colors   = [pt_colors[i] for i in order]
    pt_labels   = [pt_labels[i] for i in order]

    fig, ax = plt.subplots(figsize=(12, 6))
    x = np.arange(len(ratios))
    ax.bar(x, ratios, color=pt_colors, width=0.7, zorder=3)
    ax.set_xticks(x)
    ax.set_xticklabels(pt_labels, rotation=45, ha="right", fontsize=11)
    ax.set_ylabel("deaths / displaced", fontsize=14)
    ax.set_title("Cities ranked by mortality burden when shocked\n"
                 r"(driven by $K_{\rm shock}\ /\ \Sigma K_{\rm hosts}$)",
                 fontsize=14, pad=8)
    ax.tick_params(axis="y", labelsize=12)

    # legend — one patch per network
    handles = [mpatches.Patch(color=c, label=l)
               for l, c in zip(net_labels, net_colors)]
    ax.legend(handles=handles, fontsize=11, loc="upper left")

    # annotate capacity ratio on each bar
    for i, (r, cr) in enumerate(zip(ratios, cap_ratios)):
        ax.text(i, r * 1.04, f"{cr:.2f}", ha="center", va="bottom",
                fontsize=8, color="0.3")

    fig.tight_layout()
    out = os.path.join(FIG_DIR, "capacity_ratio_bar.png")
    fig.savefig(out, dpi=160, bbox_inches="tight")
    print("saved capacity_ratio_bar.png")


def absorption_capacity_plot(m0_vals=(0.1, 0.3, 0.8)):
    """3-panel scatter: A_i vs deaths/displaced at three m0 values."""
    net_keys   = list(U.NETWORKS.keys())
    net_labels = [k.splitlines()[0] for k in net_keys]
    net_colors = ["#2471a3", "#c0392b", "#27ae60", "#e07b39", "#8e44ad"]

    # precompute A_i and city labels (same for all m0)
    a_vals_all, pt_colors_all, pt_labels_all = [], [], []
    # store ratios per m0
    ratios_by_m0 = {m0: [] for m0 in m0_vals}

    for nk, net_label, net_color in zip(net_keys, net_labels, net_colors):
        net = U.NETWORKS[nk]
        names, pos, K, _ = U.arrays(net)
        n = len(K)

        # W at m0=1 gives a pure structural metric independent of coupling scale
        W_struct = U.gravity_W(pos, K, gamma=1.5, m0=1.0)

        for si in range(n):
            hosts = [i for i in range(n) if i != si]
            # outflow capacity: row sum of W from shocked city, normalized by K_i
            A = W_struct[si, hosts].sum() / K[si]
            a_vals_all.append(float(A))
            pt_colors_all.append(net_color)
            pt_labels_all.append(names[si])

            for m0 in m0_vals:
                W = U.gravity_W(pos, K, gamma=1.5, m0=m0)
                u = np.zeros(n); u[hosts] = 4.0
                K_max = K.copy(); K_max[hosts] = EXPAND_DEFAULT * K[hosts]
                p = dict(r=np.full(n, R_DEFAULT), W=W, K0=K.copy(), K_max=K_max,
                         u=u, shock_idx=si, delta=0.45, t_s=20.0, tau=0.0, N0=K.copy())
                t, Y = U.simulate(p, T=250, nt=2000)
                N, Kt = Y[:n], Y[n:]
                post = np.where(t >= p["t_s"])[0]
                G = p["r"][:, None] * N * (1 - N / Kt)
                d = float(-np.trapezoid(np.clip(G[:, post], None, 0), t[post], axis=1).sum())
                rate = []
                for k in post:
                    phi = N[:, k] / Kt[:, k]
                    D   = phi[:, None] - phi[None, :]
                    out = W * N[:, k][:, None] * np.maximum(D, 0.0)
                    rate.append(out[si, :].sum() - out[:, si].sum())
                disp = float(np.trapezoid(rate, t[post]))
                ratios_by_m0[m0].append(d / disp if disp > 0 else np.nan)

        print(f"  done {net_label}")

    a_vals = np.array(a_vals_all)
    handles = [mpatches.Patch(color=c, label=l)
               for l, c in zip(net_labels, net_colors)]

    fig, axes = plt.subplots(1, 3, figsize=(16, 6))
    for ax, m0 in zip(axes, m0_vals):
        ratios = np.array(ratios_by_m0[m0])
        for i in range(len(a_vals)):
            if np.isfinite(ratios[i]):
                ax.scatter(a_vals[i], ratios[i], color=pt_colors_all[i], s=70, zorder=4)
                ax.annotate(pt_labels_all[i], (a_vals[i], ratios[i]),
                            textcoords="offset points", xytext=(5, 3), fontsize=8)
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlabel(r"absorption capacity  $A_i$", fontsize=13)
        ax.set_ylabel("deaths / displaced", fontsize=13)
        ax.set_title(f"$m_0 = {m0}$", fontsize=14, pad=8)
        ax.tick_params(labelsize=11)

    axes[0].legend(handles=handles, fontsize=10)
    fig.suptitle(r"Outflow capacity  $A_i = K_i^{-1}\sum_{j} W_{ij}$  predicts mortality"
                 "\n— signal strongest at low connectivity",
                 fontsize=13, y=1.02)
    fig.tight_layout()
    out = os.path.join(FIG_DIR, "absorption_capacity_scatter.png")
    fig.savefig(out, dpi=160, bbox_inches="tight")
    print("saved absorption_capacity_scatter.png")


# Real US metro areas: (name, lon, lat, K) where K = population in 100k units
US_METROS = [
    ("New York",       -74.0,  40.7,  190),
    ("Los Angeles",   -118.2,  34.0,  130),
    ("Chicago",        -87.6,  41.8,   97),
    ("Dallas",         -96.8,  32.8,   75),
    ("Houston",        -95.4,  29.8,   70),
    ("Washington DC",  -77.0,  38.9,   63),
    ("Miami",          -80.2,  25.8,   62),
    ("Philadelphia",   -75.2,  40.0,   61),
    ("Atlanta",        -84.4,  33.7,   61),
    ("Phoenix",       -112.1,  33.4,   50),
    ("Boston",         -71.1,  42.4,   48),
    ("Riverside",     -117.4,  33.9,   47),
    ("Seattle",       -122.3,  47.6,   40),
    ("Minneapolis",    -93.2,  44.9,   37),
    ("San Diego",     -117.2,  32.7,   33),
    ("Tampa",          -82.4,  27.9,   32),
    ("Denver",        -104.9,  39.7,   29),
    ("St. Louis",      -90.2,  38.6,   28),
    ("Baltimore",      -76.6,  39.3,   28),
    ("Charlotte",      -80.8,  35.2,   27),
    ("Orlando",        -81.4,  28.5,   25),
    ("San Antonio",    -98.5,  29.4,   25),
    ("Portland",      -122.7,  45.5,   26),
    ("Sacramento",    -121.5,  38.5,   24),
    ("Pittsburgh",     -80.0,  40.4,   24),
    ("Las Vegas",     -115.1,  36.2,   23),
    ("Austin",         -97.7,  30.3,   23),
    ("Cincinnati",     -84.5,  39.1,   22),
    ("Kansas City",    -94.6,  39.1,   22),
    ("Columbus",       -82.9,  40.0,   21),
    ("Indianapolis",   -86.2,  39.8,   21),
    ("Cleveland",      -81.7,  41.5,   20),
    ("Nashville",      -86.8,  36.2,   20),
    ("San Jose",      -121.9,  37.3,   20),
    ("Jacksonville",   -81.7,  30.3,   16),
    ("Raleigh",        -78.6,  35.8,   14),
    ("Oklahoma City",  -97.5,  35.5,   14),
    ("New Orleans",    -90.1,  29.9,   12),
    ("Louisville",     -85.7,  38.2,   13),
    ("Memphis",        -90.0,  35.1,   13),
    ("Buffalo",        -78.9,  42.9,   12),
    ("Salt Lake City", -111.9,  40.8,   12),
    ("Birmingham",     -86.8,  33.5,   11),
    ("Tucson",        -110.9,  32.2,   10),
    ("Fresno",        -119.8,  36.7,   10),
    ("Tulsa",          -96.0,  36.2,   10),
    ("Omaha",          -96.0,  41.3,    9),
    ("Albuquerque",   -106.7,  35.1,    9),
    ("El Paso",       -106.4,  31.8,    8),
    ("Baton Rouge",    -91.2,  30.4,    8),
    ("Boise",         -116.2,  43.6,    8),
    ("Spokane",       -117.4,  47.7,    6),
]


def _exponent_vs_m0(pos, K, m0s=(0.05, 0.1, 0.2, 0.4, 1.0, 3.0, 10.0)):
    """Fitted scaling exponent on S_i as a function of coupling strength.

    The exponent is not universal.  On deaths-per-resident it is flat near
    -0.75 across m0 = 0.05-0.3, is -0.68 at the operating point m0 = 0.8, and
    weakens toward 0 as coupling saturates and movement stops being the
    bottleneck.  (It does NOT approach -1: that limit appeared only when
    severity was divided by the displaced count, which itself depends on S_i
    at weak coupling.)
    """
    n = len(K)
    Wst = U.gravity_W(pos, K, gamma=1.5, m0=1.0)
    S = np.array([Wst[i, [j for j in range(n) if j != i]].sum()
                  for i in range(n)])
    out = []
    for m0 in m0s:
        W = U.gravity_W(pos, K, gamma=1.5, m0=m0)
        r = []
        for si in range(n):
            d, _ = _deaths_and_disp(K, si, W)
            r.append(d / K[si])
        r = np.array(r)
        m = np.isfinite(r) & (r > 0)
        out.append((m0, float(np.polyfit(np.log(S[m]), np.log(r[m]), 1)[0])))
    return out


def real_city_absorption_plot():
    """Absorption capacity vs deaths/displaced for all US metro permutations."""
    names = [c[0] for c in US_METROS]
    pos   = np.array([[c[1], c[2]] for c in US_METROS])   # lon, lat
    K     = np.array([float(c[3]) for c in US_METROS])
    n     = len(K)

    W_struct = U.gravity_W(pos, K, gamma=1.5, m0=1.0)
    W_sim    = U.gravity_W(pos, K, gamma=1.5, m0=M0_DEFAULT)

    # net_color by broad region
    regions = {
        "Northeast":  ["New York","Philadelphia","Boston","Baltimore","Washington DC",
                        "Pittsburgh","Buffalo","Hartford","Richmond","Virginia Beach"],
        "Southeast":  ["Miami","Atlanta","Tampa","Orlando","Charlotte","Jacksonville",
                        "Raleigh","Nashville","New Orleans","Memphis","Birmingham",
                        "Baton Rouge","Louisville"],
        "Midwest":    ["Chicago","Minneapolis","St. Louis","Cincinnati","Kansas City",
                        "Columbus","Indianapolis","Cleveland","Detroit","Omaha","Tulsa"],
        "South/TX":   ["Dallas","Houston","San Antonio","Austin","Oklahoma City",
                        "El Paso"],
        "West":       ["Los Angeles","Phoenix","Riverside","Seattle","San Diego",
                        "Denver","Portland","Sacramento","Las Vegas","San Jose",
                        "Fresno","Salt Lake City","Tucson","Albuquerque","Boise","Spokane"],
    }
    reg_colors = {"Northeast":"#c0392b","Southeast":"#e07b39","Midwest":"#2471a3",
                  "South/TX":"#8e44ad","West":"#27ae60"}
    city_color = {}
    for reg, cities in regions.items():
        for c in cities:
            city_color[c] = reg_colors[reg]

    s_vals, ratios, pt_colors = [], [], []

    for si in range(n):
        hosts = [i for i in range(n) if i != si]
        S = W_struct[si, hosts].sum()
        s_vals.append(float(S))

        u = np.zeros(n); u[hosts] = 4.0
        K_max = K.copy(); K_max[hosts] = EXPAND_DEFAULT * K[hosts]
        p = dict(r=np.full(n, R_DEFAULT), W=W_sim, K0=K.copy(), K_max=K_max,
                 u=u, shock_idx=si, delta=0.45, t_s=20.0, tau=0.0, N0=K.copy())
        t, Y = U.simulate(p, T=250, nt=2000)
        N, Kt = Y[:n], Y[n:]
        post = np.where(t >= p["t_s"])[0]
        G = p["r"][:, None] * N * (1 - N / Kt)
        d = float(-np.trapezoid(np.clip(G[:, post], None, 0), t[post], axis=1).sum())
        ratios.append(d / K[si])
        pt_colors.append(city_color.get(names[si], "0.5"))
        print(f"  {names[si]:20s}  S={S:.4f}  d/K={ratios[-1]:.5f}")

    s_vals = np.array(s_vals)
    ratios  = np.array(ratios)

    mask = np.isfinite(ratios) & (ratios > 0) & (s_vals > 0)
    lx, ly = np.log(s_vals[mask]), np.log(ratios[mask])
    slope, intercept = np.polyfit(lx, ly, 1)
    resid = ly - (intercept + slope * lx)
    r2 = 1.0 - (resid ** 2).sum() / ((ly - ly.mean()) ** 2).sum()
    x_line = np.geomspace(s_vals[mask].min() * 0.8, s_vals[mask].max() * 1.2, 80)
    y_line = np.exp(intercept) * x_line ** slope

    # Is this just city size? Add log K and see whether it earns a coefficient.
    # S_i is used raw rather than per capita because the unconstrained fit puts
    # log K at ~0 — dividing by K_i would impose a +1 the data does not support.
    X = np.column_stack([np.ones(mask.sum()), lx, np.log(K[mask])])
    coef, *_ = np.linalg.lstsq(X, ly, rcond=None)
    pred = X @ coef
    r2_un = 1.0 - ((ly - pred) ** 2).sum() / ((ly - ly.mean()) ** 2).sum()
    print(f"  fit:            log S {slope:+.3f}                 R2={r2:.4f}")
    print(f"  unconstrained:  log S {coef[1]:+.3f}  log K {coef[2]:+.3f}  "
          f"R2={r2_un:.4f}   (log K ~ 0 => no per-capita division)")

    fig, ax = plt.subplots(figsize=(9, 8))
    handles = [mpatches.Patch(color=c, label=l)
               for l, c in reg_colors.items()]
    # Label only the informative points — the ends of the capacity range, the
    # largest residuals, and New Orleans. All 52 labels collide in the middle.
    idx = np.where(mask)[0]
    by_S = idx[np.argsort(s_vals[mask])]
    by_R = idx[np.argsort(-np.abs(resid))]
    to_label = set(by_S[:6]) | set(by_S[-6:]) | set(by_R[:4])
    to_label |= {i for i in idx if names[i] == "New Orleans"}

    # The high-capacity end is tightly clustered; alternate the label offset
    # there so neighbouring labels do not sit on top of each other.
    lab_off, lab_ha = {}, {}
    for rank, i in enumerate(by_S[-6:]):
        lab_off[i] = (6, 4) if rank % 2 == 0 else (6, -12)
    # The leftmost of that cluster would otherwise run rightwards into its
    # neighbour, so hang its label off the other side of the point.
    lab_off[by_S[-6]] = (-6, 4)
    lab_ha[by_S[-6]] = "right"

    for i in range(n):
        if mask[i]:
            ax.scatter(s_vals[i], ratios[i], color=pt_colors[i], s=60, zorder=4)
            if i in to_label:
                ax.annotate(names[i], (s_vals[i], ratios[i]),
                            textcoords="offset points",
                            xytext=lab_off.get(i, (6, 4)), fontsize=9.5,
                            ha=lab_ha.get(i, "left"))
    ax.plot(x_line, y_line, color="0.35", lw=2.0, ls="--",
            label=f"slope = {slope:.2f},  $R^2$ = {r2:.2f}")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"weighted out-degree centrality  $S_i = \sum_j W_{ij}$",
                  fontsize=13)
    ax.set_ylabel("crowding-related mortality per resident\n"
                  f"of struck city  at  $m_0={M0_DEFAULT}$",
                  fontsize=13)
    ax.legend(handles=handles + [ax.lines[0]], fontsize=10)

    # Inset: the exponent is not universal. It tends to -1 in the weak-coupling
    # (evacuation-limited) limit and relaxes toward 0 as coupling saturates, so
    # the headline slope is the value at this figure's operating point.
    ins = ax.inset_axes([0.085, 0.075, 0.33, 0.25])
    ev = _exponent_vs_m0(pos, K)
    xs = [e[0] for e in ev]; ys = [e[1] for e in ev]
    ins.plot(xs, ys, "o-", color="0.25", lw=1.5, ms=3.5)
    ins.plot([M0_DEFAULT], [slope], "o", color="#c0392b", ms=6, zorder=5)
    ins.set_xscale("log")
    ins.set_xlabel(r"$m_0$", fontsize=10, labelpad=0)
    ins.set_ylabel("slope", fontsize=10, labelpad=0)
    ins.set_yticks([-0.8, -0.6, -0.4])
    ins.tick_params(labelsize=8)
    ax.tick_params(labelsize=11)
    fig.tight_layout()
    out = os.path.join(FIG_DIR, "real_city_absorption_scatter.png")
    fig.savefig(out, dpi=160, bbox_inches="tight")
    print(f"saved real_city_absorption_scatter.png  (slope={slope:.2f})")


def combined_sweep_figure(m0s=None, u_vals=None, deltas=None):
    """Coupling-strength and build-effort sweeps as ONE side-by-side figure.

    Same content as cross_network_deaths_ratio.png + cross_network_build_effort.png,
    merged so the report can carry them as a single Figure 3 with one legend.
    """
    if m0s is None:
        m0s = np.geomspace(0.05, 10.0, 40)
    if u_vals is None:
        u_vals = np.geomspace(0.01, 10.0, 40)
    if deltas is None:
        deltas = np.linspace(0.05, 0.95, 30)

    net_keys   = list(U.NETWORKS.keys())
    net_labels = [k.splitlines()[0] for k in net_keys]
    colors     = ["#2471a3", "#c0392b", "#27ae60", "#e07b39", "#8e44ad"]

    m_ratios = {lab: [] for lab in net_labels}
    u_ratios = {lab: [] for lab in net_labels}
    d_ratios = {lab: [] for lab in net_labels}

    for nk, label in zip(net_keys, net_labels):
        net = U.NETWORKS[nk]
        names, pos, K, si = U.arrays(net)
        n = len(K)
        hosts = [i for i in range(n) if i != si]

        for m0 in m0s:
            W = U.gravity_W(pos, K, gamma=1.5, m0=m0)
            u = np.zeros(n); u[hosts] = 4.0
            m_ratios[label].append(_net_ratio(net, si, W, u, delta=0.45))

        W0 = U.gravity_W(pos, K, gamma=1.5, m0=M0_DEFAULT)
        for u0 in u_vals:
            u = np.zeros(n); u[hosts] = u0
            u_ratios[label].append(_net_ratio(net, si, W0, u, delta=0.45))

        u4 = np.zeros(n); u4[hosts] = 4.0
        for dl in deltas:
            d_ratios[label].append(_net_ratio(net, si, W0, u4, delta=dl))

        print(f"  done {label}")

    fig, axes = plt.subplots(1, 3, figsize=(17.5, 5.8))

    ax = axes[0]
    for label, color in zip(net_labels, colors):
        ax.plot(m0s, m_ratios[label], color=color, lw=2.5, label=label)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"network coupling strength  $m_0$", fontsize=14)

    ax = axes[1]
    for label, color in zip(net_labels, colors):
        ax.plot(u_vals, u_ratios[label], color=color, lw=2.5, label=label)
    ax.set_xscale("log")
    ax.set_xlabel(r"host city build effort  $u$", fontsize=14)

    ax = axes[2]
    for label, color in zip(net_labels, colors):
        ax.plot(deltas, d_ratios[label], color=color, lw=2.5, label=label)
    ax.set_xlabel(r"shock severity  $\delta$", fontsize=14)

    for ax in axes:
        ax.set_ylabel("crowding-related mortality\nper resident of struck city", fontsize=14)
        ax.tick_params(labelsize=12)
    axes[0].legend(fontsize=11.5)

    fig.tight_layout()
    out = os.path.join(FIG_DIR, "cross_network_sweeps_combined.png")
    fig.savefig(out, dpi=160, bbox_inches="tight")
    print("saved cross_network_sweeps_combined.png")


def scaling_robustness(gammas=(1.5, 2.0, 2.5, 3.0)):
    """Is the outflow-capacity exponent sensitive to the distance decay?

    gamma is the most contested parameter in the gravity term (1.5 here, up to
    ~2.7 in Lenormand et al. 2016 for US counties), so refit the scaling across
    its plausible range.  Prints a table; no figure.
    """
    pos = np.array([[c[1], c[2]] for c in US_METROS])
    K   = np.array([float(c[3]) for c in US_METROS])
    n   = len(K)

    print("  gamma   slope    R2")
    rows = []
    for g in gammas:
        W_struct = U.gravity_W(pos, K, gamma=g, m0=1.0)
        W_sim    = U.gravity_W(pos, K, gamma=g, m0=M0_DEFAULT)
        s_vals, ratios = [], []
        for si in range(n):
            hosts = [i for i in range(n) if i != si]
            s_vals.append(float(W_struct[si, hosts].sum()))
            d, _ = _deaths_and_disp(K, si, W_sim)
            ratios.append(d / K[si])
        s_vals, ratios = np.array(s_vals), np.array(ratios)
        m = np.isfinite(ratios) & (ratios > 0) & (s_vals > 0)
        lx, ly = np.log(s_vals[m]), np.log(ratios[m])
        slope, icpt = np.polyfit(lx, ly, 1)
        res = ly - (icpt + slope * lx)
        r2 = 1.0 - (res ** 2).sum() / ((ly - ly.mean()) ** 2).sum()
        rows.append((g, slope, r2))
        print(f"  {g:5.1f}  {slope:+.3f}  {r2:.4f}")
    return rows


def _deaths_and_disp(net_pos_K, si, W, u0=4.0, delta=0.45):
    """Run one shock scenario, return (deaths, displaced) in model units."""
    K = net_pos_K
    n = len(K)
    hosts = [i for i in range(n) if i != si]
    u = np.zeros(n); u[hosts] = u0
    K_max = K.copy(); K_max[hosts] = EXPAND_DEFAULT * K[hosts]
    p = dict(r=np.full(n, R_DEFAULT), W=W, K0=K.copy(), K_max=K_max,
             u=u, shock_idx=si, delta=delta, t_s=20.0, tau=0.0, N0=K.copy())
    t, Y = U.simulate(p, T=250, nt=2000)
    N, Kt = Y[:n], Y[n:]
    post = np.where(t >= p["t_s"])[0]
    G = p["r"][:, None] * N * (1 - N / Kt)
    d = float(-np.trapezoid(np.clip(G[:, post], None, 0), t[post], axis=1).sum())
    rate = []
    for k in post:
        phi = N[:, k] / Kt[:, k]
        D   = phi[:, None] - phi[None, :]
        out = W * N[:, k][:, None] * np.maximum(D, 0.0)
        rate.append(out[si, :].sum() - out[:, si].sum())
    disp = float(np.trapezoid(rate, t[post]))
    return d, disp


def collapse_test(m0s=None):
    """Rescaling the 27 stylised-shock curves by m0 * A_i.

    Measured, this is a weak effect: mean across-curve sd of log(deaths/
    displaced) is 1.234 unrescaled, 1.140 in m0*A_i, and 1.291 in m0*S_i.  Best
    over V = S_i*(sum K_hosts/K_i)^theta is theta ~ 1.75 at 0.992 -- still no
    real collapse.  Do not describe this figure as a collapse; the capacity
    floor is shown properly by `slack_transition()`, where the knee sits at
    slack = 1 and all build-effort levels fall on one curve.
    """
    if m0s is None:
        m0s = np.geomspace(0.05, 10.0, 12)

    net_keys   = list(U.NETWORKS.keys())
    net_labels = [k.splitlines()[0] for k in net_keys]
    net_colors = ["#2471a3", "#c0392b", "#27ae60", "#e07b39", "#8e44ad"]

    curves = []   # (A_i, cap_ratio, ratios array, label)
    for nk, net_label in zip(net_keys, net_labels):
        net = U.NETWORKS[nk]
        names, pos, K, _ = U.arrays(net)
        n = len(K)
        W1 = U.gravity_W(pos, K, gamma=1.5, m0=1.0)   # structural W at m0=1

        for si in range(n):
            hosts = [i for i in range(n) if i != si]
            A = W1[si, hosts].sum() / K[si]
            cap = K[si] / K[hosts].sum()
            ratios = []
            for m0 in m0s:
                d, disp = _deaths_and_disp(K, si, m0 * W1, delta=0.45)
                ratios.append(d / disp if disp > 0 else np.nan)
            curves.append((A, cap, np.array(ratios), names[si]))
        print(f"  done {net_label}")

    # color by capacity ratio K_shock / sum(K_hosts), log-scaled colormap
    import matplotlib.colors as mcolors
    caps = np.array([c[1] for c in curves])
    norm = mcolors.LogNorm(vmin=caps.min(), vmax=caps.max())
    cmap = plt.cm.viridis

    fig, axes = plt.subplots(1, 2, figsize=(14, 7), constrained_layout=True)

    # left: raw — ratio vs m0
    ax = axes[0]
    for A, cap, ratios, name in curves:
        ax.plot(m0s, ratios, color=cmap(norm(cap)), lw=1.8, alpha=0.85)
    ax.set_title("Raw: every city traces its own curve", fontsize=13, pad=8)
    ax.set_xlabel(r"coupling strength  $m_0$", fontsize=14)

    # right: rescaled — ratio vs m0 * A_i
    ax = axes[1]
    for A, cap, ratios, name in curves:
        ax.plot(m0s * A, ratios, color=cmap(norm(cap)), lw=1.8, alpha=0.85)
    ax.set_title(r"Rescaled by  $m_0 \times A_i$", fontsize=13, pad=8)
    ax.set_xlabel(r"effective evacuation capacity  $m_0\, A_i$", fontsize=14)

    for ax in axes:
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_ylabel("deaths / displaced", fontsize=14)
        ax.tick_params(labelsize=12)

    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    cbar = fig.colorbar(sm, ax=axes, fraction=0.03, pad=0.02)
    cbar.set_label(r"$K_{\rm shock}\ /\ \Sigma K_{\rm hosts}$", fontsize=13)
    cbar.ax.tick_params(labelsize=11)

    out = os.path.join(FIG_DIR, "collapse_test.png")
    fig.savefig(out, dpi=160, bbox_inches="tight")
    print("saved collapse_test.png")


def slack_transition(expands=(1.02, 1.05, 1.1, 1.2, 1.3, 1.5, 2.0),
                     m0=5.0, delta=0.45):
    """Mortality floor vs host slack per displaced person — absorption transition.

    At high m0 evacuation is not limiting; deaths are controlled by whether
    the network has room: sigma = (expand-1)*sum(K_hosts) / (delta*K_shock).

    Note: `sigma` here is host slack.  It is NOT S_i = sum_j W_ij, the outflow
    capacity of `real_city_absorption_plot`; the two are different quantities
    and must not share a symbol in the write-up.
    """
    net_keys   = list(U.NETWORKS.keys())
    net_labels = [k.splitlines()[0] for k in net_keys]
    markers    = ["o", "s", "^", "D", "v", "P", "X"]

    S_vals, ratios, mk, exp_idx = [], [], [], []

    for nk, net_label in zip(net_keys, net_labels):
        net = U.NETWORKS[nk]
        names, pos, K, _ = U.arrays(net)
        n = len(K)
        W = U.gravity_W(pos, K, gamma=1.5, m0=m0)

        for si in range(n):
            hosts = [i for i in range(n) if i != si]
            for ei, expand in enumerate(expands):
                S = (expand - 1) * K[hosts].sum() / (delta * K[si])
                u = np.zeros(n); u[hosts] = 4.0
                K_max = K.copy(); K_max[hosts] = expand * K[hosts]
                p = dict(r=np.full(n, R_DEFAULT), W=W, K0=K.copy(), K_max=K_max,
                         u=u, shock_idx=si, delta=delta, t_s=20.0, tau=0.0,
                         N0=K.copy())
                t, Y = U.simulate(p, T=250, nt=2000)
                N, Kt = Y[:n], Y[n:]
                post = np.where(t >= p["t_s"])[0]
                G = p["r"][:, None] * N * (1 - N / Kt)
                d = float(-np.trapezoid(np.clip(G[:, post], None, 0),
                                         t[post], axis=1).sum())
                rate = []
                for k in post:
                    phi = N[:, k] / Kt[:, k]
                    D   = phi[:, None] - phi[None, :]
                    out = W * N[:, k][:, None] * np.maximum(D, 0.0)
                    rate.append(out[si, :].sum() - out[:, si].sum())
                disp = float(np.trapezoid(rate, t[post]))
                S_vals.append(S)
                ratios.append(d / disp if disp > 0 else np.nan)
                mk.append(ei)
                exp_idx.append(ei)
        print(f"  done {net_label}")

    S_vals = np.array(S_vals)
    ratios = np.array(ratios)

    fig, ax = plt.subplots(figsize=(8.5, 7))
    cmap = plt.cm.plasma
    for ei, expand in enumerate(expands):
        sel = np.array(exp_idx) == ei
        ax.scatter(S_vals[sel], ratios[sel], s=45,
                   color=cmap(ei / (len(expands) - 1)),
                   marker=markers[ei % len(markers)],
                   label=f"expand = {expand}", zorder=3, alpha=0.85)
    ax.axvline(1.0, color="0.3", lw=1.6, ls="--", zorder=2)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"host slack per displaced person   "
                  r"$\sigma=(e-1)\,\Sigma K_{\rm hosts}\,/\,\delta K_{\rm shock}$",
                  fontsize=13)
    ax.set_ylabel(f"deaths / displaced  at  $m_0={m0}$", fontsize=13)
    ax.legend(fontsize=10)
    ax.tick_params(labelsize=12)
    fig.tight_layout()
    out = os.path.join(FIG_DIR, "slack_transition.png")
    fig.savefig(out, dpi=160, bbox_inches="tight")
    print("saved slack_transition.png")


def edge_value_map(dW=0.2):
    """Add capacity dW to each edge of the Gulf network, map lives saved."""
    names, pos, K, si = U.arrays(GULF)
    n = len(K)
    W0 = U.gravity_W(pos, K, gamma=1.5, m0=M0_DEFAULT)

    d_base, _ = _deaths_and_disp(K, si, W0, delta=0.45)

    pairs, saved = [], []
    for i in range(n):
        for j in range(i + 1, n):
            W = W0.copy()
            W[i, j] += dW
            W[j, i] += dW
            d, _ = _deaths_and_disp(K, si, W, delta=0.45)
            pairs.append((i, j))
            saved.append((d_base - d) * 0.1 * 1e6)   # people
            print(f"  {names[i]:12s}–{names[j]:12s}  lives saved: {saved[-1]:8.0f}")

    saved = np.array(saved)
    smax = saved.max()

    fig, ax = plt.subplots(figsize=(10, 7.5))
    # edges: width and color by lives saved
    for (i, j), s in zip(pairs, saved):
        frac = max(s, 0) / smax
        ax.plot([pos[i, 0], pos[j, 0]], [pos[i, 1], pos[j, 1]],
                color=plt.cm.YlOrRd(0.15 + 0.85 * frac),
                lw=1.0 + 7.0 * frac, zorder=2,
                solid_capstyle="round")
    # nodes
    for i in range(n):
        fc = "#c0392b" if i == si else "#2471a3"
        ax.scatter(*pos[i], s=90 + 5.5 * K[i], color=fc, zorder=3,
                   edgecolors="white", linewidths=1.5)
        ax.annotate(names[i], pos[i], textcoords="offset points",
                    xytext=(0, 13), ha="center", fontsize=12, zorder=4)

    # label the top 3 edges with lives saved
    top = np.argsort(saved)[::-1][:3]
    for rank, e in enumerate(top):
        i, j = pairs[e]
        mid = (pos[i] + pos[j]) / 2
        ax.annotate(f"{saved[e]:,.0f}", mid, ha="center", fontsize=11,
                    fontweight="bold", color="#7a2000",
                    bbox=dict(boxstyle="round,pad=0.22", facecolor="white",
                              edgecolor="#c0392b", alpha=0.9), zorder=5)

    ax.set_title("Lives saved by adding capacity to each corridor\n"
                 f"(shock at {names[si]},  +{dW:.1f} coupling per link,  top 3 labeled)",
                 fontsize=14, pad=10)
    ax.set_xlabel("longitude", fontsize=12)
    ax.set_ylabel("latitude", fontsize=12)
    ax.tick_params(labelsize=11)
    fig.tight_layout()
    out = os.path.join(FIG_DIR, "edge_value_map.png")
    fig.savefig(out, dpi=160, bbox_inches="tight")
    print("saved edge_value_map.png")


def cross_network_sweep(m0s=None):
    """Deaths/displaced and absorption Gini vs m0 for every network — two separate figures."""
    if m0s is None:
        m0s = np.geomspace(0.05, 10.0, 32)

    net_keys   = list(U.NETWORKS.keys())
    net_labels = [k.splitlines()[0] for k in net_keys]
    colors     = ["#2471a3", "#c0392b", "#27ae60", "#e07b39", "#8e44ad"]

    ratios_all = {}
    gini_all   = {}

    for nk, label, color in zip(net_keys, net_labels, colors):
        net = U.NETWORKS[nk]
        names, pos, K, si = U.arrays(net)
        hosts = [i for i in range(len(K)) if i != si]
        n = len(K)
        ratios, ginis = [], []

        for m0 in m0s:
            u = np.zeros(n); u[hosts] = 4.0
            W = U.gravity_W(pos, K, gamma=1.5, m0=m0)
            p = U.make_params(net, u, gamma=1.5, delta=0.45, r=R_DEFAULT, expand=EXPAND_DEFAULT)
            p["W"] = W
            t, Y = U.simulate(p, T=250, nt=2000)
            N, Kt = Y[:n], Y[n:]
            post = np.where(t >= p["t_s"])[0]

            G = p["r"][:, None] * N * (1 - N / Kt)
            d = float(-np.trapezoid(np.clip(G[:, post], None, 0), t[post], axis=1).sum())

            rate = []
            for k in post:
                phi = N[:, k] / Kt[:, k]
                D   = phi[:, None] - phi[None, :]
                out = W * N[:, k][:, None] * np.maximum(D, 0.0)
                rate.append(out[si, :].sum() - out[:, si].sum())
            disp = float(np.trapezoid(rate, t[post]))
            ratios.append(d / disp if disp > 0 else np.nan)

            # Gini of peak absorption across host cities
            gains = np.array([(N[i, post] - N[i, 0]).max() for i in hosts])
            gains = np.maximum(gains, 0)
            if gains.sum() > 0 and len(gains) > 1:
                gs = np.sort(gains)
                nh = len(gs)
                gini = (2 * np.dot(np.arange(1, nh + 1), gs) /
                        (nh * gs.sum()) - (nh + 1) / nh)
                ginis.append(float(gini))
            else:
                ginis.append(np.nan)

        ratios_all[label] = np.array(ratios)
        gini_all[label]   = np.array(ginis)
        print(f"  done {label}")

    # ── figure 1: deaths / displaced ────────────────────────────────────────
    fig, ax = plt.subplots(figsize=(7, 7))
    for label, color in zip(net_labels, colors):
        ax.plot(m0s, ratios_all[label], color=color, lw=2.5, label=label)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"network coupling strength  $m_0$", fontsize=14)
    ax.set_ylabel("deaths / displaced", fontsize=14)
    ax.set_title("Topology determines how much\nconnectivity saves lives",
                 fontsize=14, pad=8)
    ax.legend(fontsize=12)
    ax.tick_params(labelsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "cross_network_deaths_ratio_loglog.png"),
                dpi=160, bbox_inches="tight")
    print("saved cross_network_deaths_ratio_loglog.png")
    plt.close(fig)

    # log-log version (default output)
    fig, ax = plt.subplots(figsize=(7, 7))
    for label, color in zip(net_labels, colors):
        ax.plot(m0s, ratios_all[label], color=color, lw=2.5, label=label)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"network coupling strength  $m_0$", fontsize=14)
    ax.set_ylabel("deaths / displaced", fontsize=14)
    ax.set_title("Topology determines how much\nconnectivity saves lives",
                 fontsize=14, pad=8)
    ax.legend(fontsize=12)
    ax.tick_params(labelsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "cross_network_deaths_ratio.png"),
                dpi=160, bbox_inches="tight")
    print("saved cross_network_deaths_ratio.png")
    plt.close(fig)

    # ── figure 2: absorption Gini ────────────────────────────────────────────
    fig, ax = plt.subplots(figsize=(7, 7))
    for label, color in zip(net_labels, colors):
        ax.plot(m0s, gini_all[label], color=color, lw=2.5, label=label)
    ax.set_xscale("log")
    ax.set_xlabel(r"network coupling strength  $m_0$", fontsize=14)
    ax.set_ylabel("Gini coefficient of host-city absorption", fontsize=14)
    ax.set_title("High connectivity concentrates\nrefugees into dominant hubs",
                 fontsize=14, pad=8)
    ax.legend(fontsize=12)
    ax.tick_params(labelsize=12)
    ax.set_ylim(0, 1)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "cross_network_absorption_gini.png"),
                dpi=160, bbox_inches="tight")
    print("saved cross_network_absorption_gini.png")
    plt.close(fig)


def main():
    print("--- time series ---")
    plot_timeseries()
    print("--- connectivity sweep ---")
    connectivity_sweep()
    print("--- city level sweep ---")
    city_level_sweep()
    print("--- cross-network sweep ---")
    cross_network_sweep()
    print("--- animation ---")
    animate_gulf()


if __name__ == "__main__":
    main()
