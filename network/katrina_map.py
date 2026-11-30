"""
Katrina network on a real map: GIS visualization + gravity-model flows.

Reuses the Gulf-region network engine from network_metapop (six metros, shock at
New Orleans) and adds:

  * a GRAVITY model for the migration weights, W_ij ~ (K_i K_j)^a / d_ij^gamma,
    with a distance/weight threshold so you can prune the network and play with
    its structure;
  * basemap plotting of US states (from network/data/us-states.geojson, no
    heavy GIS dependency) with the network drawn at real lon/lat;
  * snapshots through the shock (node size = population, color = occupancy) and
    a flow map (arrows = net migration flux at peak overshoot).
"""

import os
import json
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

import network_metapop as nm   # engine: simulate, split, default_params, CITIES, ...

HERE = os.path.dirname(os.path.abspath(__file__))
FIG_DIR = os.path.join(HERE, "figures")
STATES = os.path.join(HERE, "data", "us-states.geojson")
os.makedirs(FIG_DIR, exist_ok=True)

POS = np.array([nm.CITIES[c]["pos"] for c in nm.NAMES])
BBOX = (-99.5, -81.5, 27.0, 37.0)   # lon_min, lon_max, lat_min, lat_max


# ----------------------------------------------------------------------
# Gravity model for the migration weights
# ----------------------------------------------------------------------
def gravity_W(gamma=2.0, mass_exp=1.0, scale=1.0, threshold=0.0):
    """W_ij = scale * (K_i K_j)^mass_exp / d_ij^gamma, optionally pruned.

    threshold removes weak edges (fraction of the max weight) so you can turn a
    dense gravity graph into a sparse one and see how structure changes the
    response.
    """
    K = np.array([nm.CITIES[c]["K"] for c in nm.NAMES])
    n = len(K)
    W = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i != j:
                d = np.linalg.norm(POS[i] - POS[j])
                W[i, j] = scale * (K[i] * K[j]) ** mass_exp / d ** gamma
    if threshold > 0:
        W[W < threshold * W.max()] = 0.0
    return W


def params_with(W):
    p = nm.default_params()
    p["W"] = W
    return p


# ----------------------------------------------------------------------
# Basemap
# ----------------------------------------------------------------------
def _rings(geom):
    if geom["type"] == "Polygon":
        return geom["coordinates"]
    if geom["type"] == "MultiPolygon":
        return [ring for poly in geom["coordinates"] for ring in poly]
    return []


def draw_states(ax):
    with open(STATES) as f:
        gj = json.load(f)
    for feat in gj["features"]:
        for ring in _rings(feat["geometry"]):
            xy = np.array(ring)
            ax.fill(xy[:, 0], xy[:, 1], facecolor="#f2efe9", edgecolor="#b9b3a7",
                    lw=0.6, zorder=0)
    ax.set_xlim(BBOX[0], BBOX[1]); ax.set_ylim(BBOX[2], BBOX[3])
    ax.set_aspect(1.25)            # rough lon/lat aspect at ~32 N
    ax.set_xticks([]); ax.set_yticks([])


def draw_edges(ax, W, color="#5b8fb0", lw_scale=4.0, alpha=0.6):
    segs, lws = [], []
    wmax = W.max()
    n = len(W)
    for i in range(n):
        for j in range(i + 1, n):
            w = max(W[i, j], W[j, i])
            if w > 0:
                segs.append([POS[i], POS[j]])
                lws.append(0.3 + lw_scale * w / wmax)
    ax.add_collection(LineCollection(segs, colors=color, linewidths=lws,
                                     alpha=alpha, zorder=1))


def draw_nodes(ax, N_col, phi_col):
    sc = ax.scatter(POS[:, 0], POS[:, 1], s=30 + 55 * N_col, c=phi_col,
                    cmap="coolwarm", vmin=0.7, vmax=1.6, edgecolors="k",
                    linewidths=0.8, zorder=3)
    for c in nm.NAMES:
        ax.annotate(c, nm.CITIES[c]["pos"], xytext=(3, 4),
                    textcoords="offset points", fontsize=7, zorder=4)
    return sc


# ----------------------------------------------------------------------
# Figures
# ----------------------------------------------------------------------
def map_snapshots(p, fname="katrina_map_snapshots.png"):
    t, Y = nm.simulate(p)
    N, K = nm.split(Y)
    phi = N / K
    pre = np.searchsorted(t, p["t_s"]) - 1
    si = nm.NAMES.index(p["shock_city"])
    peak = pre + int(np.argmax(phi[si, pre:]))
    idxs, titles = [pre, peak, len(t) - 1], ["pre-shock", "peak overshoot", "final"]

    fig, axes = plt.subplots(1, 3, figsize=(17, 5.4))
    for ax, k, title in zip(axes, idxs, titles):
        draw_states(ax)
        draw_edges(ax, p["W"])
        sc = draw_nodes(ax, N[:, k], phi[:, k])
        ax.set_title(f"{title}  (t = {t[k]:.0f})")
    fig.colorbar(sc, ax=axes, fraction=0.02, pad=0.01,
                 label=r"occupancy $\phi = N/K$")
    fig.suptitle("Katrina network on the map  (node size = population)")
    fig.savefig(os.path.join(FIG_DIR, fname), dpi=130)
    print(f"saved {fname}")


def flow_map(p, fname="katrina_flow_map.png"):
    """Arrows = net migration flux at peak overshoot."""
    t, Y = nm.simulate(p)
    N, K = nm.split(Y)
    phi = N / K
    si = nm.NAMES.index(p["shock_city"])
    pre = np.searchsorted(t, p["t_s"]) - 1
    k = pre + int(np.argmax(phi[si, pre:]))

    ph = phi[:, k]
    D = ph[:, None] - ph[None, :]
    out = p["W"] * N[:, k][:, None] * np.maximum(D, 0.0)   # flow i -> j
    net = out - out.T                                       # net i -> j

    fig, ax = plt.subplots(figsize=(9, 7))
    draw_states(ax)
    draw_edges(ax, p["W"], alpha=0.25)
    fmax = np.abs(net).max()
    for i in range(len(N)):
        for j in range(len(N)):
            if net[i, j] > 0.02 * fmax:
                dx, dy = POS[j] - POS[i]
                ax.annotate("", xy=POS[j], xytext=POS[i],
                            arrowprops=dict(arrowstyle="-|>", color="#c0392b",
                                            lw=0.5 + 5 * net[i, j] / fmax,
                                            alpha=0.8), zorder=2)
    sc = draw_nodes(ax, N[:, k], ph)
    fig.colorbar(sc, ax=ax, fraction=0.03, label=r"occupancy $\phi$")
    ax.set_title(f"Migration flow at peak overshoot (t = {t[k]:.0f})")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, fname), dpi=130)
    print(f"saved {fname}")


def structure_comparison(fname="katrina_network_structure.png"):
    """Play with structure: dense gravity graph vs distance-pruned graph."""
    configs = [
        ("dense gravity ($\\gamma$=2)", gravity_W(gamma=2.0)),
        ("steep gravity ($\\gamma$=4)", gravity_W(gamma=4.0)),
        ("pruned (threshold 15%)", gravity_W(gamma=2.0, threshold=0.15)),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(17, 5.4))
    for ax, (title, W) in zip(axes, configs):
        draw_states(ax)
        draw_edges(ax, W, lw_scale=5.0, alpha=0.7)
        K = np.array([nm.CITIES[c]["K"] for c in nm.NAMES])
        draw_nodes(ax, K, np.ones(len(K)))
        ne = int((W > 0).sum() / 2)
        ax.set_title(f"{title}\n{ne} edges")
    fig.suptitle("Network structure under different gravity models")
    fig.savefig(os.path.join(FIG_DIR, fname), dpi=130)
    print(f"saved {fname}")


def main():
    W = gravity_W(gamma=2.0, mass_exp=1.0)
    p = params_with(W)
    map_snapshots(p)
    flow_map(p)
    structure_comparison()


if __name__ == "__main__":
    main()
