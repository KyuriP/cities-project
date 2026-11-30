"""
How network structure, city size, and "infrastructure-begets-infrastructure"
building interact in disaster response.

We define several real US city clusters with contrasting network structures and,
for each, compare three rules for allocating the SAME total post-shock build
effort among the surviving cities:

  * uniform              - every city builds at the same rate
  * size-proportional    - build rate ~ city size  (infrastructure begets
                           infrastructure: big metros rebuild more easily)
  * optimal              - allocation that minimizes total crowding deaths

Migration uses a gravity model W_ij ~ (K_i K_j)^a / d_ij^gamma (normalized so the
coupling strength is comparable across networks). The engine, occupancy-gradient
migration, and over-capacity mortality are the same as the rest of the project.

Synthesis question: in which structures does the natural "build where it's easy"
(size-proportional) rule hurt most? Hypothesis: it hurts when a network's big
cities sit FAR from where the shock lands -- i.e. when size correlates with
distance-from-shock.
"""

import os
import json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

HERE = os.path.dirname(os.path.abspath(__file__))
FIG_DIR = os.path.join(HERE, "figures")
STATES = os.path.join(HERE, "data", "us-states.geojson")
os.makedirs(FIG_DIR, exist_ok=True)


# ----------------------------------------------------------------------
# US city clusters (real lon/lat; sizes ~ metro population / 100k)
# ----------------------------------------------------------------------
NETWORKS = {
    "Gulf / Southeast\n(dispersed, multi-hub)": dict(
        cities={"New Orleans": (-90.07, 29.95, 12), "Houston": (-95.37, 29.76, 70),
                "Dallas": (-96.80, 32.78, 75), "Atlanta": (-84.39, 33.75, 60),
                "Memphis": (-90.05, 35.15, 13), "Baton Rouge": (-91.19, 30.45, 8)},
        shock="New Orleans", disaster="Hurricane (Katrina)"),
    "Northeast Corridor\n(linear, NYC mega-hub)": dict(
        cities={"Boston": (-71.06, 42.36, 48), "New York": (-74.01, 40.71, 200),
                "Philadelphia": (-75.16, 39.95, 61), "Baltimore": (-76.61, 39.29, 28),
                "Washington": (-77.04, 38.91, 63)},
        shock="New York", disaster="Coastal storm surge (Sandy)"),
    "California\n(coastal, two-hub)": dict(
        cities={"San Francisco": (-122.42, 37.77, 47), "Los Angeles": (-118.24, 34.05, 130),
                "San Diego": (-117.16, 32.72, 33), "Sacramento": (-121.49, 38.58, 24),
                "Fresno": (-119.77, 36.74, 10)},
        shock="San Francisco", disaster="Earthquake (Bay Area)"),
    "Texas Triangle\n(compact, balanced)": dict(
        cities={"Houston": (-95.37, 29.76, 70), "Dallas": (-96.80, 32.78, 75),
                "San Antonio": (-98.49, 29.42, 25), "Austin": (-97.74, 30.27, 22)},
        shock="Houston", disaster="Hurricane / flood (Harvey)"),
    "Tornado Alley\n(dispersed, distant hubs)": dict(
        cities={"Oklahoma City": (-97.52, 35.47, 14), "Tulsa": (-95.99, 36.15, 10),
                "Wichita": (-97.34, 37.69, 6.5), "Kansas City": (-94.58, 39.10, 21),
                "Amarillo": (-101.83, 35.22, 3), "Little Rock": (-92.29, 34.74, 7.4),
                "Dallas": (-96.80, 32.78, 75)},
        shock="Oklahoma City", disaster="Tornado (Moore/OKC)"),
}


def arrays(net):
    names = list(net["cities"])
    pos = np.array([net["cities"][c][:2] for c in names])
    K = np.array([float(net["cities"][c][2]) for c in names])
    si = names.index(net["shock"])
    return names, pos, K, si


def gravity_W(pos, K, gamma=2.0, mass_exp=1.0, m0=0.8, threshold=0.0):
    """Gravity weights, normalized so the strongest edge has weight m0 (makes
    coupling comparable across networks of different scale)."""
    n = len(K)
    raw = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i != j:
                d = np.linalg.norm(pos[i] - pos[j])
                raw[i, j] = (K[i] * K[j]) ** mass_exp / d ** gamma
    W = m0 * raw / raw.max()
    if threshold > 0:
        W[W < threshold * W.max()] = 0.0
    return W


# ----------------------------------------------------------------------
# Engine (generic; conserves people per edge)
# ----------------------------------------------------------------------
def rhs(t, y, p):
    n = len(y) // 2
    N, K = y[:n], y[n:]
    phi = N / K
    D = phi[:, None] - phi[None, :]
    out = p["W"] * N[:, None] * np.maximum(D, 0.0)
    dN = p["r"] * N * (1 - phi) + out.sum(axis=0) - out.sum(axis=1)
    building = t >= p["t_s"] + p["tau"]
    dK = p["u"] * (1 - K / p["K_max"]) if building else np.zeros(n)
    return np.concatenate([dN, dK])


def simulate(p, T=200.0, nt=1600):
    y0 = np.concatenate([p["N0"], p["K0"]])
    t1 = np.linspace(0.0, p["t_s"], int(nt * p["t_s"] / T) + 2)
    s1 = solve_ivp(rhs, (0.0, p["t_s"]), y0, t_eval=t1, args=(p,),
                   method="LSODA", rtol=1e-8, atol=1e-10)
    y = s1.y[:, -1].copy()
    n = len(p["K0"])
    y[n + p["shock_idx"]] *= (1 - p["delta"])
    t2 = np.linspace(p["t_s"], T, int(nt * (T - p["t_s"]) / T) + 2)
    s2 = solve_ivp(rhs, (p["t_s"], T), y, t_eval=t2, args=(p,),
                   method="LSODA", rtol=1e-8, atol=1e-10)
    return np.concatenate([s1.t, s2.t]), np.concatenate([s1.y, s2.y], axis=1)


def total_deaths(p, nt=900):
    t, Y = simulate(p, nt=nt)
    n = len(p["K0"])
    N, K = Y[:n], Y[n:]
    post = t >= p["t_s"]
    G = p["r"][:, None] * N * (1 - N / K)
    return float(-np.trapezoid(np.clip(G[:, post], None, 0), t[post], axis=1).sum())


def make_params(net, u_vec, gamma=1.5, expand=1.0, delta=0.45, r=0.0004):
    names, pos, K, si = arrays(net)
    K_max = K.copy()
    hosts = [i for i in range(len(K)) if i != si]
    K_max[hosts] = expand * K[hosts]
    return dict(r=np.full(len(K), r), W=gravity_W(pos, K, gamma=gamma),
                K0=K, K_max=K_max, u=u_vec, shock_idx=si, delta=delta,
                t_s=20.0, tau=0.0, N0=K.copy())


# ----------------------------------------------------------------------
# Build-rule allocations (same total effort) and the experiment
# ----------------------------------------------------------------------
def offpath_mass(net):
    """Two-factor predictor: size-weighted mean distance of the build budget
    from the shock. Large when big cities (where size-proportional sends the
    effort) sit far from where the displaced land -- combines 'how big' and
    'how far off-path' in one number."""
    names, pos, K, si = arrays(net)
    hosts = np.array([i for i in range(len(K)) if i != si])
    d = np.linalg.norm(pos - pos[si], axis=1)[hosts]
    return float((K[hosts] / K[hosts].sum() * d).sum())


def allocations(net, u0=4.0, gamma=2.0, nt=700, maxiter=80):
    names, pos, K, si = arrays(net)
    hosts = np.array([i for i in range(len(K)) if i != si])
    U = u0 * len(hosts)                      # fixed total effort

    alloc = {}
    u = np.zeros(len(K)); u[hosts] = U / len(hosts); alloc["uniform"] = u
    u = np.zeros(len(K)); u[hosts] = U * K[hosts] / K[hosts].sum()
    alloc["size-proportional"] = u

    def deaths_from(x):
        u = np.zeros(len(K)); u[hosts] = np.clip(x, 0, None)
        return total_deaths(make_params(net, u, gamma=gamma), nt=nt)

    res = minimize(deaths_from, alloc["uniform"][hosts], method="SLSQP",
                   bounds=[(0, U)] * len(hosts),
                   constraints={"type": "eq", "fun": lambda x: x.sum() - U},
                   options={"ftol": 1e-6, "maxiter": maxiter})
    u = np.zeros(len(K)); u[hosts] = np.clip(res.x, 0, None)
    alloc["optimal"] = u
    return alloc, hosts, K, pos, si


def experiment(gamma=2.0):
    rules = ["uniform", "size-proportional", "optimal"]
    deaths = {r: [] for r in rules}
    penalty, predictor = [], []
    labels = list(NETWORKS)

    for name, net in NETWORKS.items():
        alloc, hosts, K, pos, si = allocations(net, gamma=gamma)
        d = {r: total_deaths(make_params(net, alloc[r], gamma=gamma)) for r in rules}
        for r in rules:
            deaths[r].append(d[r])
        penalty.append((d["size-proportional"] - d["optimal"]) / d["optimal"])
        predictor.append(offpath_mass(net))

    # ---- figure ----
    fig, ax = plt.subplots(1, 2, figsize=(15, 5.6))
    x = np.arange(len(labels)); w = 0.26
    for k, r in enumerate(rules):
        ax[0].bar(x + (k - 1) * w, deaths[r], w, label=r)
    ax[0].set_xticks(x); ax[0].set_xticklabels(labels, fontsize=7)
    ax[0].set_ylabel("total crowding deaths")
    ax[0].set_title("Deaths by structure x build rule")
    ax[0].legend()

    ax[1].scatter(predictor, np.array(penalty) * 100, s=90, c="C3", zorder=3)
    for i, lab in enumerate(labels):
        ax[1].annotate(lab.split("\n")[0], (predictor[i], penalty[i] * 100),
                       fontsize=8, xytext=(4, 4), textcoords="offset points")
    ax[1].axhline(0, color="0.7", lw=0.8)
    ax[1].set_xlabel("off-path mass:  size-weighted distance of budget from shock")
    ax[1].set_ylabel("infra-begets-infra penalty\n(% deaths above optimal)")
    ax[1].set_title("When does 'build where it's easy' hurt most?")

    fig.suptitle(f"Structure x size x infrastructure-begets-infrastructure "
                 f"(gravity gamma = {gamma})")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "us_structure_buildrule.png"), dpi=130)
    print("saved us_structure_buildrule.png")
    for i, lab in enumerate(labels):
        print(f"  {lab.splitlines()[0]:22s} deaths(uni/size/opt)="
              f"{deaths['uniform'][i]:.2f}/{deaths['size-proportional'][i]:.2f}/"
              f"{deaths['optimal'][i]:.2f}  penalty={penalty[i]*100:5.1f}%  "
              f"off-path-mass={predictor[i]:.2f}")


def gamma_sweep(gammas=(1.5, 2.0, 3.0, 4.0, 5.0)):
    """Sweep migration locality (gravity exponent) for every network. Higher
    gamma = more local migration, so building far from the shock helps less ->
    the infra-begets-infra penalty should grow with gamma for networks whose big
    cities sit off the displacement path, and stay flat for compact/well-placed
    ones."""
    fig, ax = plt.subplots(figsize=(8.5, 5.5))
    for name, net in NETWORKS.items():
        pens = []
        for g in gammas:
            alloc, *_ = allocations(net, gamma=g, nt=400, maxiter=35)
            ds = total_deaths(make_params(net, alloc["size-proportional"], gamma=g), nt=600)
            do = total_deaths(make_params(net, alloc["optimal"], gamma=g), nt=600)
            pens.append(100 * (ds - do) / do)
        ax.plot(gammas, pens, "o-", label=name.split("\n")[0])
    ax.set_xlabel(r"gravity exponent $\gamma$  (higher = more local migration)")
    ax.set_ylabel("infra-begets-infra penalty (% deaths above optimal)")
    ax.set_title("Locality of migration controls the build-rule penalty")
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "us_structure_gamma_sweep.png"), dpi=130)
    print("saved us_structure_gamma_sweep.png")


# ----------------------------------------------------------------------
# National map of the structures
# ----------------------------------------------------------------------
def _rings(geom):
    if geom["type"] == "Polygon":
        return geom["coordinates"]
    if geom["type"] == "MultiPolygon":
        return [r for poly in geom["coordinates"] for r in poly]
    return []


def map_structures():
    gj = json.load(open(STATES))
    fig, ax = plt.subplots(figsize=(13, 8))
    for feat in gj["features"]:
        for ring in _rings(feat["geometry"]):
            xy = np.array(ring)
            ax.fill(xy[:, 0], xy[:, 1], facecolor="#f4f1ea", edgecolor="#c2bcae",
                    lw=0.5, zorder=0)
    colors = plt.cm.tab10(np.arange(len(NETWORKS)))
    for c, (name, net) in zip(colors, NETWORKS.items()):
        names, pos, K, si = arrays(net)
        W = gravity_W(pos, K)
        segs = [[pos[i], pos[j]] for i in range(len(K)) for j in range(i + 1, len(K))]
        ax.add_collection(LineCollection(segs, colors=[c], linewidths=0.6,
                                         alpha=0.4, zorder=1))
        ax.scatter(pos[:, 0], pos[:, 1], s=20 + 2.0 * K, color=c,
                   edgecolors="k", linewidths=0.6, zorder=3,
                   label=name.split("\n")[0])
        ax.scatter(pos[si, 0], pos[si, 1], s=260, facecolors="none",
                   edgecolors="red", linewidths=2.0, zorder=4)
    ax.set_xlim(-125, -66); ax.set_ylim(24, 50)
    ax.set_aspect(1.3); ax.set_xticks([]); ax.set_yticks([])
    ax.legend(loc="lower left", fontsize=9, title="shocked city circled in red")
    # No in-figure title: the caption carries it, as with the other figures.
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "us_structures_map.png"), dpi=130)
    print("saved us_structures_map.png")


def flow_at_peak(net, gamma=2.0):
    """Migration flux on every edge at the moment of peak exodus from the
    shocked node (no building, to show the raw displacement flows)."""
    names, pos, K, si = arrays(net)
    u = np.zeros(len(K))                       # u=0: raw displacement, no rebuild
    p = make_params(net, u, gamma=gamma)
    t, Y = simulate(p)
    n = len(K)
    N, Kt = Y[:n], Y[n:]
    post = np.where(t >= p["t_s"])[0]

    def fluxmat(k):
        phi = N[:, k] / Kt[:, k]
        D = phi[:, None] - phi[None, :]
        return p["W"] * N[:, k][:, None] * np.maximum(D, 0.0), phi

    outflow = [fluxmat(k)[0][si].sum() for k in post]
    kpk = post[int(np.argmax(outflow))]
    out, phi = fluxmat(kpk)
    return names, pos, K, si, phi, out - out.T, t[kpk]   # net_ij>0 => i->j


def flow_maps(gamma=2.0):
    from matplotlib.patches import FancyArrowPatch
    gj = json.load(open(STATES))
    nets = list(NETWORKS.items())
    fig, axes = plt.subplots(2, 3, figsize=(17, 10))
    axes = axes.ravel()

    for ax, (name, net) in zip(axes, nets):
        names, pos, K, si, phi, flow, tpk = flow_at_peak(net, gamma=gamma)
        xmin, ymin = pos.min(axis=0) - 2.0
        xmax, ymax = pos.max(axis=0) + 2.0
        for feat in gj["features"]:
            for ring in _rings(feat["geometry"]):
                xy = np.array(ring)
                ax.fill(xy[:, 0], xy[:, 1], facecolor="#f4f1ea",
                        edgecolor="#c2bcae", lw=0.5, zorder=0)

        fmax = flow.max() if flow.max() > 0 else 1.0
        for i in range(len(K)):
            for j in range(len(K)):
                if flow[i, j] > 0.02 * fmax:
                    ax.add_patch(FancyArrowPatch(
                        pos[i], pos[j], arrowstyle="-|>",
                        mutation_scale=12, lw=0.4 + 4.0 * flow[i, j] / fmax,
                        color="#1f4e79", alpha=0.8, zorder=2,
                        shrinkA=6, shrinkB=6))
        sc = ax.scatter(pos[:, 0], pos[:, 1], s=40 + 3.0 * K, c=phi,
                        cmap="coolwarm", vmin=0.8, vmax=2.0, edgecolors="k",
                        linewidths=0.7, zorder=3)
        ax.scatter(pos[si, 0], pos[si, 1], s=320, facecolors="none",
                   edgecolors="red", linewidths=2.2, zorder=4)
        for c in range(len(K)):
            ax.annotate(names[c], pos[c], fontsize=7, ha="center", va="bottom",
                        zorder=5)
        ax.set_xlim(xmin, xmax); ax.set_ylim(ymin, ymax)
        ax.set_aspect(1.25); ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(f"{name.splitlines()[0]}\n{net['disaster']}", fontsize=9)

    cax = fig.add_axes([0.69, 0.10, 0.18, 0.03])
    fig.colorbar(sc, cax=cax, orientation="horizontal", label=r"occupancy $\phi$ at peak")
    axes[-1].axis("off")
    axes[-1].annotate("arrows: migration flux at peak exodus\n"
                      "(width ∝ flow, → direction)\nred ring = impact node",
                      (0.5, 0.6), ha="center", va="center", fontsize=11)
    fig.suptitle("Displacement flows after the likely disaster for each network",
                 fontsize=14)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(os.path.join(FIG_DIR, "us_flow_maps.png"), dpi=130)
    print("saved us_flow_maps.png")


def animate_flows(net_name, gamma=2.0, frames=70, u0=4.0, fps=12):
    """Animate migration flux + occupancy through the shock and recovery for one
    network. Saves a GIF to figures/."""
    from matplotlib.patches import FancyArrowPatch
    from matplotlib.animation import FuncAnimation, PillowWriter

    net = NETWORKS[net_name]
    names, pos, K, si = arrays(net)
    u = np.zeros(len(K))
    hosts = [i for i in range(len(K)) if i != si]
    u[hosts] = u0                                  # hosts rebuild (the response)
    p = make_params(net, u, gamma=gamma)
    t, Y = simulate(p, nt=2400)
    n = len(K); Npop, Kt = Y[:n], Y[n:]
    ftimes = np.linspace(max(0.0, p["t_s"] - 3), t[-1], frames)

    gj = json.load(open(STATES))
    rings = [np.array(r) for f in gj["features"] for r in _rings(f["geometry"])]
    xmin, ymin = pos.min(axis=0) - 2.0
    xmax, ymax = pos.max(axis=0) + 2.0
    fmax_all = 0.0
    for tt in ftimes:                              # global flux scale for steady widths
        k = np.searchsorted(t, tt)
        phi = Npop[:, k] / Kt[:, k]
        D = phi[:, None] - phi[None, :]
        fmax_all = max(fmax_all, (p["W"] * Npop[:, k][:, None] * np.maximum(D, 0)).max())
    fmax_all = max(fmax_all, 1e-9)

    fig, ax = plt.subplots(figsize=(7.5, 6.5))

    def draw(fi):
        ax.clear()
        for xy in rings:
            ax.fill(xy[:, 0], xy[:, 1], facecolor="#f4f1ea", edgecolor="#c2bcae",
                    lw=0.5, zorder=0)
        k = np.searchsorted(t, ftimes[fi])
        phi = Npop[:, k] / Kt[:, k]
        D = phi[:, None] - phi[None, :]
        out = p["W"] * Npop[:, k][:, None] * np.maximum(D, 0.0)
        flow = out - out.T
        for i in range(n):
            for j in range(n):
                if flow[i, j] > 0.02 * fmax_all:
                    ax.add_patch(FancyArrowPatch(
                        pos[i], pos[j], arrowstyle="-|>", mutation_scale=12,
                        lw=0.4 + 4.5 * flow[i, j] / fmax_all, color="#1f4e79",
                        alpha=0.85, zorder=2, shrinkA=6, shrinkB=6))
        ax.scatter(pos[:, 0], pos[:, 1], s=40 + 3.0 * Npop[:, k], c=phi,
                   cmap="coolwarm", vmin=0.8, vmax=2.0, edgecolors="k",
                   linewidths=0.7, zorder=3)
        ax.scatter(pos[si, 0], pos[si, 1], s=320, facecolors="none",
                   edgecolors="red", linewidths=2.2, zorder=4)
        for c in range(n):
            ax.annotate(names[c], pos[c], fontsize=7, ha="center", va="bottom", zorder=5)
        ax.set_xlim(xmin, xmax); ax.set_ylim(ymin, ymax)
        ax.set_aspect(1.25); ax.set_xticks([]); ax.set_yticks([])
        phase = "pre-shock" if ftimes[fi] < p["t_s"] else "post-shock"
        ax.set_title(f"{net_name.splitlines()[0]} — {net['disaster']}\n"
                     f"t = {ftimes[fi]:5.1f}  ({phase})", fontsize=10)

    anim = FuncAnimation(fig, draw, frames=frames, interval=1000 / fps)
    slug = net_name.splitlines()[0].split("/")[0].strip().lower().replace(" ", "_")
    out = os.path.join(FIG_DIR, f"us_flow_anim_{slug}.gif")
    anim.save(out, writer=PillowWriter(fps=fps))
    plt.close(fig)
    print(f"saved {os.path.basename(out)}")


def main():
    map_structures()
    experiment()
    gamma_sweep()
    flow_maps()


if __name__ == "__main__":
    main()
