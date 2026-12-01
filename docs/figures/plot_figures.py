# The figures of ThetaL's documentation, from the CSV files of make_data.jl, in the light and dark renderings of the
# site (docs/src/assets/<name>-light.png, -dark.png):
#   for m in light dark; do FIGSTYLE_DOCS=$m python docs/figures/plot_figures.py; done
# (from the package root). Curves at successive times are colored along the sequential map (time is ordered); schemes and
# variants by the qualitative palette.
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
fs.apply()


def read(name):
    """A CSV of make_data.jl as a dict of columns (numbers where they parse)."""
    with open(os.path.join(DATA, name)) as f:
        head = f.readline().strip().split(",")
        rows = [line.strip().split(",") for line in f if line.strip()]
    cols = {}
    for j, h in enumerate(head):
        col = [r[j] for r in rows]
        try:
            cols[h] = np.array([float(x) for x in col])
        except ValueError:
            cols[h] = np.array(col)
    return cols


def check(size=(3.4, 2.1)):
    """A small figure for one example's section."""
    fig, ax = plt.subplots(figsize=size)
    return fig, ax


def check_mcf():
    d = read("mcf_area.csv")
    fig, ax = check()
    fs.line(ax, d["t"], d["area"], fs.QUAL[0], label="computed")
    ax.plot(d["t"], d["exact"], "k--", lw=1.0, label=r"$A_0 - 2\pi t$")
    ax.set_xlabel(r"time, $t$"); ax.set_ylabel(r"area, $A$"); ax.legend()
    fig.tight_layout()
    fs.save(fig, "check_mcf")


def check_vortex():
    d = read("vortex_resolution.csv")
    fig, axs = plt.subplots(1, 2, figsize=(fs.WIDTH * 0.85, 2.1))
    m = d["t"] > 0
    fs.line(axs[0], d["t"][m], 1e4 * d["error"][m], fs.QUAL[0], marker=False)
    axs[0].set_ylim(0, None)
    axs[0].set_xlabel(r"time, $t$"); axs[0].set_ylabel(r"error ($\times 10^{-4}$)")
    fs.panel(axs[0], "a")
    axs[1].step(d["t"], d["N"], where="post", color=fs.QUAL[0], lw=fs.LW)
    axs[1].set_yscale("log", base=2)
    axs[1].set_xlabel(r"time, $t$"); axs[1].set_ylabel(r"points, $N$")
    fs.panel(axs[1], "b")
    fig.tight_layout()
    fs.save(fig, "check_vortex")


def relative_area_error(ax, d, k=None, **kw):
    m = np.ones(len(d["t"]), bool) if k is None else d["curve"] == k
    ax.plot(d["t"][m], (d["area"][m] - d["exact"][m]) / d["exact"][m], lw=1.2, **kw)


def check_hele_shaw():
    d = read("hele_shaw_area.csv")
    fig, ax = check()
    relative_area_error(ax, d, color=fs.QUAL[0])
    ax.axhline(0, color="k", ls="--", lw=0.8)
    ax.set_xlabel(r"time, $t$"); ax.set_ylabel(r"$(A - A_0 - Jt)\,/\,(A_0 + Jt)$")
    ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
    fig.tight_layout()
    fs.save(fig, "check_hele_shaw")


def check_bubbles():
    d = read("bubbles_area.csv")
    fig, ax = check()
    for k in np.unique(d["curve"]):
        relative_area_error(ax, d, k, color=fs.QUAL[int(k) - 1], label=f"bubble {int(k)}")
    ax.axhline(0, color="k", ls="--", lw=0.8)
    ax.set_xlabel(r"time, $t$"); ax.set_ylabel(r"$(A - A_0 - Jt)\,/\,(A_0 + Jt)$"); ax.legend()
    ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
    fig.tight_layout()
    fs.save(fig, "check_bubbles")


def slope(ax, x0, y0, p, label, decades=1.0):
    """A dashed reference line of slope p from (x0, y0) down `decades` in x, labeled at its lower end."""
    x = np.array([x0, x0 * 10 ** (-decades)])
    ax.plot(x, y0 * (x / x0) ** p, "k--", lw=0.8)
    ax.annotate(label, (x[1], y0 * (x[1] / x0) ** p), textcoords="offset points", xytext=(-3, 0), fontsize=8,
                ha="right", va="center")


def below(ax):
    """The legend under the axes, clear of the data."""
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.32), fontsize=7.5, ncol=1)


def loglog(ax):
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.xaxis.set_minor_formatter(NullFormatter()); ax.yaxis.set_minor_formatter(NullFormatter())


def convergence():
    fig, axs = plt.subplots(1, 4, figsize=(fs.WIDTH * 1.35, 3.0))
    d = read("conv_rigid.csv")
    for k, name in enumerate(["ETDRK2", "ExpEuler", "ETDRK2 without the rigid split"]):
        m = (d["scheme"] == name) & np.isfinite(d["error"])
        fs.line(axs[0], d["dt"][m], d["error"][m], fs.QUAL[k], label=name.replace("ETDRK2 without the rigid split", "no rigid split"))
    loglog(axs[0])
    axs[0].set_xlabel(r"step, $\Delta t$"); axs[0].set_ylabel("error after a turn"); below(axs[0])
    fs.panel(axs[0], "a")
    d = read("conv_linear.csv")
    for k, name in enumerate(["ETDRK2", "ExpEuler"]):
        m = d["scheme"] == name
        fs.line(axs[1], d["dt"][m], d["error"][m], fs.QUAL[k], label=name)
    slope(axs[1], 0.1, 3e-4, 2, r"$\Delta t^2$", 0.6); slope(axs[1], 0.1, 2.5e-2, 1, r"$\Delta t$", 0.6)
    loglog(axs[1])
    axs[1].set_xlabel(r"step, $\Delta t$"); axs[1].set_ylabel("error, linear flow"); below(axs[1])
    fs.panel(axs[1], "b")
    d = read("conv_sd.csv")
    for k, (name, start) in enumerate([("ETDRK2", "relaxed"), ("ETDRK2", "from the shape"),
                                       ("ExpEuler", "relaxed"), ("ExpEuler", "from the shape")]):
        m = (d["scheme"] == name) & (d["start"] == start)
        style = "-o" if start == "relaxed" else ":o"
        c = fs.QUAL[0 if name == "ETDRK2" else 1]
        axs[2].plot(d["dt"][m], d["error"][m], style, color=c, mfc=c, mec=c, label=f"{name}, {start}")
    loglog(axs[2])
    axs[2].set_xlabel(r"step, $\Delta t$"); axs[2].set_ylabel(r"error in $L$, surface diffusion")
    below(axs[2])
    fs.panel(axs[2], "c")
    d = read("conv_manufactured.csv")
    scales = np.unique(d["symbol_scale"])
    for c, s in zip(fs.seq(len(scales)), scales):
        m = d["symbol_scale"] == s
        fs.line(axs[3], d["dt"][m], d["error"][m], c, label=f"symbol ×{s:g}")
    slope(axs[3], 0.01, 5e-6, 2, r"$\Delta t^2$", 0.6)
    loglog(axs[3])
    axs[3].set_xlabel(r"step, $\Delta t$"); axs[3].set_ylabel("error, manufactured"); below(axs[3])
    fs.panel(axs[3], "d")
    fig.tight_layout()
    fs.save(fig, "convergence")


def step_control():
    d = read("step_control.csv")
    fig, axs = plt.subplots(1, 2, figsize=(fs.WIDTH, 2.0))
    fs.line(axs[0], d["t"], d["dt"], fs.QUAL[0])
    loglog(axs[0])
    axs[0].set_xlabel(r"time, $t$"); axs[0].set_ylabel(r"accepted step, $\Delta t$")
    fs.panel(axs[0], "a")
    fs.line(axs[1], d["t"], d["error_estimate"], fs.QUAL[0])
    axs[1].axhline(1e-4, color="k", ls="--", lw=0.8)
    loglog(axs[1])
    axs[1].set_xlabel(r"time, $t$"); axs[1].set_ylabel("embedded estimate")
    fs.panel(axs[1], "b")
    fig.tight_layout()
    fs.save(fig, "step_control")


def movie(data, name, ghost_every=10, fmt=".1f", width=3.6):
    """A run as an animated GIF, docs/src/assets/<name>-<mode>.gif: every curve at each saved time, filled, and the
    curves of every ghost_every-th frame left behind, faint; the time in the format fmt; width inches wide (at 110
    dpi). A GIF has no partial
    transparency: the page's background."""
    from matplotlib.animation import FuncAnimation, PillowWriter
    d = read(data)
    times = np.unique(d["t"])
    bg = "#1f2424" if fs.DARK else "#ffffff"
    (x0, x1), (y0, y1) = (d["x"].min(), d["x"].max()), (d["y"].min(), d["y"].max())
    pad = 0.04 * max(x1 - x0, y1 - y0)
    w = width
    fig, ax = plt.subplots(figsize=(w, w * (y1 - y0 + 4 * pad) / (x1 - x0 + 2 * pad)), facecolor=bg)
    ax.set_facecolor(bg); ax.set_aspect("equal"); ax.set_axis_off()
    ax.set_xlim(x0 - pad, x1 + pad); ax.set_ylim(y0 - pad, y1 + 3 * pad)    # room above for the time
    fig.subplots_adjust(0, 0, 1, 1)
    label = ax.text(0.02, 0.98, "", transform=ax.transAxes, ha="left", va="top", fontsize=10)
    current = []

    def frame(i):
        t = times[i]
        sel = d["t"] == t
        while current:
            current.pop().remove()
        for cid in np.unique(d["curve"][sel]):
            m = sel & (d["curve"] == cid)
            x, y = d["x"][m], d["y"][m]
            if i % ghost_every == 0:                  # leave the curve behind (the start too)
                ax.plot(x, y, color=fs.GRAY, lw=0.6, alpha=0.6)
            current.extend(ax.fill(x, y, color=fs.QUAL[0], alpha=0.15, lw=0))
            current.extend(ax.plot(x, y, color=fs.QUAL[0], lw=1.2))
        label.set_text(f"$t = {t:{fmt}}$")

    hold = 15                                         # frames to pause on the last time
    anim = FuncAnimation(fig, frame, frames=list(range(len(times))) + [len(times) - 1] * hold, blit=False)
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src", "assets",
                       f"{name}-{fs.DOCS or 'light'}.gif")
    anim.save(out, writer=PillowWriter(fps=12), dpi=110, savefig_kwargs={"facecolor": bg})
    plt.close(fig)
    print(os.path.normpath(out))


def vesicles_final():
    """The vesicles' equilibrium shapes, filled, each with its reduced area below it."""
    d = read("vesicles_final.csv")
    fig, ax = plt.subplots(figsize=(5.0, 3.6))
    for cid, nu in zip(range(1, 5), (0.9, 0.75, 0.6, 0.45)):
        m = d["curve"] == cid
        x, y = d["x"][m], d["y"][m]
        ax.fill(x, y, color=fs.QUAL[0], alpha=0.15, lw=0)
        ax.fill(x, y, facecolor="none", edgecolor=fs.QUAL[0], lw=1.4, joinstyle="round")
        ax.text(x.mean(), y.min() - 0.25, rf"$\nu = {nu:g}$", ha="center", va="top", fontsize=10)
    ax.set_aspect("equal"); ax.set_axis_off()
    fig.tight_layout()
    fs.save(fig, "vesicles_final")


def hero():
    """The last frame of the Hele-Shaw movie as a still, for the home page: the bubble at t = 8, filled, and the
    interface at each whole time before it, faint."""
    d = read("hele_shaw_movie.csv")
    times = np.unique(d["t"])
    fig, ax = plt.subplots(figsize=(3.2, 3.2))
    for t in times[(times > 0) & np.isclose(times % 1.0, 0.0)][:-1]:
        m = d["t"] == t
        ax.plot(d["x"][m], d["y"][m], color=fs.GRAY, lw=0.5, alpha=0.6)
    m = d["t"] == times[-1]
    ax.fill(d["x"][m], d["y"][m], color=fs.QUAL[0], alpha=0.15, lw=0)
    ax.plot(d["x"][m], d["y"][m], color=fs.QUAL[0], lw=1.2)
    ax.set_aspect("equal"); ax.set_axis_off()
    fs.save(fig, "hero")


# ---- the Validation page ----------------------------------------------------------------------------------------
def schemes(ax, d, x, mask=None):
    for k, name in enumerate(["ETDRK2", "ExpEuler"]):
        m = d["scheme"] == name
        if mask is not None:
            m &= mask
        fs.line(ax, d[x][m], d["error"][m], fs.QUAL[k], label=name)


def validation_vortex():
    fig, axs = plt.subplots(1, 2, figsize=(fs.WIDTH * 0.85, 2.4))
    d = read("val_vortex_dt.csv")
    schemes(axs[0], d, "dt")
    slope(axs[0], 0.05, 1.5e-4, 2, r"$\Delta t^2$", 0.8); slope(axs[0], 0.05, 2e-2, 1, r"$\Delta t$", 0.8)
    loglog(axs[0]); axs[0].legend(fontsize=7.5)
    axs[0].set_xlabel(r"step, $\Delta t$"); axs[0].set_ylabel(r"distance from exact, $t = 2$")
    fs.panel(axs[0], "a")
    d = read("val_vortex_N.csv")
    fs.line(axs[1], d["N"], d["error"], fs.QUAL[0])
    axs[1].set_yscale("log")
    axs[1].set_xlabel(r"points, $N$"); axs[1].set_ylabel(r"distance from exact, $t = 2$")
    fs.panel(axs[1], "b")
    fig.tight_layout()
    fs.save(fig, "validation_vortex")


def validation_linear():
    d = read("val_linear.csv")
    names = ["mean curvature flow", "surface diffusion"]
    fig, axs = plt.subplots(1, 3, figsize=(fs.WIDTH * 1.1, 2.6))
    for j, name in enumerate(names):
        ax = axs[j]
        ks = np.unique(d["k"][d["problem"] == name])
        for c, k in zip(fs.seq(len(ks)), ks):
            m = (d["problem"] == name) & (d["k"] == k)
            ax.plot(d["t"][m], d["theory"][m], "-", color=c, lw=1.0)
            ax.plot(d["t"][m][::2], d["ratio"][m][::2], "o", ms=fs.MS, mfc="none", mec=c, label=f"$k = {k:g}$")
        ax.set_yscale("log")
        ax.set_xlabel(r"time, $t$"); ax.set_title(name, fontsize=8.5)
        if j == 0:
            ax.set_ylabel(r"amplitude, $a_k(t)/a_k(0)$")
        ax.legend(fontsize=6.5, loc="lower left")
        fs.panel(ax, "ab"[j])
    for j, name in enumerate(names):
        m = d["problem"] == name
        ks = np.unique(d["k"][m])
        err = [np.max(np.abs(d["ratio"][m & (d["k"] == k)] / d["theory"][m & (d["k"] == k)] - 1)) for k in ks]
        fs.line(axs[2], ks, err, fs.QUAL[j], label=name)
    axs[2].set_yscale("log"); axs[2].legend(fontsize=6.5); axs[2].set_xticks(range(2, 6))
    axs[2].set_xlabel(r"mode, $k$"); axs[2].set_ylabel("largest relative error")
    fs.panel(axs[2], "c")
    fig.tight_layout()
    fs.save(fig, "validation_linear")


def validation_area():
    d = read("val_area.csv")
    fig, axs = plt.subplots(1, 2, figsize=(fs.WIDTH * 0.85, 2.4))
    for j, (name, xl) in enumerate([("mean curvature flow", r"$c$ in $\Delta t = c/\max\kappa^2$"),
                                    ("surface diffusion", r"step, $\Delta t$")]):
        schemes(axs[j], d, "step", d["problem"] == name)
        loglog(axs[j]); axs[j].legend(fontsize=7.5)
        axs[j].set_xlabel(xl); axs[j].set_ylabel("relative area error"); axs[j].set_title(name, fontsize=8.5)
        fs.panel(axs[j], "ab"[j])
    slope(axs[0], 0.1, 3e-4, 2, r"$\Delta t^2$", 0.8); slope(axs[0], 0.1, 3e-2, 1, r"$\Delta t$", 0.8)
    slope(axs[1], 1e-3, 5e-5, 2, r"$\Delta t^2$", 0.8); slope(axs[1], 1e-3, 1.5e-2, 1, r"$\Delta t$", 0.8)
    fig.tight_layout()
    fs.save(fig, "validation_area")


def validation_vesicles():
    fig, axs = plt.subplots(1, 2, figsize=(fs.WIDTH * 0.85, 2.4))
    d = read("val_vesicle_N.csv")
    r = read("val_vesicle_residual.csv")
    for j, nu in enumerate([0.9, 0.6]):
        m = (d["nu"] == nu) & (d["N"] < 256)
        ref = d["energy"][(d["nu"] == nu) & (d["N"] == 256)][0]
        err = np.maximum(np.abs(d["energy"][m] - ref) / ref, 1e-16)
        fs.line(axs[0], d["N"][m], err, fs.QUAL[j], label=rf"$\nu = {nu:g}$")
        m = r["nu"] == nu
        fs.line(axs[1], r["t"][m], r["residual"][m], fs.QUAL[j], marker=False, label=rf"$\nu = {nu:g}$")
    axs[0].set_yscale("log"); axs[0].legend(fontsize=7.5)
    axs[0].set_xlabel(r"points, $N$"); axs[0].set_ylabel(r"relative error in $E$")
    fs.panel(axs[0], "a")
    loglog(axs[1]); axs[1].legend(fontsize=7.5)
    axs[1].set_xlabel(r"time, $t$"); axs[1].set_ylabel("shape-equation residual")
    fs.panel(axs[1], "b")
    fig.tight_layout()
    fs.save(fig, "validation_vesicles")


def validation_symbol():
    fig, axs = plt.subplots(1, 4, figsize=(fs.WIDTH * 1.35, 2.7))
    d = read("val_symbol_circle.csv")
    flows = ["curve shortening", "surface diffusion"]
    for j, name in enumerate(flows):
        m = d["flow"] == name
        q = np.linspace(2, 63, 200)
        ex = 2 - q**2 if j == 0 else q**2 - q**4
        axs[0].plot(q, -ex, "-", color=fs.QUAL[j], lw=1.0)
        axs[0].plot(d["q"][m][::3], -d["measured"][m][::3], "o", ms=fs.MS, mfc="none", mec=fs.QUAL[j], label=name)
        axs[1].plot(d["q"][m], np.abs(d["measured"][m] / d["exact"][m] - 1), "o", ms=2.5, color=fs.QUAL[j], label=name)
    loglog(axs[0]); axs[0].legend(fontsize=6.5)
    axs[0].set_xlabel(r"wavenumber, $q$"); axs[0].set_ylabel(r"rate, $-\lambda$"); axs[0].set_title("unit circle", fontsize=8.5)
    fs.panel(axs[0], "a")
    axs[1].set_yscale("log"); axs[1].set_ylim(1e-12, 1e-5); axs[1].legend(fontsize=6.5)
    axs[1].set_xlabel(r"wavenumber, $q$"); axs[1].set_ylabel("relative error"); axs[1].set_title("unit circle", fontsize=8.5)
    fs.panel(axs[1], "b")
    d = read("val_symbol_star.csv")
    for j, name in enumerate(flows):
        m = d["flow"] == name
        fs.line(axs[2], d["q"][m], np.abs(d["measured"][m] / d["leading"][m] - 1), fs.QUAL[j], label=name)
    loglog(axs[2]); axs[2].legend(fontsize=6.5, loc="lower left")
    axs[2].set_xlabel(r"wavenumber, $q$"); axs[2].set_ylabel(r"$|\lambda/\sigma - 1|$")
    axs[2].set_title("five-lobed star", fontsize=8.5)
    fs.panel(axs[2], "c")
    d = read("val_symbol_windows.csv")
    a = np.linspace(0, 2 * np.pi, 200)
    axs[3].plot(a, 1 + 0.8 * np.cos(a), "-", color=fs.INK, lw=1.0, label=r"$a(x(\alpha_0))$")
    ks = np.unique(d["k"])
    for c, k in zip(fs.seq(len(ks)), ks):
        m = d["k"] == k
        axs[3].plot(d["alpha0"][m], d["stiffness"][m], "o", ms=fs.MS, mfc="none", mec=c, label=f"$k = {k:g}$")
    axs[3].set_xticks([0, np.pi, 2 * np.pi]); axs[3].set_xticklabels(["0", r"$\pi$", r"$2\pi$"])
    axs[3].set_xlabel(r"window center, $\alpha_0$"); axs[3].set_ylabel(r"local stiffness, $-\mathrm{Re}\,\lambda/q^2$")
    axs[3].set_title(r"$U = -a(x)\kappa$", fontsize=8.5); axs[3].legend(fontsize=6.5, loc="upper center")
    fs.panel(axs[3], "d")
    fig.tight_layout()
    fs.save(fig, "validation_symbol")


check_mcf()
check_vortex()
check_hele_shaw()
check_bubbles()
convergence()
step_control()
validation_vortex()
validation_linear()
validation_area()
validation_vesicles()
validation_symbol()
movie("mcf_movie.csv", "mean_curvature_flow", ghost_every=8, fmt=".3f")
movie("vortex_movie.csv", "vortex_windup", ghost_every=20)
movie("hele_shaw_movie.csv", "hele_shaw")
movie("bubbles_movie.csv", "hele_shaw_bubbles")
vesicles_final()
hero()
