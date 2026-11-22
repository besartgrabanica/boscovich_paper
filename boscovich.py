"""
Reproduction code for

    "Least Absolute Deviations Method: Historic Development From Boscovich to
     Laplace, and Its Comparison to the Method of Least Squares of Legendre
     and Gauss"

Everything numeric in the paper (centroids, slopes, intercepts, residuals,
the outlier experiment) and every computed figure is produced here.
Run `python boscovich.py` or open `reproduce.ipynb`.

Point labels follow the paper's tables:
    A = Quito, B = Rome, C = Cape of Good Hope, D = Paris, E = Lapland.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from scipy.optimize import linprog  # noqa: E402

ROOT = Path(__file__).resolve().parent
DATA_FILE = ROOT / "data" / "boscovich_dataset.json"
FIG_DIR = ROOT / "figures"
RES_DIR = ROOT / "results"

# ---------------------------------------------------------------------------
# Style (print-friendly; colours are told apart by line style as well)
# ---------------------------------------------------------------------------
INK = "#0b0b0b"
MUTED = "#52514e"
GRID = "#e1e0d9"
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
CENTROID = "#d03b3b"

plt.rcParams.update({
    "font.size": 13,
    "axes.labelsize": 14,
    "axes.titlesize": 15,
    "xtick.labelsize": 12,
    "ytick.labelsize": 12,
    "legend.fontsize": 12,
    "axes.edgecolor": "#c3c2b7",
    "axes.labelcolor": INK,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})

X_LABEL = r"$10^4 \sin^2\theta$ / 1000"
Y_LABEL = "Toises per degree / 1000"


# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------
def load_data(path: Path = DATA_FILE):
    """Return labels, locations, x (scaled), y (scaled), Laplace weights."""
    pts = json.loads(Path(path).read_text(encoding="utf-8"))["dataset"]["points"]
    labels = [p["label"] for p in pts]
    locations = [p["location"] for p in pts]
    x = np.array([p["sin2_theta_1e4"] for p in pts]) / 1000.0
    y = np.array([p["arc_length_toises_per_degree"] for p in pts]) / 1000.0
    w = np.array([p["arc_span_degrees_laplace_weight"] for p in pts])
    return labels, locations, x, y, w


# ---------------------------------------------------------------------------
# Fitting methods
# ---------------------------------------------------------------------------
def boscovich_laplace(x, y, w=None):
    """Boscovich's method (w = None) or Laplace's weighted version.

    The line is forced through the (weighted) centroid, which is the same as
    requiring the weighted residuals to sum to zero. Among such lines it
    minimises sum w_i |r_i|. The solution is the weighted median of the slopes
    s_i = (y_i - ybar)/(x_i - xbar) with weights w_i |x_i - xbar|: sort the
    slopes from largest to smallest and stop where the running weight first
    reaches half the total.

    Returns a dict with slope, intercept, centroid and the step-by-step table.
    """
    x, y = np.asarray(x, float), np.asarray(y, float)
    w = np.ones_like(x) if w is None else np.asarray(w, float)
    xbar = np.sum(w * x) / np.sum(w)
    ybar = np.sum(w * y) / np.sum(w)
    dx, dy = x - xbar, y - ybar
    keep = dx != 0
    slopes = np.full_like(x, np.nan)
    slopes[keep] = dy[keep] / dx[keep]
    h = w * np.abs(dx)
    half = h.sum() / 2.0
    order = [i for i in np.argsort(-np.nan_to_num(slopes, nan=-np.inf)) if keep[i]]
    steps, cum, stop = [], 0.0, None
    for i in order:
        cum += h[i]
        steps.append((i, slopes[i], h[i], cum))
        if stop is None and cum >= half:
            stop = i
            break
    beta1 = slopes[stop]
    beta0 = ybar - beta1 * xbar
    return {"slope": beta1, "intercept": beta0, "centroid": (xbar, ybar),
            "dx": dx, "dy": dy, "slopes": slopes, "h": h, "half": half,
            "order": order, "steps": steps, "stop": stop}


def least_squares(x, y):
    """Ordinary least squares (Legendre-Gauss)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    xbar, ybar = x.mean(), y.mean()
    sxy = np.sum((x - xbar) * (y - ybar))
    sxx = np.sum((x - xbar) ** 2)
    beta1 = sxy / sxx
    return {"slope": beta1, "intercept": ybar - beta1 * xbar,
            "centroid": (xbar, ybar), "sxy": sxy, "sxx": sxx}


def least_absolute_deviations(x, y):
    """Unconstrained L1 regression: minimise sum |y_i - b0 - b1 x_i| (linear program)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    n = len(x)
    A = np.zeros((n, 2 + 2 * n))
    A[:, 0], A[:, 1] = 1.0, x
    A[np.arange(n), 2 + np.arange(n)] = 1.0
    A[np.arange(n), 2 + n + np.arange(n)] = -1.0
    c = np.r_[0.0, 0.0, np.ones(2 * n)]
    bounds = [(None, None)] * 2 + [(0, None)] * (2 * n)
    res = linprog(c, A_eq=A, b_eq=y, bounds=bounds, method="highs")
    b0, b1 = res.x[:2]
    return {"slope": b1, "intercept": b0}


def residuals(fit, x, y):
    return np.asarray(y) - (fit["intercept"] + fit["slope"] * np.asarray(x))


# ---------------------------------------------------------------------------
# Figures: five-point data
# ---------------------------------------------------------------------------
def _limits(x, y):
    dxr, dyr = x.max() - x.min(), y.max() - y.min()
    return ((x.min() - 0.10 * dxr, x.max() + 0.12 * dxr),
            (y.min() - 0.15 * dyr, y.max() + 0.15 * dyr))


def _base(labels, x, y, centroid=None, centroid_label="G"):
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.scatter(x, y, s=70, color=INK, zorder=3)
    for lab, xi, yi in zip(labels, x, y):
        ax.annotate(lab, (xi, yi), xytext=(7, 7), textcoords="offset points",
                    fontsize=15, weight="bold", color=INK)
    if centroid is not None:
        gx, gy = centroid
        ax.scatter([gx], [gy], s=110, facecolors="none", edgecolors=CENTROID,
                   linewidths=2, zorder=4)
        ax.annotate(centroid_label, (gx, gy), xytext=(-24, 6) if centroid_label == "G" else (10, -22),
                    textcoords="offset points", fontsize=15, weight="bold",
                    color=CENTROID)
    xlim, ylim = _limits(x, y)
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_xlabel(X_LABEL)
    ax.set_ylabel(Y_LABEL)
    return fig, ax


def _line_through(ax, point, slope, **kw):
    xlim = ax.get_xlim()
    xs = np.array(xlim)
    ax.plot(xs, point[1] + slope * (xs - point[0]), **kw)
    ax.set_xlim(*xlim)


def _vertical(ax, gx, **kw):
    ylim = ax.get_ylim()
    ax.plot([gx, gx], ylim, **kw)
    ax.set_ylim(*ylim)


def _save(fig, name):
    FIG_DIR.mkdir(exist_ok=True)
    fig.savefig(FIG_DIR / name)
    plt.close(fig)
    return FIG_DIR / name


def rotation_figures(labels, x, y, fit, prefix, centroid_label):
    """Step 0 (vertical), then one figure per alignment until the stop."""
    files = []
    G = fit["centroid"]
    style = dict(color=BLUE, linestyle="--", linewidth=2)
    fig, ax = _base(labels, x, y, G, centroid_label)
    _vertical(ax, G[0], **style)
    files.append(_save(fig, prefix[0]))
    for k, (i, s, _, _) in enumerate(fit["steps"], start=1):
        fig, ax = _base(labels, x, y, G, centroid_label)
        _line_through(ax, G, s, **style)
        files.append(_save(fig, prefix[k]))
    return files


def five_point_figures(labels, x, y, w):
    files = []
    bos = boscovich_laplace(x, y)
    lap = boscovich_laplace(x, y, w)
    ls = least_squares(x, y)

    fig, ax = _base(labels, x, y, bos["centroid"])
    files.append(_save(fig, "five_points_centroid.png"))

    files += rotation_figures(labels, x, y, bos, [
        "simple_rot_step0_vertical.png",
        "simple_rot_step1_G_to_E.png",
        "simple_rot_step2_G_to_A.png"], "G")

    files += rotation_figures(labels, x, y, lap, [
        "weighted_centroid_1.png",
        "weighted_centroid_2.png",
        "weighted_centroid_3.png"], r"$G^{(w)}$")

    fig, ax = _base(labels, x, y, ls["centroid"])
    _line_through(ax, ls["centroid"], ls["slope"], color=ORANGE, linewidth=2)
    files.append(_save(fig, "l2_fitted_line.png"))
    return files


# ---------------------------------------------------------------------------
# Outlier experiment
# ---------------------------------------------------------------------------
OUTLIER_X = np.arange(1, 8, dtype=float)
OUTLIER_BASE_Y = np.array([3, 4, 5, 6, 7, 9, 8], dtype=float)
OUTLIER_STEPS = {"S0": 9.0, "S1": 19.0, "S2": 109.0}
OUTLIER_FILES = {"S0": "l1_vs_l2_first.png", "S1": "l1_vs_l2_second.png",
                 "S2": "l1_vs_l2_third.png"}


def outlier_data(step):
    y = OUTLIER_BASE_Y.copy()
    y[5] = OUTLIER_STEPS[step]
    return OUTLIER_X, y


def outlier_fits(step):
    x, y = outlier_data(step)
    return {"Boscovich (through centroid)": boscovich_laplace(x, y),
            "L1 (least absolute deviations)": least_absolute_deviations(x, y),
            "L2 (least squares)": least_squares(x, y)}


def outlier_figures():
    files = []
    styles = {"L1 (least absolute deviations)": dict(color=BLUE, linestyle="-", linewidth=2.2),
              "Boscovich (through centroid)": dict(color=AQUA, linestyle=(0, (6, 3)), linewidth=2.2),
              "L2 (least squares)": dict(color=ORANGE, linestyle="-.", linewidth=2.2)}
    for step in OUTLIER_STEPS:
        x, y = outlier_data(step)
        fits = outlier_fits(step)
        fig, ax = plt.subplots(figsize=(7, 4.6))
        ax.grid(True, color=GRID, linewidth=0.8)
        ax.set_axisbelow(True)
        ax.scatter(x, y, s=55, color=INK, zorder=3, label="Data")
        xx = np.linspace(0.5, 7.5, 50)
        for name in ["L1 (least absolute deviations)", "Boscovich (through centroid)", "L2 (least squares)"]:
            f = fits[name]
            ax.plot(xx, f["intercept"] + f["slope"] * xx, label=name, **styles[name])
        top = max(y.max(), 12) * 1.08
        ax.set_ylim(min(-1, (fits["L2 (least squares)"]["intercept"] + fits["L2 (least squares)"]["slope"] * 0.5)) - 1, top)
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.legend(loc="upper left", frameon=False)
        files.append(_save(fig, OUTLIER_FILES[step]))
    return files


# ---------------------------------------------------------------------------
# Figures: globes
# ---------------------------------------------------------------------------
GLOBE_SITES = [  # (paper file, name, lon, lat)
    ("globe_lapland.png", "Lapland", 24.0, 66.5),
    ("globe_paris.png", "Paris", 2.35, 48.85),
    ("globe_rome.png", "Rome", 12.5, 41.9),
    ("globe_cape_of_good_hope.png", "Cape of Good Hope", 18.4, -33.92),
    ("globe_quitos.png", "Quito", -78.5, 0.0),
]
FLATTENING = 0.05  # exaggerated (true value about 1/298) so the shape is visible


def _globe(highlight=None):
    R, Rp = 1.0, 1.0 - FLATTENING
    u = np.linspace(0, 2 * np.pi, 80)
    v = np.linspace(-np.pi / 2, np.pi / 2, 80)
    U, V = np.meshgrid(u, v)
    fig = plt.figure(figsize=(7, 7))
    ax = fig.add_subplot(111, projection="3d")
    ax.plot_surface(R * np.cos(V) * np.cos(U), R * np.cos(V) * np.sin(U),
                    Rp * np.sin(V), color="#cde2fb", alpha=0.18,
                    edgecolor="#9a9890", linewidth=0.15)
    phi = np.linspace(-np.pi / 2, np.pi / 2, 200)
    for _, name, lon, lat in GLOBE_SITES:
        on = highlight is None or name == highlight
        colour = BLUE if on else "#898781"
        L = np.radians(lon)
        ax.plot(R * np.cos(phi) * np.cos(L), R * np.cos(phi) * np.sin(L),
                Rp * np.sin(phi), color=colour, linewidth=1.8 if on else 0.8)
        la = np.radians(lat)
        ax.scatter(R * np.cos(la) * np.cos(L), R * np.cos(la) * np.sin(L),
                   Rp * np.sin(la), s=70 if on else 30, color=colour,
                   edgecolor=INK, depthshade=False)
        if on:
            ax.text(1.08 * np.cos(la) * np.cos(L), 1.08 * np.cos(la) * np.sin(L),
                    1.08 * Rp * np.sin(la), name, fontsize=12, color=INK)
    ax.set_box_aspect((1, 1, 1 - FLATTENING))
    ax.set_xlim(-1, 1); ax.set_ylim(-1, 1); ax.set_zlim(-1, 1)
    ax.view_init(elev=18, azim=-20)
    ax.set_axis_off()
    return fig


def globe_figures():
    files = []
    for fname, name, _, _ in GLOBE_SITES:
        files.append(_save(_globe(name), fname))
    files.append(_save(_globe(None), "globe_five_points.png"))
    return files


# ---------------------------------------------------------------------------
# Text report with every number used in the paper's tables
# ---------------------------------------------------------------------------
def report(labels, locations, x, y, w):
    out = []
    p = out.append
    p("# Numbers for the paper's tables\n")
    p("All values computed from data/boscovich_dataset.json (scaled: x = 10^4 sin^2(theta)/1000, y = toises/1000).\n")

    p("## Data\n")
    p("| Label | Location | x | y | Laplace weight (deg) |")
    p("|---|---|---|---|---|")
    for lab, loc, xi, yi, wi in zip(labels, locations, x, y, w):
        p(f"| {lab} | {loc} | {xi:.3f} | {yi:.3f} | {wi:.2f} |")

    for title, fit in [("Boscovich (unweighted)", boscovich_laplace(x, y)),
                       ("Laplace (weighted by arc span)", boscovich_laplace(x, y, w))]:
        gx, gy = fit["centroid"]
        p(f"\n## {title}\n")
        p(f"Centroid: ({gx:.3f}, {gy:.3f})\n")
        p("| Point | dx | dy | slope dy/dx | weight x abs(dx) |")
        p("|---|---|---|---|---|")
        for i, lab in enumerate(labels):
            p(f"| {lab} | {fit['dx'][i]:+.3f} | {fit['dy'][i]:+.3f} | {fit['slopes'][i]:+.3f} | {fit['h'][i]:.3f} |")
        p(f"\nTotal {fit['h'].sum():.3f}; half {fit['half']:.3f}\n")
        p("Order of alignment (largest slope first) and running total:\n")
        for i, s, h, c in fit["steps"]:
            p(f"- {labels[i]}: slope {s:+.4f}, add {h:.3f}, cumulative {c:.3f}")
        p(f"\nStop at {labels[fit['stop']]}. Fitted line: y = {fit['intercept']:.3f} + {fit['slope']:.4f} x")
        p(f"In toises: y = {1000*fit['intercept']:.0f} + {10000*fit['slope']:.0f} sin^2(theta)")
        r = residuals(fit, x, y)
        wt = np.ones_like(x) if title.startswith("Boscovich") else w
        p(f"Weighted sum of residuals {np.sum(wt*r):+.4f}; weighted sum of |residuals| {np.sum(wt*np.abs(r)):.4f}")

    ls = least_squares(x, y)
    p("\n## Least squares (L2)\n")
    p(f"Centroid: ({ls['centroid'][0]:.3f}, {ls['centroid'][1]:.3f}); Sxy = {ls['sxy']:.3f}; Sxx = {ls['sxx']:.3f}")
    p(f"Fitted line: y = {ls['intercept']:.3f} + {ls['slope']:.4f} x")
    r = residuals(ls, x, y)
    p("| Point | fitted | residual |")
    p("|---|---|---|")
    for lab, yi, ri in zip(labels, y, r):
        p(f"| {lab} | {yi-ri:.3f} | {ri:+.3f} |")
    p(f"\nSum of squared residuals: {np.sum(r**2):.4f}")

    lad = least_absolute_deviations(x, y)
    p("\n## Unconstrained L1 (for comparison)\n")
    p(f"y = {lad['intercept']:.3f} + {lad['slope']:.4f} x; sum |r| = {np.abs(residuals(lad, x, y)).sum():.4f}")

    p("\n## Outlier experiment\n")
    p("| Step | Outlier | Method | Fitted line | Total error |")
    p("|---|---|---|---|---|")
    for step in OUTLIER_STEPS:
        xs, ys = outlier_data(step)
        for name, f in outlier_fits(step).items():
            r = residuals(f, xs, ys)
            err = (f"SSR = {np.sum(r**2):.2f}" if name.startswith("L2")
                   else f"sum abs(r) = {np.abs(r).sum():.2f}")
            p(f"| {step} | (6, {OUTLIER_STEPS[step]:.0f}) | {name} | "
              f"y = {f['intercept']:.2f} + {f['slope']:.2f}x | {err} |")
    return "\n".join(out) + "\n"


def main():
    labels, locations, x, y, w = load_data()
    RES_DIR.mkdir(exist_ok=True)
    text = report(labels, locations, x, y, w)
    (RES_DIR / "paper_numbers.md").write_text(text, encoding="utf-8")
    files = five_point_figures(labels, x, y, w) + outlier_figures() + globe_figures()
    print(text)
    print("Figures written:")
    for f in files:
        print("  ", f.relative_to(ROOT))


if __name__ == "__main__":
    main()
