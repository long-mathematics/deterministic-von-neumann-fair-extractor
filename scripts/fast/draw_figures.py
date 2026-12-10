#!/usr/bin/env python3
"""Rebuild the fair-extraction figures with NumPy and Matplotlib."""

import argparse
from pathlib import Path
import sys

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
from matplotlib import font_manager as fm, ticker as tk
from matplotlib.patches import FancyBboxPatch
import matplotlib.pyplot as plt

from verify_fast import START, START_L

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "splicing"))
from startup32 import WITNESS

# Use Inter if installed and fall back to the standard Matplotlib font.
FONT = "Inter" if any(f.name == "Inter" for f in fm.fontManager.ttflist) else "DejaVu Sans"


def side(x, y):
    """One orientation of the section 7 upper bound, before reflecting p and q."""
    d = sum(x**k for k in range(16))
    startup = sum(
        c * x ** (START_L + k) * y ** (1 + m - k) for (m, k), (_, c) in START.items() if c
    )
    return (
        startup
        + x**16 * (1 + y + 13 * y**2) / d
        + 78 * x**16 * y**15 / d
        + 16 * x**32 * y**14 / d**2
    )


def fast(x):
    return side(x, 1 - x) + side(1 - x, x)


def earlier_rules(x):
    """Full read schedules from the critical splicing note, evaluated numerically.

    For a schedule k_L after the first change, sum its successive differences
    times P(L >= ell) = p**ell + q**ell. The smallest input is 0.001.
    """
    r = np.minimum(x, 1 - x)
    assert r.min() >= 0.000999
    b = 0.37752462975
    heights = [0] + [len(row) - 1 for row in WITNESS]
    previous = (0, 0)
    affine, uniform = np.zeros_like(r), np.zeros_like(r)
    for ell in range(1, 40001):
        current = (
            int(b * ell + 2.5) if ell >= 4 else 0,
            heights[ell] if ell < 32 else (8 * ell // 19 if ell <= 80 else int(b * ell + 3.5)),
        )
        if current != previous:
            subset = r * ell < 39
            surviving = np.exp(np.log1p(-r[subset]) * ell) + r[subset] ** ell
            affine[subset] += (current[0] - previous[0]) * surviving
            uniform[subset] += (current[1] - previous[1]) * surviving
            previous = current
    return affine, uniform


def plot_comparison(out, vector):
    x = np.unique(
        np.r_[
            np.linspace(0.001, 0.999, 3001),
            [0.25, 0.5, 0.75, 0.1, 0.2, 0.3, 0.4, 0.05, 0.01],
            np.geomspace(0.001, 0.11, 300),
            1 - np.geomspace(0.001, 0.11, 300),
        ]
    )
    q = 1 - x
    v = 1 / (x * q)
    bound = v - 1
    a, u = earlier_rules(x)
    a += bound
    u += bound
    h = -1 / (x * np.log2(x) + q * np.log2(q))
    # First-bit survival sum for streaming Elias, factored by binary digits.
    e = np.prod([1 + x ** (2**j) + q ** (2**j) for j in range(17)], axis=0)
    f = fast(x)
    peak = x[np.argmax(f[: len(f) // 2])]
    ff = fast(0.5)
    assert f.max() < 0.0967 and 0.0377395 < ff < 0.037740
    navy = "#152c41"
    muted = "#485f73"
    grid = "#d5e1e9"
    blue = "#3554cc"
    green = "#007864"
    fastcol = "#c93920"
    berry = "#a1357b"
    gray = "#637488"
    gold = "#96600c"
    mpl.rcParams.update(
        {
            "font.family": FONT,
            "axes.unicode_minus": True,
            "font.size": 12,
            "text.color": navy,
            "axes.labelcolor": navy,
            "axes.edgecolor": grid,
            "xtick.color": muted,
            "ytick.color": muted,
            "svg.fonttype": "path",
            "path.simplify": False,
            "svg.hashsalt": "fair-coin",
        }
    )
    fig = plt.figure(figsize=(13.1, 13.30), facecolor="#ffffff")

    def write(x, y, t, size=12, color=navy, bold=False, **kw):
        return fig.text(
            x,
            y,
            t,
            fontsize=size,
            weight=("bold" if bold else "normal"),
            va="center",
            color=color,
            **kw,
        )

    write(0.065, 0.959, "How many flips for one fair bit?", 28, bold=True)
    write(
        0.067,
        0.916,
        "After the first change, the fast extractor needs fewer than 0.0967 extra flips on average at every bias.",
        13.1,
        muted,
    )
    ax = fig.add_axes([0.071, 0.469, 0.89, 0.351])
    bot = fig.add_axes([0.071, 0.134, 0.89, 0.219])
    for z in (ax, bot):
        z.set_xlim(0, 1)
        z.set_xticks(np.linspace(0, 1, 11))
        z.set_xticklabels(["0"] + ["0." + str(i) for i in range(1, 10)] + ["1"])
        z.tick_params(axis="both", length=0, pad=8, labelsize=11)
        z.grid(axis="y", linewidth=0.78, color=grid)
        z.grid(axis="x", linewidth=0.62, color="#e3ecf0")
        z.set_axisbelow(True)
        for edge in z.spines.values():
            edge.set_visible(False)
        z.set_yscale("log")
        z.yaxis.set_minor_locator(tk.NullLocator())
        z.yaxis.set_major_formatter(tk.StrMethodFormatter("{x:g}"))
    ax.set_ylim(0.025, 22)
    ax.set_yticks([0.03, 0.05, 0.1, 0.2, 0.3, 0.5, 1, 2, 4, 8, 16])
    ax.axhspan(0.025, 1, color="#eff9f6", zorder=-4)
    main_heading = write(0.070, 0.874, "1    Extra flips after the first change", 16.7, bold=True)
    write(0.961, 0.874, "Unknown bias   /   Lower is better", 11.5, muted, ha="right")
    styles = [
        (navy, "-", 2.2),
        (blue, "-", 2.6),
        (green, (0, (5.5, 1.7)), 2.55),
        (berry, (0, (1.4, 1.6)), 2.5),
        (fastcol, "-", 3.25),
        (gold, (0, (5, 1.5, 1.4, 1.5)), 2.5),
        (gray, (0, (2, 1.5)), 2.45),
    ]

    def line(z, data, i):
        c, ls, lw = styles[i]
        if i in [0, 3, 4] and z is ax:
            xx = np.r_[0, x, 1]
            end = {0: 1, 3: 0.5, 4: 1 / 16}[i]
            data = np.r_[end, data, end]
        else:
            xx = x
        lk = z.plot(
            xx, data, color=c, ls=ls, lw=lw if z is ax else lw * 0.9, solid_capstyle="round"
        )[0]
        return lk

    handles = [
        line(ax, data, i)
        for i, data in enumerate([np.ones_like(v), a - bound, u - bound, e - bound, f])
    ]
    leg = fig.legend(
        handles,
        [
            "Von Neumann",
            "Affine (D = 3.5)",
            "Uniform ceiling",
            "Streaming Elias, first bit",
            "Fast (upper bound)",
        ],
        loc="center",
        bbox_to_anchor=(0.515, 0.844),
        frameon=False,
        ncol=5,
        handlelength=2.4,
        handletextpad=0.5,
        columnspacing=1.48,
        fontsize=11.7,
    )
    leg.get_texts()[4].set_weight("bold")
    leg.get_texts()[4].set_color(fastcol)
    for c, r in [(blue, 0.3200690776), (green, 0.232272182075)]:
        for j in [r, 1 - r]:
            ax.plot(
                j,
                1,
                "o",
                color=c,
                markersize=8,
                markeredgewidth=1.35,
                markeredgecolor="white",
                zorder=5,
            )
            dx = (0.007 if c == green else 0.006) * (1 if j < 0.5 else -1)
            ax.text(
                j + dx,
                1.28,
                f"{j:.4f}",
                ha="center",
                va="center",
                fontsize=10.7,
                color=c,
                weight="bold",
                bbox=dict(facecolor="white", edgecolor="none", pad=1),
            )
    k = np.argmin(abs(x - 0.5))
    # Center table, positioned in the empty area above the baseline.
    ax.add_patch(
        FancyBboxPatch(
            (0.342, 0.615),
            0.316,
            0.371,
            boxstyle="round,pad=0.007,rounding_size=0.012",
            transform=ax.transAxes,
            facecolor="white",
            edgecolor="#dae4ec",
            lw=0.9,
            zorder=3,
            mutation_aspect=2.2,
        )
    )

    def textrow(y0, txt, col, num=None, total=None, bold=False):
        for xi, st, ha in [(0.354, txt, "left"), (0.546, num, "right"), (0.646, total, "right")]:
            ax.text(
                xi,
                y0,
                st,
                ha=ha,
                va="center",
                transform=ax.transAxes,
                zorder=5,
                fontsize=10.85,
                weight="bold" if bold else "normal",
                color=col,
            )

    textrow(0.956, "At p = 0.5", navy, "Extra", "Total", True)
    ax.plot([0.354, 0.646], [0.921, 0.921], lw=0.9, c=grid, transform=ax.transAxes, zorder=4)
    for j, (lbl, col, dt) in enumerate(
        [
            ("Von Neumann", navy, 1),
            ("Affine", blue, a[k] - 3),
            ("Streaming Elias", berry, e[k] - 3),
            ("Uniform ceiling", green, u[k] - 3),
            ("Fast bound", fastcol, ff),
        ]
    ):
        textrow(0.886 - 0.060 * j, lbl, col, f"{dt:.5f}", f"{dt + 3:.5f}", j == 4)
    for xx in (peak, 0.5, 1 - peak):
        yy = fast(xx)
        ax.plot(
            xx,
            yy,
            "o",
            color=fastcol,
            markersize=8.2,
            markeredgewidth=1.45,
            markeredgecolor="white",
            zorder=6,
        )
        ax.text(
            xx,
            yy * 1.32,
            f"{yy:.5f}",
            fontsize=11.35,
            color=fastcol,
            ha="center",
            va="center",
            weight="bold",
            bbox=dict(facecolor="#eff9f6", edgecolor="none", pad=0.55),
        )
    bot.set_ylim(0.91, 52)
    bot.set_yticks([1, 2, 3, 4, 6, 10, 20, 40])
    write(0.070, 0.408, "2    Total input flips per fair bit", 16.7, bold=True)
    write(0.961, 0.408, "Same five rules, plus two benchmarks", 11.5, muted, ha="right")
    for i, cost in enumerate([v, a, u, e, bound + f]):
        line(bot, cost, i)
    t0 = line(bot, v / 2, 5)
    t1 = line(bot, h, 6)
    fig.legend(
        [t0, t1],
        ["Known bias, threshold rule", "Shannon limit, long-run average"],
        loc="center",
        bbox_to_anchor=(0.516, 0.379),
        frameon=False,
        ncol=2,
        handlelength=3.0,
        handletextpad=0.58,
        columnspacing=2.6,
        fontsize=12.4,
    )
    write(0.516, 0.086, "Probability of heads, p", 12.5, navy, True, ha="center")
    write(
        0.069,
        0.052,
        "The shaded region shows savings over von Neumann. Both vertical scales are logarithmic. Labels are rounded.",
        10.95,
        muted,
    )
    write(
        0.069,
        0.030,
        "The fast curve bounds both versions of the 16-flip rule. The earlier affine and uniform rules use their full schedules.",
        10.95,
        muted,
    )
    fig.savefig(out / "fair-bit-comparison.png", dpi=190, facecolor="white")
    if vector:
        fig.savefig(
            out / "fair-bit-comparison.svg",
            facecolor="white",
            metadata={
                "Title": "How many flips for one fair bit?",
                "Description": "Unknown-bias overhead and total expected input cost. The fast extractor has a proved upper bound below 0.0967 extra flips for every bias.",
            },
        )
    # Reuse the first panel at full width on the repository landing page.
    for item in fig.texts:
        if item.get_position()[1] <= 0.42:
            item.set_visible(False)
    main_heading.set_text("Extra flips after the first change")
    write(0.516, 0.425, "Probability of heads, p", 12.5, navy, True, ha="center")
    fig.savefig(
        out / "extra-flips.png",
        dpi=165,
        facecolor="white",
        bbox_inches=mpl.transforms.Bbox.from_extents(0.14, 13.30 * 0.400, 13.0, 13.30 * 0.905),
    )
    plt.close(fig)


def plot_note(out):
    """Compact figure for page 1 of the proof."""
    mpl.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42, "font.size": 10.4})
    x = np.linspace(0, 1, 5001)
    y = fast(x)

    g = "#007168"
    n = "#1A3552"
    muted = "#4B6377"
    fig, ax = plt.subplots(figsize=(8, 2.55))
    fig.subplots_adjust(left=0.074, bottom=0.204, right=0.966, top=0.946)
    ax.set_ylim(0, 1.09)
    ax.set_xlim(0, 1)
    ax.set_xticks([0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    ax.set_xticklabels(["0", ".1", ".2", ".3", ".4", ".5", ".6", ".7", ".8", ".9", "1"])
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1])
    ax.set_yticklabels(["0", "0.2", "0.4", "0.6", "0.8", "1"])
    ax.grid(axis="y", color="#dbe7eb", lw=0.7)
    ax.tick_params(length=0, pad=6, colors=muted)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.axhline(1, color=n, lw=2)
    ax.plot(x, y, lw=2.5, c=g)
    ax.fill_between(x, y, color="#d9f2eb")
    ax.text(
        0.5, 0.925, "von Neumann    1.000 extra flip", ha="center", va="top", weight="bold", color=n
    )
    ax.text(
        0.5,
        0.385,
        "Modified 16-flip rule    upper bound below 0.0967",
        ha="center",
        va="center",
        color=g,
        weight="bold",
    )
    ax.plot([0.5], [y[len(y) // 2]], "o", ms=5.5, c=g)
    ax.text(0.5, 0.175, "0.03774", ha="center", va="bottom", color=g, fontsize=9.8)
    ax.set_xlabel("Probability of zero,  p", color=n, labelpad=4)
    fig.savefig(out / "fast-overhead.pdf", metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parents[2] / "figures")
    parser.add_argument(
        "--svg", action="store_true", help="also export the full comparison in vector format"
    )
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    plot_note(args.out)
    plot_comparison(args.out, args.svg)
