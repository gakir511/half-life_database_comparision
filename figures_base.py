"""
figures_base.py
───────────────
Ratio plots for the base sample only: matched, directly measured half-life,
and beta-minus as the ONLY decay mode NuBase lists (beta-delayed channels such
as B-n are allowed; any competing mode such as alpha or EC excludes it).

Both half-lives are TOTAL half-lives: Marketin's T_1/2 column
(the total beta-decay half-life), and NuBase's ground-state half-life over all
decay modes.

  fig_base_A.png   ratio vs mass number A
  fig_base_N.png   ratio vs neutron number N, magic numbers marked
  fig_base_Z.png   ratio vs proton number Z, magic numbers marked
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from figures import load, BLUE, INK, REF, ORANGE

MAGIC = [8, 20, 28, 50, 82, 126]
LABEL = (r"Beta-minus decay only:  NuBase2020 $T_{1/2}$ / Marketin $T_{1/2}$")
WINDOW = 2   # moving-average half-width, in units of N or Z


def moving_average(x, r, width=WINDOW):
    """Moving average of log10(ratio) over x ± width, i.e. a running geometric
    mean. Averaging in log space stops a few extreme ratios dominating."""
    logr = np.log10(r)
    xs = np.arange(x.min(), x.max() + 1)
    avg = [logr[np.abs(x - c) <= width].mean()
           if (np.abs(x - c) <= width).sum() >= 5 else np.nan for c in xs]
    return xs, 10 ** np.array(avg)


def plot(base, col, xlabel, path, magic=True):
    x = base[col].to_numpy()
    r = base["ratio"].to_numpy()
    fig, ax = plt.subplots(figsize=(11, 5.6))
    if magic:
        for m in MAGIC:
            if x.min() - 2 <= m <= x.max() + 2:
                ax.axvline(m, color=ORANGE, linewidth=1.2, alpha=0.45, zorder=1)
    ax.scatter(x, r, s=12, alpha=0.5, color=BLUE, linewidths=0, zorder=3,
               label=f"Nuclei (N = {len(base)})")
    if magic:
        xs, avg = moving_average(x, r)
        ax.plot(xs, avg, color=INK, linewidth=2, zorder=4,
                label=f"Moving average (geometric mean, ±{WINDOW})")
    ax.axhline(1.0, color=REF, linewidth=1.2, linestyle="--", zorder=2,
               label="Ratio = 1")
    ax.set_yscale("log")
    ax.set_xlabel(xlabel, fontsize=11)
    ax.set_ylabel(r"$T_{1/2}^{\rm exp} \;/\; T_{1/2}^{\rm theo}$", fontsize=12)
    ax.grid(True, which="both", linestyle=":", linewidth=0.5, alpha=0.5)
    ax.legend(fontsize=9, loc="lower right")
    ax.text(0.01, 0.98, LABEL, transform=ax.transAxes, fontsize=9, color=INK,
            va="top", ha="left",
            bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#c1c9cd"))
    if magic:
        ax.text(0.99, -0.13, "orange lines: magic numbers", fontsize=8.5,
                color=INK, transform=ax.transAxes, ha="right")
    fig.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(fig)
    print(f"saved {path}")


def plot_vs_halflife(base, path="fig_base_T.png"):
    """Ratio against the NuBase measured half-life."""
    t = base["T_half_exp"].to_numpy()
    r = base["ratio"].to_numpy()
    fig, ax = plt.subplots(figsize=(11, 5.6))
    ax.scatter(t, r, s=12, alpha=0.5, color=BLUE, linewidths=0, zorder=3,
               label=f"Nuclei (N = {len(base)})")

    ax.axhline(1.0, color=REF, linewidth=1.2, linestyle="--", zorder=2,
               label="Ratio = 1")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("NuBase measured half-life  [s]", fontsize=11)
    ax.set_ylabel(r"$T_{1/2}^{\rm exp} \;/\; T_{1/2}^{\rm theo}$", fontsize=12)
    ax.grid(True, which="both", linestyle=":", linewidth=0.5, alpha=0.5)
    ax.legend(fontsize=9, loc="lower right")
    ax.text(0.01, 0.98, LABEL, transform=ax.transAxes, fontsize=9, color=INK,
            va="top", ha="left",
            bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#c1c9cd"))
    fig.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(fig)
    print(f"saved {path}")


def main():
    base = load()
    base = base[base["bminus_only"]].copy()
    base["N"] = base["A"] - base["Z"]
    print(f"base sample: {len(base)}")
    plot(base, "A", "Mass number  A", "fig_base_A.png", magic=False)
    plot(base, "N", "Neutron number  N", "fig_base_N.png")
    plot(base, "Z", "Proton number  Z", "fig_base_Z.png")
    plot_vs_halflife(base)

    # Where do the big excursions sit? Median log ratio near each magic number.
    lr = np.log10(base["ratio"])
    for col in ("N", "Z"):
        print(f"\n{col}: median ratio just below / at / just above magic numbers")
        for m in MAGIC:
            def med(lo, hi):
                s = lr[(base[col] >= lo) & (base[col] <= hi)]
                return f"{10**s.median():6.2f} (n={len(s):3d})" if len(s) else "   -        "
            print(f"  {m:4d}: below {med(m-3, m-1)}   at {med(m, m)}   above {med(m+1, m+3)}")


if __name__ == "__main__":
    main()
