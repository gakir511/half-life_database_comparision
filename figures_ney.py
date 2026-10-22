"""
figures_ney.py
──────────────
Ratio plots of NuBase against the Ney, Engel & Schunck table, with the same
cleaning as figures_base.py: NuBase ground state, directly measured half-life
(no '#' systematics), and beta-minus as the ONLY decay mode NuBase lists
(beta-delayed channels such as B-n are allowed). No neutron-emission cut.

NuBase is matched to Ney directly, not through the Marketin sample, so a nucleus
missing from Marketin is not lost here.

Both half-lives are TOTAL half-lives: Ney's Half-Life column (Gamow-Teller plus
first-forbidden), and NuBase's ground-state half-life over all decay modes.

Ney only covers Z = 20-110 on the neutron-rich side, starting a few neutrons
from stability, so light nuclei and the nuclei closest to stability are absent.

Every figure is made twice. The plain version draws all nuclei in one colour.
The "_sets" version keeps the same nuclei but colours Ney's "suspicious" set
(Str flag starting with 'S') and "random" sample set (Str flag starting with
'R') separately, each with its own legend entry.

  fig_ney_A.png   ratio vs mass number A
  fig_ney_N.png   ratio vs neutron number N, magic numbers marked
  fig_ney_Z.png   ratio vs proton number Z, magic numbers marked
  fig_ney_T.png   ratio vs NuBase measured half-life
  fig_ney_*_sets.png   the same four, with the suspicious and random sets coloured
  halflife_ney_comparison.csv   the matched sample with both half-lives
"""

import re

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from halflife import parse_nubase, compute_ratio
from figures import BLUE, INK, REF, ORANGE, VERM, GREEN
from figures_base import moving_average, MAGIC, WINDOW

LABEL = (r"Beta-minus decay only:  NuBase2020 $T_{1/2}$ / Ney $T_{1/2}$")
YLIM = (1e-4, 1e7)   # points beyond this are drawn as arrows on the edge


# ──────────────────────────────────────────────────────────────────────────────
# Ney_halflives.txt: whitespace table. Comment lines begin with '#', but the
# column-name line ("ID Z N Str ...") is NOT commented and must be skipped.
# Each data row starts with a running index, so 14 fields (0-indexed):
#   0 index  1 ID  2 Z  3 N  4 Str  5 Z-Blk  6 N-Blk  7 2KP  8 Energy
#   9 beta_2  10 Q-value [MeV]  11 Half-Life [s]  12 FF%  13 sigma_r
# There are no placeholder half-lives (unlike Marketin's 1e+100).
# ──────────────────────────────────────────────────────────────────────────────
def parse_ney(path="Ney_halflives.txt"):
    records = []
    with open(path, "r") as fh:
        for raw in fh:
            cols = raw.split()
            if not cols or cols[0].startswith("#") or cols[0] == "ID":
                continue
            Z, N = int(cols[2]), int(cols[3])
            records.append({
                "ID": cols[1],
                "Z": Z,
                "A": Z + N,
                "Str": cols[4],
                "suspicious": cols[4].startswith("S"),
                "random": cols[4].startswith("R"),
                "Q_ney": float(cols[10]),
                "T_half_theo": float(cols[11]),
                "FF_percent": float(cols[12]),
                "sigma_r": float(cols[13]),
            })
    df = pd.DataFrame(records)
    print(f"Ney:      {len(df)} entries loaded.")
    return df


def off_scale_label(base, off):
    """Legend text naming each off-scale nucleus and its ratio,
    e.g. 'Off scale: 60Fe (ratio 1.66 x 10^11)'."""
    parts = []
    for nid, r in zip(base["ID"].to_numpy()[off], base["ratio"].to_numpy()[off]):
        e = int(np.floor(np.log10(r)))
        m = re.match(r"(\d+)(\D+)", nid)
        name = rf"$^{{{m.group(1)}}}${m.group(2)}" if m else nid
        parts.append(rf"{name} (ratio {r / 10**e:.2f}$\times10^{{{e}}}$)")
    return "Off scale: " + "; ".join(parts)


def scatter_sets(ax, base, x, sets=False):
    """Scatter the ratio against x. With sets=True, Ney's suspicious and random
    sets are coloured separately. Points beyond YLIM are drawn as arrows on the
    axis edge."""
    r = base["ratio"].to_numpy()
    rc = np.clip(r, YLIM[0] * 1.6, YLIM[1] / 1.6)
    off = r != rc
    on = ~off
    sus = base["suspicious"].to_numpy() & sets
    rnd = base["random"].to_numpy() & sets
    rest = ~sus & ~rnd
    ax.scatter(x[rest & on], r[rest & on], s=12, alpha=0.5, color=BLUE,
               linewidths=0, zorder=3, label=f"Nuclei (N = {rest.sum()})")
    if sets:
        ax.scatter(x[sus & on], r[sus & on], s=14, alpha=0.7, color=VERM,
                   linewidths=0, zorder=3,
                   label=f"Ney suspicious set (N = {sus.sum()})")
        ax.scatter(x[rnd & on], r[rnd & on], s=16, alpha=0.85, color=GREEN,
                   linewidths=0, zorder=3,
                   label=f"Ney random set (N = {rnd.sum()})")
    for xi, ri, yi, si, ni in zip(x[off], r[off], rc[off], sus[off], rnd[off]):
        ax.scatter(xi, yi, marker="^" if ri > 1 else "v", s=40,
                   color=VERM if si else GREEN if ni else BLUE, zorder=5)
    if off.any():
        ax.scatter([], [], marker="^", s=40, color=INK,
                   label=off_scale_label(base, off))


def plot(base, col, xlabel, path, magic=True, sets=False):
    x = base[col].to_numpy()
    r = base["ratio"].to_numpy()
    fig, ax = plt.subplots(figsize=(11, 5.6))
    if magic:
        for m in MAGIC:
            if x.min() - 2 <= m <= x.max() + 2:
                ax.axvline(m, color=ORANGE, linewidth=1.2, alpha=0.45, zorder=1)
    scatter_sets(ax, base, x, sets)
    if magic:
        xs, avg = moving_average(x, r)
        ax.plot(xs, avg, color=INK, linewidth=2, zorder=4,
                label=f"Moving average, all nuclei (geometric mean, ±{WINDOW})")
    ax.axhline(1.0, color=REF, linewidth=1.2, linestyle="--", zorder=2,
               label="Ratio = 1")
    ax.set_yscale("log")
    ax.set_ylim(*YLIM)
    ax.set_xlabel(xlabel, fontsize=11)
    ax.set_ylabel(r"$T_{1/2}^{\rm exp} \;/\; T_{1/2}^{\rm Ney}$", fontsize=12)
    ax.grid(True, which="both", linestyle=":", linewidth=0.5, alpha=0.5)
    ax.legend(fontsize=9, loc="upper center", bbox_to_anchor=(0.5, -0.11),
              ncol=3, frameon=False)
    ax.text(0.0, 1.015, LABEL, transform=ax.transAxes, fontsize=9, color=INK,
            va="bottom", ha="left",
            bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#c1c9cd"))
    if magic:
        ax.text(0.99, 0.02, "orange lines: magic numbers", fontsize=8.5,
                color=INK, transform=ax.transAxes, ha="right")
    fig.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(fig)
    print(f"saved {path}")


def plot_vs_halflife(base, path, sets=False):
    """Ratio against the NuBase measured half-life (cf. fig_base_T.png for
    Marketin)."""
    t = base["T_half_exp"].to_numpy()
    fig, ax = plt.subplots(figsize=(11, 5.6))
    scatter_sets(ax, base, t, sets)
    ax.axhline(1.0, color=REF, linewidth=1.2, linestyle="--", zorder=2,
               label="Ratio = 1")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(*YLIM)
    ax.set_xlabel("NuBase measured half-life  [s]", fontsize=11)
    ax.set_ylabel(r"$T_{1/2}^{\rm exp} \;/\; T_{1/2}^{\rm Ney}$", fontsize=12)
    ax.grid(True, which="both", linestyle=":", linewidth=0.5, alpha=0.5)
    ax.legend(fontsize=9, loc="upper center", bbox_to_anchor=(0.5, -0.11),
              ncol=3, frameon=False)
    ax.text(0.0, 1.015, LABEL, transform=ax.transAxes, fontsize=9, color=INK,
            va="bottom", ha="left",
            bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#c1c9cd"))
    fig.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(fig)
    print(f"saved {path}")


def main():
    nb = parse_nubase()
    nb = nb[nb["bminus_only"] & ~nb["extrapolated"]]
    print(f"NuBase beta-minus only, measured: {len(nb)}")
    base = compute_ratio(parse_ney(), nb)
    base["N"] = base["A"] - base["Z"]
    print(f"base sample: {len(base)}  (suspicious set: {base['suspicious'].sum()}, "
          f"random set: {base['random'].sum()})")

    base.sort_values(["Z", "A"]).to_csv("halflife_ney_comparison.csv", index=False)
    for sets, suffix in ((False, ""), (True, "_sets")):
        plot(base, "A", "Mass number  A", f"fig_ney_A{suffix}.png", magic=False,
             sets=sets)
        plot(base, "N", "Neutron number  N", f"fig_ney_N{suffix}.png", sets=sets)
        plot(base, "Z", "Proton number  Z", f"fig_ney_Z{suffix}.png", sets=sets)
        plot_vs_halflife(base, f"fig_ney_T{suffix}.png", sets=sets)

    lr = np.log10(base["ratio"])
    print(f"\nmedian ratio {10**lr.median():.2f}, rms log10 ratio "
          f"{np.sqrt((lr**2).mean()):.2f}, within x10: {(lr.abs() < 1).mean():.0%}")
    for col in ("N", "Z"):
        print(f"\n{col}: median ratio just below / at / just above magic numbers")
        for m in MAGIC:
            def med(lo, hi):
                s = lr[(base[col] >= lo) & (base[col] <= hi)]
                return f"{10**s.median():6.2f} (n={len(s):3d})" if len(s) else "   -        "
            print(f"  {m:4d}: below {med(m-3, m-1)}   at {med(m, m)}   above {med(m+1, m+3)}")


if __name__ == "__main__":
    main()
