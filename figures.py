"""
figures.py
──────────
Review figures for the half-life comparison.

Everything here assumes the beta-minus cleaning has already happened and the
half-life is directly measured (no NuBase systematics extrapolations). Within
that base of 1,025 nuclei, inclusion and exclusion depend ONLY on neutron
emission.

  BASE    1025  beta-minus, matched, measured half-life
  STRICT   541  the above, with neutron emission at or below the 1% level in
                BOTH databases

Outputs
  fig1_progression.png   before and after the cut, then how the count changes
  fig3_trend.png         what Marketin predicts vs what NuBase measures
  fig4_nubase_filter.png how much of the Marketin-clean set NuBase removes
  fig5_criteria.png      NuBase criterion alone vs both criteria together
  halflife_final_sample.csv   the 541 surviving nuclei with both half-lives

Run halflife.py first; this script reads halflife_comparison.csv.
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# Okabe-Ito palette, validated for colour-blind separability. Do not reorder.
BLUE = "#0072B2"
ORANGE = "#E69F00"
GREEN = "#009E73"
VERM = "#D55E00"
PINK = "#CC79A7"
GREY = "#b9c0c4"
INK = "#444444"
REF = "#861000"

NL = chr(10)


def load():
    """The base sample: beta-minus as the only decay mode, matched, directly
    measured half-life."""
    d = pd.read_csv("halflife_comparison.csv")
    base = d[d["bminus_only"] & ~d["extrapolated"]].copy()
    base["Pn_theo"] = (1.0 - base["P0n"]) * 100.0
    # `primary` is `clean` restricted to measured half-lives: the strict sample
    base["strict"] = base["primary"]
    return base


def _ratio_axis(ax, annotate=False):
    """Shared styling for every ratio-versus-mass-number panel."""
    ax.axhline(1.0, color=REF, linewidth=1.2, linestyle="--", zorder=2)
    ax.set_yscale("log")
    ax.set_xlabel("Mass number  A", fontsize=11)
    ax.grid(True, which="both", linestyle=":", linewidth=0.5, alpha=0.5)
    if annotate:
        ax.text(0.985, 0.965, "measured half-life LONGER than predicted",
                transform=ax.transAxes, fontsize=9, color=INK,
                va="top", ha="right")
        ax.text(0.985, 0.035, "measured half-life SHORTER than predicted",
                transform=ax.transAxes, fontsize=9, color=INK,
                va="bottom", ha="right")


# ──────────────────────────────────────────────────────────────────────────────
# FIGURE 1 ─ THE PROGRESSION, AND HOW THE COUNT CHANGES
# ──────────────────────────────────────────────────────────────────────────────

def fig_progression(base, path="fig1_progression.png"):
    kept = base[base["strict"]]
    removed = base[~base["strict"]]

    fig = plt.figure(figsize=(13.5, 9))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1], hspace=0.30, wspace=0.20)

    # ── Top left: before any neutron cleaning ─────────────────────────────────
    ax = fig.add_subplot(gs[0, 0])
    ax.scatter(base["A"], base["ratio"], s=11, alpha=0.55, color=BLUE,
               linewidths=0)
    ax.set_title(f"Before neutron-emission cleaning   (N = {len(base)})",
                 fontsize=12)
    ax.set_ylabel(r"$T_{1/2}^{\rm exp} \;/\; T_{1/2}^{\rm theo}$", fontsize=12)
    _ratio_axis(ax, annotate=True)

    # ── Top right: after, with the removed nuclei left visible in grey ────────
    ax2 = fig.add_subplot(gs[0, 1], sharey=ax)
    ax2.scatter(removed["A"], removed["ratio"], s=11, alpha=0.4, color=GREY,
                linewidths=0, label=f"Removed (N = {len(removed)})")
    ax2.scatter(kept["A"], kept["ratio"], s=11, alpha=0.75, color=BLUE,
                linewidths=0, label=f"Neutron-clean (N = {len(kept)})")
    ax2.set_title("After neutron-emission cleaning, both databases at 1%",
                  fontsize=12)
    ax2.legend(fontsize=9, loc="lower left")
    _ratio_axis(ax2)

    # ── Bottom left: the count, as a funnel ───────────────────────────────────
    # Each bar is what remains after one more requirement is imposed.
    ax3 = fig.add_subplot(gs[1, 0])
    nb_ok = ((base["Pn_status"] == "none") |
             (base["Pn_status"].isin(["measured", "limit"]) &
              (base["Pn_nubase"] <= 1.0)))
    steps = [
        ("Beta-minus, measured", len(base), BLUE),
        ("Marketin at 1%", int((base["P0n"] >= 0.99).sum()), GREEN),
        ("Marketin strict (0.5%)", int((base["P0n"] >= 0.995).sum()), ORANGE),
        ("NuBase also at 1%", int(base["strict"].sum()), VERM),
    ]
    names = [s[0] for s in steps]
    counts = [s[1] for s in steps]
    ax3.barh(range(len(steps)), counts,
             color=[s[2] for s in steps], height=0.62)
    for i, c in enumerate(counts):
        ax3.text(c + 14, i, f"{c}   ({100 * c / len(base):.0f}%)",
                 va="center", fontsize=9.5, color=INK)
    ax3.set_yticks(range(len(steps)))
    ax3.set_yticklabels(names, fontsize=10)
    ax3.invert_yaxis()
    ax3.set_xlim(0, len(base) * 1.24)
    ax3.set_xlabel("Nuclei remaining", fontsize=11)
    ax3.set_title("How the count falls, one requirement at a time", fontsize=11.5)
    ax3.grid(True, axis="x", linestyle=":", linewidth=0.5, alpha=0.5)

    # ── Bottom right: survival along the plot's own x-axis ────────────────────
    ax4 = fig.add_subplot(gs[1, 1])
    bins = np.linspace(base["A"].min(), base["A"].max(), 15)
    centres, frac, ns = [], [], []
    for lo, hi in zip(bins[:-1], bins[1:]):
        s = base[(base["A"] >= lo) & (base["A"] < hi)]
        if len(s) >= 5:
            centres.append(0.5 * (lo + hi))
            frac.append(100 * s["strict"].mean())
            ns.append(len(s))
    ax4.plot(centres, frac, "o-", color=VERM, linewidth=2, markersize=6)
    for x, y, n in zip(centres, frac, ns):
        ax4.text(x, y + 4, str(n), ha="center", fontsize=7.5, color=INK)
    ax4.set_ylim(0, 108)
    ax4.set_xlabel("Mass number  A", fontsize=11)
    ax4.set_ylabel("Surviving the cut  [%]", fontsize=11)
    ax4.set_title("Survival is not uniform along A (labels: nuclei per bin)",
                  fontsize=11.5)
    ax4.grid(True, linestyle=":", linewidth=0.5, alpha=0.5)

    fig.suptitle("Effect of the neutron-emission cut on the half-life comparison",
                 fontsize=13.5)
    fig.savefig(path, dpi=140, bbox_inches="tight")
    print(f"saved {path}")


# ──────────────────────────────────────────────────────────────────────────────
# FIGURE 3 ─ WHAT MARKETIN PREDICTS vs WHAT NUBASE MEASURES
# ──────────────────────────────────────────────────────────────────────────────

def fig_trend(base, path="fig3_trend.png"):
    k = base[base["strict"]]

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    # ── Left: the two half-lives directly against each other ─────────────────
    ax = axes[0]
    ax.scatter(k["T_half_theo"], k["T_half_exp"], s=13, alpha=0.55,
               color=BLUE, linewidths=0)
    lim = [1e-3, 1e6]
    ax.plot(lim, lim, color=REF, linewidth=1.3, linestyle="--",
            label="perfect agreement")

    # Least-squares trend in log space. A slope below 1 means Marketin spreads
    # its predictions over a wider range than the measurements actually span.
    lx, ly = np.log10(k["T_half_theo"]), np.log10(k["T_half_exp"])
    slope, icpt = np.polyfit(lx, ly, 1)
    xs = np.linspace(np.log10(lim[0]), np.log10(lim[1]), 50)
    ax.plot(10 ** xs, 10 ** (slope * xs + icpt), color=ORANGE, linewidth=2,
            label=f"fitted trend, slope {slope:.2f}")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel("Marketin predicted half-life  [s]", fontsize=11)
    ax.set_ylabel("NuBase measured half-life  [s]", fontsize=11)
    ax.set_title(f"Predicted against measured, the {len(k)} surviving nuclei",
                 fontsize=12)
    ax.legend(fontsize=9, loc="upper left")
    ax.grid(True, which="both", linestyle=":", linewidth=0.5, alpha=0.5)

    # ── Right: the same information as a ratio, with a binned trend line ──────
    ax2 = axes[1]
    ax2.scatter(k["A"], k["ratio"], s=13, alpha=0.5, color=BLUE, linewidths=0)

    bins = np.linspace(k["A"].min(), k["A"].max(), 13)
    centres, med = [], []
    for lo, hi in zip(bins[:-1], bins[1:]):
        s = k[(k["A"] >= lo) & (k["A"] < hi)]
        if len(s) >= 6:
            centres.append(0.5 * (lo + hi))
            med.append(10 ** np.log10(s["ratio"]).mean())
    ax2.plot(centres, med, "o-", color=ORANGE, linewidth=2, markersize=6,
             zorder=4, label="geometric mean per mass bin")

    ax2.set_ylabel(r"$T_{1/2}^{\rm exp} \;/\; T_{1/2}^{\rm theo}$", fontsize=12)
    ax2.set_title("The same comparison as a ratio", fontsize=12)
    ax2.legend(fontsize=9, loc="lower left")
    _ratio_axis(ax2, annotate=True)

    geo = 10 ** np.log10(k["ratio"]).mean()
    fig.suptitle(f"Marketin against NuBase with the strict 1% cut applied   "
                 f"(N = {len(k)},  overall ratio {geo:.2f})", fontsize=13)
    fig.tight_layout()
    fig.savefig(path, dpi=140, bbox_inches="tight")
    print(f"saved {path}")


# ──────────────────────────────────────────────────────────────────────────────
# FIGURE 4 ─ HOW MUCH OF THE MARKETIN-CLEAN SET NUBASE REMOVES
# ──────────────────────────────────────────────────────────────────────────────
# Start from the nuclei Marketin already calls clean, then ask what NuBase is
# able to say about them. The key point is that most of them NuBase cannot
# check at all, so the failure rate applies only to a small checkable subset.

def fig_nubase_filter(base, path="fig4_nubase_filter.png"):
    mk = base[base["P0n"] >= 0.99]          # Marketin says at or below 1%
    meas = mk[mk["Pn_status"] == "measured"]
    n_fail = int((meas["Pn_nubase"] > 1.0).sum())
    n_pass = len(meas) - n_fail

    fig, axes = plt.subplots(2, 1, figsize=(11.5, 6.4),
                             gridspec_kw={"height_ratios": [1, 1], "hspace": 1.45})

    # ── Top bar: what NuBase can say about the Marketin-clean set ────────────
    ax = axes[0]
    parts = [
        ("No neutron channel listed", int((mk["Pn_status"] == "none").sum()), GREY),
        ("Possible emission, no value", int((mk["Pn_status"] == "unquantified").sum()), PINK),
        ("Has a measured value", len(meas), BLUE),
        ("Survives upper limit", int((mk["Pn_status"] == "limit").sum()), GREEN),
    ]
    # Segments are very uneven in width, so identify them in a legend rather
    # than printing labels inside the bar, where the small ones collide.
    left = 0
    for label, n, colour in parts:
        ax.barh(0, n, left=left, color=colour, height=0.5, edgecolor="white",
                label=f"{label}: {n} ({100 * n / len(mk):.0f}%)")
        left += n
    ax.set_xlim(0, len(mk))
    ax.set_ylim(-0.45, 0.45)
    ax.set_yticks([])
    ax.set_xlabel("Nuclei", fontsize=10)
    ax.legend(fontsize=8.5, loc="upper center", bbox_to_anchor=(0.5, -0.45),
              ncol=2, frameon=False)
    ax.set_title(f"Of the {len(mk)} nuclei Marketin already calls neutron-clean, "
                 f"what can NuBase actually check?", fontsize=11.5)

    # ── Bottom bar: the verdict on the checkable ones ────────────────────────
    ax2 = axes[1]
    for label, n, colour, x0 in [
            ("Confirmed at or below 1%", n_pass, BLUE, 0),
            ("Contradicted: NuBase measures above 1%", n_fail, VERM, n_pass)]:
        ax2.barh(0, n, left=x0, color=colour, height=0.5, edgecolor="white")
        ax2.text(x0 + n / 2, 0, f"{label}{NL}{n}  ({100 * n / len(meas):.0f}%)",
                 ha="center", va="center", fontsize=9, color="white")
    ax2.set_xlim(0, len(meas))
    ax2.set_ylim(-0.45, 0.45)
    ax2.set_yticks([])
    ax2.set_xlabel("Nuclei", fontsize=10)
    ax2.set_title(f"Verdict on the {len(meas)} NuBase can check "
                  f"(this is where the {100 * n_fail / len(meas):.0f}% comes from)",
                  fontsize=11.5)

    for a in axes:
        a.grid(True, axis="x", linestyle=":", linewidth=0.5, alpha=0.4)
        a.set_axisbelow(True)

    fig.savefig(path, dpi=140, bbox_inches="tight")
    print(f"saved {path}")


# ──────────────────────────────────────────────────────────────────────────────
# FIGURE 5 ─ ONE CRITERION vs BOTH
# ──────────────────────────────────────────────────────────────────────────────
# Left: filter on NuBase only, leaving Marketin unfiltered.
# Right: require both. The colour separates nuclei NuBase actually measured
# from those where it is simply silent, which is most of them.

def fig_criteria(base, path="fig5_criteria.png"):
    nb_ok = ((base["Pn_status"] == "none") |
             (base["Pn_status"].isin(["measured", "limit"]) &
              (base["Pn_nubase"] <= 1.0)))

    fig, axes = plt.subplots(1, 2, figsize=(14, 6), sharey=True)

    for ax, sel, title in [
            (axes[0], nb_ok, "NuBase criterion only, Marketin unfiltered"),
            (axes[1], base["strict"], "Both databases at the 1% level")]:
        s = base[sel]
        has_value = s["Pn_status"].isin(["measured", "limit"])
        ax.scatter(s.loc[~has_value, "A"], s.loc[~has_value, "ratio"],
                   s=13, alpha=0.5, color=GREY, linewidths=0,
                   label=f"NuBase has no measured value ({int((~has_value).sum())})")
        ax.scatter(s.loc[has_value, "A"], s.loc[has_value, "ratio"],
                   s=30, alpha=0.9, color=BLUE, linewidths=0,
                   label=f"NuBase measured or bounded it ({int(has_value.sum())})")
        geo = 10 ** np.log10(s["ratio"]).mean()
        ax.set_title(f"{title}{NL}N = {len(s)},  overall ratio {geo:.2f}",
                     fontsize=11.5)
        ax.legend(fontsize=9, loc="lower right")
        _ratio_axis(ax)

    axes[0].set_ylabel(r"$T_{1/2}^{\rm exp} \;/\; T_{1/2}^{\rm theo}$",
                       fontsize=12)
    axes[0].text(0.015, 0.965, "measured LONGER than predicted",
                 transform=axes[0].transAxes, fontsize=9, color=INK,
                 va="top", ha="left")
    axes[0].text(0.015, 0.035, "measured SHORTER than predicted",
                 transform=axes[0].transAxes, fontsize=9, color=INK,
                 va="bottom", ha="left")

    fig.suptitle("What each database's criterion selects on its own",
                 fontsize=13)
    fig.tight_layout()
    fig.savefig(path, dpi=140, bbox_inches="tight")
    print(f"saved {path}")


# ──────────────────────────────────────────────────────────────────────────────
# TABLE ─ THE SURVIVING SAMPLE
# ──────────────────────────────────────────────────────────────────────────────

def final_table(base, path="halflife_final_sample.csv"):
    k = base[base["strict"]].copy()
    out = k[["symbol", "Z", "A", "T_half_exp", "T_half_theo", "ratio",
             "P0n", "Pn_theo", "Pn_nubase", "Pn_status"]].sort_values(["Z", "A"])
    out.columns = ["symbol", "Z", "A", "T_half_exp_s", "T_half_theo_s", "ratio",
                   "Marketin_P0n", "Marketin_Pn_percent",
                   "NuBase_Pn_percent", "NuBase_Pn_status"]
    out.to_csv(path, index=False)
    print(f"saved {path}  ({len(out)} nuclei)")
    return out


def main():
    base = load()
    print(f"base sample (beta-minus, measured half-life): {len(base)}")
    print(f"strict sample (1% in both databases):         {int(base['strict'].sum())}")
    print()
    fig_progression(base)
    fig_trend(base)
    fig_nubase_filter(base)
    fig_criteria(base)
    final_table(base)


if __name__ == "__main__":
    main()
