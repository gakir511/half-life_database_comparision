"""
analyse_cut.py
──────────────
Follow-up analysis to halflife.py. Three outputs:

  1. halflife_cut_chart.png    – where the cut falls on the chart of nuclides,
                                 including the nuclei NuBase lists a neutron
                                 channel for but never puts a number on
  2. halflife_divergence.csv   – nuclei ranked by how much the two databases
                                 disagree about neutron-emission probability
  3. halflife_predictions.csv  – the neutron-clean nuclei that have NO
                                 experimental half-life, with Marketin's
                                 prediction and how well-validated that
                                 half-life regime is

Run halflife.py first; this script reads halflife_comparison.csv.
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import halflife as H

# Okabe-Ito categorical palette, ordered so adjacent pairs stay separable under
# the common forms of colour blindness. Validated; do not reorder casually.
C_A = "#0072B2"   # blue
C_B = "#E69F00"   # orange
C_C = "#009E73"   # green
C_D = "#D55E00"   # vermillion
C_E = "#CC79A7"   # pink

NL = chr(10)      # newline, for two-line plot titles


def load():
    d = pd.read_csv("halflife_comparison.csv")
    # Marketin's own neutron-emission probability, as a percentage
    d["Pn_theo"] = (1.0 - d["P0n"]) * 100.0
    d["N"] = d["A"] - d["Z"]
    d["abs_log_ratio"] = np.abs(np.log10(d["ratio"]))
    return d


# ──────────────────────────────────────────────────────────────────────────────
# 1 ─ CHART OF NUCLIDES
# ──────────────────────────────────────────────────────────────────────────────

def plot_cut_chart(d, path="halflife_cut_chart.png"):
    fig = plt.figure(figsize=(15.5, 11))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1], hspace=0.33, wspace=0.22)
    # Panel D (predicted vs measured emission) was dropped; C now spans the row.

    # ── Panel A: what NuBase actually knows about neutron emission ────────────
    # Data availability, independent of the cut. "No number" means NuBase flags
    # a neutron channel as open but never puts a value on it.
    ax = fig.add_subplot(gs[0, 0])
    avail = [
        ("No neutron channel listed",              d["Pn_status"] == "none",         C_A),
        ("Has a measured value",                   d["Pn_status"] == "measured",     C_B),
        ("Survives upper limit",                   d["Pn_status"] == "limit",        C_D),
        ("Possible neutron emission, no value given",
         d["Pn_status"] == "unquantified", C_C),
    ]
    for label, sel, colour in avail:
        s = d[sel]
        ax.scatter(s["N"], s["Z"], s=15, color=colour, alpha=0.85,
                   linewidths=0, label=f"{label}  ({len(s)})")
    ax.set_title("A - What NuBase knows about neutron emission", fontsize=12)

    # ── Panel B: the outcome of the cut ───────────────────────────────────────
    ax2 = fig.add_subplot(gs[0, 1])
    groups = [
        ("Kept: clean in both",              d["cut_reason"] == "kept",                      C_A),
        ("Dropped: Marketin predicts it",    d["cut_reason"] == "Marketin P0n < 0.995",      C_B),
        ("Dropped: NuBase has no number",    d["cut_reason"] == "NuBase unquantified B-n ?", C_C),
        ("Dropped: NuBase measured over 1%", d["cut_reason"] == "NuBase measures Pn > 1%",   C_D),
    ]
    other = ~(groups[0][1] | groups[1][1] | groups[2][1] | groups[3][1])
    groups.append(("Dropped: limit only, or not beta-minus only", other, C_E))
    for label, sel, colour in groups:
        s = d[sel]
        ax2.scatter(s["N"], s["Z"], s=15, color=colour, alpha=0.85,
                    linewidths=0, label=f"{label}  ({len(s)})")
    ax2.set_title("B - Outcome of the cut, by first failing criterion", fontsize=12)

    for a in (ax, ax2):
        a.plot([0, 165], [0, 165], color="#888888", linewidth=0.8, linestyle=":")
        a.set_xlabel("Neutron number  N", fontsize=11)
        a.set_ylabel("Proton number  Z", fontsize=11)
        a.legend(fontsize=8.5, loc="upper left", framealpha=0.95)
        a.grid(True, linestyle=":", linewidth=0.5, alpha=0.5)

    # ── Panel C: the unmeasured fraction against neutron excess ───────────────
    # 452 of 1,234 nuclei have a neutron channel NuBase never quantified, and
    # they are not evenly spread: they are the neutron-rich end of the sample.
    ax3 = fig.add_subplot(gs[1, :])
    bins = np.linspace(d["neutron_excess"].min(), d["neutron_excess"].max(), 13)
    centres = 0.5 * (bins[:-1] + bins[1:])
    unq = d["Pn_status"] == "unquantified"
    share, counts = [], []
    for lo, hi in zip(bins[:-1], bins[1:]):
        s = d[(d["neutron_excess"] >= lo) & (d["neutron_excess"] < hi)]
        counts.append(len(s))
        share.append(100 * unq[s.index].mean() if len(s) else np.nan)
    ax3.bar(centres, share, width=np.diff(bins) * 0.85, color=C_C, alpha=0.9)
    for x, y, n in zip(centres, share, counts):
        if n:
            ax3.text(x, (y if y == y else 0) + 2.5, str(n), ha="center",
                     fontsize=7.5, color="#555555")
    ax3.set_xlabel("Neutron excess  (A - 2Z) / A", fontsize=11)
    ax3.set_ylabel("NuBase has no number  [%]", fontsize=11)
    ax3.set_ylim(0, 112)
    ax3.set_title("C - The further from stability, the more often NuBase" + NL +
                  "leaves the channel unmeasured (labels: nuclei per bin)",
                  fontsize=11)
    ax3.grid(True, axis="y", linestyle=":", linewidth=0.5, alpha=0.5)

    fig.suptitle("The neutron-emission cut across the chart of nuclides" + NL +
                 "1,234 nuclei common to Marketin and NuBase2020", fontsize=13.5)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    print(f"Chart saved to {path}")
    return fig


# ──────────────────────────────────────────────────────────────────────────────
# 2 ─ WHERE THE TWO DATABASES DISAGREE ABOUT NEUTRON EMISSION
# ──────────────────────────────────────────────────────────────────────────────

def divergence_table(d, path="halflife_divergence.csv"):
    """Rank nuclei by the gap between predicted and measured neutron emission."""
    q = d[d["bminus_only"] & d["Pn_status"].isin(["measured", "limit"])].copy()
    q["gap_points"] = q["Pn_theo"] - q["Pn_nubase"]   # positive: Marketin higher

    out = q[["symbol", "Z", "A", "Pn_theo", "Pn_nubase", "gap_points",
             "Pn_status", "T_half_exp", "T_half_theo", "ratio",
             "abs_log_ratio", "neutron_excess", "clean"]]
    out = out.reindex(out["gap_points"].abs().sort_values(ascending=False).index)
    out.to_csv(path, index=False)
    print(f"Divergence table ({len(out)} nuclei) written to {path}")

    # Does disagreeing about neutron emission go with disagreeing about T-half?
    print()
    print("Neutron-probability gap vs half-life disagreement:")
    q["log_exp"] = np.log10(q["T_half_exp"])
    print(f"  overall Spearman correlation: "
          f"{q['gap_points'].abs().corr(q['abs_log_ratio'], method='spearman'):.3f}")
    for label, lo, hi in [("under 0.1 s", -np.inf, -1.0),
                          ("0.1 s to 100 s", -1.0, 2.0),
                          ("over 100 s", 2.0, np.inf)]:
        s = q[(q["log_exp"] >= lo) & (q["log_exp"] < hi)]
        if len(s) > 10:
            r = s["gap_points"].abs().corr(s["abs_log_ratio"], method="spearman")
            print(f"  within {label:<16} N = {len(s):3d}   correlation {r:+.3f}")
    return q


# ──────────────────────────────────────────────────────────────────────────────
# 3 ─ THE NUCLEI MARKETIN WOULD ACTUALLY BE SUPPLYING
# ──────────────────────────────────────────────────────────────────────────────
# Neutron-clean by Marketin's own reckoning, with no NuBase half-life to check
# against. NuBase membership cannot be required here: there is no NuBase entry.

def predictions_table(validated, path="halflife_predictions.csv"):
    theo = H.parse_marketin()
    exp = H.parse_nubase()

    known = set(zip(exp["Z"], exp["A"]))
    theo["has_exp"] = [(z, a) in known for z, a in zip(theo["Z"], theo["A"])]
    theo["neutron_excess"] = (theo["A"] - 2 * theo["Z"]) / theo["A"]
    theo["Pn_theo"] = (1.0 - theo["P0n"]) * 100.0

    unknown = theo[(~theo["has_exp"]) & (theo["P0n"] >= H.P0N_MIN)].copy()

    # How much validation backs each half-life regime? Taken from the nuclei
    # that DO have a measured half-life and pass the same neutron cut.
    v = validated[validated["clean"] & ~validated["extrapolated"]].copy()
    v["log_exp"] = np.log10(v["T_half_exp"])

    bands = [("under 0.1 s", -np.inf, -1.0),
             ("0.1 s to 100 s", -1.0, 2.0),
             ("over 100 s", 2.0, np.inf)]

    band_stats = {}
    for label, lo, hi in bands:
        s = v[(v["log_exp"] >= lo) & (v["log_exp"] < hi)]
        band_stats[label] = (len(s),
                             np.log10(s["ratio"]).std() if len(s) > 2 else np.nan)

    def classify(t):
        lg = np.log10(t)
        for label, lo, hi in bands:
            if lo <= lg < hi:
                return label
        return bands[-1][0]

    unknown["regime"] = unknown["T_half_theo"].apply(classify)
    unknown["n_validating"] = unknown["regime"].map(lambda r: band_stats[r][0])
    unknown["scatter_dex"] = unknown["regime"].map(lambda r: band_stats[r][1])
    unknown["uncertainty_factor"] = 10 ** unknown["scatter_dex"]

    out = unknown[["symbol", "Z", "A", "T_half_theo", "P0n", "Pn_theo",
                   "neutron_excess", "regime", "n_validating",
                   "scatter_dex", "uncertainty_factor"]].sort_values(["Z", "A"])
    out.to_csv(path, index=False)
    print(f"Predictions table ({len(out)} nuclei) written to {path}")

    print()
    print("The nuclei Marketin would supply, by half-life regime:")
    summary = (unknown.groupby("regime")
               .agg(nuclei=("A", "size"),
                    median_T_half_s=("T_half_theo", "median"),
                    validating_nuclei=("n_validating", "first"),
                    scatter_dex=("scatter_dex", "first"),
                    uncertainty_factor=("uncertainty_factor", "first"))
               .reindex([b[0] for b in bands]))
    print(summary.to_string(float_format=lambda x: f"{x:.3g}"))
    return unknown


def main():
    d = load()
    plot_cut_chart(d)
    divergence_table(d)
    predictions_table(d)


if __name__ == "__main__":
    main()
