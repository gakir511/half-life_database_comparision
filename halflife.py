"""
halflife.py
───────────
Compares theoretical β-decay half-lives (Marketin et al.) against experimental
ones (NuBase2020) for nuclei present in both data sets, and plots the ratio

    T½(exp) / T½(theo)

versus mass number A.

The comparison is run TWICE:
  • "all matched"   – every nucleus the two files have in common
  • "neutron-clean" – only nuclei where β-delayed neutron emission is below the
                      1% significance level in BOTH data sets

Running both lets us see how much the cut removes and how the trend shifts.
The `cut_reason` column of the output CSV records why each nucleus was dropped.
"""

import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# Marketin P0n threshold. P0n is the probability the decay emits NO neutron, so
# "less than 1% chance of neutron emission" means P0n >= 0.99.
# We use 0.995 instead: the table is rounded to three decimals, and at 0.99 there
# are 48 nuclei where the model claims a clean decay but NuBase has MEASURED
# substantial neutron emission. At 0.995 that drops to 8.
P0N_MIN = 0.995

# NuBase side of the same cut: total delayed-neutron branch, in percent.
PN_MAX_PERCENT = 1.0


# ──────────────────────────────────────────────────────────────────────────────
# SECTION 1 ─ PARSE Marketin_input.dat  (theoretical half-lives)
# ──────────────────────────────────────────────────────────────────────────────
# File format: space-delimited, comment lines begin with '#'.
# Column layout (0-indexed after splitting on whitespace):
#   0  : Element symbol (e.g. "O", "Ne")
#   1  : Z  – proton number
#   2  : N  – neutron number
#   3  : A  – mass number  (= Z + N)
#   4  : lambda_GT  [s⁻¹]  – Gamow-Teller decay rate
#   5  : lambda_ff  [s⁻¹]  – first-forbidden decay rate
#   6  : lambda_tot [s⁻¹]  – total decay rate
#   7  : 100·ff/tot [%]    – first-forbidden contribution
#   8  : T½         [s]    – theoretical half-life  ← we want this
#   9-14: P0n–P5n          – neutron-emission probabilities  ← and these
#   15  : <n>              – average neutron multiplicity
#   16  : <E_e>   [MeV]
#   17  : <E_nu>  [MeV]
#   18  : <E_gamma> [MeV]

def parse_marketin(path="Marketin_input.dat"):
    """Return a DataFrame of theoretical half-lives and P0n, one row per nuclide."""
    records = []

    with open(path, "r") as fh:
        for raw in fh:
            line = raw.strip()  # Remove leading/trailing whitespace

            # Skip blank lines and comment/header lines
            if not line or line.startswith("#"):
                continue

            cols = line.split()  # Split on whitespace

            Z   = int(cols[1])      # proton number
            A   = int(cols[3])      # mass number
            t12 = float(cols[8])    # theoretical half-life in seconds

            # Entries with T½ = 1e+100 are placeholders. Drop them.
            if t12 > 1e90:
                continue

            # T½ above 1e20 s (longer than the age of the universe by ~10^3)
            # is unphysical for a beta emitter. Only 19O hits this: its GT rate
            # is exactly 0 and a tiny first-forbidden rate gives 6.2e30 s,
            # against a measured 26.5 s. Treat it like a placeholder.
            if t12 > 1e20:
                continue

            records.append({
                "symbol": cols[0],   # element symbol, e.g. "Sn"
                "Z": Z,
                "A": A,
                "T_half_theo": t12,
                # P0n: probability the decay emits zero neutrons.
                # 1 - P0n is therefore the total neutron-emission probability.
                "P0n": float(cols[9]),
            })

    df = pd.DataFrame(records)
    print(f"Marketin: {len(df)} usable entries loaded.")
    return df


# ──────────────────────────────────────────────────────────────────────────────
# SECTION 2 ─ PARSE nubase_4_mas20.txt  (experimental half-lives)
# ──────────────────────────────────────────────────────────────────────────────
# File format: FIXED-WIDTH (column positions are 1-indexed in the file header;
# we use 0-indexed Python slices below).
#
#  Python slice   1-idx cols   Content
#  [0:3]          1–3          A   – mass number
#  [4:8]          5–8          ZZZi – "ZZZ" = proton number, "i" = level flag
#  [16]           17           Isomer indicator: ' ' = g.s., 'm'/'n'/… = isomer
#  [69:78]        70–78        Half-life value ('stbl'=stable, '#'=systematics)
#  [78:80]        79–80        Half-life unit
#  [119:]         120+         Decay modes, e.g. "B-=100;B-n=50.5 10"

UNIT_TO_S = {
    "ys": 1e-24,    # yoctoseconds
    "zs": 1e-21,    # zeptoseconds
    "as": 1e-18,    # attoseconds
    "fs": 1e-15,    # femtoseconds
    "ps": 1e-12,    # picoseconds
    "ns": 1e-9,     # nanoseconds
    "us": 1e-6,     # microseconds
    "ms": 1e-3,     # milliseconds
    "s" : 1.0,      # seconds
    "m" : 60.0,             # minutes
    "h" : 3_600.0,          # hours
    "d" : 86_400.0,         # days
    "y" : 3.15576e7,        # years  (Julian, 365.25 d)
    "ky": 3.15576e10,       # kiloyears
    "My": 3.15576e13,       # megayears
    "Gy": 3.15576e16,       # gigayears
    "Ty": 3.15576e19,       # terayears
    "Py": 3.15576e22,       # petayears
    "Ey": 3.15576e25,       # exayears
    "Zy": 3.15576e28,       # zettayears
    "Yy": 3.15576e31,       # yottayears
}

# Neutron-emitting β channels. B-n = one delayed neutron, B-2n = two, etc.
NEUTRON_CHANNELS = ("B-n", "B-2n", "B-3n", "B-4n")

# Matches one branch entry: a mode name, a relation, and a value.
# The trailing integer in "B-n=50.5 10" is an UNCERTAINTY (50.5 +/- 1.0 %),
# not a second percentage, so the regex deliberately stops before it.
_BRANCH_RE = re.compile(r"^([A-Za-z0-9+\-]+)\s*([=<>~])\s*([0-9.]+)")


def parse_neutron_branch(branch_field):
    """
    Read the NuBase decay-mode string and work out the total β-delayed
    neutron-emission probability, in percent.

    Returns (pn_percent, status) where status is one of:
      'none'          – no neutron channel listed, so Pn = 0
      'measured'      – a quantified value (or a '>' lower bound)
      'limit'         – only an upper limit ('<') is given
      'unquantified'  – channel is open but carries no number, e.g. "B-n ?"

    'unquantified' entries are not clean decays; they are unmeasured ones, so
    the cut treats them as failures rather than passes.
    """
    measured = 0.0      # sum of '=' , '~' and '>' values
    limit    = 0.0      # sum of '<' upper bounds
    has_unquantified = False
    saw_channel = False

    for token in branch_field.split(";"):
        token = token.strip()
        if not token:
            continue

        # Strip qualifiers like "B-=100[gs=0,m=100]" that break a naive parse
        token = token.split("[")[0].strip()

        # Mode name is everything before the first relation symbol or space
        name = re.split(r"[=<>~\s]", token, maxsplit=1)[0].strip()
        if name not in NEUTRON_CHANNELS:
            continue

        saw_channel = True
        m = _BRANCH_RE.match(token)

        if m is None:
            # Channel named but never quantified, e.g. "B-n ?" or "B-n=?"
            has_unquantified = True
            continue

        relation, value = m.group(2), float(m.group(3))
        if relation == "<":
            limit += value
        else:
            # '=', '~' and '>' all give a value we treat as real
            measured += value

    if not saw_channel:
        return 0.0, "none"
    if has_unquantified:
        return float("nan"), "unquantified"
    if measured > 0.0:
        return measured, "measured"
    return limit, "limit"


def is_beta_minus(branch_field):
    """True if NuBase records a β⁻ branch for this nuclide."""
    for token in branch_field.split(";"):
        token = token.split("[")[0].strip()
        name = re.split(r"[=<>~\s]", token, maxsplit=1)[0].strip()
        if name == "B-":
            return True
    return False


def is_bminus_only(branch_field):
    """True if every decay mode NuBase lists is β⁻ or β⁻-delayed (B-n, B-2n,
    B-A, ...). Any competing mode (A, EC, B+, SF, IT, 14C, ...) makes it False,
    even when its branch is tiny or only flagged '?'. 'IS' is the isotopic
    abundance, not a decay mode, so it is ignored."""
    names = []
    for token in branch_field.split(";"):
        token = token.split("[")[0].strip()
        if not token:
            continue
        name = re.split(r"[=<>~\s?]", token, maxsplit=1)[0].strip()
        if name != "IS":
            names.append(name)
    return bool(names) and all(n.startswith("B-") for n in names)


def parse_nubase(path="nubase_4_mas20.txt"):
    """Return a DataFrame of experimental ground-state half-lives."""
    records = []

    with open(path, "r") as fh:
        for raw in fh:
            line = raw.rstrip("\n")  # Keep leading spaces for fixed-width parsing

            # Skip comment/header lines
            if line.startswith("#"):
                continue

            # Lines shorter than 80 characters lack the half-life field entirely
            if len(line) < 80:
                continue

            # Ground-state filter: column [16] is blank for ground states and
            # carries 'm', 'n', 'p', … for isomers/levels. We only want g.s.
            if line[16] != " ":
                continue

            A = int(line[0:3].strip())          # mass number
            Z = int(line[4:7].strip())          # proton number (first 3 of ZZZi)

            t_field = line[69:78].strip()
            unit    = line[78:80].strip()

            # Skip stables and particle-unstable nuclei
            if t_field.lower() in ("stbl", "p-unst", ""):
                continue

            # NuBase uses '#' to flag values derived from systematics
            # (extrapolated, not measured). Keep the entry but REMEMBER the flag
            # so the measured-only subset can be reported separately.
            extrapolated = "#" in t_field
            t_field = t_field.replace("#", "").strip()

            # After stripping '#' the field might still be non-numeric (e.g. ">5")
            try:
                t_val = float(t_field)
            except ValueError:
                continue

            if unit not in UNIT_TO_S:  # Skip unrecognised units
                continue

            branch_field = line[119:].strip() if len(line) > 119 else ""
            pn, pn_status = parse_neutron_branch(branch_field)

            records.append({
                "Z": Z,
                "A": A,
                "T_half_exp": t_val * UNIT_TO_S[unit],
                "extrapolated": extrapolated,
                "Pn_nubase": pn,
                "Pn_status": pn_status,
                "is_bminus": is_beta_minus(branch_field),
                "bminus_only": is_bminus_only(branch_field),
            })

    df = pd.DataFrame(records)
    print(f"NuBase:   {len(df)} usable ground-state entries loaded.")
    return df


# ──────────────────────────────────────────────────────────────────────────────
# SECTION 3 ─ MERGE AND COMPUTE RATIO
# ──────────────────────────────────────────────────────────────────────────────

def compute_ratio(theo_df, exp_df):
    """
    Inner-join on (Z, A) and form T½(exp) / T½(theo).

    The join needs BOTH numbers: many nuclei share a mass number (isobars), so
    A alone does not identify a nucleus. Z pins it down.

      ratio > 1  → theory predicts a shorter half-life than measured
      ratio < 1  → theory predicts a longer half-life than measured
      ratio = 1  → perfect agreement
    """
    merged = pd.merge(theo_df, exp_df, on=["Z", "A"])
    print(f"Matched:  {len(merged)} nuclei in common.")

    merged["ratio"] = merged["T_half_exp"] / merged["T_half_theo"]

    # Neutron excess, used to show what the cut actually selects on
    merged["neutron_excess"] = (merged["A"] - 2 * merged["Z"]) / merged["A"]

    # Drop absurd ratios. This removes exactly three double-beta emitters
    # (48Ca, 82Se, 96Zr): NuBase gives their ~1e27 s double-beta half-life,
    # which single-beta theory does not describe. None is beta-minus only, so
    # the base sample would lose them anyway.
    merged = merged[merged["ratio"].between(1e-20, 1e20)].copy()
    return merged


# ──────────────────────────────────────────────────────────────────────────────
# SECTION 4 ─ THE NEUTRON-EMISSION CUT
# ──────────────────────────────────────────────────────────────────────────────

def apply_neutron_cut(merged, p0n_min=P0N_MIN, pn_max=PN_MAX_PERCENT):
    """
    Flag each nucleus as neutron-clean or not, and record why it failed.

    A nucleus is kept only if ALL of:
      • beta-minus is the ONLY decay mode NuBase lists (β⁻-delayed channels allowed)
      • Marketin P0n >= p0n_min
      • NuBase total delayed-neutron branch <= pn_max percent, with
        unquantified channels counted as failures
    """
    df = merged.copy()

    fail_mode = ~df["bminus_only"]
    fail_theo = df["P0n"] < p0n_min
    fail_unq  = df["Pn_status"] == "unquantified"
    fail_meas = (df["Pn_status"] == "measured") & (df["Pn_nubase"] > pn_max)
    fail_lim  = (df["Pn_status"] == "limit") & (df["Pn_nubase"] > pn_max)

    df["clean"] = ~(fail_mode | fail_theo | fail_unq | fail_meas | fail_lim)

    # Human-readable reason for the output table. First matching reason wins.
    reason = pd.Series("kept", index=df.index)
    reason[fail_lim]  = "NuBase limit-only above 1%"
    reason[fail_meas] = "NuBase measures Pn > 1%"
    reason[fail_unq]  = "NuBase unquantified B-n ?"
    reason[fail_theo] = f"Marketin P0n < {p0n_min}"
    reason[fail_mode] = "not beta-minus only"
    df["cut_reason"] = reason

    # Per-criterion tallies. These overlap, so they do not sum to the total.
    print()
    print(f"Neutron-emission cut  (P0n >= {p0n_min}, NuBase Pn <= {pn_max}%)")
    print(f"  not beta-minus only           : {int(fail_mode.sum())}")
    print(f"  Marketin P0n < {p0n_min}         : {int(fail_theo.sum())}")
    print(f"  NuBase unquantified 'B-n ?'   : {int(fail_unq.sum())}")
    print(f"  NuBase measures Pn > {pn_max}%     : {int(fail_meas.sum())}")
    print(f"  NuBase limit-only above {pn_max}%  : {int(fail_lim.sum())}")
    print(f"  --> kept {int(df['clean'].sum())} of {len(df)} "
          f"({100 * df['clean'].mean():.1f}%)")

    # `clean` is the neutron cut alone and is what the plots use.
    # `primary` additionally drops NuBase half-lives flagged as systematics
    # extrapolations, so it is the sample for any quoted number.
    df["primary"] = df["clean"] & ~df["extrapolated"]
    print(f"  --> of those, {int(df['primary'].sum())} have a directly measured "
          f"half-life ({int(df['clean'].sum() - df['primary'].sum())} are "
          f"systematics extrapolations)")
    return df


# ──────────────────────────────────────────────────────────────────────────────
# SECTION 5 ─ SUMMARY STATISTICS
# ──────────────────────────────────────────────────────────────────────────────

def summarise(df, label):
    """
    Describe how well theory reproduces experiment for one subset.

    Everything is done in log space because the ratio spans many decades: the
    geometric mean is the sensible average, and the scatter is quoted in dex
    (decades). A geometric mean below 1 means theory predicts half-lives that
    are systematically too long.
    """
    log_ratio = np.log10(df["ratio"])
    return {
        "subset": label,
        "N": len(df),
        "geo_mean_ratio": 10 ** log_ratio.mean(),
        "median_ratio": df["ratio"].median(),
        "scatter_dex": log_ratio.std(),
        "within_factor_2": (df["ratio"].between(0.5, 2)).mean() * 100,
        "within_factor_10": (df["ratio"].between(0.1, 10)).mean() * 100,
        "max_neutron_excess": df["neutron_excess"].max(),
    }


# ──────────────────────────────────────────────────────────────────────────────
# SECTION 6 ─ PLOT: BEFORE vs AFTER THE CUT
# ──────────────────────────────────────────────────────────────────────────────
# Removed nuclei are drawn in grey rather than deleted. The cut is strongly
# correlated with mass number, so a filtered-only plot would hide the fact that
# part of any apparent trend is the shape of the filter itself.

KEPT_COLOR    = "#2a6b8f"   # neutron-clean nuclei
REMOVED_COLOR = "#66696b"   # removed by the cut, kept visible as context
REF_COLOR     = "#861000"   # ratio = 1 reference line


def plot_before_after(df, output_path="halflife_ratio.png"):
    """Two panels: every matched nucleus, then the same plot after the cut."""
    kept    = df[df["clean"]]
    removed = df[~df["clean"]]

    fig, axes = plt.subplots(1, 2, figsize=(15, 6), sharey=True)

    # ── Panel 1: before the cut ───────────────────────────────────────────────
    ax = axes[0]
    ax.scatter(df["A"], df["ratio"], s=10, alpha=0.5, color=KEPT_COLOR,
               label=f"All matched nuclei (N = {len(df)})")
    ax.set_title(f"Before the cut\nall {len(df)} matched nuclei", fontsize=12)
    ax.set_ylabel(r"$T_{1/2}^{\rm exp} \;/\; T_{1/2}^{\rm theo}$", fontsize=13)

    # ── Panel 2: after the cut, with removed nuclei left visible in grey ──────
    ax = axes[1]
    ax.scatter(removed["A"], removed["ratio"], s=10, alpha=0.45,
               color=REMOVED_COLOR,
               label=f"Removed by the cut (N = {len(removed)})")
    ax.scatter(kept["A"], kept["ratio"], s=10, alpha=0.7, color=KEPT_COLOR,
               label=f"Neutron-clean (N = {len(kept)})")
    ax.set_title(f"After the cut\n{len(kept)} neutron-clean nuclei retained",
                 fontsize=12)

    for ax in axes:
        ax.axhline(y=1.0, color=REF_COLOR, linewidth=1.2, linestyle="--",
                   label="Ratio = 1 (perfect agreement)")
        ax.set_yscale("log")   # ratios span many orders of magnitude
        ax.set_xlabel("Mass number  A", fontsize=13)
        ax.grid(True, which="both", linestyle=":", linewidth=0.5, alpha=0.6)
        ax.legend(fontsize=9, loc="upper left")

    fig.suptitle(
        "Ratio of experimental to theoretical β-decay half-life vs. mass number\n"
        "(Marketin et al. theory · NuBase2020 experiment)",
        fontsize=13,
    )
    fig.tight_layout()
    fig.savefig(output_path, dpi=150)
    print(f"\nPlot saved to {output_path}")
    return fig


def plot_what_the_cut_selects(df, output_path="halflife_cut_selection.png"):
    """
    Diagnostic: show that the cut is a selection on nuclear structure, not a
    neutral quality filter. Left panel is survival against neutron excess,
    right panel is survival against mass number.
    """
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.6))

    # Survival fraction against neutron excess
    bins = np.linspace(df["neutron_excess"].min(), df["neutron_excess"].max(), 16)
    idx = np.digitize(df["neutron_excess"], bins)
    centres, frac = [], []
    for b in range(1, len(bins)):
        sel = df[idx == b]
        if len(sel) >= 5:
            centres.append(0.5 * (bins[b - 1] + bins[b]))
            frac.append(sel["clean"].mean() * 100)
    axes[0].plot(centres, frac, "o-", color=KEPT_COLOR, linewidth=2, markersize=7)
    axes[0].set_xlabel("Neutron excess  (A − 2Z) / A", fontsize=12)
    axes[0].set_ylabel("Surviving the cut  [%]", fontsize=12)
    axes[0].set_title("The cut deletes the neutron-rich edge", fontsize=12)

    # Survival fraction against mass number
    bins = np.linspace(df["A"].min(), df["A"].max(), 16)
    idx = np.digitize(df["A"], bins)
    centres, frac = [], []
    for b in range(1, len(bins)):
        sel = df[idx == b]
        if len(sel) >= 5:
            centres.append(0.5 * (bins[b - 1] + bins[b]))
            frac.append(sel["clean"].mean() * 100)
    axes[1].plot(centres, frac, "o-", color=KEPT_COLOR, linewidth=2, markersize=7)
    axes[1].set_xlabel("Mass number  A", fontsize=12)
    axes[1].set_ylabel("Surviving the cut  [%]", fontsize=12)
    axes[1].set_title("Survival varies along the plot's own x-axis", fontsize=12)

    for ax in axes:
        ax.set_ylim(0, 105)
        ax.grid(True, linestyle=":", linewidth=0.5, alpha=0.6)

    fig.tight_layout()
    fig.savefig(output_path, dpi=150)
    print(f"Plot saved to {output_path}")
    return fig



# ------------------------------------------------------------------------------
# SECTION 6b - THE BASELINE SAMPLE
# ------------------------------------------------------------------------------
# The nuclei where BOTH databases positively say "no neutron emission": NuBase
# actually reports a neutron branch and it sits at or below 1%, rather than
# NuBase simply listing no neutron channel at all. Everywhere else in the kept
# sample NuBase is silent, and silence is not a measurement.
#
# It is a small set, but it is the only part of the comparison where the
# neutron-clean label rests on experimental evidence from both sides.

BASE_MEAS  = "#0072B2"   # NuBase reports a measured value
BASE_LIMIT = "#E69F00"   # NuBase reports an upper limit only
NEWLINE    = chr(10)     # for two-line plot titles


def plot_baseline(df, output_path="halflife_baseline.png"):
    """Ratio vs mass number for the few nuclei with two-sided neutron evidence."""
    base = df[df["primary"] & df["Pn_status"].isin(["measured", "limit"])]
    meas = base[base["Pn_status"] == "measured"]
    lim = base[base["Pn_status"] == "limit"]

    fig, ax = plt.subplots(figsize=(11, 6.5))

    ax.scatter(meas["A"], meas["ratio"], s=70, color=BASE_MEAS, alpha=0.9,
               edgecolors="white", linewidths=1.2, zorder=3,
               label=f"NuBase measured a value (N = {len(meas)})")
    ax.scatter(lim["A"], lim["ratio"], s=70, color=BASE_LIMIT, alpha=0.9,
               marker="^", edgecolors="white", linewidths=1.2, zorder=3,
               label=f"NuBase upper limit only (N = {len(lim)})")

    # With so few points, label each one rather than making the reader guess
    ax.axhline(y=1.0, color=REF_COLOR, linewidth=1.2, linestyle="--",
               label="Ratio = 1 (perfect agreement)")
    ax.set_yscale("log")
    ax.set_xlabel("Mass number  A", fontsize=12)
    ax.set_ylabel(r"$T_{1/2}^{\rm exp} / T_{1/2}^{\rm theo}$", fontsize=13)
    ax.set_title("Baseline: both databases positively confirm no neutron emission"
                 + NEWLINE + "measured half-lives only, NuBase reports an actual "
                 "neutron branch at or below 1%", fontsize=11.5)
    ax.grid(True, which="both", linestyle=":", linewidth=0.5, alpha=0.6)
    ax.legend(fontsize=9, loc="best")

    geo = 10 ** np.log10(base["ratio"]).mean()
    ax.text(0.02, 0.02,
            f"N = {len(base)}   geometric mean ratio = {geo:.2f}",
            transform=ax.transAxes, fontsize=9, color="#444444")

    fig.tight_layout()
    fig.savefig(output_path, dpi=150)
    print(f"Plot saved to {output_path}")
    return fig

# ──────────────────────────────────────────────────────────────────────────────
# SECTION 7 ─ RUN
# ──────────────────────────────────────────────────────────────────────────────

def main():
    theo_df = parse_marketin()
    exp_df  = parse_nubase()
    merged  = compute_ratio(theo_df, exp_df)
    merged  = apply_neutron_cut(merged)

    # Where the removed nuclei go
    print("\nRemoval reasons (first matching reason per nucleus):")
    print(merged["cut_reason"].value_counts().to_string())

    # Before / after / measured-only comparison
    measured_clean = merged[merged["clean"] & ~merged["extrapolated"]]
    summary = pd.DataFrame([
        summarise(merged, "all matched"),
        summarise(merged[merged["clean"]], "neutron-clean"),
        summarise(measured_clean, "neutron-clean + measured"),
    ])
    print("\nBefore vs after the cut:")
    print(summary.to_string(index=False, float_format=lambda v: f"{v:.3f}"))

    # Final table of every matched nucleus, cut flag included
    columns = ["symbol", "Z", "A", "T_half_exp", "T_half_theo", "ratio", "P0n",
               "Pn_nubase", "Pn_status", "is_bminus", "bminus_only", "extrapolated",
               "neutron_excess", "clean", "primary", "cut_reason"]
    table = merged[columns].sort_values(["Z", "A"])
    table.to_csv("halflife_comparison.csv", index=False)
    print(f"\nTable of {len(table)} matched nuclei written to halflife_comparison.csv")

    plot_before_after(merged)
    plot_what_the_cut_selects(merged)
    plot_baseline(merged)
    plt.show()


if __name__ == "__main__":
    main()
