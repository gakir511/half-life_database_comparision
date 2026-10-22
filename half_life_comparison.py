"""
halflife_ratio.py
─────────────────
Reads theoretical half-lives from Marketin_input.dat and experimental
half-lives from nubase_4_mas20.txt, then plots the ratio
   T½(exp) / T½(theo)
versus mass number A for all nuclei present in both data sets.
"""

import pandas as pd
import matplotlib.pyplot as plt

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
#   9-14: P0n–P5n          – neutron-emission probabilities
#   15  : <n>              – average neutron multiplicity
#   16  : <E_e>   [MeV]
#   17  : <E_nu>  [MeV]
#   18  : <E_gamma> [MeV]

theo_records = []  # will collect (Z, A, T½_theo) from Marketin

with open("Marketin_input.dat", "r") as fh:
    for raw in fh:
        line = raw.strip() # Remove leading/trailing whitespace

        # Skip blank lines and comment/header lines
        if not line or line.startswith("#"):
            continue

        cols = line.split() # Split on whitespace #CHECK ***********************

        Z    = int(cols[1])          # proton number
        A    = int(cols[3])          # mass number
        t12  = float(cols[8])        # theoretical half-life in seconds

        # Entries with T½ = 1e+100 are placeholders. Drop them.
        if t12 > 1e90:
            continue

        theo_records.append({"Z": Z, "A": A, "T_half_theo": t12}) # Create a dict for each nuclide

# Build a DataFrame indexed by (Z, A) for fast merging later
theo_df = pd.DataFrame(theo_records)
print(f"Marketin: {len(theo_df)} usable entries loaded.") # Check how many entries were loaded


# ──────────────────────────────────────────────────────────────────────────────
# SECTION 2 ─ PARSE nubase_4_mas20.txt  (experimental half-lives)
# ──────────────────────────────────────────────────────────────────────────────
# File format: FIXED-WIDTH (column positions are 1-indexed in the file header;
# we use 0-indexed Python slices below).
#
#  Python slice   1-idx cols   Content
#  [0:3]          1–3          A   – mass number
#  [4:8]          5–8          ZZZi – "ZZZ" = proton number, "i" = level flag
#                              i=0 → ground state, i≠0 → isomer/level
#  [11:16]        12–16        Element label (e.g. "10Li ")
#  [16]           17           Isomer indicator: ' ' = g.s., 'm'/'n'/… = isomer
#  [69:78]        70–78        Half-life value (numeric string; 'stbl'=stable;
#                              'p-unst'=particle-unstable; '#' suffix = systematics)
#  [78:80]        79–80        Half-life unit (see conversion table below)

# Conversion factors to seconds for every unit appearing in NuBase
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

exp_records = []  # will collect (Z, A, T½_exp) in NuBase 

with open("nubase_4_mas20.txt", "r") as fh:
    for raw in fh:
        line = raw.rstrip("\n") # Remove only the trailing newline, keep leading spaces for fixed-width parsing

        # Skip comment/header lines
        if line.startswith("#"):
            continue

        # Lines shorter than 80 characters lack the half-life field entirely CHECK ******************
        if len(line) < 80:
            continue

        # Ground-state filter 
        # Column 17 (0-indexed: [16]) is blank for ground states and carries
        # 'm', 'n', 'p', … for isomers/levels.  We only want ground states.    CHECK ******************
        if line[16] != " ":
            continue

        # Extract A and Z 
        A = int(line[0:3].strip())          # mass number
        Z = int(line[4:7].strip())          # proton number (first 3 of ZZZi)

        # Extract half-life value field 
        t_field = line[69:78].strip()      
        unit    = line[78:80].strip()      

        # Skip stables and particle-unstable nuclei
        if t_field.lower() in ("stbl", "p-unst", ""):
            continue

        # NuBase uses '#' to flag values derived from systematics (extrapolated)
        # Strip the '#' so we can still parse the number; keep these entries
        # because the Marketin predictions cover the same far-from-stability region.
        t_field = t_field.replace("#", "").strip()

        # After stripping '#' the field might still be non-numeric (e.g. ">5")
        # or the unit might be unrecognised. 
        try:
            t_val = float(t_field)
        except ValueError: # Skip non-numeric half-life values
            continue

        if unit not in UNIT_TO_S: # Skip unrecognised units
            continue

        # Convert to seconds
        T_half_exp = t_val * UNIT_TO_S[unit]

        exp_records.append({"Z": Z, "A": A, "T_half_exp": T_half_exp}) # Create a dict for each nuclide experimentally measured half-life

exp_df = pd.DataFrame(exp_records) 
print(f"NuBase:{len(exp_df)} usable ground-state entries loaded.")


# ──────────────────────────────────────────────────────────────────────────────
# SECTION 3 ─ MERGE AND COMPUTE RATIO
# ──────────────────────────────────────────────────────────────────────────────
# Inner join on (Z, A) keeps only nuclei present in both data sets.
merged = pd.merge(theo_df, exp_df, on=["Z", "A"])
print(f"Matched:  {len(merged)} nuclei in common.")

# Ratio of interest: how well does the theory reproduce experiment?
#   ratio > 1  → theory predicts shorter half-life than measured
#   ratio < 1  → theory predicts longer half-life than measured
#   ratio = 1  → perfect agreement
merged["ratio"] = merged["T_half_exp"] / merged["T_half_theo"] # Add new column to the DataFrame for the ratio of experimental to theoretical half-lives

# Drop any non-finite ratios (shouldn't happen after the filters above)
merged = merged[merged["ratio"].between(1e-20, 1e20)]


# ──────────────────────────────────────────────────────────────────────────────
# SECTION 4 ─ PLOT
# ──────────────────────────────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(14, 6))

# Scatter: each point is one nucleus
ax.scatter(
    merged["A"],
    merged["ratio"],
    s=10,            # marker size
    alpha=0.5,       # transparency to handle overlapping points
    color="steelblue",
    label="Individual nuclei",
)

# Reference line: perfect theory–experiment agreement
ax.axhline(y=1.0, color="red", linewidth=1.2, linestyle="--", label="Ratio = 1 (perfect)")

# Log scale on y-axis because ratios can span many orders of magnitude
ax.set_yscale("log")

ax.set_xlabel("Mass number  A", fontsize=13)
ax.set_ylabel(r"$T_{1/2}^{\rm exp} \;/\; T_{1/2}^{\rm theo}$", fontsize=13)
ax.set_title(
    "Ratio of Experimental to Theoretical β-decay Half-Life vs. Mass Number\n"
    "(Marketin et al. theory  ·  NuBase 2020 experiment)",
    fontsize=12,
)

ax.legend(fontsize=11)
ax.grid(True, which="both", linestyle=":", linewidth=0.5, alpha=0.7)

plt.tight_layout()

output_path = "halflife_ratio.png"
plt.savefig(output_path, dpi=150)
print(f"Plot saved to {output_path}")
plt.show()