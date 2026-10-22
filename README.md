# Beta-Decay Half-Life Comparison

Compares **experimental** β⁻-decay half-lives from **NuBase2020** with **theoretical** ones from
two models, **Marketin et al.** and **Ney, Engel & Schunck**, by plotting

$$\text{ratio} = \frac{T_{1/2}^{\text{exp}}}{T_{1/2}^{\text{theo}}}$$

against mass number A, neutron number N, proton number Z, and the measured half-life.
A ratio of 1 means perfect agreement. Above 1, the nucleus lives longer than predicted.
Below 1, it decays faster than predicted.

> **Main results use the base sample:** β⁻-only, ground state, directly measured half-life,
> **with no neutron-emission cut**. The neutron cut (≤1 % β-delayed neutron emission in both
> databases) was explored, but it mostly removes the neutron-rich edge rather than cleaning the data.
> See [Neutron-emission cut](#neutron-emission-cut-explored-not-used-for-final-plots).

---

## Contents

- [Quick start](#quick-start)
- [Reference plots](#reference-plots)
- [Data files](#data-files)
- [Scripts](#scripts)
- [How the data is cleaned](#how-the-data-is-cleaned)
- [Sample sizes and summary numbers](#sample-sizes-and-summary-numbers)
- [Neutron-emission cut](#neutron-emission-cut-explored-not-used-for-final-plots)
- [Output files](#output-files)
- [Tests](#tests)
- [Known issues / to-do](#known-issues--to-do)
- [Repository history and cleanup log](#repository-history-and-cleanup-log)
- [Open questions](#open-questions)
- [Notes](#notes)

---

## Quick start

Requires Python 3 with `numpy`, `pandas` and `matplotlib`. Run from this folder, in this order:

```bash
python halflife.py        # parse + merge Marketin/NuBase -> halflife_comparison.csv + 3 plots
python figures.py         # neutron-cut review figures (reads halflife_comparison.csv)
python figures_base.py    # FINAL Marketin plots: fig_base_*.png
python figures_ney.py     # FINAL Ney plots: fig_ney_*.png + halflife_ney_comparison.csv
python analyse_cut.py     # optional follow-up on the neutron cut
```

`halflife.py` must run first because the other scripts read `halflife_comparison.csv`.
To save plots without opening windows, set `MPLBACKEND=Agg`.

---

## Reference plots

The **final** plots are `fig_base_*` (NuBase vs Marketin) and `fig_ney_*` (NuBase vs Ney).
`Half-life_Plots_Ney_Marketin_NuBase.zip` holds a copy of all 12 of them for sharing.

### NuBase / Marketin, base sample (N = 995): `fig_base_A.png`

![NuBase / Marketin ratio vs A](fig_base_A.png)

Agreement is best around A ≈ 100–170. The model clearly misses at the shell closures
(bumps near A ≈ 90 and A ≈ 140) and across the heavy region (A > 200).
`fig_base_N.png` and `fig_base_Z.png` show the same data against N and Z, with magic numbers
and a running geometric mean (±2) marked. `fig_base_T.png` plots it against the measured half-life.

### NuBase / Ney vs N, with Ney's flagged sets (N = 778): `fig_ney_N_sets.png`

![NuBase / Ney ratio vs N, sets coloured](fig_ney_N_sets.png)

Ney's "suspicious" set (`Str` flag starts with `S`, 150 nuclei) is shown in orange, and its "random" set
(`R`, 17 nuclei) in green. The structure lines up with the magic numbers N = 50, 82 and 126.
⁶⁰Fe falls off scale (ratio 1.66×10¹¹) and is drawn as an arrow.
The `fig_ney_{A,N,Z,T}.png` versions without `_sets` draw every nucleus in one colour.

### Effect of the neutron-emission cut (exploration): `fig1_progression.png`

![Effect of neutron cut](fig1_progression.png)

The cut keeps 512 of 995 nuclei. Survival rises strongly with A, from about 30 % for light nuclei
to about 100 % for the heaviest. This is why the final plots **don't** use the cut: it changes
which part of the chart is being compared.

---

## Data files

| File | Source | Contents |
|------|--------|----------|
| `Marketin_input.dat` | Marketin et al. | Theoretical β⁻ half-lives (GT + first-forbidden), P*x*n neutron-emission probabilities |
| `Ney_halflives.txt` | Ney, Engel & Schunck | Theoretical β⁻ half-lives, Z = 20–110, neutron-rich side only |
| `nubase_4_mas20.txt` | NuBase2020 | Experimental half-lives, decay modes and branching ratios |

All three give **total** β-decay half-lives. NuBase's value covers all decay modes, which is why
the base sample keeps only nuclei whose *only* NuBase decay mode is β⁻.

### `Marketin_input.dat`: whitespace-separated, `#` comment lines

| Column | Content |
|--------|---------|
| `0` | Element symbol (e.g. `"O"`, `"Ne"`) |
| `1` | `Z`, the proton number |
| `2` | `N`, the neutron number |
| `3` | `A`, the mass number (= Z + N) |
| `4` | `lambda_GT` [s⁻¹], the Gamow-Teller rate |
| `5` | `lambda_ff` [s⁻¹], the first-forbidden rate |
| `6` | `lambda_tot` [s⁻¹], the total rate |
| `7` | `100·ff/tot` [%], the first-forbidden share |
| `8` | **`T½` [s], the theoretical half-life** |
| `9–14` | `P0n`–`P5n`, the probability of emitting 0–5 neutrons (`1 − P0n` = total neutron emission) |
| `15` | `<n>`, the average neutron multiplicity |
| `16–18` | `<E_e>`, `<E_nu>`, `<E_gamma>` [MeV] |

`T½ = 1e+100` is a placeholder and is dropped.

### `Ney_halflives.txt`: whitespace-separated

Comment lines start with `#`, but the column-name line (`ID Z N Str ...`) is **not** commented
and has to be skipped explicitly. Each data row has 14 fields:

`0 index · 1 ID · 2 Z · 3 N · 4 Str · 5 Z-Blk · 6 N-Blk · 7 2KP · 8 Energy · 9 beta_2 · 10 Q-value [MeV] · 11 Half-Life [s] · 12 FF% · 13 sigma_r`

`Str` starting with `S` marks Ney's "suspicious" set, and `R` marks the "random" sample set.
There are no placeholder half-lives.

### `nubase_4_mas20.txt`: fixed width

| Python slice | 1-idx cols | Content |
|--------------|-----------|---------|
| `[0:3]` | 1–3 | `A`, the mass number |
| `[4:7]` | 5–7 | `Z` |
| `[7]` | 8 | `i`, the level flag (see below) |
| `[16]` | 17 | Isomer indicator: `' '` = ground state, `m`/`n`/… = isomer |
| `[69:78]` | 70–78 | Half-life value (`stbl` = stable, `p-unst` = particle-unstable, `#` suffix = from systematics, not measured) |
| `[78:80]` | 79–80 | Half-life unit (`ys` … `Yy`, converted to seconds by `UNIT_TO_S`) |
| `[119:]` | 120+ | Decay modes, e.g. `B-=100;B-n=50.5 10` (the trailing `10` is an **uncertainty**, not a second %) |

**Level flag `i`:** `0` = ground state · `1,2` = isomers · `3,4` = levels · `5` = resonance ·
`8,9` = isobaric analog states. `3–6` can also be isomers when a nuclide has more than two.

---

## Scripts

| Script | Role |
|--------|------|
| `halflife.py` | **Core pipeline.** Parses Marketin and NuBase, merges on (Z, A), computes the ratio, applies and labels the neutron cut, prints summary stats, and writes `halflife_comparison.csv`, `halflife_ratio.png`, `halflife_cut_selection.png` and `halflife_baseline.png`. |
| `figures_base.py` | **Final Marketin plots** (`fig_base_A/N/Z/T.png`) for the base sample, with no neutron cut. Magic numbers are marked, plus a running geometric mean over ±2 in N or Z. |
| `figures_ney.py` | **Final Ney plots** (`fig_ney_*.png`, `fig_ney_*_sets.png`) and `halflife_ney_comparison.csv`. Matches NuBase to Ney **directly**, not through the Marketin sample. |
| `figures.py` | Review figures for the neutron cut: `fig1_progression`, `fig3_trend`, `fig4_nubase_filter`, `fig5_criteria`, and `halflife_final_sample.csv`. Also defines the shared colour palette and `load()`. |
| `analyse_cut.py` | Follow-up on the cut: `halflife_cut_chart.png` (the cut on the chart of nuclides), `halflife_divergence.csv` (where the two databases disagree most on neutron emission) and `halflife_predictions.csv` (neutron-clean nuclei with no measured half-life). |
| `halflife_test.py` | Unit tests for the parsers, unit conversion, decay-mode parsing, known half-lives and the neutron cut (see [Tests](#tests)). |
| `half_life_comparison.py` | **Legacy.** The first working version (Marketin vs NuBase ratio vs A only), kept for reference. |
| `notes` | **Legacy.** A slightly different commented copy of that first version, without a `.py` extension. |

---

## How the data is cleaned

**Marketin** (`parse_marketin`)
1. Skip blank and `#` lines.
2. Drop `T½ = 1e+100` placeholders.
3. Drop `T½ > 1e20 s` as unphysical. Only ¹⁹O hits this: its GT rate is 0 and the
   tiny first-forbidden rate gives 6.2×10³⁰ s, while the measured value is 26.5 s.

**NuBase** (`parse_nubase`)
1. Skip `#` lines and lines shorter than 80 characters, which have no half-life.
2. Keep **ground states only** (column 17 blank).
3. Drop `stbl`, `p-unst` and empty half-lives, plus any value that is non-numeric after stripping `#`
   (e.g. `>5`) or has an unrecognised unit.
4. Keep `#` (systematics) values, but flag them as `extrapolated`.
5. Parse the decay-mode string for `is_bminus`, `bminus_only` and the total β-delayed neutron branch
   `Pn_nubase` with status `none` / `measured` / `limit` / `unquantified`.

**Merge** (`compute_ratio`): inner join on (Z, A), then ratio = T½(exp) / T½(theo), keeping 10⁻²⁰ < ratio < 10²⁰.

**Base sample**, used for the final plots:
- β⁻ is the **only** NuBase decay mode. β-delayed channels such as `B-n` and `B-2n` are allowed,
  but any competing mode (α, EC, β⁺, SF, IT …) excludes the nucleus.
- The half-life is **directly measured** (no `#`).
- **No neutron-emission cut.**

---

## Sample sizes and summary numbers

These counts are from a fresh run on 2026-10-22, and they match the CSVs in this repo.

| Stage | N |
|-------|---|
| NuBase usable ground states | 3199 |
| Marketin ∩ NuBase matched | 1234 |
| **Marketin base sample** (β⁻-only, measured) | **995** |
| Base + Marketin P0n ≥ 0.99 | 693 |
| Base + Marketin P0n ≥ 0.995 | 584 |
| Base + NuBase Pn ≤ 1 % as well ("strict") | 512 |
| NuBase β⁻-only, measured | 1132 |
| **Ney ∩ NuBase base sample** | **778** (150 suspicious, 17 random) |

Marketin vs NuBase over all matched subsets (from `halflife.py`):

| Subset | N | Geometric mean ratio | Median ratio | Scatter (dex) | Within ×2 | Within ×10 |
|--------|---|----|----|----|----|----|
| All matched | 1234 | 0.562 | 0.832 | 1.96 | 37 % | 70 % |
| Neutron-clean | 563 | 0.441 | 0.778 | 2.17 | 20 % | 51 % |
| Neutron-clean + measured | 512 | 0.403 | 0.740 | 2.21 | 20 % | 50 % |

A geometric mean below 1 means Marketin's predicted half-lives are systematically **too long**.
The neutron cut makes agreement **worse**, not better.

---

## Neutron-emission cut (explored, not used for final plots)

`apply_neutron_cut` in `halflife.py` keeps a nucleus only if neutron emission is ≤1 % in **both** databases:

- **Marketin:** `P0n ≥ 0.995` (`P0N_MIN`). 0.995 is used rather than 0.99 because the table is
  rounded to 3 decimals. At 0.99, 48 nuclei that Marketin calls "clean" have substantial *measured*
  neutron emission in NuBase. At 0.995 that drops to 8.
- **NuBase:** total `B-n`/`B-2n`/… branch ≤ 1 % (`PN_MAX_PERCENT`). Channels listed as `B-n ?` with
  no number count as **failures**, since an unmeasured branch is not a clean one.

The reason each nucleus was removed is stored in the `cut_reason` column of `halflife_comparison.csv`:
`Marketin P0n < 0.995` (541), `NuBase unquantified B-n ?` (77), `not beta-minus only` (38),
`NuBase measures Pn > 1%` (8), `NuBase limit-only above 1%` (7). 563 are kept.

**Why it was dropped:** survival depends strongly on neutron excess and on A, as shown in
`halflife_cut_selection.png` and in the bottom-right panel of `fig1_progression.png`. The cut is
therefore a selection on nuclear structure rather than a neutral quality filter, and it changes the
trend being measured. `halflife_baseline.png` shows the small set where *both* databases positively
report ≤1 % neutron emission.

---

## Output files

| File | Made by | Contents |
|------|---------|----------|
| `halflife_comparison.csv` | `halflife.py` | All 1234 matched nuclei: both T½, ratio, P0n, Pn, flags, `clean`, `cut_reason` |
| `halflife_ratio.png` | `halflife.py` | Ratio vs A before and after the cut |
| `halflife_cut_selection.png` | `halflife.py` | Cut survival vs neutron excess and vs A |
| `halflife_baseline.png` | `halflife.py` | Nuclei with two-sided neutron evidence |
| `fig_base_{A,N,Z,T}.png` | `figures_base.py` | **Final** NuBase / Marketin plots |
| `fig_ney_{A,N,Z,T}.png`, `fig_ney_*_sets.png` | `figures_ney.py` | **Final** NuBase / Ney plots |
| `halflife_ney_comparison.csv` | `figures_ney.py` | The 778 Ney-matched nuclei |
| `fig1_progression.png` | `figures.py` | Before/after the cut, count waterfall, survival vs A |
| `fig3_trend.png` | `figures.py` | Marketin prediction vs NuBase measurement |
| `fig4_nubase_filter.png` | `figures.py` | How much of the Marketin-clean set NuBase removes |
| `fig5_criteria.png` | `figures.py` | NuBase criterion alone vs both together |
| `halflife_final_sample.csv` | `figures.py` | The 512 strict-sample nuclei |
| `halflife_cut_chart.png` | `analyse_cut.py` | The cut on the chart of nuclides |
| `halflife_divergence.csv` | `analyse_cut.py` | Nuclei ranked by Marketin/NuBase neutron-emission disagreement |
| `halflife_predictions.csv` | `analyse_cut.py` | Neutron-clean nuclei with no measured T½ (Marketin prediction only) |
| `Half-life_Plots_Ney_Marketin_NuBase.zip` | manual | Copy of the 12 final `fig_base_*` / `fig_ney_*` plots |

---

## Tests

```bash
python -m unittest halflife_test -v
```

22 tests, all passing (2026-10-22). They work from any folder. They cover:
- **Parsers:** physical ranges, no duplicates, placeholders and ¹⁹O dropped, and `Pn_nubase` is
  NaN only for `unquantified` branches.
- **Known half-lives:** ³H, ¹⁴C, ⁹⁰Sr, ¹³⁷Cs and ²⁰O in NuBase, and ²⁰O in Marketin.
- **Unit conversion.**
- **Decay-mode parsing:** uncertainties, summed channels, limits, `?`, `[..]` qualifiers and `IS`.
- **Merge and cut:** every `clean` nucleus passes every rule, and `cut_reason == "kept"` exactly when `clean`.

## Known issues / to-do

None open. Fixed on 2026-10-22:
- `halflife_test.py` imported the old module name `halflife_ratio` and couldn't run. It was rewritten
  against `halflife.py` (53 long tests → 22 short ones that cover more).
- The `figures.py` docstring said BASE = 1025 and STRICT = 541. It now gives the current 995 and 512.

---

## Repository history and cleanup log

This repo combines two histories:
1. The original GitHub repo (`Initial commit` → `Database & Script` → `project details` → `Revise README`):
   the first script `half_life_comparison.py`, the data files and the project README.
2. The local working folder (`halflife_comparison`): the full analysis (`halflife.py`, the figure
   scripts, the Ney comparison and all the plots). Its old GitHub remote no longer existed, so it was
   merged into this repo on **2026-10-22** with `--allow-unrelated-histories`.

### Cleanup on 2026-10-22

| Removed | Why |
|---------|-----|
| `1%).sum()))` (empty file, name ends in an invisible character) | Created by accident, probably from a mistyped shell command. 0 bytes. |
| `__pycache__/*.pyc` (5 files) | Python bytecode cache, regenerated automatically. Now ignored by `.gitignore`. |
| `halflife_original.py.bak` | Byte-for-byte identical to `half_life_comparison.py`, which is kept. |
| `Marketin_imput.dat` (typo) | Byte-for-byte identical to `Marketin_input.dat`, which the scripts use. |

Added `.gitignore` with `__pycache__/`, `*.pyc` and `*.bak`.
Any removed file can be recovered with `git log --all -- <path>` and `git checkout <commit>^ -- <path>`.

The previous README's project brief, NuBase column cipher, steps and open questions have been folded into this file.

---

## Open questions

Carried over from the original README. ✔ marks how each one is currently handled.

- Which half-lives should be skipped? ✔ *Isomers/non-ground states, stables, particle-unstable,
  non-numeric, unknown units, and (in the base sample) `#` systematics and non-β⁻-only nuclei.*
- What unit is `T½` in NuBase? ✔ *Mixed. Each row has a unit field, converted via `UNIT_TO_S`.*
- Why would a nucleus have a zero predicted β⁻ rate? *Seen for ¹⁹O (GT = 0). Still open in general.*
- Should lower-bound half-lives be excluded? ✔ *Yes. Values like `>5` fail the numeric parse and are skipped.*
- Marketin records the β⁻ half-life. Should NuBase be restricted to pure β⁻? ✔ *Yes. The base sample
  requires β⁻ to be NuBase's only decay mode.*
- User input or interface? *Not implemented. The scripts process the whole dataset.*

---

## Notes

- AI was used to decipher the columns in the NuBase and Marketin files.
- AI was used to recap and comment code, write parts I didn't know how to code, check
  parameters, and create test functions.
