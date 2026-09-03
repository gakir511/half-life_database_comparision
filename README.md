# Beta-Decay Half-Life Analysis
 
Write a Python script to extract half-life values from two data files, then plot the
**ratio of experimental over theoretical half-lives versus mass number (A)**, or similar.
 
- Optionally group by element so the x-axis is one element's isotopes (e.g. oxygen's isotopes).
## Data Files
 
| File | Source | Contents |
|------|--------|----------|
| File 1 | Marketin | Theoretical `T½` |
| File 2 | NuBase | Experimental `T½` |
 
## NuBase Column Cipher
 
| Python slice | Content |
|--------------|---------|
| `[0:3]` | Exact isotope (`# Ai` — mass number) |
| `[4:7]` | `Z` |
| `[7]` | `i` — ground-state filter |
| `[69:78]` | Experimental `T½` values |
| `[78:80]` | Units |
 
**Ground-state flag (`i`):**
 
- `i=0` → ground state (gs)
- `i=1,2` → isomers
- `i=3,4` → levels
- `i=5` → resonance
- `i=8,9` → isobaric analog states
- `i=3,4,5,6` can *also* indicate isomers (when more than two isomers are present in a nuclide)
## Steps Taken So Far
 
1. Open files in raw format.
2. Loop over each row and clean usable columns:
   - Strip spacing, comment lines, characters
   - Keep `gs` isomer flags
   - Drop stable isotopes (no finite `T½`)
   - Drop particle-unstable nuclei
   - Drop placeholders
   - Strip extrapolated markers, keep `T½`
   - Skip rows with non-numerical `T½` values
   - Skip rows with unknown units
   - Only keep nuclei with a measured or estimated finite beta-decay `T½` in their
     ground state that also appears in Marketin
   - Build a dict of usable values:
     - `(Z, A)`
     - `T½`
3. `theo_df` — dataframe indexed by `(Z, A)`
4. `exp_df` — dataframe indexed by `(Z, A)`
5. Account for the various units in **both** files.
6. Find each nuclide present in **both** dataframes; create a new `merged` dataframe from them.
7. For each unique isotope, calculate the ratio and add it to the dataframe.
   - Final table has 3 columns: `ratio`, `(Z, A)`, `T½ (sec)`
## Questions / Concerns
 
- What half-life values should be skipped? (No isomers / non-ground-state / nuclear systematics?)
- Check what unit `T½` is in NuBase.
- For what reasons would a nucleus have a zero predicted β⁻ decay rate?
- What are all the skipped values in the Marketin and NuBase files?
- Some rows have lower bounds as half-life — should these be excluded?
- What other columns decide whether the half-life should be included?
- In Marketin only the *partial* half-life is recorded — so should we only look for partial
  β⁻ in NuBase?
- Should there be a user-input aspect, or just process the whole dataset?
  - If user input: a full interface, or just the ability to view certain sections/points?
  - If an interface: what trends, uncertainties, etc. should be calculated?
## Notes
 
- AI was used to decipher the columns in the NuBase and Marketin files.
- AI was used to recap/comment code, strip parts I didn't know how to code, check
  parameters, and create test functions.
---
 
## Script Structure
 
### Section 1 — Parse `Marketin_input.dat` (theoretical half-lives)
 
File format: space-delimited, comment lines begin with `#`.
 
Column layout (0-indexed after splitting on whitespace):
 
| Column | Content |
|--------|---------|
| `0` | Element symbol (e.g. `"O"`, `"Ne"`) |
| `1` | `Z` — proton number |
| `2` | `N` — neutron number |
| `3` | `A` — mass number (`= Z + N`) |
| `4` | `lambda_GT` [s⁻¹] — Gamow-Teller decay rate |
| `5` | `lambda_ff` [s⁻¹] — first-forbidden decay rate |
| `6` | `lambda_tot` [s⁻¹] — total decay rate |
| `7` | `100·ff/tot` [%] — first-forbidden contribution |
| `8` | `T½` [s] — theoretical half-life ← **we want this** |
| `9–14` | `P0n`–`P5n` — neutron-emission probabilities |
| `15` | `<n>` — average neutron multiplicity |
| `16` | `<E_e>` [MeV] |
| `17` | `<E_nu>` [MeV] |
| `18` | `<E_gamma>` [MeV] |
 
### Section 2 — Parse `nubase_4_mas20.txt` (experimental half-lives)
 
File format: **fixed-width** (column positions are 1-indexed in the file header;
the slices below are 0-indexed Python slices).
 
| Python slice | 1-idx cols | Content |
|--------------|-----------|---------|
| `[0:3]` | 1–3 | `A` — mass number |
| `[4:8]` | 5–8 | `ZZZi` — `"ZZZ"` = proton number, `"i"` = level flag (`i=0` → ground state, `i≠0` → isomer/level) |
| `[11:16]` | 12–16 | Element label (e.g. `"10Li "`) |
| `[16]` | 17 | Isomer indicator: `' '` = g.s., `'m'`/`'n'`/… = isomer |
| `[69:78]` | 70–78 | Half-life value (numeric string; `stbl` = stable; `p-unst` = particle-unstable; `#` suffix = systematics) |
| `[78:80]` | 79–80 | Half-life unit (see conversion table) |
 
### Section 3 — Merge and compute ratio
 
### Section 4 — Plot
