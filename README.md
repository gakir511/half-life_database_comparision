# half-life_database_comparision
Half-life comparison of NuBase experimental values and Marketin theoretical values focusing on Beta minus decay. 

Project: Write a Python script to extract these values from the files, and then plot the ratio of experimental over theoretical values versus mass number, A, or similar.

Marketin File 1: Theoretical T1/2				NuBase File 2: Experimental T1/2

NuBase Column Cipher 
Column [0:3] Exact Isotope (# Ai)
Column [4:7] Z
Column [7] i – Ground State filter
i=0 (gs); i=1,2 (isomers); i=3,4 (levels); i=5 (resonance); i=8,9 (isobaric analog states)
i=3,4,5,6 can also indicate isomers (when more than two isomers are present in a nuclide)
Column [69:78] Experimental T1/2 Values
Column [78:80] Units 

Steps Taken So Far:
Open files in raw format
Use for loop for each row
Clean usable columns:
Strip spacing, comment lines, characters
Keep ‘gs’ isomer flags
Drop stable isotopes (no finite T1/2)
Drop particle unstable
Drop placeholders
Strip extrapolated markers & keep T1/2
Skip row with non-numerical T1/2 values
Skip row with unknown units
Only keep nuclei with a measured or estimated finite beta-decay T1/2 in their ground state, which is also seen in Marketin.
Create a dict. of usable values:
    (Z, A)
    T1/2
theo_df = dataframe indexed by (Z, A)
exp_df = dataframe indexed by (Z, A)
Account for various units in BOTH files
Find each nuclide that is in BOTH dataframes; create a new dataframe with these            = merged
For each unique isotope, calculate the ratio and add it to the dataframe 
The table includes 3 columns: ratio, (Z, A), T1/2 (sec)

Questions/Concerns
What half-life values should be skipped? No isomers/non-ground state/nuclear systematics?
Check what unit T1/2 is in NuBase 
For what reasons would a nucleus have a zero predicted B- Decay rate?
What are all the skipped values in Marketin & NuBase files
Some rows have lower bounds as half-life: do not include?
What other columns decide if the half-life should be included?
In Marketin, only partial half-life is recorded- so only look for partial beta minus in NuBase?
User input aspect, or just the whole data? 
If user input, would you like a user interface or just be able to see certain sections/points?
If user interface, what trends, uncertainties, etc., should be calculated?

Notes
AI was used to decipher columns in NuBase and Markitin files
AI was used to racap/comment code, strip what I didn't know how to code, check parameters, and create test functions



───────────────────────────────────────────────────────
# SECTION 1 ─ PARSE Marketin_input.dat  (theoretical half-lives)
───────────────────────────────────────────────────────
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

───────────────────────────────────────────────────────
# SECTION 2 ─ PARSE nubase_4_mas20.txt  (experimental half-lives)
───────────────────────────────────────────────────────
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

───────────────────────────────────────────────────────
# SECTION 3 ─ MERGE AND COMPUTE RATIO
───────────────────────────────────────────────────────

───────────────────────────────────────────────────────
# SECTION 4 ─ PLOT
───────────────────────────────────────────────────────


