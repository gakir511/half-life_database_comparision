"""
test_halflife_ratio.py
──────────────────────
Unit tests for halflife_ratio.py covering:
  1. Data-type correctness  - Z, A are ints; T½ values are floats
  2. Physical validity      - Z in [0,118], A >= Z, T½ > 0 and finite
  3. Filtering correctness  - sentinels, stables, isomers excluded
  4. Duplicate detection    - no repeated (Z, A) pairs in either dataset
  5. NaN detection          - no missing values in any column
  6. Unit conversion        - factors are correct and ordered; all file units covered
  7. Known-value spot-checks - specific famous nuclei with well-established T½
  8. Merge integrity        - ratio is positive, finite, and NaN-free

Run with:
    python -m pytest test_halflife_ratio.py -v
or:
    python -m unittest test_halflife_ratio -v
"""

import unittest
import numpy as np
import pandas as pd

# Import the functions and constants we want to test.
# parse_marketin, parse_nubase, compute_ratio, and UNIT_TO_S must all be
# accessible at the module level (not buried inside an 'if __name__' block).
from halflife_ratio import parse_marketin, parse_nubase, compute_ratio, UNIT_TO_S

# ── File paths ─────────────────────────────────────────────────────────────────
# Adjust if your working directory differs.
MARKETIN_PATH = "Marketin_input.dat"
NUBASE_PATH   = "nubase_4_mas20.txt"


# ══════════════════════════════════════════════════════════════════════════════
# 1. MARKETIN PARSER TESTS
# ══════════════════════════════════════════════════════════════════════════════
class TestMarketinParser(unittest.TestCase):
    """Tests that parse_marketin() returns correctly typed, physically valid,
    and properly filtered data."""

    @classmethod
    def setUpClass(cls):
        # Parse once; share the result across all tests in this class.
        # setUpClass runs before any test method, so failures here abort the
        # whole class with an error rather than failing each test individually.
        cls.df = parse_marketin(MARKETIN_PATH)

    # ── 1a. Data-type tests ────────────────────────────────────────────────────

    def test_z_column_is_integer(self):
        """Z (proton number) must be an integer dtype, not a float or string."""
        self.assertTrue(
            pd.api.types.is_integer_dtype(self.df["Z"]),
            f"Expected integer dtype for Z, got {self.df['Z'].dtype}"
        )

    def test_a_column_is_integer(self):
        """A (mass number) must be an integer dtype."""
        self.assertTrue(
            pd.api.types.is_integer_dtype(self.df["A"]),
            f"Expected integer dtype for A, got {self.df['A'].dtype}"
        )

    def test_thalf_column_is_float(self):
        """T_half_theo must be a floating-point dtype."""
        self.assertTrue(
            pd.api.types.is_float_dtype(self.df["T_half_theo"]),
            f"Expected float dtype for T_half_theo, got {self.df['T_half_theo'].dtype}"
        )

    # ── 1b. Physical validity tests ───────────────────────────────────────────

    def test_z_in_valid_element_range(self):
        """Z must be between 1 and 118 (the range of known elements)."""
        self.assertTrue((self.df["Z"] >= 1).all(), "Found Z < 1 in Marketin data")
        self.assertTrue((self.df["Z"] <= 118).all(), "Found Z > 118 in Marketin data")

    def test_a_always_geq_z(self):
        """A (mass number) must always be >= Z (proton number).
        A < Z would require negative neutron number, which is unphysical."""
        violations = self.df[self.df["A"] < self.df["Z"]]
        self.assertTrue(
            violations.empty,
            f"Found {len(violations)} rows with A < Z:\n{violations}"
        )

    def test_neutron_number_nonneg(self):
        """Neutron number N = A - Z must be >= 0 for all entries."""
        N = self.df["A"] - self.df["Z"]
        self.assertTrue((N >= 0).all(), "Found negative neutron numbers in Marketin data")

    def test_thalf_strictly_positive(self):
        """All theoretical half-lives must be > 0 seconds."""
        self.assertTrue(
            (self.df["T_half_theo"] > 0).all(),
            "Found T_half_theo <= 0 in Marketin data"
        )

    def test_thalf_finite(self):
        """All theoretical half-lives must be finite (no inf or NaN)."""
        self.assertTrue(
            np.isfinite(self.df["T_half_theo"]).all(),
            "Found non-finite T_half_theo in Marketin data"
        )

    # ── 1c. Filtering tests ───────────────────────────────────────────────────

    def test_sentinel_values_excluded(self):
        """Entries with T½ = 1e+100 (no beta decay predicted) must be dropped."""
        self.assertFalse(
            (self.df["T_half_theo"] >= 1e90).any(),
            "Sentinel value 1e+100 was not filtered out of Marketin data"
        )

    # ── 1d. Integrity tests ───────────────────────────────────────────────────

    def test_no_nan_values(self):
        """No NaN values should exist in any column."""
        nan_counts = self.df.isnull().sum()
        self.assertFalse(
            self.df.isnull().any().any(),
            f"NaN values found in Marketin DataFrame:\n{nan_counts[nan_counts > 0]}"
        )

    def test_no_duplicate_z_a_pairs(self):
        """Each (Z, A) pair should appear at most once – no repeated isotopes."""
        dupes = self.df[self.df.duplicated(subset=["Z", "A"], keep=False)]
        self.assertTrue(
            dupes.empty,
            f"Duplicate (Z, A) pairs found in Marketin data:\n{dupes}"
        )

    def test_dataframe_is_nonempty(self):
        """Parser must return at least one row."""
        self.assertGreater(len(self.df), 0, "Marketin DataFrame is empty")

    # ── 1e. Spot-check known values ───────────────────────────────────────────

    def test_oxygen20_known_thalf(self):
        """²⁰O (Z=8, A=20): Marketin predicts T½ = 553.36 s.
        Checks that a specific row was parsed with the correct value."""
        row = self.df[(self.df["Z"] == 8) & (self.df["A"] == 20)]
        self.assertEqual(len(row), 1, "²⁰O (Z=8, A=20) not found in Marketin data")
        expected = 5.533611e+02   # seconds, directly from the file
        self.assertAlmostEqual(
            row["T_half_theo"].values[0], expected,
            delta=expected * 0.001,   # allow 0.1 % rounding tolerance
            msg=f"²⁰O T½ mismatch: got {row['T_half_theo'].values[0]:.4e}, expected {expected:.4e}"
        )

    def test_oxygen26_known_thalf(self):
        """²⁶O (Z=8, A=26): Marketin predicts T½ = 6.74e-3 s."""
        row = self.df[(self.df["Z"] == 8) & (self.df["A"] == 26)]
        self.assertEqual(len(row), 1, "²⁶O (Z=8, A=26) not found in Marketin data")
        expected = 6.740513e-03
        self.assertAlmostEqual(
            row["T_half_theo"].values[0], expected,
            delta=expected * 0.001,
            msg=f"²⁶O T½ mismatch: got {row['T_half_theo'].values[0]:.4e}, expected {expected:.4e}"
        )


# ══════════════════════════════════════════════════════════════════════════════
# 2. NUBASE PARSER TESTS
# ══════════════════════════════════════════════════════════════════════════════
class TestNuBaseParser(unittest.TestCase):
    """Tests that parse_nubase() returns correctly typed, physically valid,
    and properly filtered data (ground states only, no stables, no p-unst)."""

    @classmethod
    def setUpClass(cls):
        cls.df = parse_nubase(NUBASE_PATH)

    # ── 2a. Data-type tests ────────────────────────────────────────────────────

    def test_z_column_is_integer(self):
        """Z must be an integer dtype."""
        self.assertTrue(
            pd.api.types.is_integer_dtype(self.df["Z"]),
            f"Expected integer dtype for Z, got {self.df['Z'].dtype}"
        )

    def test_a_column_is_integer(self):
        """A must be an integer dtype."""
        self.assertTrue(
            pd.api.types.is_integer_dtype(self.df["A"]),
            f"Expected integer dtype for A, got {self.df['A'].dtype}"
        )

    def test_thalf_column_is_float(self):
        """T_half_exp must be a floating-point dtype."""
        self.assertTrue(
            pd.api.types.is_float_dtype(self.df["T_half_exp"]),
            f"Expected float dtype for T_half_exp, got {self.df['T_half_exp'].dtype}"
        )

    # ── 2b. Physical validity tests ───────────────────────────────────────────

    def test_z_in_valid_range(self):
        """Z must be in [0, 118]. Z=0 is the neutron (A=1, Z=0)."""
        self.assertTrue((self.df["Z"] >= 0).all(), "Found Z < 0 in NuBase data")
        self.assertTrue((self.df["Z"] <= 118).all(), "Found Z > 118 in NuBase data")

    def test_a_always_geq_z(self):
        """A must be >= Z for every row."""
        violations = self.df[self.df["A"] < self.df["Z"]]
        self.assertTrue(
            violations.empty,
            f"Found {len(violations)} rows with A < Z in NuBase data:\n{violations}"
        )

    def test_thalf_strictly_positive(self):
        """All experimental half-lives must be > 0 seconds."""
        self.assertTrue(
            (self.df["T_half_exp"] > 0).all(),
            "Found T_half_exp <= 0 in NuBase data"
        )

    def test_thalf_finite(self):
        """All experimental half-lives must be finite (no inf or NaN from
        bad unit-conversion or overflow)."""
        self.assertTrue(
            np.isfinite(self.df["T_half_exp"]).all(),
            "Found non-finite T_half_exp in NuBase data"
        )

    # ── 2c. Filtering tests ───────────────────────────────────────────────────

    def test_stable_nucleus_excluded(self):
        """⁹Be (Z=4, A=9) is marked 'stbl' in NuBase and must not appear."""
        row = self.df[(self.df["Z"] == 4) & (self.df["A"] == 9)]
        self.assertTrue(
            row.empty,
            "Stable nucleus ⁹Be (Z=4, A=9) was not filtered out"
        )

    def test_particle_unstable_excluded(self):
        """³Li (Z=3, A=3) is marked 'p-unst' in NuBase and must not appear."""
        row = self.df[(self.df["Z"] == 3) & (self.df["A"] == 3)]
        self.assertTrue(
            row.empty,
            "Particle-unstable nucleus ³Li (Z=3, A=3) was not filtered out"
        )

    def test_isomers_excluded_beryllium12(self):
        """¹²Be m (isomer, Z=4, A=12) must be excluded.
        Only the ground state ¹²Be should be present, so (Z=4, A=12)
        must appear at most once."""
        rows = self.df[(self.df["Z"] == 4) & (self.df["A"] == 12)]
        self.assertLessEqual(
            len(rows), 1,
            f"Expected at most 1 entry for ¹²Be (Z=4, A=12), found {len(rows)} "
            f"– isomer may not have been filtered"
        )

    def test_isomers_excluded_lithium10(self):
        """¹⁰Li has two isomers (m and n) that must be excluded.
        Only the ground state should appear, so (Z=3, A=10) at most once."""
        rows = self.df[(self.df["Z"] == 3) & (self.df["A"] == 10)]
        self.assertLessEqual(
            len(rows), 1,
            f"Expected at most 1 entry for ¹⁰Li (Z=3, A=10), found {len(rows)} "
            f"– isomers may not have been filtered"
        )

    # ── 2d. Integrity tests ───────────────────────────────────────────────────

    def test_no_nan_values(self):
        """No NaN values should exist in any column."""
        nan_counts = self.df.isnull().sum()
        self.assertFalse(
            self.df.isnull().any().any(),
            f"NaN values found in NuBase DataFrame:\n{nan_counts[nan_counts > 0]}"
        )

    def test_no_duplicate_z_a_pairs(self):
        """Each (Z, A) pair should appear at most once."""
        dupes = self.df[self.df.duplicated(subset=["Z", "A"], keep=False)]
        self.assertTrue(
            dupes.empty,
            f"Duplicate (Z, A) pairs found in NuBase data:\n{dupes}"
        )

    def test_dataframe_is_nonempty(self):
        """Parser must return at least one row."""
        self.assertGreater(len(self.df), 0, "NuBase DataFrame is empty")

    # ── 2e. Spot-check known values ───────────────────────────────────────────

    def test_tritium_halflife(self):
        """³H (Z=1, A=3): NuBase gives T½ = 12.32 y.
        Checks fixed-width parsing and year→seconds conversion."""
        row = self.df[(self.df["Z"] == 1) & (self.df["A"] == 3)]
        self.assertEqual(len(row), 1, "³H (Z=1, A=3) not found in NuBase data")
        expected = 12.32 * UNIT_TO_S["y"]   # ≈ 3.887e8 s
        self.assertAlmostEqual(
            row["T_half_exp"].values[0], expected,
            delta=expected * 0.01,    # allow 1 % tolerance for rounding in the file
            msg=f"³H T½ mismatch: got {row['T_half_exp'].values[0]:.4e}, expected {expected:.4e}"
        )

    def test_carbon14_halflife(self):
        """¹⁴C (Z=6, A=14): NuBase gives T½ = 5.70 ky.
        Checks kiloyear→seconds conversion."""
        row = self.df[(self.df["Z"] == 6) & (self.df["A"] == 14)]
        self.assertEqual(len(row), 1, "¹⁴C (Z=6, A=14) not found in NuBase data")
        expected = 5.70 * UNIT_TO_S["ky"]   # ≈ 1.799e11 s
        self.assertAlmostEqual(
            row["T_half_exp"].values[0], expected,
            delta=expected * 0.01,
            msg=f"¹⁴C T½ mismatch: got {row['T_half_exp'].values[0]:.4e}, expected {expected:.4e}"
        )

    def test_beryllium10_halflife(self):
        """¹⁰Be (Z=4, A=10): NuBase gives T½ = 1.387 My.
        Checks megayear→seconds conversion."""
        row = self.df[(self.df["Z"] == 4) & (self.df["A"] == 10)]
        self.assertEqual(len(row), 1, "¹⁰Be (Z=4, A=10) not found in NuBase data")
        expected = 1.387 * UNIT_TO_S["My"]   # ≈ 4.377e13 s
        self.assertAlmostEqual(
            row["T_half_exp"].values[0], expected,
            delta=expected * 0.01,
            msg=f"¹⁰Be T½ mismatch: got {row['T_half_exp'].values[0]:.4e}, expected {expected:.4e}"
        )


# ══════════════════════════════════════════════════════════════════════════════
# 3. UNIT CONVERSION TABLE TESTS
# ══════════════════════════════════════════════════════════════════════════════
class TestUnitConversion(unittest.TestCase):
    """Tests the UNIT_TO_S dictionary for correctness, ordering, and
    completeness against the actual units that appear in the NuBase file."""

    def test_seconds_factor_is_one(self):
        """'s' → 1.0 exactly (baseline unit)."""
        self.assertEqual(UNIT_TO_S["s"], 1.0)

    def test_milliseconds_factor(self):
        """'ms' → 1e-3."""
        self.assertAlmostEqual(UNIT_TO_S["ms"], 1e-3)

    def test_microseconds_factor(self):
        """'us' → 1e-6."""
        self.assertAlmostEqual(UNIT_TO_S["us"], 1e-6)

    def test_minutes_factor(self):
        """'m' → 60.0 s exactly."""
        self.assertEqual(UNIT_TO_S["m"], 60.0)

    def test_hours_factor(self):
        """'h' → 3600.0 s exactly."""
        self.assertEqual(UNIT_TO_S["h"], 3_600.0)

    def test_days_factor(self):
        """'d' → 86400.0 s exactly."""
        self.assertEqual(UNIT_TO_S["d"], 86_400.0)

    def test_years_factor(self):
        """'y' → 3.15576e7 s (Julian year = 365.25 d)."""
        self.assertAlmostEqual(UNIT_TO_S["y"], 3.15576e7, places=0)

    def test_kiloyears_is_1000_years(self):
        """'ky' must equal exactly 1000 × 'y'."""
        self.assertAlmostEqual(UNIT_TO_S["ky"], 1000 * UNIT_TO_S["y"], places=0)

    def test_megayears_is_1e6_years(self):
        """'My' must equal exactly 1 000 000 × 'y'."""
        self.assertAlmostEqual(UNIT_TO_S["My"], 1e6 * UNIT_TO_S["y"], places=0)

    def test_all_factors_are_positive(self):
        """Every conversion factor must be strictly positive."""
        for unit, factor in UNIT_TO_S.items():
            self.assertGreater(factor, 0, f"Factor for '{unit}' is not positive: {factor}")

    def test_units_in_strictly_increasing_order(self):
        """Factors must increase monotonically from smallest (ys) to largest (Yy),
        confirming no two units were accidentally swapped."""
        ordered_units = [
            "ys", "zs", "as", "fs", "ps", "ns", "us", "ms",
            "s", "m", "h", "d", "y", "ky", "My", "Gy", "Ty"
        ]
        factors = [UNIT_TO_S[u] for u in ordered_units if u in UNIT_TO_S]
        self.assertEqual(
            factors, sorted(factors),
            "UNIT_TO_S factors are not in strictly increasing order"
        )

    def test_all_nubase_units_are_covered(self):
        """Scan the actual NuBase file and verify every unit that appears
        in the half-life unit column is present in UNIT_TO_S.
        A missing unit would silently drop valid nuclei from the output."""
        seen_units = set()
        with open(NUBASE_PATH, "r") as fh:
            for raw in fh:
                if raw.startswith("#") or len(raw) < 80:
                    continue
                unit = raw[78:80].strip()
                # Only care about non-empty units after a numeric-looking t_field
                t_field = raw[69:78].strip()
                if unit and t_field and t_field.lower() not in ("stbl", "p-unst"):
                    seen_units.add(unit)

        missing = seen_units - set(UNIT_TO_S.keys())
        self.assertEqual(
            missing, set(),
            f"Units found in NuBase file that are NOT in UNIT_TO_S: {missing}"
        )


# ══════════════════════════════════════════════════════════════════════════════
# 4. MERGE AND RATIO TESTS
# ══════════════════════════════════════════════════════════════════════════════
class TestMergeAndRatio(unittest.TestCase):
    """Tests that compute_ratio() produces a valid, self-consistent result."""

    @classmethod
    def setUpClass(cls):
        theo_df   = parse_marketin(MARKETIN_PATH)
        exp_df    = parse_nubase(NUBASE_PATH)
        cls.merged = compute_ratio(theo_df, exp_df)
        # Keep copies of the source DataFrames for cross-checking
        cls.theo_df = theo_df
        cls.exp_df  = exp_df

    def test_merged_is_nonempty(self):
        """The inner join must produce at least one row."""
        self.assertGreater(len(self.merged), 0, "Merged DataFrame is empty")

    def test_merged_yields_hundreds_of_nuclei(self):
        """We expect O(100s) of matched nuclei, not a handful."""
        self.assertGreater(len(self.merged), 100,
                           f"Only {len(self.merged)} nuclei matched – unexpectedly low")

    def test_ratio_column_present(self):
        """The 'ratio' column must exist after compute_ratio()."""
        self.assertIn("ratio", self.merged.columns)

    def test_ratio_is_positive(self):
        """All ratios must be > 0 (both T½ values are positive)."""
        self.assertTrue(
            (self.merged["ratio"] > 0).all(),
            "Found ratio <= 0 in merged data"
        )

    def test_ratio_is_finite(self):
        """No ratio may be ±inf or NaN."""
        self.assertTrue(
            np.isfinite(self.merged["ratio"]).all(),
            "Found non-finite ratio in merged data"
        )

    def test_ratio_no_nan(self):
        """Explicit NaN check on the ratio column."""
        self.assertFalse(
            self.merged["ratio"].isnull().any(),
            "NaN values found in ratio column"
        )

    def test_a_geq_z_in_merged(self):
        """Physical constraint A >= Z must hold in the merged set too."""
        violations = self.merged[self.merged["A"] < self.merged["Z"]]
        self.assertTrue(
            violations.empty,
            f"Found {len(violations)} rows with A < Z in merged data"
        )

    def test_every_merged_pair_in_theo(self):
        """Every (Z, A) in the merged result must exist in the Marketin source."""
        theo_pairs   = set(zip(self.theo_df["Z"], self.theo_df["A"]))
        merged_pairs = set(zip(self.merged["Z"],  self.merged["A"]))
        orphans = merged_pairs - theo_pairs
        self.assertEqual(orphans, set(),
                         f"Merged contains (Z,A) pairs absent from Marketin: {orphans}")

    def test_every_merged_pair_in_exp(self):
        """Every (Z, A) in the merged result must exist in the NuBase source."""
        exp_pairs    = set(zip(self.exp_df["Z"],  self.exp_df["A"]))
        merged_pairs = set(zip(self.merged["Z"],  self.merged["A"]))
        orphans = merged_pairs - exp_pairs
        self.assertEqual(orphans, set(),
                         f"Merged contains (Z,A) pairs absent from NuBase: {orphans}")

    def test_ratio_consistent_with_source_values(self):
        """Spot-check: pick one nucleus and verify the ratio was computed correctly
        from the underlying T_half_exp and T_half_theo columns."""
        sample = self.merged.iloc[0]
        expected_ratio = sample["T_half_exp"] / sample["T_half_theo"]
        self.assertAlmostEqual(
            sample["ratio"], expected_ratio, places=10,
            msg="ratio column does not match T_half_exp / T_half_theo"
        )


# ══════════════════════════════════════════════════════════════════════════════
if __name__ == "__main__":
    unittest.main(verbosity=2)