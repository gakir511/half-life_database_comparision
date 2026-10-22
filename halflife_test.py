"""
halflife_test.py
Tests for halflife.py. Run with:  python -m unittest halflife_test -v
"""

import os
import unittest
import numpy as np
import halflife as H

# Read data files from this folder, wherever the tests are run from
HERE = os.path.dirname(os.path.abspath(__file__))
YEAR = H.UNIT_TO_S["y"]


class TestMarketin(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.df = H.parse_marketin(os.path.join(HERE, "Marketin_input.dat"))

    def test_loaded(self):
        self.assertGreater(len(self.df), 0)

    def test_physical(self):
        # Z is a real element, N is not negative, T½ is positive and finite
        d = self.df
        self.assertTrue(d["Z"].between(1, 118).all())
        self.assertTrue((d["A"] >= d["Z"]).all())
        self.assertTrue((d["T_half_theo"] > 0).all())
        self.assertTrue(np.isfinite(d["T_half_theo"]).all())

    def test_placeholders_dropped(self):
        # 1e+100 placeholders and the unphysical 19O (6.2e30 s) are removed
        self.assertTrue((self.df["T_half_theo"] <= 1e20).all())
        self.assertFalse(((self.df["Z"] == 8) & (self.df["A"] == 19)).any())

    def test_p0n_is_probability(self):
        self.assertTrue(self.df["P0n"].between(0, 1).all())

    def test_no_nan_or_duplicates(self):
        self.assertFalse(self.df.isna().any().any())
        self.assertFalse(self.df.duplicated(["Z", "A"]).any())

    def test_known_value(self):
        # 20O: Marketin predicts 553.36 s
        t = self.df.query("Z == 8 and A == 20")["T_half_theo"].item()
        self.assertAlmostEqual(t, 553.3611, places=3)


class TestNuBase(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.df = H.parse_nubase(os.path.join(HERE, "nubase_4_mas20.txt"))

    def test_loaded(self):
        self.assertGreater(len(self.df), 0)

    def test_physical(self):
        d = self.df
        self.assertTrue(d["Z"].between(0, 118).all())   # Z = 0 is the free neutron
        self.assertTrue((d["A"] >= d["Z"]).all())
        self.assertTrue((d["T_half_exp"] > 0).all())
        self.assertTrue(np.isfinite(d["T_half_exp"]).all())

    def test_ground_states_only(self):
        # One ground state per nucleus, so no repeated (Z, A)
        self.assertFalse(self.df.duplicated(["Z", "A"]).any())

    def test_nan_only_where_expected(self):
        # Pn is NaN only for 'B-n ?' style branches, every other column is filled
        d = self.df
        self.assertFalse(d.drop(columns="Pn_nubase").isna().any().any())
        self.assertTrue((d["Pn_nubase"].isna() == (d["Pn_status"] == "unquantified")).all())

    def test_pn_status_values(self):
        allowed = {"none", "measured", "limit", "unquantified"}
        self.assertTrue(set(self.df["Pn_status"]) <= allowed)

    def test_known_values(self):
        # Well-known half-lives, checked to 1%
        known = {(1, 3): 12.32 * YEAR,     # tritium
                 (6, 14): 5700 * YEAR,     # carbon-14
                 (38, 90): 28.91 * YEAR,   # strontium-90
                 (55, 137): 30.04 * YEAR,  # caesium-137
                 (8, 20): 13.51}           # oxygen-20
        for (z, a), t in known.items():
            got = self.df.query("Z == @z and A == @a")["T_half_exp"].item()
            self.assertAlmostEqual(got / t, 1, delta=0.01, msg=f"Z={z} A={a}")


class TestUnits(unittest.TestCase):

    def test_values(self):
        self.assertEqual(H.UNIT_TO_S["s"], 1.0)
        self.assertEqual(H.UNIT_TO_S["h"], 3600.0)
        self.assertAlmostEqual(H.UNIT_TO_S["y"], 365.25 * 86400)

    def test_increasing(self):
        # Units are listed shortest to longest
        v = list(H.UNIT_TO_S.values())
        self.assertEqual(v, sorted(v))


class TestBranchParsing(unittest.TestCase):

    def test_neutron_branch(self):
        cases = {"B-=100": (0.0, "none"),
                 "B-=100;B-n=50.5 10": (50.5, "measured"),   # 10 is the uncertainty
                 "B-=100;B-n=3;B-2n=1": (4.0, "measured"),   # channels add up
                 "B-=100;B-n<0.1": (0.1, "limit"),
                 "B-=100;B-n=0.5;B-2n<2": (0.5, "measured"), # measured wins over limit
                 "B-=100[gs=0,m=100];B-n=2": (2.0, "measured")}
        for field, want in cases.items():
            self.assertEqual(H.parse_neutron_branch(field), want, field)

    def test_unquantified(self):
        for field in ("B-=100;B-n ?", "B-=100;B-n=?"):
            pn, status = H.parse_neutron_branch(field)
            self.assertTrue(np.isnan(pn))
            self.assertEqual(status, "unquantified")

    def test_bminus(self):
        self.assertTrue(H.is_beta_minus("B-=100"))
        self.assertFalse(H.is_beta_minus("B+=100"))
        self.assertFalse(H.is_beta_minus("B-n=100"))        # B-n alone is not B-

    def test_bminus_only(self):
        self.assertTrue(H.is_bminus_only("B-=100;B-n=5;B-2n ?"))
        self.assertTrue(H.is_bminus_only("IS=10;B-=100"))   # IS is abundance, not a mode
        self.assertFalse(H.is_bminus_only("B-=99;A=1"))
        self.assertFalse(H.is_bminus_only("B-=100;EC ?"))   # any other mode excludes it
        self.assertFalse(H.is_bminus_only(""))


class TestMergeAndCut(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        theo = H.parse_marketin(os.path.join(HERE, "Marketin_input.dat"))
        exp = H.parse_nubase(os.path.join(HERE, "nubase_4_mas20.txt"))
        cls.df = H.apply_neutron_cut(H.compute_ratio(theo, exp))

    def test_ratio(self):
        d = self.df
        self.assertTrue(np.allclose(d["ratio"], d["T_half_exp"] / d["T_half_theo"]))
        self.assertTrue((d["ratio"] > 0).all())
        self.assertFalse(d.duplicated(["Z", "A"]).any())

    def test_clean_rows_pass_every_rule(self):
        c = self.df[self.df["clean"]]
        self.assertTrue(c["bminus_only"].all())
        self.assertTrue((c["P0n"] >= H.P0N_MIN).all())
        self.assertFalse((c["Pn_status"] == "unquantified").any())
        self.assertTrue((c["Pn_nubase"] <= H.PN_MAX_PERCENT).all())

    def test_cut_reason_matches(self):
        # 'kept' if and only if the nucleus is clean
        self.assertTrue(((self.df["cut_reason"] == "kept") == self.df["clean"]).all())

    def test_primary_is_measured_and_clean(self):
        p = self.df[self.df["primary"]]
        self.assertTrue(p["clean"].all())
        self.assertFalse(p["extrapolated"].any())


if __name__ == "__main__":
    unittest.main()
