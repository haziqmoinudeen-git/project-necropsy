import pathlib
import sys
import unittest

sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/"scripts"/"analysis"))
from probability import bounds


class ProbabilityTests(unittest.TestCase):
    def test_known_joint(self):
        self.assertEqual(bounds(("AND","a","b"),{"a":1,"b":1})[:2],(1,1))

    def test_missing_is_unconstrained(self):
        self.assertEqual(bounds(("AND","a","unknown"),{"a":.4})[:2],(0,.4))

    def test_impossible_component(self):
        self.assertEqual(bounds(("AND","a","b"),{"a":0,"b":1})[:2],(0,0))

    def test_alternatives(self):
        lo,hi=bounds(("OR","a","b"),{"a":.4,"b":.3})[:2]
        self.assertAlmostEqual(lo,.4)
        self.assertAlmostEqual(hi,.7)

    def test_overlapping_alternatives(self):
        lo,hi=bounds(("OR",("AND","a","b"),("AND","b","c")),{"a":.8,"b":.5,"c":.2})[:2]
        self.assertAlmostEqual(lo,.3)
        self.assertAlmostEqual(hi,.5)

    def test_equal_margins_unequal_dependence(self):
        self.assertEqual(bounds(("AND","a","b"),{"a":.5,"b":.5})[:2],(0,.5))


if __name__=="__main__":
    unittest.main()
