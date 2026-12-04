import sys
import unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from quantification import em,tpm

class QuantificationTests(unittest.TestCase):
    def test_equal_counts_different_lengths(self):
        a,b=tpm([100,100],[1000,2000])
        self.assertAlmostEqual(a,2*b)
        self.assertAlmostEqual(a+b,1e6)
    def test_unique_fragments(self):
        r=em(2,[([0],60),([1],40)])
        self.assertAlmostEqual(r["counts"][0],60)
        self.assertAlmostEqual(r["counts"][1],40)
    def test_ambiguous_analytic_solution(self):
        r=em(3,[([0],60),([1],30),([0,1],90),([2],20)])
        self.assertTrue(r["converged"])
        for actual,expected in zip(r["counts"],[120,60,20]):
            self.assertAlmostEqual(actual,expected,places=6)
        self.assertAlmostEqual(sum(r["counts"]),200)
        self.assertTrue(all(b>=a-1e-9 for a,b in zip(r["loglik"],r["loglik"][1:])))
    def test_unidentifiable(self):
        r=em(2,[([0,1],100)])
        self.assertEqual(r["counts"],[50,50]) # symmetry, not unique identification
    def test_unexpressed(self):
        r=em(2,[([0],100)])
        self.assertEqual(r["counts"],[100,0])
    def test_invalid_inputs(self):
        for c,l in [([1],[0]),([-1],[1]),([0],[1]),([1,2],[1])]:
            with self.assertRaises(ValueError): tpm(c,l)
        with self.assertRaises(ValueError): em(2,[([0,0],10)])
        with self.assertRaises(ValueError): em(2,[([2],10)])
    def test_nonconvergence_reported(self):
        r=em(2,[([0],60),([1],30),([0,1],90)],max_iter=1)
        self.assertFalse(r["converged"])
if __name__=="__main__":unittest.main()
