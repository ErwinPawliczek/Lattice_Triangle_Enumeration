import sys
import unittest
from fractions import Fraction
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from arithmetic import E_exact

class EulerFactorTest(unittest.TestCase):
    def test_exact_factors(self):
        self.assertEqual(E_exact(1), Fraction(1, 1))
        self.assertEqual(E_exact(2), Fraction(4, 3))
        self.assertEqual(E_exact(25), Fraction(7, 3))
        self.assertEqual(E_exact(50), Fraction(28, 9))
        self.assertEqual(E_exact(130), Fraction(260, 63))

if __name__ == "__main__":
    unittest.main()
