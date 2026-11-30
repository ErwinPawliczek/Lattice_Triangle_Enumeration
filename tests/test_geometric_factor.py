import math
import sys
import unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from geometry import G_quadrature

class GeometricFactorTest(unittest.TestCase):
    def test_right_angle_value_with_finite_quadrature(self):
        # This tolerance is a regression check for the numerical implementation,
        # not a rigorous quadrature error bound.
        got = G_quadrature(math.pi / 2, order=256)
        expected = 10 / 9 + math.pi / 12
        self.assertLess(abs(got - expected), 2e-5)

if __name__ == "__main__":
    unittest.main()
