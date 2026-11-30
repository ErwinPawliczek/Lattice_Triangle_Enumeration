import subprocess
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

class ExactCountOracleTest(unittest.TestCase):
    def test_35_independent_small_grid_comparisons(self):
        subprocess.run([str(ROOT / "build/exact_counts"), "--self-test"], check=True)

if __name__ == "__main__":
    unittest.main()
