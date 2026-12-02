import itertools
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.stats import permutation_test

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from analyze import difference, normalize


class Isotopes(unittest.TestCase):
    def test_enrichment(self):
        fraction = normalize([1, 2, 1])
        np.testing.assert_allclose(fraction, [.25, .5, .25])
        self.assertEqual(fraction @ np.array([0, .5, 1]), .5)
        with self.assertRaises(ValueError):
            normalize([1, np.nan])

    def test_permutation_matches_independent_enumeration(self):
        x, y = [10,11,12,13], [1,2,3,4]
        pooled = x + y
        distances = [abs((2*sum(group)-sum(pooled))/4)
                     for group in itertools.combinations(pooled,4)]
        expected = sum(d>=abs(difference(x,y)) for d in distances)/len(distances)
        self.assertAlmostEqual(permutation_test((x,y),difference,n_resamples=np.inf).pvalue,expected)
