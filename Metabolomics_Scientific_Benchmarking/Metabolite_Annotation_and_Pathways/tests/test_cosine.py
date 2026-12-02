from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from match import cosine


class CosineTests(unittest.TestCase):
    def test_shift_and_fragment_uniqueness(self):
        query = np.array([[10, .6], [20, .8]])
        reference = np.array([[9, .6], [19, .8]])
        self.assertEqual(cosine(query, reference), (0,0))
        score, matched = cosine(query, reference, shift=1)
        self.assertAlmostEqual(score, 1)
        self.assertEqual(matched, 2)
        self.assertEqual(cosine(query, np.array([[10, .6], [10.01, .8]]))[1],1)
