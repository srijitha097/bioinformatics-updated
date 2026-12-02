from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from human import cv, leave_one_out_drift


class QualityControlTests(unittest.TestCase):
    def test_cv_and_log_linear_drift(self):
        values = pd.DataFrame([[1.,2.,4.,8.,16.]])
        self.assertAlmostEqual(cv(values).iloc[0], np.std(values.to_numpy(),ddof=1)/6.2)
        uncorrected, corrected = leave_one_out_drift(values,np.arange(5))
        self.assertGreater(uncorrected.iloc[0], .6)
        self.assertAlmostEqual(corrected.iloc[0], 0)
