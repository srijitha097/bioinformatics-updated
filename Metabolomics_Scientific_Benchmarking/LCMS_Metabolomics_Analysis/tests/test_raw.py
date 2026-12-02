"""Known-answer test for the centroid-to-scan aggregation."""
from io import BytesIO
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.io import netcdf_file

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from raw import chromatogram


class ChromatogramTests(unittest.TestCase):
    def test_scan_boundaries_and_empty_scan(self):
        source = BytesIO()
        file = netcdf_file(source, "w")
        file.createDimension("scan", 3)
        file.createDimension("point", 4)
        for name, kind, axis, values in [
            ("scan_acquisition_time", "d", "scan", [10, 20, 30]),
            ("point_count", "i", "scan", [2, 0, 2]),
            ("intensity_values", "d", "point", [4, 2, 7, 1]),
            ("mass_values", "d", "point", [100, 101, 110, 111]),
        ]:
            file.createVariable(name, kind, (axis,))[:] = values
        file.flush()
        data = source.getvalue()
        file.close()
        actual = chromatogram(BytesIO(data))
        expected = ([10,20,30], [6,0,8], [4,0,7], [110,111], [7,1])
        for observed, reference in zip(actual, expected):
            np.testing.assert_array_equal(observed, reference)
