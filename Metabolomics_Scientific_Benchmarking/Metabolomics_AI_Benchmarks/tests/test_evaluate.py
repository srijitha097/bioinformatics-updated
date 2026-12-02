from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from evaluate import evaluate, score


class EvaluateTests(unittest.TestCase):
    def test_tolerance_and_types(self):
        key = dict(answer=1,mode="number",atol=.01)
        self.assertTrue(score(1.001,key))
        self.assertFalse(score(True,key))
        self.assertFalse(score(float("nan"),key))
        self.assertFalse(score(1.1,key))
        self.assertTrue(score(["B","A"],dict(answer=["A","B"],mode="set")))
        evidence_key = dict(answer={},mode="review",required_evidence=["measurement"])
        self.assertIsNone(score({"explanation":"Justification","evidence":["measurement"]},evidence_key))
        self.assertFalse(score({"explanation":"Justification","evidence":[]},evidence_key))

    def test_invalid_submissions(self):
        with self.assertRaises(ValueError):
            evaluate({}, {}, {"unknown":{"answer":7}})
