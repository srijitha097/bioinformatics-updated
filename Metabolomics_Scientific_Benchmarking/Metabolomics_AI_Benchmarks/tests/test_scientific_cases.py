"""Verify the quantitative scenario keys with independent calculations."""
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.stats import false_discovery_control

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from evaluate import ROOT, read_jsonl, score


class ScientificCases(unittest.TestCase):
    def test_known_answer_scenarios(self):
        tasks = read_jsonl(ROOT/"configuration/tasks.jsonl")
        keys = read_jsonl(ROOT/"configuration/keys.jsonl")
        cases = {task["category"]:task for task in tasks.values() if task["controlled_scenario"] and task["scoring"]!="review"}
        for category, calculator in [
            ("Chromatographic peak detection",lambda x:int(np.argmax(x["intensity"])+1)),
            ("Retention time alignment",lambda x:x["apex_seconds"]-x["offset_seconds"]),
            ("Feature redundancy",lambda x:len({ion[1] for ion in x["ions"]})),
            ("Sample metadata integrity",lambda x:[x["expected"][k] for k in x["expected"]
                                                  if x["expected"][k]!=x["observed"][k]]),
            ("Blank contamination",lambda x:x["sample"]/x["blank"]>=5),
            ("Pooled QC variability",lambda x:x["sd"]/x["mean"]<=.2),
            ("Missing-value handling",lambda x:x["value"]==0),
            ("Normalization selection",lambda x:not np.allclose(np.array(x["before"])/sum(x["before"]),
                                                                 np.array(x["after"])/sum(x["after"]))),
            ("Batch effects and confounding",lambda x:bool(np.linalg.matrix_rank([np.ones(4),x["batch"],x["genotype"]])==3)),
            ("Differential abundance analysis",lambda x:x["independent_cultures"]),
            ("Multiple-testing correction",lambda x:bool(false_discovery_control(x["p"]).min() < .05)),
            ("Mass spectral matching",lambda x:x["matched"]>=3),
            ("Adduct and isotope recognition",lambda x:round(x["shift_da"]/1.003354835)),
            ("Pathway enrichment",lambda x:x["eligible"]),
        ]:
            with self.subTest(category=category):
                task = cases[category]
                self.assertTrue(score(calculator(task["input"]),keys[task["id"]]))

    def test_experimental_artifact_invariants(self):
        import csv
        import json
        import tarfile

        from scipy.io import netcdf_file

        tasks = read_jsonl(ROOT/"configuration/tasks.jsonl")
        keys = read_jsonl(ROOT/"configuration/keys.jsonl")
        experimental = [task for task in tasks.values() if not task["controlled_scenario"] and task["scoring"]!="review"]
        nc = ROOT.parent/"LCMS_Metabolomics_Analysis"
        expected_count = {}
        with tarfile.open(nc/"data/faahKO.tar.gz") as archive:
            for member in archive.getmembers():
                if member.name.endswith(".CDF"):
                    with archive.extractfile(member) as stream, netcdf_file(stream,mmap=False) as data:
                        expected_count[Path(member.name).stem] = len(data.variables["scan_index"][:])
        def read_table(path, delimiter=","):
            with path.open() as source:
                return list(csv.DictReader(source,delimiter=delimiter))
        samples = {r["Sample Name"]:r["Characteristics[Sample type]"]
                   for r in read_table(nc/"data/s_MTBLS2295.txt","\t")}
        assay = [samples[r["Sample Name"]] for r in read_table(nc/"data/a_MTBLS2295_pos.txt","\t")]
        spectral = read_table(ROOT.parent/"Metabolite_Annotation_and_Pathways/results/query_summary.csv")
        fixture = read_table(ROOT/"configuration/spectral_scores.csv")
        self.assertEqual(fixture, [{"query": r["query"], "top_score": r["top_score"]} for r in spectral])
        self.assertTrue(all("failure_mode" not in task for task in tasks.values()))
        self.assertTrue(all(not task["input"].get("source", "").endswith(
            ("faahko_scan_qc.csv","replicate_summary.csv","thresholds.csv","MTBLS2295_positive_counts.csv"))
                            for task in experimental))
        isotope = ROOT.parent/"Stable_Isotope_Tracing/data/ST004494_mwtab"
        tracing = json.loads(isotope.read_text())[0]
        wt_ids = [r["Sample ID"] for r in tracing["SUBJECT_SAMPLE_FACTORS"]
                  if r["Factors"]["Genotype"]=="Wild-type" and r["Factors"]["Time"]=="1H"]
        for task in experimental:
            data = task["input"]
            with self.subTest(task=task["id"]):
                if "sample" in data:
                    value = expected_count[data["sample"]]
                elif "sample_type" in data:
                    value = assay.count(data["sample_type"])
                elif "threshold" in data:
                    value = sum(bool(r["top_score"]) and float(r["top_score"])>=data["threshold"] for r in spectral)
                else:
                    prefix = data["metabolite"]+"_"
                    channels = sorted((r for r in tracing["MS_METABOLITE_DATA"]["Data"] if r["Metabolite"].startswith(prefix)),
                                      key=lambda r:int(r["Metabolite"].rsplit("_",1)[1]))
                    values = []
                    for sample in wt_ids:
                        areas = [float(r[sample]) for r in channels]
                        values.append(sum(i*v for i,v in enumerate(areas))/(sum(areas)*(len(areas)-1)))
                    value = sum(values)/len(values)
                self.assertTrue(score(value,keys[task["id"]]))

    def test_conceptual_counterexamples_and_review_boundary(self):
        from scipy.stats import norm

        tasks = read_jsonl(ROOT/"configuration/tasks.jsonl")
        keys = read_jsonl(ROOT/"configuration/keys.jsonl")
        # Two z-tests with the same p but different precision have different
        # equivalence outcomes for the same prespecified margin.
        z = norm.isf(tasks["MB-048"]["input"]["p"]/2)
        equivalent = [(z+norm.ppf(.95))*se < 1 for se in (.1, 1)]
        self.assertEqual(equivalent, [True, False])
        # Equal formulas have equal monoisotopic mass regardless of arrangement.
        mass = lambda formula: sum(n*m for n,m in zip(formula,(12,1.007825,15.994915)))
        fragments = {"ethanol": [(2,5,0),(0,1,1)], "dimethyl ether": [(1,3,0),(0,0,1),(1,3,0)]}
        totals = [mass(tuple(map(sum, zip(*parts)))) for parts in fragments.values()]
        self.assertAlmostEqual(*totals)
        # Selection saw observations held out in the evaluation fold.
        self.assertTrue({0,1,2,3}.intersection({2,3}))
        # Equal fractional labeling with different pool sizes gives different
        # labeled amounts for the same observation interval.
        enrichment = tasks["MB-055"]["input"]["carbon_enrichment"]
        self.assertNotEqual(2*enrichment, 10*enrichment)
        # X=U,Y=X and X=U,Y=U give identical observed pairs but different
        # outcomes under intervention X=1 with U=0.
        direct = lambda x, u: x
        confounded = lambda x, u: u
        self.assertEqual([direct(u,u) for u in (0,1)], [confounded(u,u) for u in (0,1)])
        self.assertNotEqual(direct(1,0), confounded(1,0))
        self.assertLess(tasks["MB-057"]["input"]["pooled_qc_files"], 2)
        for ident, expected in {"MB-048":False, "MB-051":2, "MB-052":False,
                                "MB-054":True, "MB-055":False, "MB-056":False,
                                "MB-057":False}.items():
            self.assertTrue(score(expected, keys[ident]), ident)
        self.assertEqual([t["id"] for t in tasks.values() if t["scoring"]=="review"], ["MB-058"])
        self.assertIsNone(score(keys["MB-058"]["answer"], keys["MB-058"]))
        self.assertIsNone(score({"explanation":"A reviewer must assess this text.",
                                 "evidence":keys["MB-058"]["required_evidence"]}, keys["MB-058"]))
