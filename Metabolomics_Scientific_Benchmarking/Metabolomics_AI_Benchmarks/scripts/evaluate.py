"""Score benchmark submissions against separate keys."""
import argparse
from collections import defaultdict
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def read_jsonl(path):
    rows = {}
    for line in path.read_text().splitlines():
        row = json.loads(line)
        key = row["id"]
        if not isinstance(key, str) or not key or key in rows:
            raise ValueError(f"Invalid or duplicate task ID: {key}")
        rows[key] = row
    return rows


def score(answer, key):
    expected = key["answer"]
    mode = key["mode"]
    if mode == "number":
        return (type(answer) in (int, float) and math.isfinite(answer)
                and math.isclose(answer, expected, rel_tol=0, abs_tol=key["atol"]))
    if mode == "set":
        return (isinstance(answer, list) and all(isinstance(item, str) for item in answer)
                and set(answer) == set(expected))
    if mode == "exact":
        return type(answer) is type(expected) and answer == expected
    if mode == "review":
        if not isinstance(answer, dict) or not isinstance(answer.get("explanation"), str):
            return False
        evidence = answer.get("evidence")
        if not isinstance(evidence, list) or not all(isinstance(item, str) for item in evidence):
            return False
        return None if answer["explanation"].strip() and set(key["required_evidence"]).issubset(evidence) else False
    raise ValueError(f"Unknown scoring mode {mode}")


def evaluate(tasks, keys, responses):
    if tasks.keys() != keys.keys() or responses.keys() - tasks.keys():
        raise ValueError("Task, reference, or submission IDs are inconsistent")
    results = defaultdict(lambda: dict(correct=0, incorrect=0, missing=0, review=0))
    failures = defaultdict(int)
    for ident, task in tasks.items():
        if ident not in responses:
            outcome = "missing"
        else:
            outcome = {True:"correct", False:"incorrect", None:"review"}[score(responses[ident]["answer"], keys[ident])]
        results[task["category"]][outcome] += 1
        if outcome == "incorrect":
            failures[keys[ident].get("failure_mode", "unspecified")] += 1
    return {"categories": dict(results), "failure_modes": dict(failures)}


def main():
    command = argparse.ArgumentParser()
    command.add_argument("submission", type=Path)
    args = command.parse_args()
    print(json.dumps(evaluate(read_jsonl(ROOT/"configuration/tasks.jsonl"),
                              read_jsonl(ROOT/"configuration/keys.jsonl"),
                              read_jsonl(args.submission)), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
