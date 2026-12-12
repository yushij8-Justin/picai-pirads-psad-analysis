#!/usr/bin/env python3
"""Post hoc descriptive reporting tables from selected patients; no model fitting."""

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "04_analysis/results"
CENTERS = ("PCNN", "RUMC", "ZGT")


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def summary(values):
    clean = np.array([v for v in values if v is not None and np.isfinite(v)], dtype=float)
    if not len(clean):
        return {"available": 0, "median": "", "q1": "", "q3": ""}
    return {"available": len(clean), "median": float(np.median(clean)),
            "q1": float(np.quantile(clean, .25)), "q3": float(np.quantile(clean, .75))}


def generate(records):
    RESULTS.mkdir(parents=True, exist_ok=True)
    baseline, pirads, isup, hist = [], [], [], []
    for center in (*CENTERS, "overall"):
        group = [r for r in records if center == "overall" or r["center"] == center]
        record = {"center": center, "n": len(group), "positive": sum(r["y"] for r in group),
                  "negative": sum(1-r["y"] for r in group)}
        for field in ("age", "psa", "volume", "density"):
            stats = summary(r[field] for r in group)
            record.update({f"{field}_{key}": value for key, value in stats.items()})
        baseline.append(record)
        for score in range(1, 6):
            subset = [r for r in group if r["pirads"] == score]
            pirads.append({"center": center, "pirads": score, "n": len(subset),
                           "positive": sum(r["y"] for r in subset),
                           "negative": sum(1-r["y"] for r in subset)})
        counts = Counter(r["isup_grade"] for r in group)
        for grade in range(6):
            isup.append({"center": center, "isup_grade": grade, "n": counts[grade]})
        counts = Counter(r["histopath_type"] for r in group)
        for kind in ("SysBx", "MRBx", "SysBx+MRBx", "RP"):
            hist.append({"center": center, "histopath_type": kind, "n": counts[kind]})
    write_csv(RESULTS / "cohort_characteristics.csv", baseline)
    write_csv(RESULTS / "pirads_by_outcome.csv", pirads)
    write_csv(RESULTS / "isup_distribution.csv", isup)
    write_csv(RESULTS / "histopath_type.csv", hist)
    print("Generated aggregate descriptive reporting tables; no model refitting.")


if __name__ == "__main__":
    from run import SOURCE, EXPECTED_SHA, prepare
    assert hashlib.sha256(SOURCE.read_bytes()).hexdigest() == EXPECTED_SHA
    with SOURCE.open(newline="", encoding="utf-8-sig") as fh:
        raw = list(csv.DictReader(fh))
    records, flow, audit = prepare(raw)
    assert flow == json.loads((ROOT / "03_data/flow.json").read_text(encoding="utf-8"))
    assert not any(audit.values())
    generate(records)
