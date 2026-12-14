"""Express the original paired AUC estimate in percentage points.

Run with --input primary_auc.csv --output auc_scale.csv, or use the repository defaults.
Reads only the locked aggregate results. No model fitting or new endpoints.
"""
import argparse
import csv
import hashlib
from decimal import Decimal as D
from pathlib import Path

BASE = Path(__file__).resolve().parent / "results"
SOURCE_SHA = "a2a4bf5a0e678b71aa28eaf16f2894399165122911213071aff6c70d78a2d1ec"


def derive(source, output):
    if hashlib.sha256(source.read_bytes()).hexdigest() != SOURCE_SHA:
        raise ValueError("Expected the verified primary_auc.csv")
    with source.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    sites, mean = rows[:-1], rows[-1]
    assert [r["center"] for r in sites] == ["PCNN", "RUMC", "ZGT"]
    assert mean["center"] == "equal_center_mean"
    for r in rows:
        diff = D(r["auc_plus_density"]) - D(r["auc_pirads"])
        assert abs(diff - D(r["auc_difference"])) < D("1e-14")
    assert abs(sum(D(r["auc_difference"]) for r in sites) / len(sites)
               - D(mean["auc_difference"])) < D("1e-14")
    # These are limits from the original joint bootstrap, never averages of limits.
    values = []
    for label, suffix in (("estimate", ""), ("lower_95", "_ci_low"), ("upper_95", "_ci_high")):
        raw = D(mean["auc_difference"+suffix])
        values.append([mean["center"], label, str(raw), f"{raw:.4f}", f"{100*raw:.2f}"])
    with output.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["estimand", "statistic", "source_auc_units", "auc_units", "percentage_points"])
        writer.writerows(values)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", type=Path, default=BASE.parent.parent / "04_analysis/results/primary_auc.csv")
    ap.add_argument("--output", type=Path, default=BASE / "auc_scale.csv")
    args = ap.parse_args()
    derive(args.input, args.output)
