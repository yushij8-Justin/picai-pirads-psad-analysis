#!/usr/bin/env python3
"""Create manuscript-ready numbers from aggregate S3/S4 outputs only."""

import csv
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "04_analysis/results"


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def generate():
    flow = json.loads((ROOT / "03_data/flow.json").read_text(encoding="utf-8"))
    primary = read_csv(RESULTS / "primary_auc.csv")
    status = json.loads((RESULTS / "run_status.json").read_text(encoding="utf-8"))
    assert len(primary) == 4 and status.get("primary_status")
    values = []

    def add(key, value, source, digits=None):
        display = "" if value is None or value == "" else (
            f"{float(value):.{digits}f}" if digits is not None else str(int(value)))
        values.append({"key": key, "display_value": display, "source": source})

    centers = ("PCNN", "RUMC", "ZGT")
    f = flow["centers"]
    add("all_exams", flow["total_source_records"], "03_data/flow.json")
    for key, field in (("histopath_exams", "histopath_recorded"),
                       ("structural_exams", "structurally_eligible_records"),
                       ("selected_patients", "selected_patients"),
                       ("positive", "positive"), ("negative", "negative")):
        add(key, sum(f[c][field] for c in centers), "03_data/flow.json")
    add("excluded_no_histopath", sum(f[c]["all_records"]-f[c]["histopath_recorded"] for c in centers), "03_data/flow.json")
    add("excluded_structural", sum(f[c]["histopath_recorded"]-f[c]["structurally_eligible_records"] for c in centers), "03_data/flow.json")
    add("repeat_exams_removed", sum(f[c]["structurally_eligible_records"]-f[c]["selected_patients"] for c in centers), "03_data/flow.json")
    for c in centers:
        for field in ("all_records", "histopath_recorded", "structurally_eligible_records",
                      "selected_patients", "positive", "negative"):
            add(f"{c}_{field}", f[c][field], "03_data/flow.json")
        add(f"{c}_positive_percent", 100*f[c]["positive"]/f[c]["selected_patients"], "03_data/flow.json", 1)
    add("overall_positive_percent", 100*sum(f[c]["positive"] for c in centers)/sum(f[c]["selected_patients"] for c in centers), "03_data/flow.json", 1)
    for row in primary:
        c = row["center"]
        for field in ("auc_pirads", "auc_pirads_ci_low", "auc_pirads_ci_high",
                      "auc_plus_density", "auc_plus_density_ci_low", "auc_plus_density_ci_high",
                      "auc_difference", "auc_difference_ci_low", "auc_difference_ci_high"):
            add(f"{c}_{field}", row[field], "04_analysis/results/primary_auc.csv", 3)
        if c == "equal_center_mean":
            for field in ("auc_difference", "auc_difference_ci_low", "auc_difference_ci_high"):
                add(f"{c}_{field}_4dp", row[field], "04_analysis/results/primary_auc.csv", 4)
    for filename, label in (("reported_psad_auc.csv", "reported_psad"),
                            ("computed_psad_same_subset_auc.csv", "computed_same_subset"),
                            ("biopsy_only_auc.csv", "biopsy_only")):
        if not (RESULTS / filename).exists():
            continue
        for row in read_csv(RESULTS / filename):
            c = row["center"]
            add(f"{label}_{c}_n", row["n"], f"04_analysis/results/{filename}")
            for field in ("auc_difference", "auc_difference_ci_low", "auc_difference_ci_high"):
                add(f"{label}_{c}_{field}", row[field], f"04_analysis/results/{filename}", 3)
    grade3 = read_csv(RESULTS / "pirads3_descriptive.csv")[0]
    for field in ("n", "positive", "negative"):
        add(f"pirads3_{field}", grade3[field], "04_analysis/results/pirads3_descriptive.csv")
    for row in read_csv(RESULTS / "calibration.csv"):
        c, model = row["center"], row["model"]
        for field in ("observed_fraction", "mean_predicted", "calibration_intercept",
                      "intercept_ci_low", "intercept_ci_high", "calibration_slope",
                      "slope_ci_low", "slope_ci_high"):
            if row[field]:
                add(f"{c}_{model}_{field}", row[field], "04_analysis/results/calibration.csv", 3)
    characteristics = RESULTS / "cohort_characteristics.csv"
    if characteristics.exists():
        for row in read_csv(characteristics):
            c = row["center"]
            for field in ("age", "psa", "volume", "density"):
                for statistic in ("median", "q1", "q3"):
                    digits = 3 if field == "density" else 1
                    add(f"{c}_{field}_{statistic}", row[f"{field}_{statistic}"],
                        "04_analysis/results/cohort_characteristics.csv", digits)
    add("bootstrap_repetitions", status["primary_bootstrap"]["requested_bootstrap"], "04_analysis/results/run_status.json")
    add("bootstrap_failed", status["primary_bootstrap"]["failed_bootstrap"], "04_analysis/results/run_status.json")
    write_csv(RESULTS / "reporting_numbers.csv", values)
    print(f"Prepared {len(values)} manuscript display values from aggregate outputs.")


if __name__ == "__main__":
    generate()
