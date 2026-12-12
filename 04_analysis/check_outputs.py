#!/usr/bin/env python3
"""Independent aggregate-output checks; does not read patient-level records."""

import csv
import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "04_analysis/results"
CENTERS = ("PCNN", "RUMC", "ZGT")


def table(name):
    with (RESULTS / name).open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


flow = json.loads((ROOT / "03_data/flow.json").read_text())
status = json.loads((RESULTS / "run_status.json").read_text())
audit = json.loads((RESULTS / "label_audit.json").read_text())
primary = table("primary_auc.csv")
assert len(primary) == 4
assert audit == {}, f"unresolved label audit: {audit}"
assert hashlib.sha256((ROOT / "03_data/raw/marksheet.csv").read_bytes()).hexdigest() == status["source_sha256"]
assert hashlib.sha256((ROOT / "02_design/sap.md").read_bytes()).hexdigest() == status["sap_sha256"]
assert sum(flow["centers"][c]["all_records"] for c in CENTERS) == flow["total_source_records"] == 1500
assert sum(flow["centers"][c]["structurally_eligible_records"] for c in CENTERS) == 997
assert sum(flow["centers"][c]["selected_patients"] for c in CENTERS) == 982
for center, row in zip(CENTERS, primary[:3]):
    f = flow["centers"][center]
    assert row["center"] == center
    assert int(row["n"]) == f["valid_outcome_patients"] == f["positive"] + f["negative"]
    assert int(row["positive"]) == f["positive"] and int(row["negative"]) == f["negative"]
    assert f["all_records"] >= f["histopath_recorded"] >= f["identifiers_available"]
    assert f["identifiers_available"] >= f["psa_available"] >= f["volume_positive"]
    assert f["volume_positive"] >= f["pirads_valid"] >= f["selected_patients"]
for row in primary:
    assert abs(float(row["auc_plus_density"]) - float(row["auc_pirads"]) - float(row["auc_difference"])) < 1e-12
    for key in ("auc_pirads", "auc_plus_density", "auc_difference"):
        assert float(row[key + "_ci_low"]) <= float(row[key]) <= float(row[key + "_ci_high"])
for key in ("auc_pirads", "auc_plus_density", "auc_difference"):
    assert abs(float(primary[-1][key]) - sum(float(r[key]) for r in primary[:3]) / 3) < 1e-12
assert int(primary[-1]["n"]) == 982 and int(primary[-1]["positive"]) == 403
assert status["primary_bootstrap"]["requested_bootstrap"] == 2000
assert status["primary_bootstrap"]["failed_bootstrap"] == 0
assert status["primary_status"] == "AVERAGE_GAIN_SUPPORTED" == (
    "AVERAGE_GAIN_SUPPORTED" if float(primary[-1]["auc_difference_ci_low"]) > 0 else "OTHER")
reported = table("reported_psad_auc.csv")
computed = table("computed_psad_same_subset_auc.csv")
assert [(r["center"], r["n"], r["positive"]) for r in reported] == [
    (r["center"], r["n"], r["positive"]) for r in computed]
print("Aggregate QC passed: flow, labels, hashes, paired effects, center mean, bootstrap and sensitivity subset.")
