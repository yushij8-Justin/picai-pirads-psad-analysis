#!/usr/bin/env python3
"""Frozen PI-CAI S2 analysis. Outputs aggregate data only; never exports rows/IDs.

Run from any directory:
  .venv/bin/python papers/2026-12-11-picai-pirads-psad/04_analysis/run.py --self-test
  .venv/bin/python papers/2026-12-11-picai-pirads-psad/04_analysis/run.py
"""

import argparse
import csv
import hashlib
import json
import math
import warnings
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.special import expit
from scipy.stats import rankdata
import statsmodels.api as sm


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "03_data/raw/marksheet.csv"
RESULTS = ROOT / "04_analysis/results"
EXPECTED_SHA = "23eab23790886258440b4af2842733332003f2c59f0a007b1e7b6b44572cf0ae"
SAP_SHA = "5260b9d084090502717ffc2baf8b65d17efe838da964670b5803281ead902998"
CENTERS = ("PCNN", "RUMC", "ZGT")
HIST = ("SysBx", "MRBx", "SysBx+MRBx", "RP")
REQUIRED = {"patient_id", "study_id", "mri_date", "center", "histopath_type", "psa",
            "prostate_volume", "psad", "lesion_PIRADS", "lesion_ISUP", "case_ISUP", "case_csPCa"}
SEED = 20261211
BOOT = 2000


def missing(value):
    return str(value or "").strip().lower() in {"", "nan", "na", "n/a", "none", "null"}


def finite_num(value, minimum=None):
    if missing(value):
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(number) or (minimum is not None and number < minimum):
        return None
    return number


def integer_grade(value):
    number = finite_num(value)
    if number is None or not number.is_integer() or not 0 <= number <= 5:
        return None
    return int(number)


def boolean_label(value):
    token = str(value or "").strip().lower()
    if token in {"1", "true", "yes"}:
        return 1
    if token in {"0", "false", "no"}:
        return 0
    return None


def pirads_max(value):
    grades = []
    for token in str(value or "").split(","):
        token = token.strip()
        if token in {"1", "2", "3", "4", "5"}:
            grades.append(int(token))
    return max(grades) if grades else None


def lesion_grade_max(value):
    tokens = [x.strip() for x in str(value or "").split(",")]
    grades = [integer_grade(x) for x in tokens if not missing(x)]
    invalid = any(x is None for x in grades)
    valid = [x for x in grades if x is not None]
    return (max(valid) if valid else None), invalid


def date_key(row):
    raw = str(row["mri_date"] or "").strip()
    try:
        date = pd.to_datetime(raw, errors="raise")
        stamp = date.isoformat()
    except (ValueError, TypeError, OverflowError):
        stamp = "9999-12-31"
    return stamp, str(row["study_id"])


def prepare(rows):
    """Filter on structure, select one exam per patient, then unlock labels."""
    flow = {center: Counter() for center in CENTERS}
    hist_all = {center: Counter() for center in CENTERS}
    eligible = []
    for row in rows:
        center = str(row["center"] or "").strip()
        if center not in CENTERS:
            continue
        c = flow[center]
        c["all_records"] += 1
        hist_type = str(row["histopath_type"] or "").strip()
        hist_all[center][hist_type if hist_type in HIST else "missing_or_other"] += 1
        if hist_type not in HIST:
            continue
        c["histopath_recorded"] += 1
        if missing(row["patient_id"]) or missing(row["study_id"]):
            continue
        c["identifiers_available"] += 1
        psa = finite_num(row["psa"], 0)
        if psa is None:
            continue
        c["psa_available"] += 1
        volume = finite_num(row["prostate_volume"], 0)
        if volume is None or volume == 0:
            continue
        c["volume_positive"] += 1
        pirads = pirads_max(row["lesion_PIRADS"])
        if pirads is None:
            continue
        c["pirads_valid"] += 1
        c["structurally_eligible_records"] += 1
        eligible.append((row, psa, volume, pirads))

    by_patient = defaultdict(list)
    for item in eligible:
        by_patient[str(item[0]["patient_id"])].append(item)
    cross_center = {patient for patient, items in by_patient.items()
                    if len({str(x[0]["center"]).strip() for x in items}) > 1}
    selected = []
    for patient, items in by_patient.items():
        if patient in cross_center:
            for center in {str(x[0]["center"]).strip() for x in items}:
                flow[center]["cross_center_patients_excluded"] += 1
            continue
        selected.append(min(items, key=lambda x: date_key(x[0])))

    audit = Counter()
    retained = []
    for row, psa, volume, pirads in selected:
        center = str(row["center"]).strip()
        c = flow[center]
        c["selected_patients"] += 1
        grade = integer_grade(row["case_ISUP"])
        if grade is None:
            c["invalid_or_missing_case_isup"] += 1
            continue
        c["valid_outcome_patients"] += 1
        y = int(grade >= 2)
        c["positive"] += y
        c["negative"] += 1 - y
        reported_label = boolean_label(row["case_csPCa"])
        if reported_label is None:
            audit["case_cspca_unparseable"] += 1
        elif reported_label != y:
            audit["case_cspca_discordant"] += 1
        lesion_grade, lesion_invalid = lesion_grade_max(row["lesion_ISUP"])
        if lesion_invalid:
            audit["lesion_isup_invalid_token"] += 1
        if lesion_grade is None:
            audit["lesion_isup_no_numeric_grade"] += 1
        elif int(lesion_grade >= 2) != y:
            audit["lesion_isup_binary_discordant"] += 1
        reported_psad = finite_num(row["psad"], 0)
        retained.append({"center": center, "y": y, "pirads": pirads,
                         "density": psa / volume, "reported_density": reported_psad,
                         "histopath_type": str(row["histopath_type"]).strip(),
                         "age": finite_num(row.get("patient_age"), 0),
                         "psa": psa, "volume": volume, "isup_grade": grade})

    flow_out = {
        "status": "final patient selection and outcome flow",
        "source_sha256": EXPECTED_SHA,
        "sap_sha256": SAP_SHA,
        "total_source_records": len(rows),
        "cross_center_unique_patients_excluded": len(cross_center),
        "centers": {
            center: {key: int(flow[center][key]) for key in (
                "all_records", "histopath_recorded", "identifiers_available",
                "psa_available", "volume_positive", "pirads_valid",
                "structurally_eligible_records", "cross_center_patients_excluded",
                "selected_patients", "invalid_or_missing_case_isup",
                "valid_outcome_patients", "positive", "negative")}
            | {"histopath_type_all_records": dict(hist_all[center])}
            for center in CENTERS
        },
    }
    return retained, flow_out, dict(audit)


def auc(y, probabilities):
    y = np.asarray(y, dtype=int)
    positive, negative = int(y.sum()), int(len(y) - y.sum())
    if not positive or not negative:
        raise ValueError("AUC requires both outcome classes")
    ranks = rankdata(np.asarray(probabilities, dtype=float))
    return float((ranks[y == 1].sum() - positive * (positive + 1) / 2) / (positive * negative))


def matrix(records, density_key):
    scores = np.array([r["pirads"] for r in records], dtype=float)
    density = np.array([r[density_key] for r in records], dtype=float)
    return np.column_stack((np.ones(len(records)), scores, np.log2(1 + density / 0.10)))


def fit_predict(train, test, density_key):
    y = np.array([r["y"] for r in train], dtype=int)
    x_train, x_test = matrix(train, density_key), matrix(test, density_key)
    out = []
    for width in (2, 3):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            fitted = sm.Logit(y, x_train[:, :width]).fit(disp=0, maxiter=100)
        if not fitted.mle_retvals.get("converged", False):
            raise RuntimeError("unpenalized logistic failed to converge")
        predicted = expit(x_test[:, :width] @ fitted.params)
        if not np.all(np.isfinite(predicted)):
            raise RuntimeError("nonfinite prediction")
        out.append(predicted)
    return out


def validation(records, centers=CENTERS, density_key="density", boot=BOOT, seed=SEED):
    by_center = {center: [r for r in records if r["center"] == center] for center in centers}
    if any(min(sum(r["y"] for r in subset), sum(1-r["y"] for r in subset)) < 20
           for subset in by_center.values()):
        raise ValueError("center below frozen 20 positive/20 negative stopping threshold")
    def folds(groups, predictions=False):
        metrics, oof = {}, []
        for center in centers:
            test = groups[center]
            train = [r for other in centers if other != center for r in groups[other]]
            p0, p1 = fit_predict(train, test, density_key)
            y = [r["y"] for r in test]
            metrics[center] = (auc(y, p0), auc(y, p1))
            if predictions:
                oof.extend((r, float(a), float(b)) for r, a, b in zip(test, p0, p1))
        return metrics, oof
    point, oof = folds(by_center, True)
    rng = np.random.default_rng(seed)
    draws = {center: [] for center in centers}
    failed = 0
    for _ in range(boot):
        sample = {}
        for center, subset in by_center.items():
            classes = [[r for r in subset if r["y"] == label] for label in (0, 1)]
            sample[center] = [r for cls in classes for r in (cls[i] for i in rng.integers(0, len(cls), len(cls)))]
        try:
            metrics, _ = folds(sample)
        except (ValueError, RuntimeError, np.linalg.LinAlgError, Warning):
            failed += 1
            continue
        for center in centers:
            draws[center].append(metrics[center])
    interval_valid = failed <= 0.05 * boot
    rows = []
    for center in centers:
        subset = by_center[center]
        arr = np.array(draws[center], dtype=float).reshape(-1, 2)
        p0, p1 = point[center]
        row = {"center": center, "n": len(subset), "positive": sum(r["y"] for r in subset),
               "negative": sum(1-r["y"] for r in subset), "auc_pirads": p0,
               "auc_plus_density": p1, "auc_difference": p1-p0}
        for key, values in (("auc_pirads", arr[:, 0]), ("auc_plus_density", arr[:, 1]),
                            ("auc_difference", arr[:, 1]-arr[:, 0])):
            row[key + "_ci_low"] = float(np.quantile(values, .025)) if interval_valid else None
            row[key + "_ci_high"] = float(np.quantile(values, .975)) if interval_valid else None
        rows.append(row)
    mean = {"center": "equal_center_mean", "n": sum(r["n"] for r in rows),
            "positive": sum(r["positive"] for r in rows), "negative": sum(r["negative"] for r in rows)}
    arr0 = np.mean([np.asarray(draws[c])[:, 0] for c in centers], axis=0) if interval_valid else np.array([])
    arr1 = np.mean([np.asarray(draws[c])[:, 1] for c in centers], axis=0) if interval_valid else np.array([])
    for key, values in (("auc_pirads", arr0), ("auc_plus_density", arr1),
                        ("auc_difference", arr1-arr0)):
        mean[key] = float(np.mean([r[key] for r in rows]))
        mean[key + "_ci_low"] = float(np.quantile(values, .025)) if interval_valid else None
        mean[key + "_ci_high"] = float(np.quantile(values, .975)) if interval_valid else None
    rows.append(mean)
    return rows, oof, {"requested_bootstrap": boot, "successful_bootstrap": boot-failed,
                       "failed_bootstrap": failed, "interval_reportable": interval_valid,
                       "seed": seed}


def write_csv(path, rows):
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_json(path, content):
    path.write_text(json.dumps(content, ensure_ascii=False, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def calibration(oof):
    rows = []
    for center in CENTERS:
        group = [(r, a, b) for r, a, b in oof if r["center"] == center]
        y = np.array([r["y"] for r, _, _ in group])
        for model, index in (("pirads", 1), ("plus_density", 2)):
            probs = np.array([item[index] for item in group])
            row = {"center": center, "model": model, "n": len(group),
                   "positive": int(y.sum()), "observed_fraction": float(y.mean()),
                   "mean_predicted": float(probs.mean()), "calibration_intercept": None,
                   "intercept_ci_low": None, "intercept_ci_high": None,
                   "calibration_slope": None, "slope_ci_low": None, "slope_ci_high": None}
            if min(y.sum(), len(y)-y.sum()) >= 20:
                logits = np.log(np.clip(probs, 1e-12, 1-1e-12) / np.clip(1-probs, 1e-12, 1))
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter("error")
                        intercept = sm.GLM(y, np.ones((len(y), 1)), family=sm.families.Binomial(),
                                           offset=logits).fit()
                        slope = sm.Logit(y, np.column_stack((np.ones(len(y)), logits))).fit(disp=0)
                    ci_i, ci_s = intercept.conf_int(), slope.conf_int()
                    row.update(calibration_intercept=float(intercept.params[0]),
                               intercept_ci_low=float(ci_i[0, 0]), intercept_ci_high=float(ci_i[0, 1]),
                               calibration_slope=float(slope.params[1]),
                               slope_ci_low=float(ci_s[1, 0]), slope_ci_high=float(ci_s[1, 1]))
                except (ValueError, RuntimeError, np.linalg.LinAlgError, Warning):
                    pass
            rows.append(row)
    return rows


def self_test():
    assert pirads_max("N/A, 3, 5") == 5
    assert pirads_max("N/A") is None
    assert auc([0, 0, 1, 1], [.1, .5, .5, .9]) == .875
    assert integer_grade("2.0") == 2 and integer_grade("2.5") is None
    rng = np.random.default_rng(57)
    rows = []
    for center in CENTERS:
        for i in range(100):
            score = int(rng.integers(2, 6))
            psa = float(rng.uniform(3, 20))
            volume = float(rng.uniform(30, 100))
            risk = expit(-3.2 + .58 * score + 1.2 * psa / volume)
            label = int(rng.random() < risk)
            rows.append({"patient_id": f"{center}-{i}", "study_id": f"{center}-{i}",
                         "mri_date": "2020-01-01", "center": center, "histopath_type": "SysBx",
                         "psa": str(psa), "prostate_volume": str(volume), "psad": str(psa/volume),
                         "lesion_PIRADS": str(score), "lesion_ISUP": str(2 if label else 1),
                         "case_ISUP": str(2 if label else 1), "case_csPCa": str(bool(label))})
    rows.append(dict(rows[0], study_id="later", mri_date="2021-01-01", case_ISUP=""))
    prepared, flow, audit = prepare(rows)
    assert len(prepared) == 300 and not any(audit.values())
    assert sum(flow["centers"][c]["selected_patients"] for c in CENTERS) == 300
    metrics, oof, boot = validation(prepared, boot=12)
    assert len(metrics) == 4 and len(oof) == 300 and boot["successful_bootstrap"] == 12
    print("Synthetic test passed: selection, label audit, paired AUC, refitting bootstrap.")


def run_real():
    assert hashlib.sha256(SOURCE.read_bytes()).hexdigest() == EXPECTED_SHA, "source version changed"
    assert hashlib.sha256((ROOT / "02_design/sap.md").read_bytes()).hexdigest() == SAP_SHA, "SAP changed"
    with SOURCE.open(newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        if not REQUIRED <= set(reader.fieldnames or []):
            raise RuntimeError(f"source columns missing: {sorted(REQUIRED - set(reader.fieldnames or []))}")
        raw = list(reader)
    records, flow, audit = prepare(raw)
    RESULTS.mkdir(parents=True, exist_ok=True)
    write_json(ROOT / "03_data/flow.json", flow)
    write_json(RESULTS / "label_audit.json", audit)
    status = {"source_sha256": EXPECTED_SHA, "sap_sha256": SAP_SHA, "seed": SEED,
              "bootstrap_repetitions": BOOT, "numpy": np.__version__,
              "pandas": pd.__version__, "scipy": scipy.__version__,
              "statsmodels": sm.__version__, "s3_final_flow_created": True}
    critical = ("case_cspca_unparseable", "case_cspca_discordant",
                "lesion_isup_invalid_token", "lesion_isup_binary_discordant")
    if any(audit.get(x, 0) for x in critical):
        status.update(primary_status="STOPPED_LABEL_AUDIT", stop_reason=critical)
        write_json(RESULTS / "run_status.json", status)
        print("Stopped at frozen label audit; see aggregate audit and flow.")
        return
    if any(min(flow["centers"][c]["positive"], flow["centers"][c]["negative"]) < 20 for c in CENTERS):
        status.update(primary_status="STOPPED_CENTER_CLASS_COUNT")
        write_json(RESULTS / "run_status.json", status)
        print("Stopped at frozen 20/20 center class threshold; see aggregate flow.")
        return
    from summarize_cohort import generate as generate_cohort_tables
    generate_cohort_tables(records)
    try:
        primary, oof, boot = validation(records)
    except (ValueError, RuntimeError, np.linalg.LinAlgError, Warning) as exc:
        status.update(primary_status="STOPPED_PRIMARY_MODEL", stop_reason=str(exc))
        write_json(RESULTS / "run_status.json", status)
        print("Stopped at frozen model failure rule; see run status.")
        return
    write_csv(RESULTS / "primary_auc.csv", primary)
    status["primary_bootstrap"] = boot
    main = primary[-1]
    if not boot["interval_reportable"]:
        status["primary_status"] = "INDETERMINATE_BOOTSTRAP_FAILURE"
    elif main["auc_difference_ci_low"] > 0:
        status["primary_status"] = "AVERAGE_GAIN_SUPPORTED"
    elif main["auc_difference_ci_high"] <= 0:
        status["primary_status"] = "AVERAGE_GAIN_REFUTED"
    else:
        status["primary_status"] = "AVERAGE_GAIN_UNCERTAIN"
    status["prespecified_magnitude_reached"] = main["auc_difference"] >= .03
    status["all_centers_nonnegative"] = all(r["auc_difference"] >= 0 for r in primary[:-1])
    write_csv(RESULTS / "calibration.csv", calibration(oof))
    grade3 = [(r, a, b) for r, a, b in oof if r["pirads"] == 3]
    y3 = [r["y"] for r, _, _ in grade3]
    grade3_row = {"n": len(grade3), "positive": sum(y3), "negative": len(y3)-sum(y3),
                  "observed_fraction": sum(y3)/len(y3) if y3 else None,
                  "auc_pirads": None, "auc_plus_density": None}
    if min(grade3_row["positive"], grade3_row["negative"]) >= 20:
        grade3_row["auc_pirads"] = auc(y3, [a for _, a, _ in grade3])
        grade3_row["auc_plus_density"] = auc(y3, [b for _, _, b in grade3])
    write_csv(RESULTS / "pirads3_descriptive.csv", [grade3_row])
    sensitivities = {}
    reported = [r for r in records if r["center"] in ("RUMC", "ZGT")
                and r["reported_density"] is not None and r["reported_density"] > 0]
    for name, subset, centers, density_key in (
            ("reported_psad", reported, ("RUMC", "ZGT"), "reported_density"),
            ("computed_psad_same_subset", reported, ("RUMC", "ZGT"), "density"),
            ("biopsy_only", [r for r in records if r["histopath_type"] != "RP"], CENTERS, "density")):
        try:
            result, _, info = validation(subset, centers, density_key, boot=BOOT)
            write_csv(RESULTS / f"{name}_auc.csv", result)
            sensitivities[name] = {"status": "estimated", "bootstrap": info}
        except (ValueError, RuntimeError, np.linalg.LinAlgError, Warning) as exc:
            sensitivities[name] = {"status": "not_estimable", "reason": str(exc),
                                   "n_by_center": {c: sum(r["center"] == c for r in subset) for c in centers}}
    status["sensitivity_analyses"] = sensitivities
    write_json(RESULTS / "run_status.json", status)
    from prepare_reporting import generate as generate_reporting
    generate_reporting()
    print(json.dumps({"primary_status": status["primary_status"],
                      "n": len(records), "audit": audit,
                      "primary_bootstrap_failed": boot["failed_bootstrap"]}, ensure_ascii=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    self_test() if args.self_test else run_real()
