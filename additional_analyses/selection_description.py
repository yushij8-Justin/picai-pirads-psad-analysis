#!/usr/bin/env python3
"""Post hoc PI-CAI description of tissue-sampling records. Python 3.10+.

Run with --source marksheet.csv --output DIRECTORY, or run in the project.
No disease labels are used. All exported rows are group summaries.
"""
import argparse
import csv
import datetime as dt
import hashlib
from collections import Counter, defaultdict
from decimal import Decimal as D, ROUND_HALF_UP
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHA = "23eab23790886258440b4af2842733332003f2c59f0a007b1e7b6b44572cf0ae"
SITES = ("All", "PCNN", "RUMC", "ZGT")
TISSUE = {"SysBx", "MRBx", "SysBx+MRBx", "RP"}
FIELDS = ("center", "patient_id", "study_id", "mri_date", "histopath_type",
          "patient_age", "psa", "prostate_volume", "lesion_PIRADS")


def available(s, positive=False):
    if not s:
        return None
    v = D(s)
    return v if v.is_finite() and v >= 0 and (v > 0 or not positive) else None


def load(source):
    if hashlib.sha256(source.read_bytes()).hexdigest() != SHA:
        raise ValueError("Source does not match the frozen marksheet.")
    with source.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream)
        header = next(reader)
        use = [header.index(k) for k in FIELDS]
        for line in reader:
            site, pid, study, date, hist, age, psa, vol, scores = [line[i].strip() for i in use]
            assert site in SITES[1:] and hist in TISSUE | {""} and pid and study
            grades = [int(x.strip()) for x in scores.split(",")
                      if x.strip() in {"1", "2", "3", "4", "5"}]
            assert grades, "This study version requires a valid PI-RADS score for each exam."
            p, v = available(psa), available(vol, positive=True)
            yield dict(site=site, pid=pid, order=(dt.date.fromisoformat(date), study),
                       recorded=hist in TISSUE, age=available(age), psa=p, volume=v,
                       density=p / v if p is not None and v is not None else None,
                       score=max(grades))


def quantile(x, q):
    # Linear interpolation between order statistics, with zero-based ranks.
    i = (len(x)-1) * D(q)
    k = int(i)
    return x[k] + (i-k)*(x[min(k+1, len(x)-1)]-x[k])


def display(x, digits=1):
    return str(x.quantize(D(1).scaleb(-digits), rounding=ROUND_HALF_UP))


def percent(x, n):
    return display(D(x) * 100 / n) if n else ""


def summarize(a, unit, site, status):
    g = [r for r in a if r["recorded"] == status]
    n = len(g)
    result = dict(unit=unit, center=site, tissue_record="yes" if status else "no",
                  n=n, distinct_patients=len({r["pid"] for r in g}))
    for key, digits in (("age", 1), ("psa", 1), ("volume", 1), ("density", 3)):
        x = sorted(r[key] for r in g if r[key] is not None)
        result[key+"_available"] = len(x)
        result[key+"_missing"] = n-len(x)
        for label, q in (("q1", ".25"), ("median", ".5"), ("q3", ".75")):
            result[key+"_"+label] = display(quantile(x, q), digits) if x else ""
    counts = Counter(r["score"] for r in g)
    assert sum(counts[i] for i in range(1, 6)) == n
    for label, options in [(str(i), [i]) for i in range(1, 6)]+[("1_2", [1, 2]), ("3_5", [3, 4, 5])]:
        count = sum(counts[k] for k in options)
        result[f"pirads_{label}_n"] = count
        result[f"pirads_{label}_percent"] = percent(count, n)
    return result


def save(path, data):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, list(data[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def main(source, output):
    all_exams = list(load(source))
    by_id = defaultdict(list)
    for r in all_exams:
        by_id[r["pid"]].append(r)
    assert len(all_exams) == 1500 and len(by_id) == 1476
    assert all(len({r["site"] for r in g}) == 1 for g in by_id.values())
    # Choose before grouping, even if predictors are absent or a later exam had tissue.
    first = [min(g, key=lambda r: r["order"]) for g in by_id.values()]
    baselines, coverage, overlap = [], [], []
    for unit, data in (("examination", all_exams), ("one_per_patient", first)):
        for site in SITES:
            a = [r for r in data if site == "All" or r["site"] == site]
            for flag in [True, False]:
                baselines.append(summarize(a, unit, site, flag))
            for label, scores in [("all", range(1, 6)), ("1-2", (1, 2)), ("3-5", (3, 4, 5))]:
                g = [r for r in a if r["score"] in scores]
                m = sum(r["recorded"] for r in g)
                coverage.append(dict(unit=unit, center=site, pirads=label, total=len(g),
                                     recorded=m, no_record=len(g)-m, recorded_percent=percent(m, len(g)),
                                     score_share_all_percent=percent(len(g), len(a)),
                                     score_share_recorded_percent=percent(m, sum(r["recorded"] for r in a))))
            if unit == "examination":
                reps = Counter(r["pid"] for r in a)
                ids = [{r["pid"] for r in a if r["recorded"] == status} for status in (True, False)]
                assert len(ids[0] | ids[1]) == len(reps)
                overlap.append(dict(center=site, exams=len(a), patients=len(reps),
                                    with_record=len(ids[0]), without_record=len(ids[1]),
                                    in_both_groups=len(ids[0] & ids[1]),
                                    multiple_exams=sum(n > 1 for n in reps.values()),
                                    excess_exams=len(a)-len(reps)))
    assert [x["n"] for x in baselines[:8]] == [1032, 468, 350, 0, 485, 315, 197, 153]
    output.mkdir(exist_ok=True, parents=True)
    for suffix, table in (("baseline", baselines), ("coverage", coverage), ("overlap", overlap)):
        save(output / f"selection_{suffix}.csv", table)
    print("Saved three aggregate tables. No outcome analysis or patient export.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=HERE.parent/"03_data/raw/marksheet.csv")
    parser.add_argument("--output", type=Path, default=HERE/"results")
    args = parser.parse_args()
    main(args.source, args.output)
