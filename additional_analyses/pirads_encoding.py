"""Post hoc PI-RADS encoding checks on the original PI-CAI cohort.

Run from the project or give --source and --output. Requires the unchanged
run.py for cohort selection, numeric fits and the exact original AUC definition.
Writes only aggregate results. Does not call run_real or change the primary files.
"""
import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.special import expit

import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "04_analysis"))
import run as original

CENTERS = original.CENTERS
TYPES = ("numeric", "five_mle", "five_smoothed", "four_mle")
BOOT = original.BOOT
SEED = original.SEED
HERE = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, data):
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(data[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def fit(x, y, penalty):
    """Newton scoring of summed binomial log likelihood minus b'P b / 2."""
    beta = np.zeros(x.shape[1])
    for _ in range(100):
        mu = expit(x @ beta)
        grad = x.T @ (mu - y) + penalty @ beta
        information = x.T @ ((mu * (1 - mu))[:, None] * x) + penalty
        step = np.linalg.solve(information, grad)
        if not np.isfinite(step).all():
            raise ArithmeticError("nonfinite")
        if np.max(np.abs(step)) < 1e-9 and np.max(np.abs(grad)) < 1e-7:
            return beta
        beta -= step
    raise ArithmeticError("no_convergence")


def encode(score, density, kind):
    k = 4 if kind == "four_mle" else 5
    level = np.maximum(score, 6-k) - (6-k)
    design = np.column_stack((np.eye(k)[level], density))
    penalty = np.zeros((k+1, k+1))
    if kind == "five_smoothed":
        d = np.diff(np.eye(k), axis=0)
        penalty[:k, :k] = d.T @ d
    return level, design, penalty


def categorical(z, x, penalty, y, train, test):
    yt, xt = y[train], x[train]
    k = x.shape[1]-1
    n = np.bincount(z[train], minlength=k)
    events = np.bincount(z[train], weights=yt, minlength=k)
    smooth = penalty[0, 0] > 0
    if not smooth:
        if not n.all():
            return "empty_level", None
        if np.any((events == 0) | (n == events)):
            return "single_outcome_level", None
        # A common PSAD slope has a finite optimum if the two outcome
        # classes cannot be ordered perfectly within every category.
        overlap = False
        for level in range(k):
            use = z[train] == level
            yes, no = xt[use & (yt == 1), -1], xt[use & (yt == 0), -1]
            if yes.min() < no.max() and no.min() < yes.max():
                overlap = True
                break
        if not overlap:
            return "check_separation", None
    try:
        if smooth:
            pars = fit(xt[:, :-1], yt, penalty[:-1, :-1])
            # Enforce the exact equality at an unobserved boundary level,
            # avoiding spurious rank differences from floating-point noise.
            if n[0] == 0:
                assert n[1] and abs(pars[0]-pars[1]) < 1e-7
                pars[0] = pars[1]
            assert n[1:].min() > 0
            p0 = expit(pars[z[test]])
        else:
            # Exact categorical-only MLE, retaining ties in equal rates.
            p0 = (events / n)[z[test]]
        beta = fit(xt, yt, penalty)
        if smooth and n[0] == 0:
            assert abs(beta[0]-beta[1]) < 1e-7
            beta[0] = beta[1]
        p1 = expit(beta[z[test]] + x[test, -1] * beta[-1])
        return "ok", (original.auc(y[test], p0), original.auc(y[test], p1))
    except (ArithmeticError, np.linalg.LinAlgError):
        return "numeric_failure", None


def simulate(records):
    site = np.array([r["center"] for r in records])
    y = np.array([r["y"] for r in records], dtype=int)
    score = np.array([r["pirads"] for r in records], dtype=int)
    d = np.log2(1 + np.array([r["density"] for r in records])/0.10)
    assert len(y) == 982 and y.sum() == 403
    folds = [np.where(site == c)[0] for c in CENTERS]
    strata = [[idx[y[idx] == val] for val in (0, 1)] for idx in folds]
    matrices = [encode(score, d, k) for k in TYPES[1:]]
    fits = np.full((BOOT+1, len(TYPES), len(CENTERS), 2), np.nan)
    reason = {(k, c): Counter() for k in TYPES for c in CENTERS}
    support, point = [], {}
    rng = np.random.default_rng(SEED)
    for b in range(BOOT+1):
        groups = folds if b == 0 else [
            np.concatenate([g[rng.integers(0, len(g), len(g))] for g in pair])
            for pair in strata]
        for f, c in enumerate(CENTERS):
            test = groups[f]
            train = np.concatenate([g for j, g in enumerate(groups) if j != f])
            if not b:
                for lev in range(1, 6):
                    s = train[score[train] == lev]
                    support.append(dict(held_out=c, pirads=lev, training_n=len(s),
                                        cases=int(y[s].sum()), noncases=int(len(s)-y[s].sum()),
                                        test_n=int(sum(score[test] == lev))))
            if c == "PCNN":
                assert y[train[score[train] == 1]].sum() == 0
            # Refit both original models on this exact draw for paired contrasts.
            a, e = original.fit_predict([records[i] for i in train],
                                        [records[i] for i in test], "density")
            fits[b, 0, f] = original.auc(y[test], a), original.auc(y[test], e)
            if b:
                reason[(TYPES[0], c)]["ok"] += 1
            else:
                point[(TYPES[0], c)] = "ok"
                assert original.auc(y[test], a) == original.auc(y[test], score[test])
            for j, matrix in enumerate(matrices, start=1):
                label, result = categorical(*matrix, y, train, test)
                if result is not None:
                    fits[b, j, f] = result
                if b:
                    reason[TYPES[j], c][label] += 1
                else:
                    point[TYPES[j], c] = label
    return fits, reason, support, point


def summarize(fits, reason, point):
    rows, checks = [], []
    for j, kind in enumerate(TYPES):
        ok = np.isfinite(fits[1:, j]).all(axis=(1, 2))
        valid = int(ok.sum())
        failures = BOOT-valid
        allow = failures <= 0.05*BOOT and np.isfinite(fits[0, j]).all()
        for f,c in enumerate((*CENTERS, "equal_center_mean")):
            summary = c == "equal_center_mean"
            if not summary:
                counts = reason[kind, c]
                assert sum(counts.values()) == BOOT
                checks.append(dict(encoding=kind, held_out=c, point=point[kind,c],
                                   successful_folds=counts["ok"], empty=counts["empty_level"],
                                   pure=counts["single_outcome_level"],
                                   separation_check=counts["check_separation"],
                                   numerical_failure=counts["numeric_failure"]))
            current = fits[:, j].mean(axis=1) if summary else fits[:, j, f]
            original_fit = fits[:, 0].mean(axis=1) if summary else fits[:, 0, f]
            delta = current[:, 1]-current[:, 0]
            diff = delta-(original_fit[:, 1]-original_fit[:, 0])
            row = dict(encoding=kind, center=c, complete_draws=valid, failures=failures,
                       point_available=int(np.isfinite(current[0]).all()), interval_reported=int(allow))
            for name, v in (("auc_pirads", current[:, 0]), ("auc_plus_density", current[:, 1]),
                            ("auc_difference", delta), ("gain_change_vs_numeric", diff)):
                row[name] = float(v[0]) if np.isfinite(v[0]) else ""
                if allow and not (j == 0 and name == "gain_change_vs_numeric"):
                    lo, hi = np.quantile(v[1:][ok], [.025, .975], method="linear")
                    row[name+"_ci_low"], row[name+"_ci_high"] = float(lo), float(hi)
                else:
                    row[name+"_ci_low"] = row[name+"_ci_high"] = ""
            rows.append(row)
    return rows, checks


def main(source, output, reference):
    if sha(source) != original.EXPECTED_SHA:
        raise ValueError("Unexpected marksheet version")
    with source.open(encoding="utf-8-sig", newline="") as f:
        records, flow, audit = original.prepare(list(csv.DictReader(f)))
    assert not any(audit.values())
    if (original.ROOT / "03_data/flow.json").exists():
        assert sha(original.ROOT/"02_design/sap.md") == original.SAP_SHA
        assert flow == json.loads((original.ROOT/"03_data/flow.json").read_text())
    fits, reason, support, point = simulate(records)
    rows, checks = summarize(fits, reason, point)
    with reference.open(encoding="utf-8", newline="") as f:
        primary = list(csv.DictReader(f))
    assert len(primary) == 4 and BOOT == 2000 and SEED == 20261211
    for observed, saved in zip(rows[:4], primary):
        assert observed["center"] == saved["center"]
        for k, value in saved.items():
            if k.startswith("auc_"):
                assert abs(float(observed[k])-float(value)) < 1e-12, (k, saved["center"])
    assert not rows[7]["point_available"] and rows[7]["complete_draws"] == 0
    assert all(not z["separation_check"] and not z["numerical_failure"] for z in checks)
    output.mkdir(exist_ok=True, parents=True)
    for suffix, table in (("auc", rows), ("support", support), ("diagnostics", checks)):
        write(output/("pirads_encoding_"+suffix+".csv"), table)
    print("Primary point values and all original intervals matched. Aggregate output only.")


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--source", type=Path, default=original.SOURCE)
    arg.add_argument("--reference", type=Path, default=HERE.parent/"04_analysis/results/primary_auc.csv")
    arg.add_argument("--output", type=Path, default=HERE/"results")
    args = arg.parse_args()
    main(args.source, args.output, args.reference)
