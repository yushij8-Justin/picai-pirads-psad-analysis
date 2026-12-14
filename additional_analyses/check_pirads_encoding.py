"""Check aggregate PI-RADS sensitivity results against the original analysis."""
from pathlib import Path
from math import isclose
import csv
import numpy as np
import statsmodels.api as sm

HERE = Path(__file__).resolve().parent
FOLDER = HERE/"results"
SITES = ("PCNN", "RUMC", "ZGT")
CODES = ("numeric", "five_mle", "five_smoothed", "four_mle")


def read(name):
    folder = HERE.parent / "04_analysis/results" if name in ("primary_auc", "pirads_by_outcome") else FOLDER
    with (folder/(name+".csv")).open() as f:
        return list(csv.DictReader(f))


counts = {(r["center"], int(r["pirads"])): r for r in read("pirads_by_outcome")}
support = read("pirads_encoding_support")
assert len(support) == 15
for site in SITES:
    train = [row for row in support if row["held_out"] == site]
    for row in train:
        lev = int(row["pirads"])
        assert int(row["test_n"]) == int(counts[site, lev]["n"])
        for key, old in [("training_n", "n"), ("cases", "positive"), ("noncases", "negative")]:
            assert int(row[key]) == sum(int(counts[s, lev][old]) for s in SITES if s != site)
    ys = np.array([[int(z["cases"]), int(z["noncases"])] for z in train])
    beta = sm.GLM(ys, sm.add_constant(np.arange(1,6)), family=sm.families.Binomial()).fit().params
    assert beta[1] > 0
assert (support[0]["cases"], support[0]["training_n"], support[0]["test_n"]) == ("0","1","90")
results = {(r["encoding"], r["center"]): r for r in read("pirads_encoding_auc")}
assert len(results)==16
for z in read("primary_auc"):
    for key in z:
        if key.startswith("auc_"):
            assert isclose(float(results["numeric", z["center"]][key]), float(z[key]), abs_tol=1e-12, rel_tol=0)
for code in CODES:
    mean = results[code, "equal_center_mean"]
    if code=="five_mle":
        assert not mean["auc_difference"] and not results[code,"PCNN"]["auc_pirads"]
        assert int(mean["complete_draws"])==0
    else:
        for key in ("auc_pirads", "auc_plus_density", "auc_difference", "gain_change_vs_numeric"):
            assert abs(float(mean[key])-np.mean([float(results[code,s][key]) for s in SITES])) < 1e-12
    for site in (*SITES, "equal_center_mean"):
        r = results[code, site]
        if r["auc_difference"]:
            difference = float(r["auc_plus_density"])-float(r["auc_pirads"])
            assert abs(float(r["auc_difference"])-difference)<1e-12
            assert abs(float(r["gain_change_vs_numeric"])-difference+float(results["numeric",site]["auc_difference"]))<1e-12
        assert int(r["complete_draws"])+int(r["failures"])==2000
        assert bool(r["auc_difference_ci_low"])==(int(r["failures"])<=100)
        if r["auc_difference_ci_low"]:
            assert float(r["auc_difference_ci_low"])<float(r["auc_difference_ci_high"])
for row in read("pirads_encoding_diagnostics"):
    assert sum(int(row[k]) for k in ("successful_folds", "empty", "pure", "separation_check", "numerical_failure"))==2000
    assert row["separation_check"]==row["numerical_failure"]=="0"
    if row["encoding"]=="five_mle" and row["held_out"]=="PCNN":
        assert (row["empty"],row["pure"])==("786","1214")
assert [int(results[c,"equal_center_mean"]["complete_draws"]) for c in CODES]==[2000,0,2000,1922]
print("Aggregate checks passed: training support, baseline ordering, paired estimates, original intervals and failures.")
