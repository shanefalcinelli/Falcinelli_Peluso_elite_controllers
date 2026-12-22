"""Panel permutation, HLA associations and WEKA OneR. Python 3.12, numpy, pandas, scipy."""
import os
import re
import tempfile
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from scipy.stats.contingency import odds_ratio

out = Path("results")


def permutation(meta, npx):
    # Freedman–Lane test. Each permutation moves complete participant profiles.
    m = meta.dropna(subset=["Age", "Gender"]).sort_values(["Cohort", "SampleID"])
    y = npx.loc[m.SampleID].to_numpy()
    z = np.column_stack([np.ones(len(m)), m.Age, m.Gender == "Male"])
    x = np.column_stack([z, m.Cohort == "EC", m.Cohort == "ART"])
    residuals = y - z @ np.linalg.lstsq(z, y, rcond=None)[0]
    # Adjacent contrasts annihilate the reduced fitted values. Applying these
    # weights to permuted residuals is equivalent to refitting the full model.
    w = np.array([[0, 0, 0, 1, 0], [0, 0, 0, -1, 1]]) @ np.linalg.pinv(x)

    def count(effects):
        a, b = effects
        return max(np.sum((a > 0) & (b > 0)), np.sum((a < 0) & (b < 0)))

    observed = count(w @ y)
    draws = 99999
    rng = np.random.default_rng(20261222)
    extreme = 0
    for _ in range(draws):
        # Permute the weights by the inverse of the participant permutation.
        perm = rng.permutation(len(y))
        extreme += count(w[:, perm] @ residuals) >= observed
    pd.DataFrame([dict(statistic=observed, permutations=draws, extreme=extreme,
                       p=(extreme + 1) / (draws + 1))]).to_csv(out / "permutation.csv", index=False)


def hla():
    counts = pd.read_csv(out / "HLA_counts.csv").set_index("group")
    rows = []
    for first, ref in [("Selected", "Typical"), ("Selected", "ART"),
                       ("Typical", "ART"), ("AllEC", "ART")]:
        groups = counts.loc[[first, ref]]
        table = np.column_stack([groups.carriers, groups.total - groups.carriers])
        fit = odds_ratio(table, kind="conditional")
        ci = fit.confidence_interval(confidence_level=.95)
        rows.append(dict(first=first, ref=ref, OR=fit.statistic, low=ci.low, high=ci.high,
                         p=fisher_exact(table, alternative="two-sided").pvalue))
    pd.DataFrame(rows).to_csv(out / "Table_S3.csv", index=False)


def oner(meta, npx, classpath, directory):
    # WEKA 3.8.6. The class is the last column of the ARFF file.
    groups = pd.read_csv(out / "ec_groups.csv", dtype={"SampleID": str}).set_index("SampleID")
    x = npx.loc[groups.index].join(meta.set_index("SampleID")[["CD4abs", "Intact_10E6_FLIP"]])
    if x.isna().any().any():
        raise ValueError("Incomplete EC predictor matrix")
    # Keep the intermediate Weka input in the private results folder.
    path = directory / "EC.arff"
    with path.open("w") as file:
        print("@relation EC", file=file)
        for key in x:
            print(f"@attribute '{key}' numeric", file=file)
        print("@attribute subgroup {typical,selected}\n@data", file=file)
        x.assign(subgroup=groups.Union.map({True: "selected", False: "typical"})).to_csv(
            file, index=False, header=False)
    cmd = ["java", "-Dweka.packageManager.offline=true", "-cp", classpath,
           "weka.classifiers.rules.OneR", "-t", str(path), "-x", "10", "-s", "1", "-B", "6"]
    report = subprocess.check_output(cmd, text=True)
    (out / "OneR.txt").write_text(report)
    # Read the full-fit threshold directly from WEKA. Test the rule selection
    # procedure on held-out folds separately from this descriptive cutoff.
    model = report.split("=== Classifier model (full training set) ===")[1]
    rule = re.search(r"(?m)^([^:\n]+):\s*<\s*([-+.0-9eE]+)\s*-> selected\s*>=\s*([-+.0-9eE]+)\s*-> typical", model)
    if not rule or rule[1].strip() != "HCLS1" or float(rule[2]) != float(rule[3]):
        raise ValueError("Full-data OneR rule differs from Figure S3. Check results/OneR.txt.")
    cutoff = float(rule[2])
    cv = report.split("=== Stratified cross-validation ===")[1]
    counts = re.findall(r"(?m)^\s*(\d+)\s+(\d+)\s*\|\s*[ab] = (typical|selected)", cv)
    if [row[2] for row in counts] != ["typical", "selected"]:
        raise ValueError("Check WEKA class order")
    tn, fp, fn, tp = [int(value) for row in counts for value in row[:2]]
    auc = (tp / (tp + fn) + tn / (tn + fp)) / 2
    pd.DataFrame([dict(tn=tn, fp=fp, fn=fn, tp=tp, AUROC=auc, feature=rule[1].strip(), cutoff=cutoff)]).to_csv(out / "OneR.csv", index=False)


if __name__ == "__main__":
    task = sys.argv[1]
    if task == "tables":
        hla()
    else:
        meta = pd.read_csv("raw_data/meta.csv", dtype={"SampleID": str})
        meta.Cohort = meta.Cohort.replace({"HIV neg": "PWoH"})
        npx = pd.read_csv("raw_data/npx.csv", dtype={"SampleID": str}).pivot(
            index="SampleID", columns="Assay", values="NPX")
        if task == "2":
            permutation(meta, npx)
        elif task == "S3":
            with tempfile.TemporaryDirectory(dir=out) as directory:
                oner(meta, npx, os.environ["WEKA_CP"], Path(directory))
        else:
            raise ValueError("Expected 2, S3 or tables")
