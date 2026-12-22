"""Draw Figures 2 and S2 from Supplementary Data 1 and 2. Optionally compare refitted results."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import f, false_discovery_control

import volcano


def omnibus(long):
    """Recover the two-df cohort F test used to order the Figure 2A columns."""
    effects = long.pivot(index="Assay", columns="contrast", values="effect_NPX")
    var = long.pivot(index="Assay", columns="contrast", values="standard_error") ** 2
    ec, art = effects.EC_minus_PWoH, effects.ART_minus_PWoH
    np.testing.assert_allclose(art - ec, effects.ART_minus_EC, atol=1e-11)
    # Var(ART - EC) determines the covariance of the two contrasts vs PWoH.
    v1, v2 = var.EC_minus_PWoH, var.ART_minus_PWoH
    cov = (v1 + v2 - var.ART_minus_EC) / 2
    statistic = (v2 * ec**2 + v1 * art**2 - 2 * cov * ec * art) / (v1 * v2 - cov**2) / 2
    # Intercept, two cohort indicators, age and gender.
    n = long.model_participants.unique().item()
    q = false_discovery_control(f.sf(statistic, 2, n - 5), method="bh")
    pattern = np.select([(ec > 0) & (art > ec), (ec < 0) & (art < ec)],
                        ["Increasing", "Decreasing"], default="Nonmonotonic")
    return pd.DataFrame({"Assay": effects.index, "EC_minus_PWoH_effect": ec,
                         "ART_minus_PWoH_effect": art, "overall_cohort_BH_q_368": q,
                         "point_estimate_pattern": pattern})


def compare(name, reference, keys):
    calculated = pd.read_csv(Path("results") / (name + ".csv"))
    a = reference.set_index(keys, verify_integrity=True).sort_index()
    b = calculated.set_index(keys, verify_integrity=True).sort_index()
    pd.testing.assert_index_equal(a.index, b.index)
    for field in a.columns:
        if field in ("OlinkID", "UniProt") and field not in b:
            continue
        if pd.api.types.is_numeric_dtype(a[field]):
            np.testing.assert_allclose(a[field], b[field], rtol=1e-10, atol=1e-12, err_msg=field)
        else:
            pd.testing.assert_series_equal(a[field], b[field], check_dtype=False)
    print(f"{name}: {len(a):,} rows agree.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cohort", help="Supplementary Data 1 (.xlsx)")
    parser.add_argument("subgroups", help="Supplementary Data 2 (.xlsx)")
    parser.add_argument("--check", action="store_true", help="Compare against results from run.R 2 S2")
    args = parser.parse_args()
    cohort = pd.read_excel(args.cohort)
    sub = pd.read_excel(args.subgroups).rename(columns={
        "Olink ID": "OlinkID", "Selected, n": "selected_n", "Other, n": "other_n",
        "Mean NPX, selected": "selected_mean", "Mean NPX, other": "other_mean",
        "Difference in NPX": "effect", "95% CI, lower": "low", "95% CI, upper": "high",
        "P value": "p", "BH-adjusted P": "q", "−log₁₀(adjusted P)": "minus_log10_q",
        "Adjusted P < 0.05": "significant"})
    sub.Selection = sub.Selection.replace({"Union of Figure 3A–C": "Union", "Figure 3A": "A",
                                           "Figure 3B": "B", "Figure 3C": "C"})
    if (len(cohort) != 1104 or len(sub) != 1472 or sub.duplicated(["Panel", "Assay"]).any()
            or set(sub["Panel"]) != set("ABCD")):
        raise ValueError("Check the two Supplementary Data workbooks and their order.")
    effects = omnibus(cohort)
    if args.check:
        compare("Supplementary_Data_1", cohort, ["Assay", "contrast"])
        compare("Supplementary_Data_2", sub, ["Panel", "Assay"])
        compare("cohort_effects", effects, ["Assay"])

    volcano.OUT = Path("results") / "supplements"
    volcano.OUT.mkdir(exist_ok=True, parents=True)
    cohort.to_csv(volcano.OUT / "Supplementary_Data_1.csv", index=False)
    sub.to_csv(volcano.OUT / "Supplementary_Data_2.csv", index=False)
    effects.to_csv(volcano.OUT / "cohort_effects.csv", index=False)
    for target in ("2", "S2"):
        volcano.render(target)
    print("Wrote Figures 2 and S2 to results/supplements/.")


if __name__ == "__main__":
    main()
