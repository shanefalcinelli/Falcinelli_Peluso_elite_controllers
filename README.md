# Plasma Proteomic Profiles of a Subset of HIV Elite Controllers Resemble Those of People Without HIV

This repository generates Figures 1–6 and S1–S3 for the study of 62 elite controllers (ECs), 37 ART-suppressed non-controllers (ART) and 50 people without HIV (PWoH).

- **With Supplementary Data 1 and 2**, draw Figures 2 and S2 using Python.
- **With participant-level data**, fit the models and generate all nine figures using R and Python.

Run commands from the repository root. Participant data are excluded. Keep `raw_data/` and `results/` private. They can contain sample identifiers, HLA calls, subgroup membership and individual predictions.

## Setup

Use Python 3.12 and [requirements.txt](requirements.txt). The examples use a macOS or Linux shell.

```sh
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
```

### Using the supplementary workbooks

```sh
python3 code/supplements.py Supplementary_Data_1.xlsx Supplementary_Data_2.xlsx
```

[This script](code/supplements.py) writes two PDFs to `results/supplements/`. It uses the reported contrasts and recovers the cohort F statistic for the Figure 2A column order from their estimates and standard errors. The permutation test requires participant data.

### Using participant-level data

Use R 4.5.0 and the Python environment above. Only Figure 6 requires additional R packages. Only S3 requires Java and WEKA. See [Figure 6](#figure-6) and [Figure S3](#figure-s3) before running all nine.

[Prepare the inputs](code/prepare.py) from the normalized Olink workbook, demographics CSV and linked clinical workbook. Substitute local file paths.

```sh
python3 code/prepare.py /path/NPX.xlsx /path/demographics.csv --linked /path/linked.xlsx
```

The linked workbook supplies Figure 4B and HLA data through `Participant_Master`, matched by `RawSampleID`. Omit `--linked` for analyses that do not need these fields. Skip conversion if the [input files](#input-files) are ready.

| Command | Output |
| --- | --- |
| `Rscript run.R 2` | Figure 2 |
| `Rscript run.R 3 4 S1` | Any combination of figure identifiers |
| `Rscript run.R core` | Figures 1–5, S1 and S2 |
| `Rscript run.R all` | All nine figures |
| `Rscript run.R tables` | Table 1 summaries and Tables S1–S3 with available fields |

[run.R](run.R) computes each requested figure’s dependencies and writes vector PDFs and supporting CSVs to `results/`. Repeating a command replaces the corresponding files.

## Figure guide

| Figure | Analysis | Source |
| --- | --- | --- |
| 1 | EC vs ART. Adjust each endpoint for age and gender using residuals plus the observed mean. Compare adjusted values by Mann–Whitney U test. | [Clinical tests](code/clinical.R) · [Plots](code/distributions.py) |
| 2 | Adjust for age and gender. Test 368 overall cohort effects and apply Benjamini–Hochberg (BH) correction jointly across 1,104 pairwise contrasts. Permute participant residual profiles jointly 99,999 times. | [Models](code/cohort.R) · [Permutation](code/statistical_tests.py) · [Plots](code/volcano.py) |
| 3 | Cluster participants by complete linkage and Euclidean distance using 226, 368 and 225 assays in A, B and C. | [Selection](code/clustering.R) · [Trees](code/dendrograms.R) |
| 4 | Compare EC subgroups on unadjusted measures. Log₁₀-transform both FLIP measures. Use Mann–Whitney U tests in A, B and D and Welch’s t test in C. | [Clinical tests](code/clinical.R) · [Plots](code/distributions.py) |
| 5 | Plot IL1B, BID and SCRN1 NPX with BH-adjusted P values from S2A. | [Contrasts](code/subgroups.R) · [Plots](code/distributions.py) |
| 6 | Fit random forests with nested cross-validation and estimate held-out SHAP contributions. | [RF and SHAP](code/rf_shap.R) · [Plots](code/figure6.py) |
| S1 | Compare absolute CD4 counts between EC subgroups by Mann–Whitney U test. | [Clinical tests](code/clinical.R) · [Plot](code/distributions.py) |
| S2 | Compare the remaining ECs minus selected ECs by two-sided Welch tests. Apply BH across 368 assays within each panel. | [Contrasts](code/subgroups.R) · [Plots](code/volcano.py) |
| S3 | Plot the held-out OneR ROC and the full-data HCLS1 cutoff. | [OneR](code/statistical_tests.py) · [Plots](code/distributions.py) |

### Figure 3 and EC subgroup definitions

Panels A and C select assays across all cohorts after adjustment for gender alone or age and gender, respectively. One EC lacks age. Panel B uses all assays. Panels B and C cluster all ECs and PWoH.

The study team selected the outlined regions visually. The code recomputes the trees and applies the recorded branch orientations and one-based leaf positions. Positions 60–97, 52–82 and 13–55 select 7, 4 and 7 ECs in A, B and C. Their union defines 9 PWoH-like and 53 typical ECs. These positions apply only to the study trees. The subgroup analyses are exploratory because the same proteomic measurements defined the groups.

### Figure 6

Install the R packages with

```r
install.packages("remotes")
remotes::install_version("ranger", version = "0.18.0", upgrade = "never")
remotes::install_version("pROC", version = "1.18.5", upgrade = "never")
remotes::install_version("fastshap", version = "0.1.1", upgrade = "never")
```

The full grid is computationally intensive. To use four workers on macOS or Linux, run `RF_WORKERS=4 Rscript run.R 6`. The default is one worker. The reference build used LLVM libc++. Compiler and package versions can affect seeded results.

Each outer training set determines the protein ranking, which stays fixed during inner tuning. Models combine 10, 15 or 20 proteins with intact HIV DNA and CD4 count. Ten held-out probabilities per participant are averaged before calculating AUROC and average precision (AP). The highest AUROC selects the panel size.

| Comparison | Proteins | AUROC | AP |
| --- | ---: | ---: | ---: |
| EC vs ART | 15 | 0.822 | 0.856 |
| PWoH-like vs typical ECs | 20 | 0.849 | 0.638 |

Files prefixed `EC_ART_` and `EC_subgroups_` contain metrics, settings, predictions, importance and contributions. Use `python3 code/figure6.py` to redraw the figure from these files.

### Figure S3

Use Java 21, WEKA 3.8.6 and Bounce 0.18. Set the classpath before running S3 or all figures.

```sh
export WEKA_CP="/path/to/weka.jar:/path/to/bounce.jar"
Rscript run.R S3
```

The full-data rule classifies HCLS1 NPX below −0.7816 as PWoH-like. WEKA selects a rule within each training fold of stratified 10-fold cross-validation (seed 1, minimum bucket size 6). Held-out binary classifications yield AUROC 0.8145.

## Input files

[inputs.R](code/inputs.R) checks participant and assay coverage. Keep the study keys as strings and preserve their sort order for clustering and resampling. Leave missing measurements blank.

| File | Columns |
| --- | --- |
| `raw_data/npx.csv` | One row per participant and assay (54,832 rows). Include `SampleID`, `Assay` and numeric `NPX`. Use `OlinkID` and `UniProt` for annotations. |
| `raw_data/meta.csv` | One row per participant (149 rows). Include `SampleID`, `Cohort` (EC, ART, PWoH or HIV neg), `Age` in years and `Gender` (Female or Male). |

Clinical fields are `Intact_10E6_FLIP` and `Total` per million PBMCs on the original scale, `CD4abs` in cells/µL, `CD4CD8ratio` and `Days_since_HIV_diagnosis`. Figure 4B uses the FLIP field labeled **total HIV bands per million PBMCs**. Figure 1 requires only the metadata file.

[Table summaries](code/tables.R) also use `Race` and `CMV_status`. The study extract lacks PWoH CD4 counts and CD4:CD8 ratios and has incomplete PWoH CMV data. Table S1 records the Figure 3 labels. Table S2 exports paired HLA calls. Table S3 uses `HLA_B` and `HLA_B2` for exact carrier comparisons.

## Check the results

```sh
Rscript run.R 2 S2
python3 code/supplements.py Supplementary_Data_1.xlsx Supplementary_Data_2.xlsx --check
```

The check compares 1,104 cohort contrasts, 1,472 subgroup contrasts and 368 cohort effects with the workbooks. Figure 2A has 224 increasing, 138 nonmonotonic and 6 decreasing estimates (permutation P = .006). Figures 2B–D have 117, 202 and 92 significant assays. Figures S2A–D have 135, 140, 37 and 134.
