# Run from the repository root. Examples: Rscript run.R 2 3 or Rscript run.R all
args <- commandArgs(trailingOnly = TRUE)
core <- c("1", "2", "3", "4", "5", "S1", "S2")
figures <- c(core, "S3", "6")
if (!length(args) || any(!args %in% c("all", "core", figures, "tables")))
  stop("Usage: Rscript run.R all | core | 1 2 3 4 5 6 S1 S2 S3 tables (choose one or more)")
targets <- unique(unlist(lapply(args, function(x) {
  if (x == "all") figures else if (x == "core") core else x
})))
wants <- function(x) any(x %in% targets)
if (wants("S3") && (!nzchar(Sys.getenv("WEKA_CP")) || !nzchar(Sys.which("java"))))
  stop("Figure S3 requires java on PATH and WEKA_CP. See README.md.")
if (wants("6")) source("code/rf_shap.R")
python <- Sys.getenv("PYTHON", if (.Platform$OS.type == "windows") "python" else "python3")
if (!nzchar(Sys.which(python))) stop("Activate the Python environment or set PYTHON.")
Sys.setenv(MPLBACKEND = "Agg")
# Fixed ordering is essential for tie-breaking, sample folds and annotated leaves.
invisible(Sys.setlocale("LC_COLLATE", "C"))
dir.create("results", showWarnings = FALSE)
save_table <- function(x, name) {
  write.csv(x, file.path("results", paste0(name, ".csv")), row.names = FALSE)
}
py <- function(script, ...) {
  status <- system2(python, c(file.path("code", script), ...))
  if (status != 0L) stop("Failed to run ", script, ". See the error above.")
}
source("code/inputs.R")
source("code/cohort.R")
source("code/clustering.R")
source("code/clinical.R")
source("code/subgroups.R")
d <- read_inputs(need_npx = any(targets != "1"))
if (wants("4")) require_fields(d$meta, "Total", "Figure 4B in meta.csv")
if (wants(c("6", "S3"))) require_fields(d$meta, c("CD4abs", "Intact_10E6_FLIP"), "meta.csv")

# Only the subgroup analyses depend on the annotated Figure 3 trees.
g <- NULL
if (wants(c("3", "4", "5", "6", "S1", "S2", "S3", "tables"))) {
  layout <- study_layout(d)
  g <- ec_groups(d, layout)
  save_table(layout, "Figure_3_layout")
  save_table(data.frame(SampleID = rownames(g), g), "ec_groups")
}
if (wants(c("5", "S2"))) welch <- subgroup_analysis(d, g)
for (fig in intersect(figures, targets)) {
  message("Figure ", fig)
  if (fig %in% c("1", "4", "S1")) {
    clinical_figure(d$meta, g, fig)
    py("distributions.py", fig)
  } else if (fig == "2") {
    cohort_analysis(d)
    py("statistical_tests.py", "2")
    py("volcano.py", "2")
  } else if (fig == "3") {
    source("code/dendrograms.R")
    plot_figure3(d, layout)
  } else if (fig == "5") {
    protein_values(d, g, fig, c("IL1B", "BID", "SCRN1"), welch)
    py("distributions.py", fig)
  } else if (fig == "S2") {
    py("volcano.py", "S2")
  } else if (fig == "S3") {
    py("statistical_tests.py", "S3")
    rule <- read.csv("results/OneR.csv")
    protein_values(d, g, fig, rule$feature)
    py("distributions.py", fig)
  } else if (fig == "6") {
    run_forests(d, g)
    py("figure6.py")
  }
}
if (wants("tables")) {
  source("code/tables.R")
  study_tables(d$meta, g, layout)
  if (all(c("HLA_B", "HLA_B2") %in% names(d$meta))) py("statistical_tests.py", "tables")
  else warning("HLA-B fields missing. Skipped Tables S2 and S3.")
}
message("Finished. See results/.")
