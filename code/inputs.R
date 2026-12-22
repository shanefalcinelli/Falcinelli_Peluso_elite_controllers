# Keep the sample keys as strings to preserve leading zeros and the study order.
require_fields <- function(x, needed, file) {
  absent <- setdiff(needed, names(x))
  if (length(absent)) stop(file, " needs columns ", paste(absent, collapse = ", "))
}

read_inputs <- function(need_npx = TRUE) {
  m <- read.csv("raw_data/meta.csv", colClasses = c(SampleID = "character"),
                na.strings = c("", "NA"), fileEncoding = "UTF-8-BOM", check.names = FALSE)
  require_fields(m, c("SampleID", "Cohort", "Age", "Gender"), "meta.csv")
  if (anyNA(m$SampleID) || any(!nzchar(m$SampleID)) || anyDuplicated(m$SampleID))
    stop("Each participant must have a distinct, nonempty SampleID.")
  m$Cohort[m$Cohort == "HIV neg"] <- "PWoH"
  m$cohort <- factor(m$Cohort, levels = c("PWoH", "EC", "ART"))
  m$gender <- factor(m$Gender, levels = c("Female", "Male"))
  m$age <- m$Age
  if (anyNA(m$cohort) || any(table(m$cohort) != c(50, 62, 37)))
    stop("Expected 50 PWoH, 62 ECs and 37 ART-suppressed participants.")
  if (!is.numeric(m$age) || anyNA(m$gender) ||
      !all(table(m$cohort[is.finite(m$age)]) == c(50, 61, 37)))
    stop("Check gender coding and age. One EC lacks age.")
  m <- m[order(m$SampleID), , drop = FALSE]
  if (!need_npx) return(list(meta = m))

  z <- read.csv("raw_data/npx.csv", colClasses = c(SampleID = "character", Assay = "character"),
                na.strings = c("", "NA"), fileEncoding = "UTF-8-BOM", check.names = FALSE)
  require_fields(z, c("SampleID", "Assay", "NPX"), "npx.csv")
  assays <- sort(unique(z$Assay))
  if (!setequal(z$SampleID, m$SampleID) || anyNA(z$Assay) || length(assays) != 368L ||
      nrow(z) != nrow(m) * length(assays) || anyDuplicated(z[c("SampleID", "Assay")]) ||
      !is.numeric(z$NPX) || any(!is.finite(z$NPX)))
    stop("Expected one finite NPX value per participant and assay (149 x 368).")
  Y <- matrix(NA_real_, nrow(m), length(assays), dimnames = list(m$SampleID, assays))
  Y[cbind(match(z$SampleID, m$SampleID), match(z$Assay, assays))] <- z$NPX
  fields <- intersect(c("Assay", "OlinkID", "UniProt"), names(z))
  annotation <- unique(z[fields])
  if (anyDuplicated(annotation$Assay)) stop("Inconsistent annotation within an assay.")
  annotation <- annotation[match(assays, annotation$Assay), , drop = FALSE]
  rownames(annotation) <- NULL
  list(meta = m, Y = Y, annotation = annotation)
}
