# Figures 1, 4 and S1. Each endpoint uses its own complete cases.
clinical_figure <- function(m, g, fig) {
  adjusted <- fig == "1"
  z <- if (adjusted) subset(m, cohort != "PWoH") else subset(m, cohort == "EC")
  z$first <- if (adjusted) z$cohort == "EC" else g[z$SampleID, "Union"]
  labs <- if (adjusted) c("EC", "ART") else c("PWoH-like", "Typical")
  vars <- switch(fig,
    "1" = c("Intact_10E6_FLIP", "CD4abs", "CD4CD8ratio", "Days_since_HIV_diagnosis"),
    "4" = c("Intact_10E6_FLIP", "Total", "Days_since_HIV_diagnosis", "CD4CD8ratio"),
    "S1" = "CD4abs")
  require_fields(z, vars, "meta.csv")
  tests <- values <- list()
  for (i in seq_along(vars)) {
    v <- vars[i]
    keep <- complete.cases(z[, c(v, if (adjusted) c("age", "gender")), drop = FALSE])
    u <- z[keep, ]
    y <- u[[v]]
    if (!is.numeric(y) || any(!is.finite(y)) || any(table(factor(u$first, levels = c(FALSE, TRUE))) < 2))
      stop("Check values and group sizes for ", v)
    if (v %in% c("Intact_10E6_FLIP", "Total")) {
      if (any(y <= 0)) stop("Expected positive values on the original scale for ", v)
      y <- log10(y)
    }
    if (adjusted) y <- residuals(lm(y ~ age + gender, data = u)) + mean(y)
    x <- y[u$first]
    b <- y[!u$first]
    welch <- fig == "4" && v == "Days_since_HIV_diagnosis"
    test <- if (welch) t.test(x, b) else wilcox.test(x, b, exact = FALSE)
    tests[[i]] <- data.frame(figure = fig, panel = LETTERS[i], variable = v,
        first = labs[1], second = labs[2], n1 = length(x), n2 = length(b),
        median1 = median(x), median2 = median(b), p = test$p.value,
        test = if (welch) "Welch" else "Mann-Whitney", adjusted = adjusted)
    values[[i]] <- data.frame(panel = LETTERS[i], group = ifelse(u$first, 1, 2),
                              value = y, p = test$p.value)
  }
  save_table(do.call(rbind, tests), paste0("Figure_", fig, "_tests"))
  save_table(do.call(rbind, values), paste0("Figure_", fig, "_values"))
}
