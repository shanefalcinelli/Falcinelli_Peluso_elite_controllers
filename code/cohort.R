# Figure 2. The cohort fits also select the assays for Figure 3A and 3C.
cohort_fit <- function(Y, meta, covariates) {
  keep <- complete.cases(meta[, c('cohort', covariates), drop = FALSE])
  m <- meta[keep, , drop = FALSE]
  contrasts(m$cohort) <- contr.treatment(levels(m$cohort), base = 1L)
  contrasts(m$gender) <- contr.treatment(levels(m$gender), base = 1L)
  if (any(table(m$cohort) < 2L)) stop(call. = FALSE)
  X <- model.matrix(reformulate(c('cohort', covariates)), m)
  Z <- model.matrix(reformulate(covariates), m)
  if (qr(X)$rank != ncol(X) || qr(Z)$rank != ncol(Z) || nrow(X) <= ncol(X)) stop(call. = FALSE)
  V <- solve(crossprod(X))
  fit <- lm.fit(X, Y[keep, , drop = FALSE])
  reduced <- lm.fit(Z, Y[keep, , drop = FALSE])
  df <- nrow(X) - ncol(X)
  sse <- colSums(as.matrix(fit$residuals)^2)
  if (any(!is.finite(sse) | sse <= 0)) stop(call. = FALSE)
  df1 <- ncol(X) - ncol(Z)
  statistic <- pmax(0, (colSums(as.matrix(reduced$residuals)^2) - sse) / df1) / (sse / df)
  p <- pf(statistic, df1, df, lower.tail = FALSE)
  list(X = X, V = V, beta = fit$coefficients, residuals = fit$residuals, s2 = sse / df, df = df, df1 = df1, F = statistic, p = p, q = p.adjust(p, 'BH'), keep = keep)
}

contrast_matrix <- function(X) {
  L <- matrix(0, 3L, ncol(X), dimnames = list(c('ART_minus_EC', 'EC_minus_PWoH', 'ART_minus_PWoH'), colnames(X)))
  if (!all(c('cohortEC', 'cohortART') %in% colnames(X))) stop(call. = FALSE)
  L['ART_minus_EC', c('cohortART', 'cohortEC')] <- c(1, -1)
  L['EC_minus_PWoH', 'cohortEC'] <- 1
  L['ART_minus_PWoH', 'cohortART'] <- 1
  L
}

overlap_counts <- function(d, q_column, effect_column, analysis) {
  comparisons <- c('ART_minus_EC', 'EC_minus_PWoH', 'ART_minus_PWoH')
  assays <- sort(unique(d$Assay))
  significant <- sapply(comparisons, function(cn) {
    z <- d[d$contrast == cn, , drop = FALSE]
    if (anyDuplicated(z$Assay) || !setequal(z$Assay, assays)) stop(call. = FALSE)
    z[[q_column]][match(assays, z$Assay)] < 0.05
  })
  effects <- sapply(comparisons, function(cn) {
    z <- d[d$contrast == cn, , drop = FALSE]
    z[[effect_column]][match(assays, z$Assay)]
  })
  output <- list()
  for (i in seq_along(comparisons)) for (j in i:length(comparisons)) output[[length(output) + 1L]] <- data.frame(analysis = analysis, set1 = comparisons[i], set2 = comparisons[j], intersection = sum(significant[, i] & significant[, j]), union = sum(significant[, i] | significant[, j]))
  common <- rowSums(significant) == 3L
  output[[length(output) + 1L]] <- data.frame(analysis = analysis, set1 = 'ALL_THREE', set2 = 'ALL_THREE', intersection = sum(common), union = sum(rowSums(significant) > 0L))
  output[[length(output) + 1L]] <- data.frame(analysis = analysis, set1 = 'ALL_THREE_ART_gt_EC_gt_PWoH', set2 = 'direction', intersection = sum(common & effects[, 1] > 0 & effects[, 2] > 0 & effects[, 3] > 0), union = sum(common))
  do.call(rbind, output)
}

# All inferential contrasts share the same full model and residual variance.
cohort_analysis <- function(d) {
  f <- cohort_fit(d$Y,d$meta,c("age","gender"))
  L <- contrast_matrix(f$X)
  b <- L %*% f$beta
  se <- sqrt(outer(diag(L %*% f$V %*% t(L)), f$s2))
  w <- qt(.975,f$df)*se
  long <- do.call(rbind,lapply(seq_len(nrow(L)),function(i)
    data.frame(d$annotation,contrast=rownames(L)[i],effect_NPX=b[i,],
      standard_error=se[i,],CI95_low=b[i,]-w[i,],CI95_high=b[i,]+w[i,],
      p_value=2*pt(-abs(b[i,]/se[i,]),f$df),row.names=NULL)))
  long$BH_all_1104_contrasts <- p.adjust(long$p_value,"BH")
  long$model_participants <- sum(f$keep)
  long$model_formula <- "NPX ~ cohort + age + gender"
  a <- b["EC_minus_PWoH",]
  delta <- b["ART_minus_EC",]
  pattern <- ifelse(a>0 & delta>0,"Increasing",
                    ifelse(a<0 & delta<0,"Decreasing","Nonmonotonic"))
  wide <- data.frame(d$annotation,EC_minus_PWoH_effect=a,
    ART_minus_PWoH_effect=b["ART_minus_PWoH",],ART_minus_EC_effect=delta,
    F_statistic=f$F,df1=f$df1,df2=f$df,overall_p=f$p,
    overall_cohort_BH_q_368=f$q,point_estimate_pattern=pattern)
  save_table(long,"Supplementary_Data_1")
  save_table(wide,"cohort_effects")
  save_table(overlap_counts(long,"BH_all_1104_contrasts","effect_NPX","adjusted"),"overlap")
}

