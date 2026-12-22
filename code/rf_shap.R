# Figure 6. R 4.5.0, ranger 0.18.0 (LLVM libc++), pROC 1.18.5, fastshap 0.1.1.
library(ranger)
library(fastshap)

# Each outer fit has its own explicit seed. Serial by default.
map_folds <- function(index, fun) {
  workers <- as.integer(Sys.getenv("RF_WORKERS", "1"))
  if (is.na(workers) || workers < 1) stop("RF_WORKERS must be a positive integer.")
  if (.Platform$OS.type == "windows" || workers == 1) return(lapply(index, fun))
  ans <- parallel::mclapply(index, fun, mc.cores = min(workers, length(index)), mc.set.seed = FALSE)
  if (any(vapply(ans, function(a) is.null(a) || inherits(a, "try-error"), logical(1))))
    stop("An RF worker failed. Run with RF_WORKERS=1 to inspect the error.")
  ans
}

folds <- function(y, seed) {
  set.seed(seed)
  id <- integer(length(y))
  for (label in c("pos", "neg")) {
    ix <- which(y == label)
    id[ix] <- sample(rep(1:10, length.out = length(ix)))
  }
  id
}

fit_forest <- function(x, y, hp, seed) {
  ranger(x = x, y = y, probability = TRUE, num.trees = 1000, seed = seed,
         mtry = hp$mtry, min.node.size = hp$min.node.size,
         max.depth = hp$max.depth, sample.fraction = hp$sample.fraction,
         num.threads = 1)
}

probability <- function(object, newdata) {
  predict(object, data = newdata, num.threads = 1)$predictions[, "pos"]
}

tune <- function(x, y, inner, seed) {
  p <- ncol(x)
  grid <- expand.grid(mtry = unique(round(c(sqrt(p), p/3, p/2, p))),
                      min.node.size = c(1, 3, 5, 10), max.depth = c(0, 5, 10),
                      sample.fraction = c(1, .8, .6))
  score <- function(j) {
    aucs <- vapply(unique(inner), function(k) {
      test <- inner == k
      positive <- y[test] == "pos"
      if (length(unique(positive)) < 2) return(NA_real_)
      fit <- fit_forest(x[!test, ], y[!test], grid[j, ], seed)
      pred <- probability(fit, x[test, ])
      as.numeric(pROC::auc(positive, pred, direction = "<", quiet = TRUE))
    }, numeric(1))
    mean(aucs, na.rm = TRUE)
  }
  grid$mean_auc <- vapply(seq_len(nrow(grid)), score, numeric(1))
  grid[which.max(grid$mean_auc), ]
}

average_precision <- function(y, score) {
  positive <- y[order(score, decreasing = TRUE)]
  mean((cumsum(positive) / seq_along(positive))[positive == 1])
}

performance <- function(y, score) {
  curve <- pROC::roc(y, score, direction = "<", quiet = TRUE)
  set.seed(42)
  ci <- pROC::ci.auc(curve, method = "bootstrap", boot.n = 1000, boot.stratified = TRUE)
  set.seed(42)
  ap <- replicate(1000, {
    ix <- sample.int(length(y), replace = TRUE)
    if (length(unique(y[ix])) == 2) average_precision(y[ix], score[ix]) else NA_real_
  })
  limits <- quantile(ap, c(.025, .975), na.rm = TRUE, names = FALSE)
  data.frame(AUROC = as.numeric(curve$auc), ROC_lower = ci[1], ROC_upper = ci[3],
             AP = average_precision(y, score), AP_lower = limits[1], AP_upper = limits[2])
}

# Rank assays once per outer training set. Both clinical predictors enter every fit.
outer_data <- function(x, y, train, assays, n) {
  p <- vapply(x[train, assays], function(v) {
    positive <- y[train] == "pos"
    t.test(v[positive], v[!positive])$p.value
  }, numeric(1))
  selected <- assays[head(order(p.adjust(p, "BH"), p), n)]
  values <- x[, c(selected, "Intact_10E6_FLIP", "CD4abs")]
  list(train = values[train, ], test = values[!train, ])
}

analyze_forest <- function(x, positive, assays, comparison) {
  y <- factor(ifelse(positive, "pos", "neg"), levels = c("neg", "pos"))
  splits <- lapply(1:10, function(r) folds(y, 42 + r))
  sizes <- c(10, 15, 20)
  evaluate <- function(n) {
    message(comparison, " with ", n, " assays")
    fit_fold <- function(i) {
      r <- (i - 1L) %/% 10L + 1L
      k <- (i - 1L) %% 10L + 1L
      train <- splits[[r]] != k
      z <- outer_data(x, y, train, assays, n)
      seed <- 42 + r*1000 + k*10
      inner <- folds(y[train], 42 + r*100 + k)
      hp <- tune(z$train, y[train], inner, seed)
      fit <- fit_forest(z$train, y[train], hp, seed)
      list(test = which(!train), prediction = probability(fit, z$test),
           settings = data.frame(iteration = r, fold = k, seed, hp))
    }
    fits <- map_folds(1:100, fit_fold)
    out <- matrix(NA_real_, nrow(x), 10)
    for (f in fits) out[f$test, f$settings$iteration] <- f$prediction
    settings <- lapply(fits, function(f) f$settings)
    stopifnot(!anyNA(out))
    score <- Reduce("+", as.data.frame(out)) / 10
    list(score = score, settings = do.call(rbind, settings),
         metrics = data.frame(assays = n, performance(as.integer(positive), score)))
  }
  models <- lapply(sizes, evaluate)
  metrics <- do.call(rbind, lapply(models, function(m) m$metrics))
  best <- with(metrics, order(-AUROC, ROC_upper - ROC_lower)[1])
  metrics$selected <- seq_along(sizes) == best
  model <- models[[best]]

  # Explain the selected panel size on each held-out fold.
  explain_fold <- function(i) {
    hp <- model$settings[i, ]
    train <- splits[[hp$iteration]] != hp$fold
    z <- outer_data(x, y, train, assays, sizes[best])
    fit <- fit_forest(z$train, y[train], hp, hp$seed)
    set.seed(hp$seed)
    sv <- fastshap::explain(fit, X = z$train, newdata = z$test,
                             pred_wrapper = probability, nsim = 50)
    data.frame(SampleID = rep(rownames(z$test), ncol(sv)), iteration = hp$iteration,
               fold = hp$fold, feature = rep(colnames(sv), each = nrow(sv)),
               shap = as.vector(sv), raw = as.vector(as.matrix(z$test)))
  }
  message(comparison, " SHAP for ", sizes[best], " assays")
  contributions <- do.call(rbind, map_folds(1:100, explain_fold))
  save_table(model$settings, paste0(comparison, "_settings"))
  # Omitted assays contribute zero to mean absolute importance.
  importance <- do.call(rbind, lapply(split(contributions, contributions$feature), function(a) {
    data.frame(feature = a$feature[1], mean_abs_SHAP = sum(abs(a$shap)) / (10*nrow(x)),
               folds_selected = nrow(unique(a[c("iteration", "fold")])))
  }))
  importance <- importance[order(-importance$mean_abs_SHAP), ]
  predictions <- data.frame(SampleID = rownames(x), truth = as.integer(positive),
                            rf_prob_oof = model$score)
  for (name in c("metrics", "importance", "predictions", "contributions"))
    save_table(get(name), paste(comparison, name, sep = "_"))
}

run_forests <- function(d, g) {
  # Study keys sort within ART and EC in the order used for resampling.
  m <- subset(d$meta, cohort != "PWoH")
  m <- m[order(as.character(m$cohort), m$SampleID), ]
  x <- data.frame(d$Y[m$SampleID, ], m[c("Intact_10E6_FLIP", "CD4abs")],
                  row.names = m$SampleID, check.names = FALSE)
  if (anyNA(x)) stop("Figure 6 requires complete NPX and clinical predictors.")
  ec <- m$cohort == "EC"
  analyze_forest(x, ec, colnames(d$Y), "EC_ART")
  analyze_forest(x[ec, ], unname(g[m$SampleID[ec], "Union"]), colnames(d$Y), "EC_subgroups")
}
