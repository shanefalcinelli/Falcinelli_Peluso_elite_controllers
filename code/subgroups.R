# Figure 5 and Figure S2. Positive effects mean higher NPX among the remaining ECs.
subgroup_analysis <- function(d,g) {
  Y <- d$Y[rownames(g),,drop=FALSE]
  panels <- lapply(1:4,function(j){
    selected <- g[,j]
    x <- Y[!selected,,drop=FALSE]
    y <- Y[selected,,drop=FALSE]
    a <- apply(x,2,stats::var)/nrow(x)
    b <- apply(y,2,stats::var)/nrow(y)
    se <- sqrt(a+b)
    df <- (a+b)^2/(a^2/(nrow(x)-1)+b^2/(nrow(y)-1))
    effect <- colMeans(x)-colMeans(y)
    p <- 2*pt(-abs(effect/se),df)
    w <- qt(.975,df)*se
    data.frame(Panel=LETTERS[j],Selection=colnames(g)[j],d$annotation,
      selected_n=nrow(y),other_n=nrow(x),selected_mean=colMeans(y),other_mean=colMeans(x),
      effect=effect,SE=se,df=df,low=effect-w,high=effect+w,p=p,q=p.adjust(p,"BH"))
  })
  z <- do.call(rbind,panels)
  z$minus_log10_q <- -log10(z$q)
  z$significant <- z$q<.05
  save_table(z,"Supplementary_Data_2")
  save_table(z[z$Assay %in% c("IL1B","BID","SCRN1"),],"Figure5_assays")

  # Direction of the other-minus-selected contrast after covariate adjustment.
  m <- d$meta[match(rownames(g), d$meta$SampleID), ]
  keep <- complete.cases(m$age, m$gender)
  adjusted <- lapply(1:4, function(j) {
    other <- as.integer(!g[keep,j])
    X <- model.matrix(~ other + age + gender, data = m[keep, ])
    beta <- lm.fit(X, Y[keep, ])$coefficients["other", ]
    data.frame(Panel = LETTERS[j], Assay = colnames(Y), effect = panels[[j]]$effect,
               adjusted_effect = beta, same_direction = sign(beta) == sign(panels[[j]]$effect))
  })
  save_table(do.call(rbind, adjusted), "EC_adjusted_contrasts")
  z
}

# Figure 5 shows raw NPX and the q values from the full 368-assay comparison.
# Figure S3B shows the feature selected by the full-data OneR fit.
protein_values <- function(d, g, fig, proteins, contrasts = NULL) {
  panels <- lapply(seq_along(proteins), function(i) {
    v <- proteins[i]
    q <- if (fig == "5") contrasts$q[contrasts$Panel == "A" & contrasts$Assay == v] else NA_real_
    stopifnot(length(q) == 1, v %in% colnames(d$Y))
    data.frame(panel = if (fig == "5") LETTERS[i] else "B", assay = v,
               group = ifelse(g[, "Union"], 1, 2), value = d$Y[rownames(g), v], p = q)
  })
  save_table(do.call(rbind, panels), paste0("Figure_", fig, "_values"))
}
