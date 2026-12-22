# Figure 3. The leaf order, highlighted regions and EC labels come from study_layout().
plot_figure3 <- function(d, layout) {
  colours <- c(EC = "#053C5E", ART = "#A31621", PWoH = "#A49966")
  cohort <- setNames(as.character(d$meta$cohort), d$meta$SampleID)

  # Page coordinates are in points, measured from the upper left.
  width <- 7.2 * 72
  panel_height <- 2.15 * 72
  pdf("results/Figure_3.pdf", width = 7.2, height = 7.15, pointsize = 12,
      family = "Helvetica", useDingbats = FALSE)
  on.exit(dev.off(), add = TRUE)
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i")
  plot.new()
  plot.window(c(0, width), c(7.15 * 72, 0))

  for (k in c("A", "B", "C")) {
    z <- layout[layout$Panel == k, ]
    z <- z[order(z$Position), ]
    assays <- read.csv(paste0("results/Figure_3", k, "_assays.csv"))$Assay
    samples <- z$SampleID[order(z$TreeOrder)]
    tree <- hclust(dist(d$Y[samples, assays, drop = FALSE]), method = "complete")
    n <- nrow(z)
    step <- width * 0.83 / n
    leaf_x <- width * 0.14 + (z$Position - 0.5) * step
    top <- (match(k, LETTERS) - 1) * panel_height
    base <- top + 94.32
    y <- base - 73.2672 * tree$height / max(tree$height)

    # Convert each merge to two vertical branches and one horizontal connector.
    # The two child subtrees must occupy adjacent intervals in the rotated order.
    pos <- match(tree$labels, z$SampleID)
    x <- c(leaf_x[pos], numeric(n - 1))
    h <- c(rep(base, n), y)
    lo <- hi <- c(pos, numeric(n - 1))
    for (i in seq_len(n - 1)) {
      child <- tree$merge[i, ]
      j <- ifelse(child < 0, -child, n + child)
      stopifnot(min(hi[j]) + 1 == max(lo[j]))
      lo[n+i] <- min(lo[j])
      hi[n+i] <- max(hi[j])
      x[n+i] <- mean(x[j])
      segments(x[j], h[j], x[j], y[i], lwd = 0.6, lend = "butt")
      segments(x[j[1]], y[i], x[j[2]], y[i], lwd = 0.6, lend = "butt")
    }

    text(width * 0.015, top + 11, k, adj = c(0, 0.5), font = 2, cex = 16/12)
    strip <- top + 111.6
    text(width * 0.125, strip, "Cohort", adj = c(1, 0.5))
    rect(leaf_x - step/2, strip - 3.72, leaf_x + step/2, strip + 3.72,
         col = colours[cohort[z$SampleID]], border = NA)
    region <- range(leaf_x[z$SelectedRegion])
    rect(region[1] - step/2, min(y) - 2.59, region[2] + step/2, strip + 5.79,
         border = "#D00000", lwd = 0.5)

    # Stagger nearby labels while pointing to the exact corresponding leaves.
    marked <- which(!is.na(z$PlotLabel))
    stopifnot(all(cohort[z$SampleID[marked]] == "EC"))
    upper <- -Inf
    for (i in marked) {
      a <- leaf_x[i]
      lower <- a - upper < 8
      if (!lower) upper <- a
      centre <- strip + 21.6 + 13.82 * lower
      polygon(a + c(-1.5, 1.5, 0), strip + c(9.28, 9.28, 6.28),
              col = "black", border = NA)
      segments(a, strip + 9.28, a, centre - 6, lwd = 0.4, lend = "butt")
      text(a, centre, z$PlotLabel[i])
    }
  }

  key <- 3 * panel_height + 15.12
  left <- width * c(0.25, 0.44, 0.65)
  rect(left, key - 5, left + 10, key + 5, col = colours, border = NA)
  text(left + 14, key, names(colours), adj = c(0, 0.5))
  polygon(131.5 + c(-3, 3, 0), key + c(24, 24, 18), col = "black", border = NA)
  text(139, key + 21, expression(paste("ECs clustering with PWoH in ", symbol("\263"),
                                      "1 analysis")), adj = c(0, 0.5))
  invisible(NULL)
}
