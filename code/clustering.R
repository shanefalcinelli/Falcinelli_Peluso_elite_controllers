# Figure 3. The annotated regions and branch rotations specify the visual selections.
study_layout <- function(d) {
  flip <- list(
    A = c(14, 24, 29, 36, 43, 44, 46, 47, 50, 54, 57, 59, 60, 63, 65, 68, 70, 75, 77, 79, 80, 81, 82, 83, 84, 85, 88, 90, 93, 94, 97, 98, 100, 101, 102, 104, 105, 107, 108, 109, 111, 112, 113, 114, 115, 116, 119, 120, 121, 124, 125, 126, 128, 129, 130, 131, 132, 133, 134, 135, 136, 137, 138, 139, 140, 141, 142, 143, 144, 145, 146, 147, 148),
    B = c(24, 29, 31, 39, 51, 59, 63, 66, 67, 69, 72, 75, 81, 82, 83, 85, 86, 91, 92, 93, 94, 95, 96, 99, 100, 101, 102, 103, 104, 105, 106, 107, 108, 109, 110, 111),
    C = c(9, 12, 19, 23, 26, 30, 31, 33, 35, 40, 42, 43, 48, 49, 50, 51, 52, 53, 54, 56, 60, 62, 63, 64, 65, 66, 67, 68, 70, 71, 73, 75, 76, 78, 79, 81, 82, 83, 84, 86, 87, 88, 89, 90, 91, 92, 93, 94, 95, 96, 97, 98, 99, 100, 101, 102, 103, 104, 105, 106, 107, 108, 109, 110, 111)
  )
  label_positions <- list(
    A = c(95, 67, 61, 97, 85, 91, 83, 26, 42),
    B = c(89, 60, 1, 88, 45, 67, 82, 63, 12),
    C = c(55, 15, 57, 53, 27, 50, 46, 1, 31)
  )
  a <- cohort_fit(d$Y,d$meta,"gender")
  cfit <- cohort_fit(d$Y,d$meta,c("age","gender"))
  features <- list(A=a$q<.05,B=rep(TRUE,ncol(d$Y)),C=cfit$q<.05)
  if (!all(vapply(features, sum, integer(1)) == c(226L, 368L, 225L)))
    stop("The assay sets differ from Figure 3. Check cohort, age, gender and NPX inputs.")
  regions <- list(A=60:97,B=52:82,C=13:55)
  panels <- lapply(names(features),function(k) {
    keep <- k=="A" | d$meta$cohort!="ART"
    h <- hclust(dist(d$Y[keep,features[[k]],drop=FALSE]),"complete")
    m <- h$merge
    m[flip[[k]], ] <- m[flip[[k]], 2:1, drop = FALSE]
    save_table(data.frame(Assay = colnames(d$Y)[features[[k]]]), paste0("Figure_3", k, "_assays"))
    walk <- function(i) if(i<0) -i else c(walk(m[i,1]),walk(m[i,2]))
    idx <- walk(nrow(m))
    pos <- seq_along(idx)
    data.frame(Panel=k,SampleID=h$labels[idx],Position=pos,TreeOrder=idx,
      PlotLabel=match(pos, label_positions[[k]]),SelectedRegion=pos %in% regions[[k]])
  })
  do.call(rbind,panels)
}

ec_groups <- function(d,layout) {
  ids <- d$meta$SampleID[d$meta$cohort=="EC"]
  groups <- sapply(c("A","B","C"),function(k)
    ids %in% layout$SampleID[layout$Panel==k & layout$SelectedRegion])
  groups <- cbind(Union=rowSums(groups)>0,groups)
  rownames(groups) <- ids
  if (!all(colSums(groups) == c(9, 7, 4, 7)))
    stop("Figure 3 membership differs. Check the sample order and annotated tree.")
  labeled <- list()
  for(k in c("A","B","C")){
    z <- layout[layout$Panel==k & !is.na(layout$PlotLabel),]
    labeled[[k]] <- z$SampleID[order(z$PlotLabel)]
    stopifnot(setequal(z$SampleID,ids[groups[,1]]), identical(labeled[[k]], labeled$A))
  }
  groups
}

