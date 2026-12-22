study_tables <- function(m,g,layout){
  marked <- layout[layout$Panel=="A" & !is.na(layout$PlotLabel),]
  marked <- marked[order(marked$PlotLabel),]
  s1 <- data.frame(Label=marked$PlotLabel,g[marked$SampleID,2:4])
  save_table(s1,"Table_S1")
  if(all(c("HLA_B","HLA_B2") %in% names(m))){
    h <- m[m$cohort!="PWoH",]
    h$Group <- ifelse(h$cohort=="ART","ART",ifelse(g[match(h$SampleID,rownames(g)),1],"Selected","Typical"))
    targets <- c("13:02","27:02","27:05","51:01","57:01","57:02","57:03","58:01","81:01")
    format_b <- function(x) {
      x <- sub("^([0-9]{2})([0-9]{2})$","\\1:\\2",as.character(x))
      stopifnot(!anyNA(x),all(grepl("^[0-9]{2}:[0-9]{2}$",x)))
      x
    }
    h$carrier <- format_b(h$HLA_B) %in% targets | format_b(h$HLA_B2) %in% targets
    save_table(h[,c("SampleID","Group",grep("^HLA_",names(h),value=TRUE),"carrier")],"Table_S2_private")
    groups <- split(h$carrier,h$Group)
    groups$AllEC <- h$carrier[h$cohort=="EC"]
    counts <- do.call(rbind, lapply(names(groups), function(k) {
      data.frame(group = k, carriers = sum(groups[[k]]), total = length(groups[[k]]))
    }))
    save_table(counts, "HLA_counts")
  }
  # Table 1. Percentages use the full cohort as the denominator.
  vars <- intersect(c("Age","Gender","Race","Intact_10E6_FLIP","CD4abs",
                      "CD4CD8ratio","CMV_status","Days_since_HIV_diagnosis"),names(m))
  if (!any(is.finite(m$CD4abs[m$cohort=="PWoH"]))) warning("PWoH CD4 values unavailable for Table 1")
  summaries <- list(); tests <- list()
  for(v in vars){
    for(k in levels(m$cohort)){
      x <- m[[v]][m$cohort==k]
      # Unknown race counts as missing in summaries and as a category in Fisher tests.
      if(v=="Race") x[x=="Unknown/Not Reported"] <- NA
      a <- na.omit(x)
      value <- if(!length(a)) "Unavailable" else if(is.numeric(a))
        paste(signif(quantile(a,c(0,.25,.5,.75,1)),5),collapse=" / ") else
        paste(sprintf("%s %d (%.1f%%)", names(table(a)), table(a), 100*table(a)/length(x)), collapse=" | ")
      summaries[[length(summaries)+1]] <- data.frame(variable=v,cohort=k,N=length(x),
        observed=length(a),missing=sum(is.na(x)),summary=value)
    }
    if(v=="CMV_status") next
    cohorts <- if(v %in% c("Intact_10E6_FLIP","Days_since_HIV_diagnosis"))
      c("EC","ART") else c("EC","ART","PWoH")
    comparisons <- c(list(overall=cohorts),combn(cohorts,2,simplify=FALSE))
    for(i in seq_along(comparisons)){
      pair <- comparisons[[i]]
      keep <- !is.na(m[[v]]) & m$cohort %in% pair
      x <- m[[v]][keep]; group <- droplevels(m$cohort[keep])
      if(nlevels(group)!=length(pair) || length(unique(x))<2) next
      f <- if(is.numeric(x)){
        if(i==1) kruskal.test(x,group) else wilcox.test(x~group,exact=FALSE)
      } else if(v=="Gender" && i==1) chisq.test(table(x,group)) else
        fisher.test(table(x,group),workspace=2e6)
      tests[[length(tests)+1]] <- data.frame(variable=v,comparison=if(i==1) "Overall" else paste(pair,collapse="/"),
                                             method=f$method,p=f$p.value)
    }
  }
  save_table(do.call(rbind,summaries),"Table_1")
  save_table(do.call(rbind,tests),"Table_1_tests")
}
