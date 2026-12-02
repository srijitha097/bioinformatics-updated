library(limma)
root <- "LCMS_Metabolomics_Analysis"
results <- file.path(root,"results")
metadata <- read.csv(file.path(results,"deposited_samples.csv"))
genotype <- factor(metadata$genotype,levels=c("WT","KO"))
design <- model.matrix(~genotype)
for (variant in c("primary","narrow")) {
  signal <- as.matrix(read.csv(file.path(results,paste0(variant,"_intensity.csv")),row.names=1))
  stopifnot(identical(colnames(signal),metadata$id))
  log_signal <- log2(signal)
  keep <- rowSums(is.finite(log_signal[,genotype=="WT"]))>=4 &
          rowSums(is.finite(log_signal[,genotype=="KO"]))>=4
  log_signal <- log_signal[keep,,drop=FALSE]
  complete <- complete.cases(log_signal)
  factors <- apply(log_signal[complete,,drop=FALSE], 2, median)
  stopifnot(sum(complete)>=10, all(is.finite(factors)))
  normalized <- sweep(log_signal,2,factors-mean(factors))
  for (method in c("unscaled","median_scaled","complete_case")) {
    x <- switch(method,unscaled=log_signal,median_scaled=normalized,complete_case=normalized[complete,,drop=FALSE])
    fit <- eBayes(lmFit(x, design),trend=TRUE)
    stats <- topTable(fit, coef="genotypeKO", sort.by="none", number=Inf, confint=TRUE)
    stopifnot(isTRUE(all.equal(stats$adj.P.Val,p.adjust(stats$P.Value,"BH"))))
    write.csv(data.frame(feature=rownames(stats),stats),
              file.path(results,paste(variant,method,"differential.csv",sep="_")),row.names=FALSE)
  }
  if (variant=="primary") {
    complete_signal <- normalized[complete,,drop=FALSE]
    pca <- prcomp(t(complete_signal),center=TRUE)
    pdf(file.path(root,"figures/faahko_exploratory.pdf"),width=7,height=5)
    group_colors <- ifelse(genotype=="KO","#9d3929","#22577a")
    pct <- pca$sdev^2/sum(pca$sdev^2)*100
    plot(pca$x[,1:2],col=group_colors,pch=19,xlab=sprintf("PC1 (%.1f%%)",pct[1]),
         ylab=sprintf("PC2 (%.1f%%)",pct[2]))
    legend("topright",legend=c("KO","WT"),col=c("#9d3929","#22577a"),pch=19,bty="n")
    top <- read.csv(file.path(results,"primary_median_scaled_differential.csv"))
    plot(top$logFC,-log10(top$P.Value),pch=19,cex=.6,
         col=ifelse(top$adj.P.Val<.05,"#9d3929","#555555"),xlab="log2(KO / WT)",ylab="-log10(p)")
    selected <- head(intersect(top$feature[order(top$P.Value)], rownames(complete_signal)),20)
    heatmap(complete_signal[selected,,drop=FALSE],Colv=NA,scale="row",margins=c(6,5))
    boxplot(log_signal, las=2, ylab="Log2 area")
    boxplot(normalized, las=2, ylab="Median-scaled log2 area")
    invisible(dev.off())
  }
}
