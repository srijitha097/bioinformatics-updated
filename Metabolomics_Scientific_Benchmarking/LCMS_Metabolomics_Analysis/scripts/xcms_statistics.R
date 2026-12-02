suppressPackageStartupMessages(library(limma))
root <- "LCMS_Metabolomics_Analysis"
out <- file.path(root,"results")
metadata <- read.csv(file.path(out,"deposited_samples.csv"))
genotype <- factor(metadata$genotype,levels=c("WT","KO"))
design <- model.matrix(~genotype)
read_areas <- function(filename) {
  area <- as.matrix(read.csv(file.path(out,filename),row.names=1,check.names=FALSE))
  colnames(area) <- tools::file_path_sans_ext(colnames(area))
  stopifnot(setequal(colnames(area),metadata$id))
  area <- area[,metadata$id,drop=FALSE]
  area[!is.finite(area) | area <= 0] <- NA_real_
  area
}
detected <- read_areas("xcms_unfilled_areas.csv")
filled <- read_areas("xcms_filled_areas.csv")
stopifnot(identical(dimnames(detected),dimnames(filled)))
eligible <- rowSums(is.finite(detected[,genotype=="WT"]))>=4 &
            rowSums(is.finite(detected[,genotype=="KO"]))>=4
complete <- complete.cases(detected)
stopifnot(any(eligible),sum(complete)>=10)
factors <- apply(log2(detected[complete,,drop=FALSE]),2,median)
matrices <- list(unfilled=detected,filled=filled)
for (variant in names(matrices)) {
  x <- log2(matrices[[variant]][eligible,,drop=FALSE])
  x <- sweep(x,2,factors-mean(factors))
  fit <- eBayes(lmFit(x,design),trend=TRUE)
  statistics <- topTable(fit,coef="genotypeKO",sort.by="none",number=Inf,confint=TRUE)
  write.csv(data.frame(feature=rownames(statistics),statistics),
            file.path(out,paste0("xcms_",variant,"_differential.csv")),row.names=FALSE)
}
