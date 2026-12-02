args <- commandArgs(trailingOnly = TRUE)
root <- "LCMS_Metabolomics_Analysis"
member <- "faahKO/data/faahko.rda"
untar(file.path(root,"data/faahKO.tar.gz"), files=member, exdir=file.path(root,"data"))
load(file.path(root,"data",member))
peaks <- as.data.frame(attr(faahko,"peaks"))
metadata <- attr(faahko,"phenoData")
stopifnot(nrow(metadata)==12, !anyDuplicated(rownames(metadata)))
peaks$id <- rownames(metadata)[peaks$sample]
write.csv(peaks,file.path(root,"results/deposited_peaks.csv"),row.names=FALSE)
write.csv(data.frame(id=rownames(metadata), genotype=metadata$class),
          file.path(root,"results/deposited_samples.csv"),row.names=FALSE)
