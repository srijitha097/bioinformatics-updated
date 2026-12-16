library(limma)
path <- commandArgs(TRUE)[1]
m <- read.csv(file.path(path,"qc/samples.csv"))
ids <- readLines(file.path(path,"qc/retained.txt"))
b <- matrix(readBin(file.path(path,"qc/values.bin"),"numeric",length(ids)*nrow(m),size=4),nrow=length(ids))
d <- model.matrix(~tissue+gender+factor(Sentrix_ID),m)
stopifnot(qr(d)$rank==ncol(d))
fit <- eBayes(lmFit(log2((b+1e-4)/(1-b+1e-4)),d),trend=TRUE)
z <- topTable(fit,coef="tissueTumor",number=Inf,sort.by="none")
tum <- m$tissue=="Tumor"
z$delta <- rowMeans(b[,tum])-rowMeans(b[,!tum])
z$probe <- ids
z$direction <- ifelse(z$adj.P.Val<.05 & abs(z$delta)>=.1,ifelse(z$delta>0,"hyper","hypo"),"other")
print(table(z$direction))
write.csv(z[order(z$P.Value),],gzfile(file.path(path,"differential_methylation/sites.csv.gz")),row.names=FALSE)
