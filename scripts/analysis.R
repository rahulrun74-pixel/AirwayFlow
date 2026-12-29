library(DESeq2)
library(airway)
data(airway)
airway$dex <- factor(airway$dex, levels=c("untrt","trt"))
airway$cell <- factor(airway$cell)
x <- assay(airway)
stopifnot(ncol(x)==8, !anyNA(x), !anyNA(airway$dex), !anyNA(airway$cell),
          all(table(airway$cell,airway$dex)==1), all(x>=0), all(x==round(x)),
          !anyDuplicated(rownames(x)), all(colSums(x)>0))
save_table <- function(x,name) write.table(x,name,sep="\t",quote=FALSE,row.names=FALSE)
save_table(data.frame(sample=colnames(x),line=airway$cell,group=airway$dex,
                      counts=colSums(x),detected=colSums(x>0)), "samples.tsv")
keep <- rowSums(x>=10)>=4
d <- DESeqDataSet(airway[keep,], design= ~ cell + dex)
d <- DESeq(d,parallel=FALSE)
r <- results(d,contrast=c("dex","trt","untrt"),alpha=0.05)
save_table(data.frame(gene=rownames(r),as.data.frame(r)), "genes.tsv")
pdf("pca.pdf",width=8,height=5)
print(plotPCA(varianceStabilizingTransformation(d,blind=TRUE),intgroup=c("dex","cell")))
dev.off()
capture.output(cat("Input genes",nrow(x)," Retained",sum(keep),"\n"),summary(r),sessionInfo(),file="session.txt")
