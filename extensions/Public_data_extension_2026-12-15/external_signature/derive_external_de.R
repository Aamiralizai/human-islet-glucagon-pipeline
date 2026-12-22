args<-commandArgs(trailingOnly=TRUE)
root<-if(length(args)) normalizePath(args[1],winslash='/',mustWork=TRUE) else stop('Provide external_signature folder')
suppressPackageStartupMessages(library(edgeR))
suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(jsonlite))
plan<-file.path(dirname(root),'plans','external_signature_plan.json')
if(!file.exists(plan)) stop('Frozen external_signature_plan.json must exist before derivation')
out<-file.path(root,'derived');dir.create(out,showWarnings=FALSE)
counts<-as.matrix(read.csv(gzfile(file.path(root,'downloads','GSE278831_gene_counts.csv.gz')),row.names=1,check.names=FALSE))
expected<-paste0('S',2:12)
stopifnot(identical(colnames(counts),expected),!anyDuplicated(rownames(counts)),all(is.finite(counts)),all(counts>=0))
condition<-factor(c(rep('SCR',3),rep('M3KD',4),rep('M14KD',4)),levels=c('SCR','M3KD','M14KD'))
design_info<-data.frame(sample=expected,GSM=paste0('GSM',8555631:8555641),condition=condition,
 replicate=c(1:3,1:4,1:4),raw_library_sum=colSums(counts),nonzero_genes=colSums(counts>0))
write.table(design_info,file.path(out,'external_sample_design.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
y<-DGEList(counts=counts,group=condition)
keep<-filterByExpr(y,group=condition)
y<-y[keep,,keep.lib.sizes=FALSE]
y<-calcNormFactors(y,method='TMM')
log2_total_counts<-log2(colSums(counts));log2_total_counts<-log2_total_counts-mean(log2_total_counts)
design<-model.matrix(~0+condition+log2_total_counts)
colnames(design)<-sub('condition','',colnames(design))
rownames(design)<-colnames(counts)
stopifnot(qr(design)$rank==ncol(design))
v<-voom(y,design=design,plot=FALSE)
fit<-lmFit(v,design)
cont<-makeContrasts(M3KD_vs_SCR=M3KD-SCR,M14KD_vs_SCR=M14KD-SCR,levels=design)
fitc<-eBayes(contrasts.fit(fit,cont))
tables<-list()
for(coef in colnames(cont)){
 tab<-topTable(fitc,coef=coef,number=Inf,sort.by='none',adjust.method='BH')
 tab<-data.frame(mouse_ensembl=rownames(tab),tab,row.names=NULL)
 write.table(tab,file.path(out,paste0('DE_',coef,'.tsv')),sep='\t',quote=FALSE,row.names=FALSE)
 tables[[coef]]<-tab
}
write.table(data.frame(mouse_ensembl=rownames(v$E),v$E,check.names=FALSE),file.path(out,'external_logCPM.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
write.table(data.frame(sample=rownames(design),design,check.names=FALSE),file.path(out,'external_design_matrix.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
saveRDS(list(y=y,v=v,fit=fitc,condition=condition,design=design),file.path(out,'external_limma_fit.rds'))
metadata<-list(source='GSE278831',species='Mus musculus',cells='alphaTC1-6',samples=ncol(counts),raw_genes=nrow(counts),
 genes_retained=sum(keep),fraction_noninteger=sum(abs(counts-round(counts))>1e-6)/length(counts),
 group_counts=as.list(table(condition)),design_columns=colnames(design),design_rank=qr(design)$rank,
 residual_df=unique(fitc$df.residual),edgeR=as.character(packageVersion('edgeR')),limma=as.character(packageVersion('limma')),
 contrasts=colnames(cont),method='edgeR filterByExpr defaults; TMM; voom; limma empirical Bayes; three-level condition plus centered log2 original library sum; separate BH adjustment per contrast',
 note='Re-derived external signature candidate, not exact reproduction of reported ScreenDMT result; no HPAP outcomes accessed')
write_json(metadata,file.path(out,'external_de_metadata.json'),pretty=TRUE,auto_unbox=TRUE)
capture.output(sessionInfo(),file=file.path(out,'R_sessionInfo.txt'))
print(metadata)
