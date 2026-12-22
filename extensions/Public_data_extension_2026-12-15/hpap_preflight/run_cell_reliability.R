suppressPackageStartupMessages({library(Seurat); library(Matrix); library(jsonlite); library(digest)})
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
source_path <- normalizePath(args[1],winslash="/",mustWork=TRUE)
out <- normalizePath(args[2],winslash="/",mustWork=TRUE)
stopifnot(grepl("/Public_data_extension_2026-12-15/hpap_preflight$",out))
base <- dirname(out)
stamp <- function(...) {cat(format(Sys.time(),"%Y-%m-%d %H:%M:%S"),...,"\n");flush.console()}
read_selected <- function(path,classes) {
  header <- strsplit(readLines(path,n=1),"\t",fixed=TRUE)[[1]]
  stopifnot(all(names(classes)%in%header))
  cls <- setNames(rep("NULL",length(header)),header);cls[names(classes)]<-classes
  read.delim(path,colClasses=cls,check.names=FALSE,stringsAsFactors=FALSE)
}
files <- c(signature=file.path(base,"results/frozen_human_programme.tsv"),
           background=file.path(base,"results/frozen_score_background.tsv"),
           eligibility=file.path(base,"results/molecular_eligibility.tsv"),
           original_scores=file.path(base,"results/programme_donor_features.tsv"),
           gate=file.path(base,"qa/programme_measurability_gate.json"))
input_hashes <- lapply(files,function(path)list(path=path,sha256=digest(path,algo="sha256",file=TRUE)))
sig <- read.delim(files["signature"],check.names=FALSE,stringsAsFactors=FALSE)
background <- read.delim(files["background"],stringsAsFactors=FALSE)$gene
eligible <- read_selected(files["eligibility"],c(donor="character",primary_molecular_eligible="logical"))
original <- read_selected(files["original_scores"],c(donor="character",programme_raw="numeric",programme_z="numeric"))
gate <- fromJSON(files["gate"])
up <- sig$matched_hpap_gene[sig$arm=="up"]
down <- sig$matched_hpap_gene[sig$arm=="down"]
stopifnot(length(background)==29771,length(up)==10,length(down)==36,
          !anyDuplicated(background),!anyDuplicated(c(up,down)),all(c(up,down)%in%background),gate$gate_passed)
center <- gate$score_scaling$rank_score_mean
scale <- gate$score_scaling$rank_score_SD
donors <- sort(eligible$donor[eligible$primary_molecular_eligible])
linked <- sort(eligible$donor)
stopifnot(length(donors)==37,length(linked)==38,scale>0)
stamp("Frozen inputs verified; loading source read-only")
source_info <- file.info(source_path)[,c("size","mtime")]
obj <- readRDS(source_path)
source_dim <- dim(obj)
md <- obj@meta.data
alpha_index <- which(as.character(md[["Cell Type"]])=="Alpha")
get_counts <- function(x) tryCatch(GetAssayData(x,assay="RNA",layer="counts"),
                                  error=function(e)GetAssayData(x,assay="RNA",slot="counts"))
ac <- get_counts(obj)[,alpha_index,drop=FALSE]
amd <- md[colnames(ac),c("Library","nCount_RNA","nFeature_RNA","Percent MT"),drop=FALSE]
amd$donor <- trimws(as.character(amd$Library))
source_genes <- rownames(ac)
rm(obj,md,alpha_index);invisible(gc(full=TRUE))
stamp("Full Seurat object released; alpha-only raw-count bytes",as.numeric(object.size(ac)))
stopifnot(nrow(ac)==36601,ncol(ac)==50211,all(background%in%rownames(ac)),
          all(c(up,down)%in%rownames(ac)),all(linked%in%amd$donor))
bg_idx <- match(background,rownames(ac));up_idx <- match(up,background);down_idx <- match(down,background)
score_counts <- function(totals,detail=FALSE) {
  library <- sum(totals);stopifnot(library>0)
  cpm <- totals[bg_idx]/library*1e6
  ranks <- rank(cpm,ties.method="average")/length(background)
  raw <- mean(ranks[up_idx])-mean(ranks[down_idx])
  value <- list(raw=raw,z=(raw-center)/scale,library=library)
  if(detail) value$background_counts<-totals[bg_idx]
  value
}
full <- lapply(linked,function(d) {
  ix <- which(amd$donor==d);v<-score_counts(Matrix::rowSums(ac[,ix,drop=FALSE]))
  data.frame(donor=d,n_alpha_cells=length(ix),programme_raw=v$raw,programme_z=v$z,pseudobulk_library_size=v$library)
})
full<-do.call(rbind,full)
matching<-match(full$donor,original$donor)
stopifnot(max(abs(full$programme_raw-original$programme_raw[matching]))<1e-12,
          max(abs(full$programme_z-original$programme_z[matching]))<1e-11)
write.table(full,file.path(out,"cell_reliability_full_scores.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
set.seed(20261215,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
records<-vector("list",length(donors)*100)
witness_genes<-list();witness_hist<-list();members<-vector("list",length(donors)*100)
k<-0L
for(d in donors) {
  ix<-which(amd$donor==d);stopifnot(length(ix)>=50)
  dc<-ac[,ix,drop=FALSE]
  for(draw in seq_len(100)) {
    take<-sample.int(ncol(dc),50,replace=FALSE)
    totals<-Matrix::rowSums(dc[,take,drop=FALSE])
    value<-score_counts(totals,detail=draw%in%c(1,100))
    k<-k+1L
    records[[k]]<-data.frame(donor=d,draw=draw,n_available=length(ix),n_sampled=50,
                             library_size=value$library,programme_raw=value$raw,programme_z=value$z)
    members[[k]]<-data.frame(donor=d,draw=draw,cell_barcodes=paste(colnames(dc)[take],collapse=";"))
    if(draw%in%c(1,100)) {
      bgc<-value$background_counts
      counts_table<-table(bgc)
      witness_hist[[length(witness_hist)+1L]]<-data.frame(donor=d,draw=draw,
        count=as.numeric(names(counts_table)),n_background_genes=as.integer(counts_table))
      allsig<-c(up,down); sig_counts<-totals[match(allsig,rownames(ac))]
      witness_genes[[length(witness_genes)+1L]]<-data.frame(donor=d,draw=draw,gene=allsig,
        arm=c(rep("up",length(up)),rep("down",length(down))),count=as.numeric(sig_counts))
    }
  }
  rm(dc);invisible(gc(FALSE))
  stamp("Completed donor",d,"draws",k)
}
stopifnot(k==3700)
scores<-do.call(rbind,records)
write.table(scores,file.path(out,"cell_reliability_scores.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
write_gz <- function(value,name) {con<-gzfile(file.path(out,name),"wt");write.table(value,con,sep="\t",row.names=FALSE,quote=FALSE);close(con)}
write_gz(do.call(rbind,members),"cell_reliability_membership.tsv.gz")
write_gz(do.call(rbind,witness_genes),"cell_reliability_witness_signature_counts.tsv.gz")
write_gz(do.call(rbind,witness_hist),"cell_reliability_witness_background_histograms.tsv.gz")
rm(ac,records,members,witness_genes,witness_hist);invisible(gc(full=TRUE))
bydonor<-do.call(rbind,lapply(donors,function(d){
  x<-scores[scores$donor==d,];f<-full[full$donor==d,]
  data.frame(donor=d,n_alpha_cells=f$n_alpha_cells,full_programme_raw=f$programme_raw,
    full_programme_z=f$programme_z,subsample_mean_raw=mean(x$programme_raw),subsample_sd_raw=sd(x$programme_raw),
    subsample_mean_z=mean(x$programme_z),subsample_sd_z=sd(x$programme_z),
    raw_bias=mean(x$programme_raw)-f$programme_raw,z_bias=mean(x$programme_z)-f$programme_z,
    subsample_z_p025=unname(quantile(x$programme_z,.025)),subsample_z_p975=unname(quantile(x$programme_z,.975)))
}))
bydraw<-do.call(rbind,lapply(seq_len(100),function(b){
  x<-scores[scores$draw==b,];f<-full$programme_z[match(x$donor,full$donor)]
  data.frame(draw=b,n_donors=nrow(x),pearson=cor(x$programme_z,f),spearman=cor(x$programme_z,f,method="spearman"),
    rmse_z=sqrt(mean((x$programme_z-f)^2)),mean_bias_z=mean(x$programme_z-f))
}))
write.table(bydonor,file.path(out,"cell_reliability_by_donor.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
write.table(bydraw,file.path(out,"cell_reliability_by_draw.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
within<-mean(bydonor$subsample_sd_z^2);between_ms<-100*var(bydonor$subsample_mean_z)
conditional_icc<-(between_ms-within)/(between_ms+99*within)
unchanged<-identical(file.info(source_path)[,c("size","mtime")],source_info)
summary<-list(date="2026-12-15",seed=20261215,RNGkind=RNGkind(),
 source_path=source_path,source_size_bytes=source_info$size,source_mtime=as.character(source_info$mtime),
 source_sha256_previously_verified_before_and_after_extraction="bd9222a987eee080cb3cf6663d780ecff974df0e4f1a8d281314a17551244367",
 source_hash_note="No additional3GB rehash in this sensitivity; source opened read-only and size/mtime checked unchanged",
 source_size_mtime_unchanged=unchanged,source_dim=source_dim,
 frozen_input_hashes=input_hashes,frozen_up_genes=up,frozen_down_genes=down,
 n_background_genes=length(background),score_rank_rule="average ties divided by29771; mean up minus mean down",
 rank_score_mean=center,rank_score_SD=scale,donor_order=donors,
 n_linked=length(linked),n_eligible=length(donors),n_subsamples=100,n_cells_per_subsample=50,
 n_draw_scores=nrow(scores),selection="Cell Type exactly Alpha; 50cells without replacement independently within donor and draw",
 median_draw_pearson=median(bydraw$pearson),median_draw_spearman=median(bydraw$spearman),
 median_draw_rmse_z=median(bydraw$rmse_z),median_donor_subsample_sd_z=median(bydonor$subsample_sd_z),
 conditional_finite_cell_sampling_ICC=conditional_icc,
 ICC_definition="(MS_between-MS_within)/(MS_between+(100-1)*MS_within), balanced donor-by-draw ANOVA; overlapping subsamples conditional on these stored cells, not biological repeatability",
 prior_qc_filtered_sensitivity=list(status="not_run_unrecoverable_prior_predicate",
   reason="Numeric historical cell-QC rules not recovered from retained code, metadata or supplement; no thresholds invented. Old compact annotated_alpha counts also differ from current strict Alpha selection.",
   example="One donor had 305 compact annotated alpha cells versus 304 strict alpha cells"),
 phenotype_outcome_values_loaded=FALSE,associations_fitted=FALSE,source_written=FALSE)
stopifnot(unchanged)
write_json(summary,file.path(out,"cell_reliability_summary.json"),pretty=TRUE,auto_unbox=TRUE,null="null",digits=17)
stamp("Reliability sensitivity complete; large objects released")
