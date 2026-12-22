suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(jsonlite)
  library(digest)
})
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
input <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
out <- normalizePath(args[2], winslash = "/", mustWork = TRUE)
stopifnot(grepl("/Public_data_extension_2026-12-15/hpap_preflight$", out))
stamp <- function(...) {cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), ..., "\n"); flush.console()}
write_csv_gz <- function(value, name) {
  con <- gzfile(file.path(out, name), "wt")
  on.exit(close(con))
  write.csv(value, con, row.names = FALSE, na = "")
}
get_layer <- function(obj, layer) {
  tryCatch(GetAssayData(obj, assay = "RNA", layer = layer),
           error = function(e) GetAssayData(obj, assay = "RNA", slot = layer))
}
one_or_join <- function(x) paste(sort(unique(as.character(x[!is.na(x)]))), collapse = "|")
stamp("Loading source read-only", input)
obj <- readRDS(input)
stamp("Loaded", paste(dim(obj), collapse = "x"), "bytes", as.numeric(object.size(obj)))
md <- obj@meta.data
required <- c("Library", "Cell Type", "Chemistry", "Tissue Source", "Sex", "Diabetes Status", "nCount_RNA", "nFeature_RNA", "Percent MT")
stopifnot(all(required %in% names(md)))
counts <- get_layer(obj, "counts")
norm <- get_layer(obj, "data")
stopifnot(identical(dim(counts), dim(norm)), identical(rownames(counts), rownames(norm)),
          identical(colnames(counts), colnames(norm)), nrow(counts) > 30000,
          all(counts@x >= 0), all(counts@x == round(counts@x)))
md <- md[colnames(counts), , drop = FALSE]
stopifnot(identical(rownames(md), colnames(counts)), !anyNA(md$Library))
md$donor <- trimws(as.character(md$Library))
md$cell_barcode <- rownames(md)
ct <- as.data.frame(table(donor = md$donor, cell_type = as.character(md[["Cell Type"]])), stringsAsFactors = FALSE)
write_csv_gz(ct[ct$Freq > 0, ], "donor_celltype_counts.csv.gz")
alpha <- which(as.character(md[["Cell Type"]]) == "Alpha")
stopifnot(length(alpha) > 1000)
amd <- md[alpha, c("cell_barcode", "donor", required), drop = FALSE]
donors <- sort(unique(amd$donor))
grp <- Matrix::sparseMatrix(i = seq_along(alpha), j = match(amd$donor, donors), x = 1,
                           dims = c(length(alpha), length(donors)), dimnames = list(amd$cell_barcode, donors))
ncells <- as.numeric(Matrix::colSums(grp))
stamp("Strict Alpha selection", length(alpha), "cells across", length(donors), "donors")
acounts <- counts[, alpha, drop = FALSE]
anorm <- norm[, alpha, drop = FALSE]
rawsum <- as.matrix(acounts %*% grp)
meanlog <- as.matrix(anorm %*% grp)
meanlog <- sweep(meanlog, 2, ncells, "/")
detected <- as.matrix((acounts > 0) %*% grp)
detected <- sweep(detected, 2, ncells, "/")
stopifnot(all(rawsum >= 0), all(rawsum == round(rawsum)), identical(colnames(rawsum), donors))
libsize <- colSums(rawsum)
logcpm <- log1p(sweep(rawsum, 2, libsize, "/") * 1e6)
as_wide <- function(x) data.frame(gene = rownames(x), as.data.frame(x, check.names = FALSE), check.names = FALSE)
write_csv_gz(as_wide(rawsum), "alpha_donor_raw_count_sums.csv.gz")
write_csv_gz(as_wide(meanlog), "alpha_donor_mean_log_normalized.csv.gz")
write_csv_gz(as_wide(logcpm), "alpha_donor_log1p_cpm.csv.gz")
write_csv_gz(as_wide(detected), "alpha_donor_detection_fraction.csv.gz")
qclist <- lapply(donors, function(d) {
  x <- amd[amd$donor == d, , drop = FALSE]
  data.frame(donor = d, n_alpha_cells = nrow(x), pseudobulk_library_size = libsize[d],
             mean_nCount_RNA = mean(x$nCount_RNA), median_nCount_RNA = median(x$nCount_RNA),
             mean_nFeature_RNA = mean(x$nFeature_RNA), median_nFeature_RNA = median(x$nFeature_RNA),
             mean_percent_MT = mean(x[["Percent MT"]]), median_percent_MT = median(x[["Percent MT"]]),
             chemistry = one_or_join(x$Chemistry), tissue_source = one_or_join(x[["Tissue Source"]]),
             RNA_sex = one_or_join(x$Sex), RNA_diabetes_status = one_or_join(x[["Diabetes Status"]]),
             stringsAsFactors = FALSE)
})
qc <- do.call(rbind, qclist)
write.csv(qc, file.path(out, "alpha_donor_qc.csv"), row.names = FALSE, na = "")
write_csv_gz(amd, "alpha_cell_metadata.csv.gz")
sample_cells <- unique(round(seq(1, ncol(acounts), length.out = min(100, ncol(acounts)))))
sample_genes <- unique(round(seq(1, nrow(acounts), length.out = min(1000, nrow(acounts)))))
reconstructed <- log1p(sweep(as.matrix(acounts[sample_genes, sample_cells, drop = FALSE]),
                            2, Matrix::colSums(acounts[, sample_cells, drop = FALSE]), "/") * 1e4)
normalization_error <- max(abs(reconstructed - as.matrix(anorm[sample_genes, sample_cells, drop = FALSE])))
provenance <- list(date = "2026-12-15", source = input, source_size_bytes = file.info(input)$size,
                   source_md5 = unname(tools::md5sum(input)), R_version = R.version.string,
                   packages = sapply(c("Seurat", "SeuratObject", "Matrix", "jsonlite", "digest"), function(p) as.character(packageVersion(p))),
                   source_dim = dim(obj), source_assays = Assays(obj), source_metadata_columns = names(obj@meta.data),
                   source_celltype_counts = as.list(table(md[["Cell Type"]])),
                   selection = "Cell Type exactly Alpha; excludes mixed labels/doublets; no phenotype-based selection",
                   n_alpha_cells = length(alpha), n_alpha_donors = length(donors), n_genes = nrow(counts),
                   counts_integer_nonnegative = TRUE, counts_and_data_aligned = TRUE,
                   matrix_sha256_policy = "File SHA256 recorded in final manifest after extraction",
                   mean_log_data_definition = "Arithmetic donor mean of deposited RNA data layer in cells labelled Alpha",
                   sampled_log1p10k_reconstruction_max_abs_error = normalization_error,
                   pseudobulk_logcpm_definition = "log1p(1e6 * raw_count_gene_sum / all_gene_total_raw_counts_per_donor)",
                   outcomes_loaded = FALSE, source_saved_or_modified = FALSE,
                   authoritative_source_page = "https://www.gaultonlab.org/pages/Islet_expression_HPAP/",
                   source_paper = "https://doi.org/10.2337/db23-0130")
write_json(provenance, file.path(out, "extraction_provenance.json"), pretty = TRUE, auto_unbox = TRUE, null = "null")
writeLines(capture.output(sessionInfo()), file.path(out, "R_sessionInfo.txt"))
stamp("Extraction complete; source was not saved", nrow(qc), "donors")
