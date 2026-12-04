#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(Matrix)
  library(GMMAT)
})

option_list <- list(
  make_option("--grm-bin", type = "character", help = "PLINK binary GRM .grm.bin"),
  make_option("--grm-id", type = "character", help = "PLINK binary GRM .grm.id"),
  make_option("--grm-nbin", type = "character", help = "PLINK binary GRM .grm.N.bin"),
  make_option("--pheno", type = "character", help = "TRACTOR phenotype/covariate TSV"),
  make_option("--covar-columns", type = "character", help = "File listing covariate column names"),
  make_option("--id-col", type = "character", default = "IID"),
  make_option("--pheno-col", type = "character", default = "PHENO"),
  make_option("--method", type = "character", default = "linear"),
  make_option("--grm-cutoff", type = "double", default = 0),
  make_option("--ridge", type = "double", default = 0),
  make_option("--output", type = "character", help = "Output RDS file")
)
opt <- parse_args(OptionParser(option_list = option_list))
for (required in c("grm-bin", "grm-id", "grm-nbin", "pheno", "covar-columns", "output")) {
  if (is.null(opt[[required]]) || !file.exists(opt[[required]])) {
    stop("Missing required file for --", required, ": ", opt[[required]])
  }
}
if (!opt$method %in% c("linear", "logistic")) {
  stop("--method must be linear or logistic")
}

pheno <- fread(opt$pheno, sep = "\t", header = TRUE, data.table = FALSE)
if (!opt$id_col %in% names(pheno)) {
  stop("Missing ID column ", opt$id_col, " in ", opt$pheno)
}
if (!opt$pheno_col %in% names(pheno)) {
  stop("Missing phenotype column ", opt$pheno_col, " in ", opt$pheno)
}
covars <- readLines(opt$covar_columns)
covars <- trimws(covars[nzchar(trimws(covars)) & trimws(covars) != "none"])
requested_covars <- covars
missing_covars <- setdiff(covars, names(pheno))
if (length(missing_covars)) {
  message("Skipping covariate columns not found in ", opt$pheno, ": ", paste(missing_covars, collapse = ", "))
  message("Available columns: ", paste(names(pheno), collapse = ", "))
  covars <- intersect(covars, names(pheno))
}
report_lines <- c(
  paste0("source=", opt$pheno),
  paste0("requested=", paste(requested_covars, collapse = ",")),
  paste0("applied=", paste(covars, collapse = ",")),
  paste0("skipped=", paste(missing_covars, collapse = ","))
)
writeLines(report_lines, paste0(opt$output, ".filter_report.txt"))

grm_ids <- fread(opt$grm_id, header = FALSE, data.table = FALSE)
if (ncol(grm_ids) < 2) {
  stop("Expected at least two columns in ", opt$grm_id)
}
names(grm_ids)[1:2] <- c("FID", "IID")
n <- nrow(grm_ids)
con <- file(opt$grm_bin, "rb")
values <- readBin(con, what = "double", n = as.integer(n * (n + 1) / 2), size = 4, endian = "little")
close(con)
if (length(values) != n * (n + 1) / 2) {
  stop("Unexpected GRM binary size in ", opt$grm_bin)
}
grm <- matrix(0, nrow = n, ncol = n)
index <- 1L
for (i in seq_len(n)) {
  grm[i, seq_len(i)] <- values[index:(index + i - 1L)]
  index <- index + i
}
grm <- grm + t(grm) - diag(diag(grm))
rownames(grm) <- grm_ids$IID
colnames(grm) <- grm_ids$IID

sample_ids <- as.character(pheno[[opt$id_col]])
grm_index <- match(sample_ids, grm_ids$IID)
if (any(is.na(grm_index))) {
  stop("Samples missing from GRM: ", paste(unique(sample_ids[is.na(grm_index)]), collapse = ", "))
}
grm <- grm[grm_index, grm_index, drop = FALSE]
diag(grm) <- diag(grm) + opt$ridge
if (opt$grm_cutoff > 0) {
  grm[upper.tri(grm) & grm < opt$grm_cutoff] <- 0
  grm[lower.tri(grm) & grm < opt$grm_cutoff] <- 0
}
grm <- Matrix(grm, sparse = opt$grm_cutoff > 0)

model_data <- data.frame(ID = sample_ids, PHENO = pheno[[opt$pheno_col]], check.names = FALSE)
for (covar in covars) {
  model_data[[covar]] <- as.numeric(pheno[[covar]])
}
if (nrow(model_data) != length(sample_ids)) {
  stop("Mismatched phenotype row count after covariate conversion")
}
formula <- as.formula(if (length(covars)) paste("PHENO ~", paste(covars, collapse = " + ")) else "PHENO ~ 1")
family <- if (opt$method == "logistic") binomial() else gaussian()
null_model <- GMMAT::glmmkin(fixed = formula, data = model_data, id = "ID", kins = grm, family = family)
saveRDS(null_model, opt$output)
message("Wrote ", opt$output)
