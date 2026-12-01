#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
})

option_list <- list(
  make_option("--score-script", type = "character", default = "/opt/Tractor-Mix/TractorMix.score.R"),
  make_option("--null-model", type = "character", help = "RDS file from fit_tractormix_null.R"),
  make_option("--infiles", type = "character", help = "Comma-separated ancestry dosage files"),
  make_option("--output", type = "character", help = "Output raw result TSV"),
  make_option("--ac-threshold", type = "integer", default = 50),
  make_option("--n-core", type = "integer", default = 4),
  make_option("--chunk-size", type = "integer", default = 2048)
)
opt <- parse_args(OptionParser(option_list = option_list))
for (required in c("null-model", "infiles", "output")) {
  if (is.null(opt[[required]]) || !nzchar(as.character(opt[[required]]))) {
    stop("Missing required argument --", required)
  }
}
if (!file.exists(opt$score_script)) {
  stop("Missing Tractor-Mix score script: ", opt$score_script)
}
if (!file.exists(opt$null_model)) {
  stop("Missing null model: ", opt$null_model)
}
infiles <- strsplit(opt$infiles, ",", fixed = TRUE)[[1]]
missing_files <- infiles[!file.exists(infiles)]
if (length(missing_files)) {
  stop("Missing dosage files: ", paste(missing_files, collapse = ", "))
}

source(opt$score_script)
null_model <- readRDS(opt$null_model)
TractorMix.score(
  obj = null_model,
  infiles = infiles,
  outfiles = opt$output,
  AC_threshold = opt$ac_threshold,
  n_core = opt$n_core,
  chunk_size = opt$chunk_size
)
