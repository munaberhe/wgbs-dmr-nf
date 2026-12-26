#!/usr/bin/env Rscript
# Call differentially methylated regions for one contrast with DMRcaller.
# Replicates are pooled within each condition before testing.

suppressPackageStartupMessages({
  library(optparse)
  library(GenomicRanges)
  library(DMRcaller)
})

# 1. INPUTS ---------------------------------------------------------------
opt <- parse_args(OptionParser(option_list = list(
  make_option("--target", help = "Comma-separated CpG reports, target condition"),
  make_option("--reference", help = "Comma-separated CpG reports, reference condition"),
  make_option("--output", help = "Output TSV"),
  make_option("--method", default = "bins", help = "bins, neighbourhood or noise_filter"),
  make_option("--test", default = "score", help = "score or fisher"),
  make_option("--bin_size", type = "integer", default = 100),
  make_option("--min_diff", type = "double", default = 0.2),
  make_option("--pvalue", type = "double", default = 0.01),
  make_option("--min_cytosines", type = "integer", default = 4),
  make_option("--min_reads", type = "integer", default = 4),
  make_option("--cores", type = "integer", default = 1)
)))

for (name in c("target", "reference", "output")) {
  if (is.null(opt[[name]])) stop("Missing required option --", name)
}

# 2. LOAD and 3. CHECK ----------------------------------------------------
read_condition <- function(file_string) {
  files <- strsplit(file_string, ",", fixed = TRUE)[[1]]
  missing <- files[!file.exists(files)]
  if (length(missing) > 0) stop("Files not found: ", paste(missing, collapse = ", "))

  replicates <- lapply(files, readBismark)
  if (length(replicates) == 1) return(replicates[[1]])
  poolMethylationDatasets(GRangesList(replicates))
}

target <- read_condition(opt$target)
reference <- read_condition(opt$reference)
message("Target cytosines: ", length(target), "; reference cytosines: ", length(reference))

# 4. PROCESS --------------------------------------------------------------
# DMRcaller compares condition 2 with condition 1. Reference goes first, so
# "gain" means the target is more methylated than the reference.
dmrs <- computeDMRs(
  reference, target,
  regions = NULL,
  context = "CG",
  method = opt$method,
  binSize = opt$bin_size,
  test = opt$test,
  pValueThreshold = opt$pvalue,
  minCytosinesCount = opt$min_cytosines,
  minProportionDifference = opt$min_diff,
  minGap = 200,
  minSize = 50,
  minReadsPerCytosine = opt$min_reads,
  cores = opt$cores
)

# 5. OUTPUT ---------------------------------------------------------------
# Coordinates are 1-based and include both ends (the GRanges convention).
if (length(dmrs) == 0) {
  result <- data.frame(
    chrom = character(), start = integer(), end = integer(),
    reference_meth = numeric(), target_meth = numeric(),
    meth_diff = numeric(), pvalue = numeric(), direction = character()
  )
} else {
  result <- data.frame(
    chrom = as.character(seqnames(dmrs)),
    start = start(dmrs),
    end = end(dmrs),
    reference_meth = round(dmrs$proportion1, 4),
    target_meth = round(dmrs$proportion2, 4),
    meth_diff = round(dmrs$proportion2 - dmrs$proportion1, 4),
    pvalue = signif(dmrs$pValue, 6),
    direction = ifelse(dmrs$proportion2 > dmrs$proportion1, "hyper", "hypo")
  )
  result <- result[order(result$chrom, result$start), ]
}
write.table(result, opt$output, sep = "\t", quote = FALSE, row.names = FALSE)

# 6. REPORT ---------------------------------------------------------------
message("Wrote ", nrow(result), " DMRs to ", opt$output)