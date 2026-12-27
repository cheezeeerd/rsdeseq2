# Time and memory of the transcript-level steps in rsdeseq2 and edgeR.
#
# Rscript benchmark_transcripts_edger.R RSDESEQ2 SCRATCH [GENES] [REPEATS]
#
# Reading: one simulated Salmon output per sample with 100 resamples, read by
# `rsdeseq2 transcripts` and by edgeR's catchSalmon in a fresh process. Usage:
# differentialUsageRust and diffSplice on fits of the same counts, one worker
# each, in this process. Needs GNU time.
suppressMessages({library(edgeR); library(rsdeseq2)})
arguments <- commandArgs(trailingOnly = TRUE)
program <- normalizePath(arguments[[1L]]); scratch <- arguments[[2L]]
genes <- if (length(arguments) > 2L) as.integer(arguments[[3L]]) else 20000L
repeats <- if (length(arguments) > 3L) as.integer(arguments[[4L]]) else 3L
dir.create(scratch, showWarnings = FALSE, recursive = TRUE)
set.seed(1)
gene <- rep(seq_len(genes), sample(2:9, genes, TRUE, c(4, 4, 3, 2, 2, 1, 1, 1))); n <- length(gene)
simulate <- function(samples) {
  mean <- 2^rnorm(n, 6, 2)
  counts <- matrix(rnbinom(n * samples, mu = mean, size = 8), n)
  dimnames(counts) <- list(paste0("t", seq_len(n)), paste0("s", seq_len(samples)))
  counts
}
rows <- list()
add <- function(step, samples, program, seconds, mb = NA) {
  rows[[length(rows) + 1L]] <<- data.frame(step = step, transcripts = n, samples = samples, program = program,
    seconds = round(seconds, 2), peak_mib = round(mb))
  print(rows[[length(rows)]], row.names = FALSE)
}
measure <- function(command, args) {
  log <- tempfile()
  if (system2("/usr/bin/time", c("-v", "-o", log, command, args), stdout = FALSE, stderr = FALSE)) stop("failed: ", command)
  text <- readLines(log)
  field <- function(name) sub(".*: ", "", grep(name, text, value = TRUE))
  clock <- as.numeric(strsplit(field("Elapsed"), ":")[[1L]])
  c(sum(clock * 60^(rev(seq_along(clock)) - 1)), as.numeric(field("Maximum resident")) / 1024)
}
samples <- 6L; counts <- simulate(samples)
dirs <- file.path(scratch, paste0("salmon", seq_len(samples)))
for (i in seq_len(samples)) {
  dir.create(file.path(dirs[[i]], "aux_info", "bootstrap"), recursive = TRUE, showWarnings = FALSE)
  length <- 500 + (seq_len(n) * 37L) %% 4000L
  write.table(data.frame(Name = rownames(counts), Length = length, EffectiveLength = length - 180 - i, TPM = 1,
    NumReads = counts[, i]), file.path(dirs[[i]], "quant.sf"), sep = "\t", quote = FALSE, row.names = FALSE)
  writeLines('{\n"samp_type": "gibbs",\n"num_bootstraps": 100,\n"num_valid_targets": 1\n}'
    , file.path(dirs[[i]], "aux_info", "meta_info.json"))
  meta <- file.path(dirs[[i]], "aux_info", "meta_info.json")
  writeLines(sub('_targets": 1', paste0('_targets": ', n), readLines(meta)), meta)
  con <- gzfile(file.path(dirs[[i]], "aux_info", "bootstrap", "bootstraps.gz"), "wb", compression = 4)
  for (b in 1:100) writeBin(as.double(rpois(n, counts[, i])), con)
  close(con)
}
script <- file.path(scratch, "catch.R")
writeLines(c("suppressMessages(library(edgeR))", "d <- commandArgs(TRUE)", "x <- catchSalmon(sample.dirs = d, verbose = FALSE)"), script)
for (i in seq_len(repeats)) {
  Sys.setenv(RAYON_NUM_THREADS = 1)
  ours <- measure(program, c("transcripts", "--salmon", dirs, "--counts-output", file.path(scratch, "counts.tsv"),
    "--normalization-factors-output", file.path(scratch, "factors.tsv")))
  add("read and divide", samples, "rsdeseq2", ours[[1]], ours[[2]])
  theirs <- measure(file.path(R.home("bin"), "Rscript"), c("--vanilla", script, dirs))
  add("read and divide", samples, "edgeR", theirs[[1]], theirs[[2]])
}
for (samples in c(6L, 24L, 100L)) {
  counts <- simulate(samples); design <- cbind(intercept = 1, treated = rep(0:1, each = samples / 2))
  rownames(design) <- colnames(counts)
  fit <- DESeq(counts, design = design, minReplicatesForReplace = Inf, warnOutliersFraction = 1, quiet = TRUE)
  theirs <- glmQLFit(normLibSizes(DGEList(counts)), design)
  for (i in seq_len(repeats)) {
    add("usage tests", samples, "rsdeseq2", system.time(differentialUsageRust(fit, gene))[["elapsed"]])
    add("usage tests", samples, "edgeR", system.time(diffSplice(theirs, coef = 2, geneid = gene, exonid = rownames(counts), verbose = FALSE))[["elapsed"]])
  }
}
rows <- do.call(rbind, rows)
write.table(rows, file.path(scratch, "timings.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(aggregate(cbind(seconds, peak_mib) ~ program + step + samples, rows, median, na.action = na.pass), row.names = FALSE)
