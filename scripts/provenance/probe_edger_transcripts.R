# Black-box probes of edgeR's transcript functions on quantification output.
#
# Rscript probe_edger_transcripts.R QUANT_DIRECTORY OUTPUT_DIRECTORY
#
# Each probe compares what edgeR returns with a calculation written here from
# Baldoni et al. (2024) and edgeR's help pages, and records the difference.
suppressMessages({library(edgeR); library(rhdf5)})
arguments <- commandArgs(trailingOnly = TRUE)
root <- arguments[[1L]]; output <- arguments[[2L]]
dir.create(output, showWarnings = FALSE, recursive = TRUE)
records <- list()
record <- function(probe, question, value) {
  records[[length(records) + 1L]] <<- data.frame(probe = probe, question = question,
    value = if (is.numeric(value)) format(value, digits = 3) else as.character(value))
  message(probe, " | ", question, " | ", records[[length(records)]]$value)
}
gap <- function(a, b) max(abs(a - b) / pmax(abs(b), 1e-300))
samples <- paste0("sample", 1:6)
quiet <- function(expr) { sink(nullfile()); on.exit(sink()); force(expr) }

salmon_resamples <- function(dir) {
  n <- nrow(read.delim(file.path(dir, "quant.sf")))
  con <- gzcon(file(file.path(dir, "aux_info/bootstrap/bootstraps.gz"), "rb")); on.exit(close(con))
  matrix(readBin(con, "double", n = 1e6), nrow = n)
}
kallisto_resamples <- function(dir) {
  h5 <- file.path(dir, "abundance.h5")
  b <- as.integer(h5read(h5, "aux/num_bootstrap"))
  vapply(seq_len(b) - 1L, function(i) as.numeric(h5read(h5, paste0("bootstrap/bs", i))),
    numeric(length(h5read(h5, "est_counts"))))
}
# Baldoni et al. (2024), equations for the pooled and moderated estimates.
paper <- function(resamples) {
  pearson <- df <- 0
  for (u in resamples) {
    mean <- rowMeans(u); seen <- mean > 0
    pearson <- pearson + ifelse(seen, rowSums((u - mean)^2) / ifelse(seen, mean, 1), 0)
    df <- df + ifelse(seen, ncol(u) - 1, 0)
  }
  moderate(pearson, df)
}
moderate <- function(pearson, df) {
  raw <- ifelse(df > 0, pearson / df, NA)
  prior <- max(1, median(raw[df > 0]) / qf(0.5, median(df[df > 0]), 3))
  value <- pmax(1, (3 * prior + ifelse(df > 0, df * raw, 0)) / (3 + df))
  list(value = value, prior = prior, df = df)
}

for (tool in c("kallisto", "kallistors", "salmon_bootstrap", "salmon_gibbs")) {
  dirs <- file.path(root, tool, samples)
  salmon <- startsWith(tool, "salmon")
  catch <- if (salmon) catchSalmon else catchKallisto
  fit <- quiet(catch(sample.dirs = dirs, divide = FALSE, remove.version = FALSE, verbose = FALSE))
  resamples <- lapply(dirs, if (salmon) salmon_resamples else kallisto_resamples)
  expected <- paper(resamples)
  record(tool, "largest relative gap of Overdispersion to the paper's formula",
    gap(fit$genes$Overdispersion, expected$value))
  record(tool, "relative gap of the prior", gap(fit$overdispersion.prior, expected$prior))
  record(tool, "transcripts without counts in some sample's resamples", sum(expected$df < max(expected$df)))
  record(tool, "transcripts without counts in any resample", sum(expected$df == 0))
  record(tool, "resample type", paste(unique(fit$resample.type), collapse = ","))
  divided <- quiet(catch(sample.dirs = dirs, remove.version = FALSE, verbose = FALSE))
  record(tool, "gap of divided counts to counts / Overdispersion",
    max(abs(divided$counts - fit$counts / fit$genes$Overdispersion)))
  effective <- fit$other$effective.length
  record(tool, "gap of offset.prior to log(length) minus its row mean",
    max(abs(fit$offset.prior - (log(effective) - rowMeans(log(effective))))))
  record(tool, "gap of AveEffLen to the geometric mean", gap(fit$genes$AveEffLen, exp(rowMeans(log(effective)))))
  record(tool, "gap of Max2MinEffLen", gap(fit$genes$Max2MinEffLen,
    apply(effective, 1, max) / apply(effective, 1, min)))
  table <- data.frame(transcript = rownames(fit), overdispersion = sprintf("%.17g", fit$genes$Overdispersion),
    average_length = sprintf("%.17g", fit$genes$AveEffLen), max_to_min = sprintf("%.17g", fit$genes$Max2MinEffLen))
  write.table(table, file.path(output, paste0(tool, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

  tx2gene <- read.delim(file.path(root, "tx2gene.tsv"))
  catch_gene <- if (salmon) catchSalmonGene else catchKallistoGene
  gene <- quiet(catch_gene(sample.dirs = dirs, tx2gene = tx2gene, divide = FALSE, remove.version = FALSE,
    gene.length = "tximport", verbose = FALSE))
  id <- tx2gene$gene[match(rownames(fit), tx2gene$transcript)]
  grouped <- paper(lapply(resamples, rowsum, group = id, reorder = FALSE))
  names(grouped$value) <- unique(id)
  record(tool, "gene counts equal sums of transcripts", max(abs(gene$counts - rowsum(fit$counts, id)[rownames(gene), ])))
  record(tool, "relative gap of gene Overdispersion to the formula on gene sums",
    gap(gene$genes$Overdispersion, grouped$value[rownames(gene)]))
  tpm <- fit$counts / effective; tpm <- t(t(tpm) / colSums(tpm)) * 1e6
  weighted <- rowsum(tpm * effective, id) / rowsum(tpm, id)
  detected <- is.finite(weighted)[rownames(gene), ]
  record(tool, "relative gap of gene lengths (tximport rule) to TPM-weighted means, detected genes",
    gap(gene$other$effective.length[detected], weighted[rownames(gene), ][detected]))
  table <- data.frame(gene = rownames(gene), overdispersion = sprintf("%.17g", gene$genes$Overdispersion))
  write.table(table, file.path(output, paste0(tool, "_genes.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
}

files <- file.path(root, "rsem", paste0(samples, ".isoforms.results"))
fit <- quiet(catchRSEM(parent.dir = file.path(root, "rsem"), files = basename(files), ngibbs = 200, divide = FALSE, remove.version = FALSE, verbose = FALSE))
tables <- lapply(files, read.delim)
pearson <- df <- 0
for (table in tables) {
  mean <- table$posterior_mean_count; seen <- mean > 0
  pearson <- pearson + ifelse(seen, 199 * table$posterior_standard_deviation_of_count^2 / ifelse(seen, mean, 1), 0)
  df <- df + ifelse(seen, 199, 0)
}
expected <- moderate(pearson, df)
record("rsem", "largest relative gap of Overdispersion, sum of 199 sd^2 / mean",
  gap(fit$genes$Overdispersion, expected$value))
record("rsem", "relative gap of the prior", gap(fit$overdispersion.prior, expected$prior))
write.table(data.frame(transcript = rownames(fit), overdispersion = sprintf("%.17g", fit$genes$Overdispersion)),
  file.path(output, "rsem.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Which effective lengths count as not estimated.
scratch <- tempfile(); dir.create(scratch)
for (i in 1:3) file.copy(file.path(root, "salmon_gibbs", samples[i]), scratch, recursive = TRUE)
shortfall <- c(0, 0.2, 0.49, 0.5, 0.51, 1, 5)
path <- file.path(scratch, "sample1", "quant.sf")
quant <- read.delim(path)
quant$EffectiveLength[seq_along(shortfall)] <- quant$Length[seq_along(shortfall)] - shortfall
write.table(quant, path, sep = "\t", quote = FALSE, row.names = FALSE)
short <- quiet(catchSalmon(sample.dirs = file.path(scratch, samples[1:3]), remove.version = FALSE, verbose = FALSE))
replaced <- short$other$effective.length[seq_along(shortfall), 1] != quant$EffectiveLength[seq_along(shortfall)]
record("length", "shortfalls below the annotated length that are replaced", paste(shortfall[replaced], collapse = ","))
others <- apply(short$other$effective.length[seq_along(shortfall), 2:3], 1, min)
record("length", "replacement equals the smallest other effective length",
  all(short$other$effective.length[seq_along(shortfall), 1][replaced] == others[replaced]))

# Samples may differ in the number and the kind of their resamples.
drop <- function(sample, keep) {
  dir <- file.path(scratch, sample)
  u <- salmon_resamples(dir)[, seq_len(keep), drop = FALSE]
  con <- gzfile(file.path(dir, "aux_info/bootstrap/bootstraps.gz"), "wb"); writeBin(as.vector(u), con); close(con)
  meta <- file.path(dir, "aux_info/meta_info.json")
  writeLines(sub('"num_bootstraps": [0-9]+', paste0('"num_bootstraps": ', keep), readLines(meta, warn = FALSE)), meta)
  u
}
unequal <- list(drop("sample1", 7), drop("sample2", 12), salmon_resamples(file.path(scratch, "sample3")))
fit <- quiet(catchSalmon(sample.dirs = file.path(scratch, samples[1:3]), divide = FALSE, remove.version = FALSE, verbose = FALSE))
record("unequal", "relative gap with 7, 12 and 20 resamples", gap(fit$genes$Overdispersion, paper(unequal)$value))
meta <- file.path(scratch, "sample1", "aux_info/meta_info.json")
writeLines(sub('"samp_type": "[a-z]+"', '"samp_type": "bootstrap"', readLines(meta, warn = FALSE)), meta)
mixed <- tryCatch(quiet(catchSalmon(sample.dirs = file.path(scratch, samples[1:3]), verbose = FALSE)),
  error = function(e) conditionMessage(e), warning = function(w) conditionMessage(w))
record("mixed", "bootstrap and Gibbs samples together", if (is.character(mixed)) mixed else "accepted")
writeLines(sub('"num_bootstraps": [0-9]+', '"num_bootstraps": 0', readLines(meta, warn = FALSE)), meta)

records <- do.call(rbind, records)
writeLines(c(paste0("# ", R.version.string, "; edgeR ", packageVersion("edgeR"), "; limma ", packageVersion("limma"))),
  file.path(output, "probe.tsv"))
suppressWarnings(write.table(records, file.path(output, "probe.tsv"), sep = "\t", quote = FALSE,
  row.names = FALSE, append = TRUE))
