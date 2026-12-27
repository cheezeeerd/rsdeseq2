# Black-box probe of DESeq2's treatment of tximport's average transcript lengths.
#
# Rscript probe_deseq2_length_factors.R OUTPUT_DIRECTORY
suppressMessages(library(DESeq2))
output <- commandArgs(trailingOnly = TRUE)[[1L]]
dir.create(output, showWarnings = FALSE, recursive = TRUE)
set.seed(41)
genes <- 200L; samples <- 6L
counts <- matrix(rnbinom(genes * samples, mu = rep(2^runif(genes, 1, 10), samples), size = 5), genes)
counts <- t(t(counts) * c(1L, 2L, 1L, 3L, 1L, 2L)); counts[cbind(1:30, rep(1:6, 5))] <- 0L; storage.mode(counts) <- "integer"
lengths <- matrix(exp(rnorm(genes, 7, 0.6)) * exp(rnorm(genes * samples, 0, 0.2)), genes)
dimnames(counts) <- dimnames(lengths) <- list(paste0("tx", seq_len(genes)), paste0("s", seq_len(samples)))
txi <- list(counts = counts, abundance = counts / lengths, length = lengths, countsFromAbundance = "no")
info <- data.frame(group = gl(2, 3), row.names = colnames(counts))
dds <- suppressMessages(DESeqDataSetFromTximport(txi, info, ~ group))
fitted <- suppressMessages(estimateSizeFactors(dds))
observed <- normalizationFactors(fitted)
geometric <- function(x) exp(rowMeans(log(x)))
relative <- lengths / geometric(lengths)
size <- estimateSizeFactorsForMatrix(counts / relative)
expected <- t(t(relative) * size)
expected <- expected / geometric(expected)
gap <- function(a, b) max(abs(a / b - 1))
positive <- suppressMessages(normalizationFactors(estimateSizeFactors(dds, type = "poscounts")))
nonzero <- apply(counts, 1, function(x) if (all(x == 0)) 0 else exp(sum(log(x[x > 0])) / length(x)))
size <- estimateSizeFactorsForMatrix(counts / relative, geoMeans = nonzero)
candidate <- t(t(relative) * size); candidate <- candidate / geometric(candidate)
controls <- 1:50
control <- suppressMessages(normalizationFactors(estimateSizeFactors(dds, controlGenes = controls)))
size <- estimateSizeFactorsForMatrix(counts / relative, controlGenes = controls)
selected <- t(t(relative) * size); selected <- selected / geometric(selected)
rows <- c("ratio: gap to lengths / row geometric mean x size factors of counts / relative lengths, rows rescaled",
  "poscounts: the same gap, geometric means of the non-zero raw counts", "50 control genes: the same gap", "size factors stored beside the factors")
values <- c(gap(observed, expected), gap(positive, candidate), gap(control, selected), is.null(sizeFactors(fitted)) == FALSE)
writeLines(c(paste0("# ", R.version.string, "; DESeq2 ", packageVersion("DESeq2")),
  "question\tvalue", paste(rows, format(values, digits = 3), sep = "\t")), file.path(output, "probe.tsv"))
exact <- function(x) { x[] <- sprintf("%.17g", x); x }
write.table(counts, file.path(output, "counts.tsv"), sep = "\t", quote = FALSE, col.names = NA)
write.table(exact(lengths), file.path(output, "lengths.tsv"), sep = "\t", quote = FALSE, col.names = NA)
write.table(exact(observed), file.path(output, "factors.tsv"), sep = "\t", quote = FALSE, col.names = NA)
fit <- suppressMessages(DESeq(dds, quiet = TRUE)); table <- as.data.frame(results(fit))
write.table(exact(as.matrix(table)), file.path(output, "wald.tsv"), sep = "\t", quote = FALSE, col.names = NA)
fit <- suppressMessages(DESeq(dds, test = "LRT", reduced = ~ 1, quiet = TRUE)); table <- as.data.frame(results(fit))
write.table(exact(as.matrix(table)), file.path(output, "lrt.tsv"), sep = "\t", quote = FALSE, col.names = NA)
cat(readLines(file.path(output, "probe.tsv")), sep = "\n")
