# Compare the usage tests of rsdeseq2 with edgeR's diffSplice at equal dispersions.
#
# Rscript compare_usage_edger.R COUNTS FACTORS DESIGN TX2GENE DIAGNOSTICS TRANSCRIPTS GENES [OUTPUT]
#
# COUNTS, FACTORS, DESIGN and TX2GENE are inputs of `rsdeseq2 usage`, TRANSCRIPTS
# and GENES its tables, and DIAGNOSTICS the --fit-diagnostics-output of
# `rsdeseq2 wald` on the same input, which holds the dispersions. The last design
# column is tested. With legacy = TRUE edgeR's quasi-F statistic is a deviance
# difference divided by its degrees of freedom and a quasi-dispersion that it
# returns, so the product gives edgeR's likelihood-ratio statistic.
suppressMessages(library(edgeR))
paths <- commandArgs(trailingOnly = TRUE)
matrix_of <- function(path) as.matrix(read.delim(path, row.names = 1, check.names = FALSE))
counts <- matrix_of(paths[[1]]); factors <- matrix_of(paths[[2]]); design <- matrix_of(paths[[3]])
map <- read.delim(paths[[4]]); diagnostics <- read.delim(paths[[5]], row.names = 1, check.names = FALSE)
transcripts <- read.delim(paths[[6]]); genes <- read.delim(paths[[7]])
kept <- which(rowSums(counts) > 0 & is.finite(diagnostics$dispersion))
gene <- map[[2]][match(rownames(counts), map[[1]])][kept]
started <- proc.time()[["elapsed"]]
fit <- glmQLFit(counts[kept, ], design, dispersion = diagnostics$dispersion[kept],
  offset = log(factors[kept, ]), legacy = TRUE)
splice <- function(fit) diffSplice(fit, coef = ncol(design), geneid = gene, exonid = rownames(counts)[kept], verbose = FALSE)
result <- splice(fit)
message("edgeR seconds: ", round(proc.time()[["elapsed"]] - started, 2))
# edgeR reports fold changes with a prior count; compare the maximum likelihood ones.
fit$coefficients <- fit$unshrunk.coefficients
effects <- splice(fit)
name <- as.character(result$gene.genes$GeneID)
n <- as.integer(table(result$genes$GeneID)[name])
edger <- data.frame(gene = name, n = n, stat = result$gene.F[, 1] * (n - 1) * result$gene.s2.post,
  p = result$gene.F.p.value[, 1])
ours <- genes[match(edger$gene, genes$gene), ]
position <- match(result$genes$GeneID, name)
table <- data.frame(transcript = result$genes$ExonID, n = n[position],
  stat = result$t[, 1]^2 * result$gene.s2.post[position],
  effect = effects$coefficients[, 1] / log(2), p = result$p.value[, 1])
mine <- transcripts[match(table$transcript, transcripts$transcript), ]
rows <- list()
report <- function(what, value) rows[[length(rows) + 1L]] <<- c(what, format(value, digits = 3))
gap <- function(a, b) max(abs(a - b) / pmax(1, abs(b)))
report("genes tested by both", sum(ours$status == "tested"))
report("genes tested by one only", sum(ours$status != "tested") + sum(genes$status == "tested") - sum(ours$status == "tested"))
report("numbers of transcripts differ", sum(ours$nTranscripts != edger$n))
report("largest gap of the gene statistics", gap(ours$stat, edger$stat))
report("median gap of the gene statistics", median(abs(ours$stat - edger$stat)))
for (method in c("pair", "exact", "approximate")) {
  rows_of <- which(mine$method == method)
  if (!length(rows_of)) next
  report(paste("transcripts,", method), length(rows_of))
  report(paste("largest gap of the transcript statistics,", method), gap(mine$stat[rows_of], table$stat[rows_of]))
}
# Without counts in one group the estimate is infinite, and each program stops elsewhere.
effect_gap <- abs(mine$log2FoldChange - table$effect)[abs(mine$log2FoldChange) < 8]
report("usage log2 fold changes, median gap", median(effect_gap))
report("usage log2 fold changes, 99% of the gaps are below", quantile(effect_gap, 0.99, names = FALSE))
report("rank correlation of gene p-values, chi-square against quasi-F", cor(ours$pvalue, edger$p, method = "spearman"))
least <- tapply(as.numeric(table$p), result$genes$GeneID, min)[name]
ratio <- result$gene.bonferroni.p.value[, 1] / least
below <- result$gene.bonferroni.p.value[, 1] < 1
report("edgeR's Bonferroni factor is n - 1", all(abs(ratio - (n - 1))[below] < 1e-8))
report("edgeR's Bonferroni factor is n", all(abs(ratio - n)[below] < 1e-8))
rows <- do.call(rbind, rows)
text <- c(paste0("# ", R.version.string, "; edgeR ", packageVersion("edgeR"), "; limma ", packageVersion("limma")),
  "comparison\tvalue", paste(rows[, 1], rows[, 2], sep = "\t"))
if (length(paths) >= 8) writeLines(text, paths[[8]])
cat(text, sep = "\n")
