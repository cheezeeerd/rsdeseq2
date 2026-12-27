# False positives and power of transcript expression and usage tests.
#
# Rscript simulate_transcript_tests.R RSDESEQ2 OUTPUT [REPLICATES] [GENES]
#
# Estimated counts follow the model of Baldoni et al. (2024): the variance is
# s * mean + dispersion * mean^2, with s the overdispersion of the transcript.
# Both programs get counts divided by s: rounded for rsdeseq2, as such for
# edgeR. edgeR runs its recommended quasi-likelihood pipeline.
suppressMessages(library(edgeR))
arguments <- commandArgs(trailingOnly = TRUE)
program <- normalizePath(arguments[[1L]]); output <- arguments[[2L]]
replicates <- if (length(arguments) > 2L) as.integer(arguments[[3L]]) else 5L
genes <- if (length(arguments) > 3L) as.integer(arguments[[4L]]) else 6000L
scratch <- tempfile(); dir.create(scratch)
file <- function(name) file.path(scratch, name)
write_matrix <- function(x, name, label = "name") {
  write.table(data.frame(rownames(x), x, check.names = FALSE), file(name), sep = "\t", quote = FALSE,
    row.names = FALSE, col.names = c(label, colnames(x)))
}
run <- function(...) {
  status <- system2(program, c(...), stderr = file("log"))
  if (status != 0L) stop(paste(readLines(file("log")), collapse = "\n"))
}
simulate <- function(n, scenario) {
  size <- sample(c(1L, 2L, 3L, 4L, 5L, 6L, 8L, 12L), genes, TRUE, c(3, 5, 4, 3, 2, 1.5, 1, 0.5))
  gene <- rep(seq_len(genes), size); transcripts <- length(gene)
  share <- rgamma(transcripts, 0.7); share <- share / rowsum(share, gene)[gene, 1]
  mean <- exp(rnorm(genes, 5.5, 1.5))[gene] * share
  s <- 1 + ifelse(size[gene] > 1, rlnorm(transcripts, 0.3, 1.1), rlnorm(transcripts, -2.5, 0.5))
  dispersion <- (0.03 + 1.5 / (mean / s + 5)) * exp(rnorm(transcripts, 0, 0.4))
  # Whole-gene changes leave usage alone; switches move a gene's reads between two transcripts.
  expressed <- if (scenario == "null") rep(FALSE, genes) else runif(genes) < 0.15
  switched <- if (scenario == "usage") runif(genes) < 0.15 & size > 1 else rep(FALSE, genes)
  change <- ifelse(expressed, sample(c(-1, 1), genes, TRUE), 0)[gene]
  treated <- mean * 2^change
  usage <- rep(FALSE, transcripts)
  members <- split(seq_len(transcripts), gene)
  for (g in which(switched)) {
    pair <- members[[g]][order(-mean[members[[g]]])[1:2]]
    treated[pair] <- treated[rev(pair)]; usage[pair] <- TRUE
  }
  depth <- exp(rnorm(2 * n, 0, 0.2))
  mu <- cbind(matrix(mean, transcripts, n), matrix(treated, transcripts, n)) %*% diag(depth)
  counts <- s * matrix(rnbinom(length(mu), mu = mu / s, size = 1 / dispersion), transcripts)
  dimnames(counts) <- list(paste0("t", seq_len(transcripts)), paste0("s", seq_len(2 * n)))
  list(counts = counts / s, gene = paste0("g", gene), usage = usage, switched = switched, expressed = mean != treated)
}
rows <- list()
# A transcript that keeps its own share still differs from the others of its gene
# if two of them switch, so false calls are also counted without switched genes.
note <- function(n, scenario, replicate, level, method, p, q, truth, switched = rep(FALSE, length(p))) {
  tested <- !is.na(p); q[is.na(q)] <- 1
  null <- tested & !truth & !switched
  rows[[length(rows) + 1L]] <<- data.frame(samples = n, scenario = scenario, replicate = replicate, test = level,
    method = method, tested = sum(tested), below_0.01 = mean(p[null] < 0.01), below_0.05 = mean(p[null] < 0.05),
    called = sum(q < 0.05), false = sum(q < 0.05 & !truth & !switched), beside_switch = sum(q < 0.05 & !truth & switched), true = sum(q < 0.05 & truth), changed = sum(truth[tested]))
}
for (n in c(3L, 5L, 10L)) for (scenario in c("null", "expression", "usage")) for (replicate in seq_len(replicates)) {
  set.seed(1000L * n + 100L * match(scenario, c("null", "expression", "usage")) + replicate)
  data <- simulate(n, scenario)
  group <- gl(2, n); design <- model.matrix(~ group); colnames(design) <- c("intercept", "treated")
  rownames(design) <- colnames(data$counts)
  keep <- filterByExpr(data$counts, group = group)
  counts <- data$counts[keep, ]; gene <- data$gene[keep]
  usage <- data$usage[keep]; expressed <- data$expressed[keep]
  beside <- data$switched[as.integer(sub("g", "", gene))]
  gene_truth <- function(names) data$switched[as.integer(sub("g", "", names))]
  rounded <- round(counts)
  write_matrix(format(rounded, scientific = FALSE, trim = TRUE), "counts.tsv"); write_matrix(design, "design.tsv", "sample")
  write.table(data.frame(transcript = rownames(counts), gene = gene), file("map.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  run("usage", "--counts", file("counts.tsv"), "--design", file("design.tsv"), "--tx2gene", file("map.tsv"),
    "--transcript-output", file("u.tsv"), "--gene-output", file("g.tsv"))
  run("wald", "--counts", file("counts.tsv"), "--design", file("design.tsv"), "--output", file("w.tsv"),
    "--min-replicates-for-replace", "inf")
  u <- read.delim(file("u.tsv")); g <- read.delim(file("g.tsv")); w <- read.delim(file("w.tsv"))
  note(n, scenario, replicate, "transcript usage", "rsdeseq2", u$pvalue, u$padj, usage, beside)
  note(n, scenario, replicate, "gene usage", "rsdeseq2", g$pvalue, g$padj, gene_truth(g$gene))
  note(n, scenario, replicate, "gene usage, Simes", "rsdeseq2", g$simesPvalue, g$simesPadj, gene_truth(g$gene))
  note(n, scenario, replicate, "expression", "rsdeseq2", w$pvalue, w$padj, expressed)
  y <- normLibSizes(DGEList(counts, group = group))
  fit <- glmQLFit(y, design)
  de <- glmQLFTest(fit)$table$PValue
  note(n, scenario, replicate, "expression", "edgeR", de, p.adjust(de, "BH"), expressed)
  splice <- diffSplice(fit, coef = 2, geneid = gene, exonid = rownames(counts), verbose = FALSE)
  p <- splice$p.value[match(rownames(counts), splice$genes$ExonID), 1]
  note(n, scenario, replicate, "transcript usage", "edgeR", p, p.adjust(p, "BH"), usage, beside)
  name <- as.character(splice$gene.genes$GeneID)
  p <- splice$gene.F.p.value[, 1]
  note(n, scenario, replicate, "gene usage", "edgeR", p, p.adjust(p, "BH"), gene_truth(name))
  p <- splice$gene.simes.p.value[, 1]
  note(n, scenario, replicate, "gene usage, Simes", "edgeR", p, p.adjust(p, "BH"), gene_truth(name))
  message(n, " ", scenario, " ", replicate)
}
rows <- do.call(rbind, rows)
write.table(rows, output, sep = "\t", quote = FALSE, row.names = FALSE)
summary <- aggregate(cbind(below_0.01, below_0.05, called, false, beside_switch, true, changed) ~ method + test + scenario + samples, rows, mean)
summary$fdr <- with(summary, false / pmax(called - beside_switch, 1)); summary$power <- with(summary, ifelse(changed > 0, true / changed, NA))
print(summary[c("samples", "scenario", "test", "method", "below_0.01", "below_0.05", "called", "beside_switch", "fdr", "power")], digits = 3, row.names = FALSE)
