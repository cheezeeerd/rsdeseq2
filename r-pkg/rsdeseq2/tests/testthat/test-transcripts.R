transcript_data <- function(genes = 60L, samples = 6L) {
  set.seed(19)
  geneid <- rep(paste0("g", seq_len(genes)), length.out = 3L * genes)
  n <- length(geneid)
  mu <- 2^stats::runif(n, 3, 10)
  counts <- matrix(stats::rnbinom(n * samples, mu = mu, size = 8), n)
  counts[1L, ] <- 0
  counts[2L, 4:6] <- counts[2L, 4:6] * 6
  lengths <- exp(stats::rnorm(n, 7, 0.5)) * matrix(exp(stats::rnorm(n * samples, 0, 0.15)), n)
  infReps <- lapply(seq_len(samples), function(i) {
    matrix(stats::rpois(n * 10L, rep(counts[, i], 10L)) * 1, n) * sample(c(0.8, 1.2), n * 10L, TRUE)
  })
  names <- paste0("tx", seq_len(n))
  dimnames(counts) <- dimnames(lengths) <- list(names, paste0("s", seq_len(samples)))
  infReps <- lapply(infReps, function(x) { rownames(x) <- names; x })
  list(counts = counts, abundance = counts / lengths, length = lengths, infReps = infReps,
       countsFromAbundance = "no", geneid = geneid)
}
sample_table <- function(txi) {
  data.frame(condition = factor(rep(c("A", "B"), each = 3L)), row.names = colnames(txi$counts))
}

testthat::test_that("overdispersion follows the published formula", {
  txi <- transcript_data()
  pearson <- df <- 0
  for (u in txi$infReps) {
    mean <- rowMeans(u)
    pearson <- pearson + ifelse(mean > 0, rowSums((u - mean)^2) / mean, 0)
    df <- df + ifelse(mean > 0, ncol(u) - 1, 0)
  }
  raw <- ifelse(df > 0, pearson / df, NA)
  prior <- max(1, stats::median(raw, na.rm = TRUE) / stats::qf(0.5, stats::median(df[df > 0]), 3))
  expected <- pmax(1, (3 * prior + ifelse(df > 0, df * raw, 0)) / (3 + df))
  out <- rtaOverdispersionRust(txi$infReps, "bootstrap")
  testthat::expect_equal(out$prior, prior, tolerance = 1e-12)
  testthat::expect_equal(unname(out$overdispersion), unname(expected), tolerance = 1e-12)
  testthat::expect_identical(is.na(unname(out$raw)), unname(df == 0))
  testthat::expect_identical(names(out$overdispersion), rownames(txi$counts))
  divided <- dividedCountsRust(txi$counts, out)
  testthat::expect_identical(divided, {
    x <- round(txi$counts / out$overdispersion); storage.mode(x) <- "integer"; x
  })
})

testthat::test_that("transcript inputs are checked", {
  txi <- transcript_data(10L)
  testthat::expect_error(rtaOverdispersionRust(txi$infReps[[1L]]), "list")
  testthat::expect_error(rtaOverdispersionRust(lapply(txi$infReps, function(x) x[, 1L, drop = FALSE])), "two resamples")
  broken <- txi$infReps; rownames(broken[[2L]]) <- rev(rownames(broken[[2L]]))
  testthat::expect_error(rtaOverdispersionRust(broken), "same row names")
  testthat::expect_error(dividedCountsRust(txi$counts, rep(0.5, nrow(txi$counts))), "at least 1")
  testthat::expect_error(lengthFactorsRust(txi$counts, txi$length[1:2, ]), "dimensions")
  testthat::expect_error(lengthFactorsRust(txi$counts, txi$length * 0), "effective length")
})

testthat::test_that("tximport lengths are used as DESeq2 uses them", {
  testthat::skip_if_not_installed("DESeq2")
  txi <- transcript_data()
  testthat::expect_message(
    dds <- DESeqDataSetFromTranscriptsRust(txi, sample_table(txi), ~ condition, type = "bootstrap"), "tximport")
  testthat::expect_true("avgTxLength" %in% SummarizedExperiment::assayNames(dds))
  testthat::expect_true(all(S4Vectors::mcols(dds)$overdispersion >= 1))
  reference <- suppressMessages(DESeq2::DESeq(dds, quiet = TRUE))
  factors <- lengthFactorsRust(SummarizedExperiment::assay(dds, "counts"), txi$length)
  testthat::expect_equal(factors, DESeq2::normalizationFactors(reference), tolerance = 1e-12)
  testthat::expect_message(fit <- DESeq(dds), "avgTxLength")
  testthat::expect_equal(DESeq2::normalizationFactors(fit), DESeq2::normalizationFactors(reference), tolerance = 1e-12)
  actual <- as.data.frame(results(fit)); expected <- as.data.frame(DESeq2::results(reference))
  for (column in c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue")) {
    testthat::expect_equal(actual[[column]], expected[[column]], tolerance = 1e-5)
  }
  # A second fit starts from the same factors, and supplied ones win.
  testthat::expect_silent(again <- DESeq(fit, quiet = TRUE))
  testthat::expect_identical(as.data.frame(results(again)), actual)
  testthat::expect_silent(sized <- DESeq(dds, sizeFactors = rep(1, 6L), quiet = TRUE))
  testthat::expect_null(DESeq2::normalizationFactors(sized))
  transformed <- suppressMessages(varianceStabilizingTransformation(dds, blind = TRUE))
  expected <- suppressMessages(DESeq2::varianceStabilizingTransformation(DESeq2::estimateSizeFactors(dds), blind = TRUE))
  testthat::expect_equal(SummarizedExperiment::assay(transformed), SummarizedExperiment::assay(expected), tolerance = 1e-5)
})

testthat::test_that("length bias or missing resamples cannot slip through", {
  testthat::skip_if_not_installed("DESeq2")
  txi <- transcript_data(10L)
  scaled <- txi; scaled$countsFromAbundance <- "lengthScaledTPM"
  testthat::expect_error(DESeqDataSetFromTranscriptsRust(scaled, sample_table(txi), ~ condition), "countsFromAbundance")
  txi$infReps <- NULL
  testthat::expect_error(DESeqDataSetFromTranscriptsRust(txi, sample_table(txi), ~ condition), "inferential replicates")
})

testthat::test_that("usage statistics equal nested models fitted by glm", {
  testthat::skip_if_not_installed("MASS")
  txi <- transcript_data(20L)
  design <- cbind(intercept = 1, treated = rep(0:1, each = 3L))
  rownames(design) <- colnames(txi$counts)
  fit <- DESeq(txi$counts, design = design, quiet = TRUE)
  # glm needs one dispersion per model, so set the same one everywhere.
  fit$dispersions[] <- 0.2
  usage <- differentialUsageRust(fit, txi$geneid)
  testthat::expect_identical(rownames(usage$genes), unique(txi$geneid))
  testthat::expect_identical(usage$transcripts$status[[1L]], "notFitted")
  control <- stats::glm.control(epsilon = 1e-13, maxit = 100)
  for (gene in c("g1", "g2", "g7")) {
    rows <- which(txi$geneid == gene & rowSums(txi$counts) > 0)
    long <- data.frame(y = as.vector(t(txi$counts[rows, ])), tx = factor(rep(rows, each = 6L)),
                       x = rep(design[, 2L], length(rows)), o = log(rep(fit$sizeFactors, length(rows))))
    deviance <- function(formula) {
      stats::glm(formula, MASS::negative.binomial(theta = 5), long, offset = o, control = control)$deviance
    }
    alternative <- deviance(y ~ tx + tx:x)
    testthat::expect_equal(usage$genes[gene, "stat"], deviance(y ~ tx + x) - alternative, tolerance = 1e-6)
    testthat::expect_identical(usage$genes[gene, "df"], length(rows) - 1L)
    long$own <- long$x * (long$tx == rows[[1L]])
    testthat::expect_equal(usage$transcripts$stat[[rows[[1L]]]],
      deviance(y ~ tx + x) - deviance(y ~ tx + x + own), tolerance = 1e-5)
  }
  testthat::expect_equal(usage$genes$pvalue, stats::pchisq(usage$genes$stat, usage$genes$df, lower.tail = FALSE))
  testthat::expect_equal(usage$genes$padj, stats::p.adjust(usage$genes$pvalue, "BH"))
  testthat::expect_equal(usage$transcripts$padj, stats::p.adjust(usage$transcripts$pvalue, "BH"))
})

testthat::test_that("usage targets, gene columns and workers agree", {
  testthat::skip_if_not_installed("DESeq2")
  txi <- transcript_data(20L)
  dds <- suppressMessages(DESeqDataSetFromTranscriptsRust(txi, sample_table(txi), ~ condition, type = "bootstrap"))
  S4Vectors::mcols(dds)$gene_id <- txi$geneid
  testthat::expect_error(differentialUsageRust(dds, "gene_id"), "rsdeseq2")
  fit <- suppressMessages(DESeq(dds))
  usage <- differentialUsageRust(fit, "gene_id")
  testthat::expect_identical(usage, differentialUsageRust(fit, txi$geneid, name = resultsNames(fit)[[2L]], nproc = 2L))
  testthat::expect_identical(usage, differentialUsageRust(fit, txi$geneid, contrast = c(0, 1)))
  testthat::expect_true("approximate" %in% differentialUsageRust(fit, "gene_id", exactLimit = 2L)$transcripts$method)
  testthat::expect_error(differentialUsageRust(fit, "gene_id", name = "other"), "resultsNames")
  testthat::expect_error(differentialUsageRust(fit, "gene_id", contrast = 1), "coefficient")
  testthat::expect_error(differentialUsageRust(fit, txi$geneid[-1L]), "one value per transcript")
  testthat::expect_error(differentialUsageRust(fit, "absent"), "mcols")
})

testthat::test_that("usage does not mix replaced and original counts", {
  set.seed(3)
  counts <- matrix(stats::rnbinom(60L * 16L, mu = 200, size = 10), 60L,
                   dimnames = list(paste0("t", 1:60), paste0("s", 1:16)))
  counts[1L, 1L] <- 60000L
  design <- cbind(intercept = 1, treated = rep(0:1, each = 8L))
  geneid <- rep(paste0("g", 1:20), 3L)
  fit <- DESeq(counts, design = design, fitType = "mean", quiet = TRUE, warnOutliersFraction = 1)
  testthat::expect_gt(fit$nRefit, 0L)
  testthat::expect_message(usage <- differentialUsageRust(fit, geneid), "without outlier replacement")
  plain <- DESeq(counts, design = design, fitType = "mean", minReplicatesForReplace = Inf, quiet = TRUE,
                 warnOutliersFraction = 1)
  testthat::expect_equal(usage$genes, differentialUsageRust(plain, geneid)$genes, tolerance = 1e-10)
})
