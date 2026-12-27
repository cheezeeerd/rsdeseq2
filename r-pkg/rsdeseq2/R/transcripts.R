# Transcript-level helpers. Rust estimates, divides and tests; R checks the
# shapes, aligns names and assembles tables.
.rsdeseq2_numeric_matrix <- function(x, label) {
  if (!is.matrix(x) || !is.numeric(x)) stop(sprintf("%s must be a numeric matrix", label), call. = FALSE)
  storage.mode(x) <- "double"
  x
}

rtaOverdispersionRust <- function(infReps, type = c("gibbs", "bootstrap")) {
  type <- match.arg(type)
  if (is.data.frame(infReps) || !is.list(infReps) || !length(infReps)) {
    stop("infReps must be a list with one matrix of resamples per sample, as from tximport", call. = FALSE)
  }
  infReps <- lapply(infReps, .rsdeseq2_numeric_matrix, label = "each element of infReps")
  names <- rownames(infReps[[1L]])
  for (matrix in infReps) {
    if (!is.null(rownames(matrix)) && !is.null(names) && !identical(rownames(matrix), names)) {
      stop("all matrices of infReps must have the same row names", call. = FALSE)
    }
  }
  out <- .Call("rsdeseq2_rta_overdispersion", unname(infReps), if (identical(type, "gibbs")) 1L else 0L,
               PACKAGE = "rsdeseq2")
  for (field in c("overdispersion", "raw", "df")) names(out[[field]]) <- names
  out$type <- type
  out
}

dividedCountsRust <- function(counts, overdispersion) {
  counts <- .rsdeseq2_numeric_matrix(counts, "counts")
  if (is.list(overdispersion)) overdispersion <- overdispersion$overdispersion
  if (!is.numeric(overdispersion) || length(overdispersion) != nrow(counts)) {
    stop("overdispersion must be numeric with one value per row of counts", call. = FALSE)
  }
  if (!is.null(names(overdispersion)) && !is.null(rownames(counts)) &&
      !identical(names(overdispersion), rownames(counts))) {
    stop("overdispersion names must equal the row names of counts", call. = FALSE)
  }
  out <- .Call("rsdeseq2_divided_counts", counts, as.numeric(overdispersion), PACKAGE = "rsdeseq2")
  if (all(out <= .Machine$integer.max)) storage.mode(out) <- "integer"
  out
}

lengthFactorsRust <- function(counts, lengths, method = c("ratio", "poscounts")) {
  method <- match.arg(method)
  counts <- .rsdeseq2_validate_counts(counts)
  lengths <- .rsdeseq2_numeric_matrix(lengths, "lengths")
  if (nrow(lengths) != nrow(counts) || ncol(lengths) != ncol(counts)) {
    stop("lengths must have the same dimensions as counts", call. = FALSE)
  }
  .Call("rsdeseq2_length_factors", counts, lengths, if (identical(method, "ratio")) 0L else 1L,
        PACKAGE = "rsdeseq2")
}

# DESeq2 turns tximport's average lengths into normalization factors unless
# the dataset already has size or normalization factors.
.rsdeseq2_dataset_length_factors <- function(object, counts, sizeFactors, normalizationFactors) {
  if (!is.null(sizeFactors) || !is.null(normalizationFactors) ||
      !("avgTxLength" %in% SummarizedExperiment::assayNames(object))) {
    return(normalizationFactors)
  }
  message("using 'avgTxLength' from assays(dds), correcting for library size")
  lengths <- SummarizedExperiment::assay(object, "avgTxLength")
  factors <- lengthFactorsRust(counts, lengths)
  dimnames(factors) <- dimnames(counts)
  factors
}

DESeqDataSetFromTranscriptsRust <- function(txi, colData, design, type = c("gibbs", "bootstrap"), ...) {
  if (!requireNamespace("DESeq2", quietly = TRUE)) {
    stop("DESeq2 is required to build a DESeqDataSet", call. = FALSE)
  }
  if (!is.list(txi) || is.null(txi$counts) || is.null(txi$length)) {
    stop("txi must be a tximport result with counts and length", call. = FALSE)
  }
  if (is.null(txi$infReps)) {
    stop("txi has no inferential replicates; quantify with bootstrap or Gibbs samples and import with dropInfReps = FALSE",
         call. = FALSE)
  }
  if (!identical(txi$countsFromAbundance, "no")) {
    stop("import with countsFromAbundance = \"no\", so that lengths are corrected once", call. = FALSE)
  }
  rta <- rtaOverdispersionRust(txi$infReps, match.arg(type))
  names(rta$overdispersion) <- rownames(txi$counts)
  txi$counts <- dividedCountsRust(txi$counts, rta)
  object <- DESeq2::DESeqDataSetFromTximport(txi, colData, design, ...)
  rows <- S4Vectors::mcols(object)
  rows$overdispersion <- unname(rta$overdispersion)
  S4Vectors::mcols(object) <- rows
  object
}

.rsdeseq2_usage_labels <- function(object, fit, geneid) {
  if (length(geneid) == 1L && nrow(fit$counts) != 1L) {
    if (!inherits(object, "DESeqDataSet") || !(geneid %in% names(S4Vectors::mcols(object)))) {
      stop("geneid must be a column of mcols(object) or have one value per transcript", call. = FALSE)
    }
    geneid <- S4Vectors::mcols(object)[[geneid]]
  }
  if (length(geneid) != nrow(fit$counts)) stop("geneid must have one value per transcript", call. = FALSE)
  if (!is.null(names(geneid)) && !is.null(rownames(fit$counts)) &&
      !identical(names(geneid), rownames(fit$counts))) {
    stop("geneid names must equal the row names of the counts", call. = FALSE)
  }
  geneid <- as.character(geneid)
  geneid[!nzchar(geneid)] <- NA_character_
  if (all(is.na(geneid))) stop("geneid has no gene", call. = FALSE)
  geneid
}

.rsdeseq2_usage_contrast <- function(fit, name, contrast) {
  coefficients <- colnames(fit$design)
  if (!is.null(name) && !is.null(contrast)) stop("give only one of name and contrast", call. = FALSE)
  if (is.null(contrast)) {
    if (is.null(name)) name <- coefficients[[length(coefficients)]]
    if (!is.character(name) || length(name) != 1L || !(name %in% coefficients)) {
      stop("name must be one of resultsNames(object)", call. = FALSE)
    }
    return(as.numeric(coefficients == name))
  }
  if (!is.numeric(contrast) || length(contrast) != length(coefficients) || any(!is.finite(contrast))) {
    stop("contrast must be numeric with one value per coefficient of resultsNames(object)", call. = FALSE)
  }
  as.numeric(contrast)
}

differentialUsageRust <- function(object, geneid, name = NULL, contrast = NULL, exactLimit = 10L, nproc = 1L) {
  fit <- if (inherits(object, "DESeqDataSet")) .rsdeseq2_fitted_view(object) else object
  if (!inherits(fit, "rsdeseq2RustFit")) stop("object must be the result of rsdeseq2::DESeq()", call. = FALSE)
  labels <- .rsdeseq2_usage_labels(object, fit, geneid)
  contrast <- .rsdeseq2_usage_contrast(fit, name, contrast)
  if (isTRUE(fit$nRefit > 0L)) {
    # Counts, dispersions and coefficients must belong together.
    message("refitting without outlier replacement for the usage test")
    fit <- DESeq(fit$counts, fitType = fit$fitType, design = fit$design, nproc = nproc,
                 sizeFactors = if (is.null(fit$normalizationFactors)) fit$sizeFactors,
                 normalizationFactors = fit$normalizationFactors, weights = fit$weights,
                 minReplicatesForReplace = Inf, quiet = TRUE, warnOutliersFraction = 1)
  }
  genes <- unique(labels[!is.na(labels)])
  index <- match(labels, genes)
  index[is.na(index)] <- 0L
  counts <- .rsdeseq2_validate_counts(fit$counts)
  out <- .Call(
    "rsdeseq2_usage", counts, fit$design,
    if (is.null(fit$normalizationFactors)) as.numeric(fit$sizeFactors), fit$normalizationFactors, fit$weights,
    as.numeric(fit$dispersions), fit$beta, as.numeric(fit$baseMean), index, length(genes), contrast,
    exactLimit, nproc, PACKAGE = "rsdeseq2")
  states <- c("tested", "noGene", "notFitted", "singleTranscript", "notConverged")
  methods <- c("exact", "approximate", "pair")
  code <- out$transcriptCodes[, 1L]
  code[code == 0L] <- NA_integer_
  names <- rownames(counts)
  if (is.null(names)) names <- as.character(seq_len(nrow(counts)))
  transcripts <- data.frame(
    gene = labels, baseMean = as.numeric(fit$baseMean), log2FoldChange = out$transcripts[, 1L],
    stat = out$transcripts[, 2L], pvalue = out$transcripts[, 3L], padj = out$transcripts[, 4L],
    method = methods[code], status = states[out$transcriptCodes[, 2L]],
    row.names = names, stringsAsFactors = FALSE)
  table <- data.frame(
    nTranscripts = out$geneCodes[, 1L], stat = out$genes[, 1L], df = as.integer(out$genes[, 2L]),
    pvalue = out$genes[, 3L], padj = out$genes[, 4L], simesPvalue = out$genes[, 5L],
    simesPadj = out$genes[, 6L], bonferroniPvalue = out$genes[, 7L],
    status = states[out$geneCodes[, 2L]], row.names = genes, stringsAsFactors = FALSE)
  if (requireNamespace("S4Vectors", quietly = TRUE)) {
    transcripts <- S4Vectors::DataFrame(transcripts, check.names = FALSE)
    table <- S4Vectors::DataFrame(table, check.names = FALSE)
  }
  list(transcripts = transcripts, genes = table)
}
