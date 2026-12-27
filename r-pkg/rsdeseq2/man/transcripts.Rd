\name{transcripts}
\alias{transcripts}
\alias{rtaOverdispersionRust}
\alias{dividedCountsRust}
\alias{lengthFactorsRust}
\alias{DESeqDataSetFromTranscriptsRust}
\alias{differentialUsageRust}
\title{Transcript-level expression and usage}
\description{
Transcript counts are estimates: reads that match several transcripts are
assigned to them by a model, which adds variance. These functions measure that
variance from the bootstrap or Gibbs samples of kallisto or Salmon, divide the
counts by it, and test differential transcript usage.
}
\usage{
DESeqDataSetFromTranscriptsRust(txi, colData, design,
  type = c("gibbs", "bootstrap"), ...)

differentialUsageRust(object, geneid, name = NULL, contrast = NULL,
  exactLimit = 10L, nproc = 1L)

rtaOverdispersionRust(infReps, type = c("gibbs", "bootstrap"))

dividedCountsRust(counts, overdispersion)

lengthFactorsRust(counts, lengths, method = c("ratio", "poscounts"))
}
\arguments{
\item{txi}{Result of \code{tximport::tximport()} with \code{txOut = TRUE},
  \code{dropInfReps = FALSE} and \code{countsFromAbundance = "no"}.}
\item{colData, design, \dots}{Passed to \code{DESeq2::DESeqDataSetFromTximport()}.}
\item{type}{How the resamples were drawn. The calculation is the same.}
\item{object}{A dataset or fit returned by \code{\link{DESeq}}, with one row
  per transcript.}
\item{geneid}{Gene of each transcript: a vector, or the name of a column of
  \code{mcols(object)}. Transcripts with a missing gene are not tested.}
\item{name}{Coefficient to test, one of \code{resultsNames(object)}. Defaults
  to the last.}
\item{contrast}{Numeric contrast to test in place of \code{name}.}
\item{exactLimit}{Largest number of transcripts of a gene for exact transcript
  tests. Beyond it a close approximation saves time.}
\item{nproc}{Number of worker threads. Results do not depend on it.}
\item{infReps}{List with one matrix per sample, transcripts by resamples.}
\item{counts}{Estimated counts for \code{dividedCountsRust}, integer counts for
  \code{lengthFactorsRust}.}
\item{overdispersion}{Result of \code{rtaOverdispersionRust}, or its
  \code{overdispersion}.}
\item{lengths}{Effective lengths, with the dimensions of \code{counts}.}
\item{method}{Size-factor method, as in \code{\link{estimateSizeFactorsRust}}.}
}
\details{
The overdispersion is that of Baldoni et al. (2024), which edgeR's
\code{catchSalmon()} reports. Divided counts are rounded to integers.
\code{\link{DESeq}} turns the lengths into normalization factors as DESeq2 does.

\code{differentialUsageRust} compares a model in which all transcripts of a gene
share the tested effect with one in which each has its own, at the dispersions
of the fit. The likelihood-ratio statistic has a chi-square distribution with
one degree of freedom less than there are transcripts. edgeR's
\code{diffSplice()} uses the same models with quasi-F tests, so its p-values
differ. A transcript test compares one transcript with the others. If two
transcripts of a gene switch, the rest can differ from these others too, so
start from the gene tests.

If \code{\link{DESeq}} replaced outlier counts, the usage test first refits the
original counts.
}
\value{
\code{DESeqDataSetFromTranscriptsRust}: a \code{DESeqDataSet} of divided counts
with the overdispersion in \code{mcols()}.

\code{differentialUsageRust}: a list of two tables. \code{transcripts} has the
log2 fold change relative to the gene's other transcripts, the statistic,
p-value, adjusted p-value, the method (\code{exact}, \code{approximate} or
\code{pair}) and the status. \code{genes} has the number of transcripts, the
statistic and its degrees of freedom, p-values, and the Simes and Bonferroni
combinations of the transcript tests. Rows that were not tested have missing
values and a status that says why.

\code{rtaOverdispersionRust}: a list with the moderated \code{overdispersion},
the \code{raw} estimates, their \code{df} and the \code{prior}.

\code{dividedCountsRust} and \code{lengthFactorsRust}: matrices like
\code{counts}.
}
\references{
Baldoni PL, Chen Y, Hediyeh-zadeh S, et al. (2024). Dividing out quantification
uncertainty allows efficient assessment of differential transcript expression
with edgeR. \emph{Nucleic Acids Research} 52(3), e13.

Baldoni PL, Chen L, Li M, Chen Y, Smyth GK (2025). Dividing out quantification
uncertainty enables assessment of differential transcript usage with limma and
edgeR. \emph{Nucleic Acids Research} 53(22), gkaf1305.
}
\examples{
\dontrun{
txi <- tximport::tximport(files, type = "salmon", txOut = TRUE,
                          dropInfReps = FALSE)
dds <- DESeqDataSetFromTranscriptsRust(txi, samples, ~ condition)
mcols(dds)$gene <- tx2gene$gene[match(rownames(dds), tx2gene$transcript)]
dds <- DESeq(dds)
results(dds)
usage <- differentialUsageRust(dds, "gene")
}
}
