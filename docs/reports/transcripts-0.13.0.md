# Transcript-level analysis in 0.13.0, checked against edgeR

edgeR 5.0.1 with limma 4.0.1 and DESeq2 1.54.2 under R 4.6.2 on Linux
x86_64. [Package hashes](../../config/r-reference/transcript-reference-2026-12-27.tsv)
· [Overdispersion and lengths](../provenance/specs/transcript_quantification.md)
· [Usage tests](../provenance/specs/transcript_usage.md)

## Overdispersion

A simulated transcriptome of 292 transcripts in 124 genes was quantified in six
samples with kallisto 0.52.0, kallistors 0.9.0, Salmon 2.14.0 (bootstrap and Gibbs
samples) and RSEM 1.3.1. rsdeseq2 read the files itself.

| Quantity | Largest relative difference from edgeR |
| --- | ---: |
| Transcript overdispersion, all five outputs | 1.8e-15 |
| Gene overdispersion, all but RSEM | 2.7e-15 |
| Average effective length and its range | 1.1e-15 |

## Differential expression

DESeq2 ran on the same rounded divided counts with the same lengths. Normalization
factors agree to 1e-13 relative; Wald and likelihood-ratio statistics and p-values
to 1e-5.

## Usage statistics

edgeR's quasi-F statistics, multiplied by the quasi-dispersions they were divided by,
are likelihood-ratio statistics. The comparison uses 48,360 simulated transcripts in 9,000 genes, 12 samples
and a design with batch and age, at equal dispersions.

| Statistic | Rows | Largest difference |
| --- | ---: | ---: |
| Genes | 9,000 | 3.0e-3 (median 2.4e-8) |
| Transcripts of pairs | 3,074 | 1.4e-4 |
| Transcripts, exact | 38,287 | 7.0e-3 |
| Transcripts, approximate | 6,997 | 3.1e-4 |

Differences are relative for statistics above 1. Two transcripts differ by more than 1e-3. For five
genes with the largest differences in statistics or fold changes, a 50-digit calculation agrees with
rsdeseq2 to 6e-11 in the statistics, so the difference comes from where edgeR stops its iterations.
Usage log2 fold changes differ by 7e-6 in the median, and 99% of them by less than 2e-4. The rank
correlation of the gene p-values, chi-square against quasi-F, is 0.998.
[All values](../provenance/observations/transcripts_edger_5.0.1/usage_statistics.tsv)

## False positives and power

Ten simulated datasets per setting, with 6,000 genes and about 21,000 transcripts before
filtering. The variance of a count is `s mean + dispersion mean^2`, with `s` the
known overdispersion. rsdeseq2 got rounded divided counts, edgeR unrounded ones, and
edgeR ran `glmQLFit`, `glmQLFTest` and `diffSplice` with their defaults. Both used the transcripts that
`filterByExpr` kept.

Fraction of p-values below 0.05 without any change (ideal 0.05):

| Samples per group | Expression, rsdeseq2 | edgeR | Transcript usage, rsdeseq2 | edgeR | Gene usage, rsdeseq2 | edgeR |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 0.039 | 0.051 | 0.036 | 0.051 | 0.034 | 0.053 |
| 5 | 0.048 | 0.051 | 0.047 | 0.053 | 0.048 | 0.055 |
| 10 | 0.052 | 0.052 | 0.052 | 0.054 | 0.052 | 0.055 |

False discovery rate and power at an adjusted p-value of 0.05, with expression changes
in 15% of the genes and usage switches in 15% of those with several transcripts:

| Samples per group | Test | FDR, rsdeseq2 | edgeR | Power, rsdeseq2 | edgeR |
| ---: | --- | ---: | ---: | ---: | ---: |
| 3 | Expression | 0.034 | 0.039 | 0.546 | 0.573 |
| | Transcript usage | 0.032 | 0.057 | 0.622 | 0.634 |
| | Gene usage | 0.033 | 0.047 | 0.625 | 0.638 |
| 5 | Expression | 0.042 | 0.038 | 0.736 | 0.740 |
| | Transcript usage | 0.041 | 0.048 | 0.710 | 0.709 |
| | Gene usage | 0.042 | 0.048 | 0.713 | 0.711 |
| 10 | Expression | 0.044 | 0.039 | 0.869 | 0.870 |
| | Transcript usage | 0.049 | 0.051 | 0.777 | 0.775 |
| | Gene usage | 0.047 | 0.049 | 0.775 | 0.773 |

- Chi-square tests hold their level. With three samples per group they are
  conservative and find about 1 to 3 percentage points fewer changes than edgeR.
- Rounding divided counts has no visible cost here, so no real-valued count path was added.
- If two transcripts of a gene switch, the others keep their own share but
  can differ from the consensus of the rest. Such calls are not counted
  above. With ten samples per group there were 36 per dataset in rsdeseq2 and 13 in
  edgeR, beside about 900 calls. Start from the gene tests.

The simulation draws counts from the assumed model. It does not cover outliers, and the
usage test has no Cook's masking.
[Results per dataset](../data/transcript_simulation_0.13.0_edger_5.0.1.tsv)

## Time and memory

86,790 transcripts in 20,000 genes on a 2.3 GHz Xeon, one worker, medians of
five runs. Reading covers six Salmon outputs with 100 Gibbs samples each, in a
fresh process. The usage tests start from fitted models in one R session.

| Step | Samples | rsdeseq2 | edgeR | Ratio |
| --- | ---: | ---: | ---: | ---: |
| Read, estimate and divide | 6 | 1.42 s, 88 MiB | 3.72 s, 357 MiB | 2.6×, 4.1× less memory |
| Usage tests | 6 | 0.39 s | 0.61 s | 1.6× |
| | 24 | 1.04 s | 1.46 s | 1.4× |
| | 100 | 3.76 s | 5.01 s | 1.3× |

This was a virtual machine, so take the ratios as approximate.
[Timings](../data/transcript_timings_0.13.0_edger_5.0.1.tsv)

## Reproduce

```sh
Rscript scripts/provenance/probe_edger_transcripts.R QUANT_DIRECTORY OUTPUT
Rscript scripts/validation/simulate_transcript_tests.R RSDESEQ2 OUTPUT.tsv 10 6000
Rscript scripts/benchmarks/benchmark_transcripts_edger.R RSDESEQ2 SCRATCH 20000 5
```

`scripts/references/simulate_transcriptome.py` and `quantify_transcriptome.sh` make `QUANT_DIRECTORY`.
