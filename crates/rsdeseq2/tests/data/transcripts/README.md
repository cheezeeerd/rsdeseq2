# Transcript quantification fixture

Simulated reads of 292 transcripts in 124 genes, six samples in two groups. In
16 genes two or more transcripts exchange their shares; `truth.tsv` lists them. The
files were made with:

```sh
python3 scripts/references/simulate_transcriptome.py sim
KALLISTORS=kallistors scripts/references/quantify_transcriptome.sh sim quant 20
Rscript scripts/references/generate_transcript_reference.R crates/rsdeseq2/tests/data/transcripts
```

| Directory | Program | Samples | Resamples |
| --- | --- | ---: | --- |
| `kallisto` | kallisto 0.52.0 | 2 | 20 bootstraps |
| `kallistors` | kallistors 0.9.0 | 2 | 20 bootstraps |
| `salmon_bootstrap` | Salmon 2.14.0 | 2 | 20 bootstraps |
| `salmon_gibbs` | Salmon 2.14.0 | 6 | 20 Gibbs samples |
| `rsem` | RSEM 1.3.1 | 2 | mean and deviation of 200 Gibbs samples |

Files that no reader uses, such as logs, were left out. `reference/` holds the results of edgeR and DESeq2;
`reference/versions.txt` names their versions.
