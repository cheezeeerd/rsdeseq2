#!/usr/bin/env bash
# Quantify the simulated reads; tool versions are recorded in the fixture README.
set -euo pipefail
sim=$1 out=$2 resamples=${3:-20}
mkdir -p "$out"/{kallisto,kallistors,salmon_bootstrap,salmon_gibbs,rsem} index
kallisto index -i index/kallisto.idx "$sim/transcripts.fa" > /dev/null 2>&1
if [ -n "${KALLISTORS:-}" ]; then "$KALLISTORS" index -i index/kallistors.idx "$sim/transcripts.fa" > /dev/null 2>&1; fi
salmon index -t "$sim/transcripts.fa" -i index/salmon -k 25 > /dev/null 2>&1
rsem-prepare-reference --bowtie2 --transcript-to-gene-map <(tail -n +2 "$sim/tx2gene.tsv" | awk '{print $2"\t"$1}') "$sim/transcripts.fa" index/rsem > /dev/null 2>&1
for i in 1 2 3 4 5 6; do
  reads=("$sim/sample${i}_1.fastq.gz" "$sim/sample${i}_2.fastq.gz")
  kallisto quant -i index/kallisto.idx -o "$out/kallisto/sample$i" -b "$resamples" --seed 42 "${reads[@]}" 2> /dev/null
  if [ -n "${KALLISTORS:-}" ]; then "$KALLISTORS" quant -i index/kallistors.idx -o "$out/kallistors/sample$i" -b "$resamples" --seed 42 "${reads[@]}" 2> /dev/null; fi
  salmon quant -i index/salmon -l IU -1 "${reads[0]}" -2 "${reads[1]}" -p 1 --numBootstraps "$resamples" -o "$out/salmon_bootstrap/sample$i" 2> /dev/null
  salmon quant -i index/salmon -l IU -1 "${reads[0]}" -2 "${reads[1]}" -p 1 --numGibbsSamples "$resamples" -o "$out/salmon_gibbs/sample$i" 2> /dev/null
  rsem-calculate-expression --bowtie2 --paired-end --calc-pme --gibbs-number-of-samples 200 --seed 42 --no-bam-output "${reads[@]}" index/rsem "sample$i" > /dev/null 2>&1
  mv "sample$i.isoforms.results" "$out/rsem/"; rm -rf "sample$i.stat" "sample$i.genes.results"
done
