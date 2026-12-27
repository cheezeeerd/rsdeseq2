#!/usr/bin/env python3
"""Simulate a small transcriptome and paired reads with known usage switches.

Writes transcripts.fa, tx2gene.tsv, truth.tsv and gzipped paired FASTQ files for
two groups of three samples. Every draw comes from one seeded generator.
"""
import argparse
import gzip
import math
import random
from pathlib import Path

ISOFORMS = [2] * 34 + [3] * 24 + [4] * 12 + [5] * 6 + [8] * 2 + [13]
SINGLES = 45
SWITCHED = 16
CHANGED = 20
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def gamma_poisson(rng, mean, dispersion):
    rate = rng.gammavariate(1 / dispersion, mean * dispersion)
    # Knuth's method in blocks keeps exp() away from underflow.
    count, remaining = 0, rate
    while remaining > 0:
        step = min(remaining, 50.0)
        limit, product = math.exp(-step), rng.random()
        while product > limit:
            count += 1
            product *= rng.random()
        remaining -= step
    return count


def transcripts(rng):
    rows = []
    for gene, isoforms in enumerate(ISOFORMS + [1] * SINGLES):
        exons = ["".join(rng.choices("ACGT", k=rng.randint(90, 420))) for _ in range(9)]
        seen = set()
        while len(seen) < isoforms:
            kept = tuple(i for i in range(9) if rng.random() < 0.62)
            if len(kept) >= 2:
                seen.add(kept)
        for number, kept in enumerate(sorted(seen)):
            name = f"tx{gene + 1:03d}.{number + 1}"
            rows.append((name, f"gene{gene + 1:03d}", "".join(exons[i] for i in kept)))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--seed", type=int, default=20261227)
    parser.add_argument("--pairs", type=int, default=60000)
    args = parser.parse_args()
    rng = random.Random(args.seed)
    args.output.mkdir(parents=True, exist_ok=True)
    rows = transcripts(rng)
    by_gene = {}
    for index, (_, gene, _) in enumerate(rows):
        by_gene.setdefault(gene, []).append(index)
    genes = list(by_gene)
    multi = [g for g in genes if len(by_gene[g]) > 1]
    switched = set(rng.sample(multi, SWITCHED))
    changed = {g: rng.choice([-1.5, 1.5]) for g in rng.sample(genes, CHANGED)}
    share = [[0.0] * len(rows) for _ in range(2)]
    level = {g: math.exp(rng.gauss(0, 1.1)) for g in genes}
    for gene, members in by_gene.items():
        weights = [rng.gammavariate(1.0, 1.0) + 0.05 for _ in members]
        weights.sort(reverse=True)
        other = weights[::-1] if gene in switched else weights
        for group, values in enumerate((weights, other)):
            scale = level[gene] * (2 ** changed.get(gene, 0.0) if group else 1.0)
            for member, value in zip(members, values):
                share[group][member] = scale * value / sum(values) * len(rows[member][2])
    with open(args.output / "transcripts.fa", "w") as out:
        for name, _, sequence in rows:
            out.write(f">{name}\n{sequence}\n")
    with open(args.output / "tx2gene.tsv", "w") as out:
        out.write("transcript\tgene\n")
        out.writelines(f"{name}\t{gene}\n" for name, gene, _ in rows)
    with open(args.output / "truth.tsv", "w") as out:
        out.write("gene\tusage_switched\tlog2_fold_change\n")
        out.writelines(f"{g}\t{int(g in switched)}\t{changed.get(g, 0.0)}\n" for g in genes)
    for sample in range(6):
        group = sample // 3
        depth = args.pairs * [0.8, 1.0, 1.3, 1.1, 0.75, 1.2][sample]
        fragment = [180, 190, 230, 185, 205, 240][sample]
        total = sum(share[group])
        paths = [args.output / f"sample{sample + 1}_{mate}.fastq.gz" for mate in (1, 2)]
        with gzip.open(paths[0], "wt", 3) as first, gzip.open(paths[1], "wt", 3) as second:
            serial = 0
            for index, (_, _, sequence) in enumerate(rows):
                pairs = gamma_poisson(rng, depth * share[group][index] / total + 1e-9, 0.03)
                for _ in range(pairs):
                    size = min(len(sequence), max(80, round(rng.gauss(fragment, 25))))
                    start = rng.randint(0, len(sequence) - size)
                    piece = sequence[start:start + size]
                    mates = piece[:75], piece[-75:].translate(COMPLEMENT)[::-1]
                    if rng.random() < 0.5:
                        mates = mates[::-1]
                    serial += 1
                    for out, mate in zip((first, second), mates):
                        out.write(f"@r{serial}\n{mate}\n+\n{'I' * len(mate)}\n")


if __name__ == "__main__":
    main()
