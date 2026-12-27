#!/usr/bin/env python3
"""Arbitrary-precision usage tests: transcripts with a shared effect.

Builds the full design of all transcripts of a gene and maximizes the penalized
negative-binomial likelihood by Newton steps with dense linear algebra. The
equations are in docs/provenance/specs/transcript_usage.md. Nothing here uses
the block structure that the Rust fit depends on.

Without arguments, writes the cases of the Rust test to standard output.
"""

import json
import random

from mpmath import mp

mp.dps = 50
RIDGE = mp.mpf("1e-6") / mp.log(2) ** 2


def fit(gene, members, shared):
    """Half deviances of `members` and the effects at the optimum.

    With `shared`, one coefficient carries the tested effect of all members.
    """
    design = [[mp.mpf(value) for value in row] for row in gene["design"]]
    width, samples = len(design[0]), len(design)
    tested = gene["coefficient"]
    others = [column for column in range(width) if column != tested]
    effects = 1 if shared else len(members)
    size = effects + len(others) * len(members)
    rows, data = [], []
    for position, member in enumerate(members):
        for sample in range(samples):
            row = [mp.mpf(0)] * size
            row[0 if shared else position] = design[sample][tested]
            for index, column in enumerate(others):
                row[effects + position * len(others) + index] = design[sample][column]
            rows.append(row)
            data.append((
                mp.mpf(gene["counts"][member][sample]),
                mp.log(mp.mpf(gene["offsets"][member][sample])),
                mp.mpf(gene["dispersions"][member]),
                mp.mpf(gene["weights"][member][sample]) if gene.get("weights") else mp.mpf(1),
            ))
    # Each transcript carries the ridge of its effect, shared or not.
    ridge = [RIDGE * (len(members) if shared else 1)] * effects + [RIDGE] * (size - effects)
    active = [[(i, v) for i, v in enumerate(row) if v] for row in rows]

    def objective(beta):
        total = mp.fsum(r * b * b for r, b in zip(ridge, beta)) / 2
        for row, (count, offset, dispersion, weight) in zip(active, data):
            eta = offset + mp.fsum(v * beta[i] for i, v in row)
            total += weight * ((count + 1 / dispersion) * mp.log1p(dispersion * mp.exp(eta)) - count * eta)
        return total

    beta = [mp.mpf(0)] * size
    for position in range(len(members)):
        block = data[position * samples:(position + 1) * samples]
        beta[effects + position * len(others)] = mp.log(
            mp.fsum(y / mp.exp(o) for y, o, _, _ in block) / samples + mp.mpf("0.1"))
    current = objective(beta)
    for _ in range(400):
        gradient = [-r * b for r, b in zip(ridge, beta)]
        hessian = mp.diag(ridge)
        for row, (count, offset, dispersion, weight) in zip(active, data):
            mean = mp.exp(offset + mp.fsum(v * beta[i] for i, v in row))
            scale = 1 + dispersion * mean
            for i, v in row:
                gradient[i] += weight * v * (count - mean) / scale
                for j, w in row:
                    hessian[i, j] += weight * v * w * mean * (1 + dispersion * count) / scale ** 2
        step = mp.lu_solve(hessian, mp.matrix(gradient))
        factor = mp.mpf(1)
        while True:
            trial = [b + factor * s for b, s in zip(beta, step)]
            value = objective(trial)
            if value <= current or factor * max(map(abs, step)) < mp.mpf("1e-18"):
                break
            factor /= 2
        moved = max(abs(a - b) for a, b in zip(trial, beta))
        beta, current = trial, value
        # Newton steps square the error: the next one would be near 1e-40.
        if moved < mp.mpf("1e-20"):
            break
    else:
        raise ArithmeticError("no convergence")
    losses = []
    for position in range(len(members)):
        loss = mp.mpf(0)
        for row, (count, offset, dispersion, weight) in list(zip(active, data))[position * samples:(position + 1) * samples]:
            mean = mp.exp(offset + mp.fsum(v * beta[i] for i, v in row))
            loss += weight * (count + 1 / dispersion) * mp.log((1 + dispersion * mean) / (1 + dispersion * count))
            if count:
                loss += weight * count * mp.log(count / mean)
        losses.append(loss)
    return losses, beta[:effects]


def usage(gene):
    members = list(range(len(gene["counts"])))
    own, effects = fit(gene, members, shared=False)
    null, (shared,) = fit(gene, members, shared=True)
    result = {"stat": 2 * (mp.fsum(null) - mp.fsum(own)), "exact": [], "approximate": []}
    for member in members:
        rest = [other for other in members if other != member]
        losses, (consensus,) = fit(gene, rest, shared=True)
        result["exact"].append((
            2 * (mp.fsum(null) - mp.fsum(losses) - own[member]), (effects[member] - consensus) / mp.log(2)))
        result["approximate"].append((
            2 * (null[member] - own[member]), (effects[member] - shared) / mp.log(2)))
    return result


def simulate(rng, transcripts, design, weighted, empty):
    samples = len(design)
    dispersions = [round(10 ** rng.uniform(-2.5, 0), 6) for _ in range(transcripts)]
    counts, offsets = [], []
    for transcript in range(transcripts):
        level, change = 10 ** rng.uniform(0.5, 4), rng.gauss(0, 0.8)
        offset = [round(rng.uniform(0.6, 1.6), 6) for _ in range(samples)]
        row = []
        for sample in range(samples):
            mean = offset[sample] * level * 2 ** (change * design[sample][1])
            rate = rng.gammavariate(1 / dispersions[transcript], mean * dispersions[transcript])
            row.append(max(0, round(rng.gauss(rate, rate ** 0.5))))
        if empty and transcript == 0:
            row = [0 if values[1] else count for count, values in zip(row, design)]
        counts.append(row if any(row) else [1] + row[1:])
        offsets.append(offset)
    gene = {"design": design, "coefficient": 1, "counts": counts, "offsets": offsets, "dispersions": dispersions}
    if weighted:
        gene["weights"] = [[round(rng.uniform(0.2, 1), 3) for _ in range(samples)] for _ in range(transcripts)]
    return gene


def main():
    rng = random.Random(7)
    groups = [[1, int(sample >= 3)] for sample in range(6)]
    covariate = [[1, int(sample >= 4), [0.2, -1.1, 0.7, 1.4][sample % 4]] for sample in range(8)]
    plans = [(2, groups, False, False), (3, groups, False, False), (5, groups, False, False),
             (3, groups, False, True), (4, covariate, False, False), (3, covariate, True, False),
             (2, groups, True, True), (6, groups, False, False)]
    cases = []
    for plan in plans:
        gene = simulate(rng, *plan)
        result = usage(gene)
        pairs = lambda rows: [[mp.nstr(value, 25) for value in row] for row in rows]
        gene["expected"] = {"stat": mp.nstr(result["stat"], 25), "exact": pairs(result["exact"]),
                            "approximate": pairs(result["approximate"])}
        cases.append(gene)
    print(json.dumps(cases, indent=1))


if __name__ == "__main__":
    main()
