//! Usage tests of one gene.
use super::reparam::TestedEffect;
use super::shared_fit::{
    Coefficients, FirstStep, FitScratch, GainScratch, GeneData, Problem, fit_shared_effect,
};
use super::{UsageInput, UsageMethod, UsageOptions, UsageStatus};
use crate::errors::DeseqError;
use crate::normalization::Offsets;

/// Statistics of one gene and its tested transcripts.
#[derive(Default)]
pub(super) struct GeneOutput {
    pub(super) status: UsageStatus,
    pub(super) stat: f64,
    pub(super) transcripts: Vec<TranscriptOutput>,
}

pub(super) struct TranscriptOutput {
    pub(super) row: usize,
    pub(super) log2_fold_change: f64,
    pub(super) stat: f64,
    pub(super) method: UsageMethod,
}

/// Working memory of one worker.
#[derive(Default)]
pub(super) struct GeneScratch {
    fit: FitScratch,
    first: FirstStep,
    data: GeneData,
    rows: Vec<usize>,
    active: Vec<usize>,
    own_effects: Vec<f64>,
    own_gains: Vec<f64>,
    /// Coefficients of the separate fits, and those that their gains start from.
    own: Coefficients,
    own_at_means: Coefficients,
    own_shared_at_means: Vec<f64>,
    others: Coefficients,
    gain: GainScratch,
}

pub(super) fn test_gene(
    input: UsageInput<'_>,
    effect: &TestedEffect,
    members: &[usize],
    options: &UsageOptions,
    scratch: &mut GeneScratch,
) -> Result<GeneOutput, DeseqError> {
    let glm = input.glm;
    let q = effect.others;
    let GeneScratch {
        fit: fit_scratch,
        first,
        data,
        rows,
        active,
        own_effects,
        own_gains,
        own,
        own_at_means,
        own_shared_at_means,
        others,
        gain: gain_scratch,
    } = scratch;
    rows.clear();
    data.clear(effect.samples);
    for &row in members {
        let dispersion = glm.dispersions[row];
        let counts = glm.counts.row(row)?;
        if dispersion.is_finite() && dispersion > 0.0 && counts.iter().any(|&count| count > 0) {
            rows.push(row);
            let factors = match glm.offsets {
                Offsets::PerSample(factors) => factors,
                Offsets::PerCell(factors) => factors.row(row)?,
            };
            let weights = glm.weights.map(|weights| weights.row(row)).transpose()?;
            data.push(effect, counts, factors, weights, dispersion);
        }
    }
    let n = rows.len();
    if n < 2 {
        return Ok(GeneOutput {
            status: UsageStatus::SingleTranscript,
            ..GeneOutput::default()
        });
    }
    let not_converged = || GeneOutput {
        status: UsageStatus::NotConverged,
        ..GeneOutput::default()
    };
    let problem = Problem {
        effect,
        data,
        max_iterations: options.max_iterations,
    };

    // Alternative: each transcript has its own effect. The common start of the
    // null model is their average weighted by information, where uninformative
    // infinite effects do not count.
    own_effects.clear();
    own_gains.clear();
    own_shared_at_means.clear();
    own.nuisance.resize(n * q, 0.0);
    let (mut weighted, mut total) = (0.0, 0.0);
    for (index, &row) in rows.iter().enumerate() {
        let columns = index * q..(index + 1) * q;
        own.shared = effect.start(input.beta.row(row)?, &mut own.nuisance[columns.clone()]);
        let mut optimum = fit_shared_effect(problem, &[index], own, None, fit_scratch);
        if optimum.is_none() {
            // The stored coefficients may be unusable; start from no effect.
            own.shared = 0.0;
            own.nuisance[columns].fill(0.0);
            optimum = fit_shared_effect(problem, &[index], own, None, fit_scratch);
        }
        let Some(optimum) = optimum else {
            return Ok(not_converged());
        };
        own_effects.push(own.shared);
        own_gains.push(optimum.gain);
        own_shared_at_means.push(fit_scratch.at_means.shared);
        weighted += own.shared * optimum.information;
        total += optimum.information;
    }
    own_at_means
        .nuisance
        .clone_from(&fit_scratch.at_means.nuisance);

    // Null: all transcripts share the effect.
    let null = own;
    null.shared = weighted / total;
    active.clear();
    active.extend(0..n);
    if fit_shared_effect(problem, active, null, None, fit_scratch).is_none()
        || first.prepare(problem, null, fit_scratch).is_none()
    {
        return Ok(not_converged());
    }
    for (index, gain) in own_gains.iter_mut().enumerate() {
        own_at_means.shared = own_shared_at_means[index];
        *gain += first.gain(problem, index, own_at_means, gain_scratch);
    }
    let statistic = |gain: f64| (2.0 * gain).max(0.0);
    let gene_stat = statistic(own_gains.iter().sum());

    let mut output = Vec::with_capacity(n);
    let mut push = |index: usize, difference: f64, stat: f64, method| {
        output.push(TranscriptOutput {
            row: rows[index],
            log2_fold_change: difference / std::f64::consts::LN_2,
            stat,
            method,
        });
    };
    if n == 2 {
        let difference = own_effects[0] - own_effects[1];
        push(0, difference, gene_stat, UsageMethod::Pair);
        push(1, -difference, gene_stat, UsageMethod::Pair);
    } else if n > options.exact_limit {
        // At the shared effect a transcript's part of the null is already its
        // own constrained maximum.
        for index in 0..n {
            push(
                index,
                own_effects[index] - null.shared,
                statistic(own_gains[index]),
                UsageMethod::Approximate,
            );
        }
    } else {
        for index in 0..n {
            active.clear();
            active.extend((0..n).filter(|&other| other != index));
            others.shared = null.shared;
            others.nuisance.clone_from(&null.nuisance);
            let Some(optimum) =
                fit_shared_effect(problem, active, others, Some(first), fit_scratch)
            else {
                return Ok(not_converged());
            };
            let gains = active
                .iter()
                .map(|&other| first.gain(problem, other, &fit_scratch.at_means, gain_scratch))
                .sum::<f64>();
            push(
                index,
                own_effects[index] - others.shared,
                statistic(gains + optimum.gain + own_gains[index]),
                UsageMethod::Exact,
            );
        }
    }
    Ok(GeneOutput {
        status: UsageStatus::Tested,
        stat: gene_stat,
        transcripts: output,
    })
}
