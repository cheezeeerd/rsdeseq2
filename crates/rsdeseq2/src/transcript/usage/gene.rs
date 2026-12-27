//! Usage tests of one gene.
use super::reparam::TestedEffect;
use super::shared_fit::{
    Coefficients, FirstStep, FitScratch, Optimum, Problem, Transcript, fit_shared_effect,
};
use super::{UsageInput, UsageMethod, UsageOptions, UsageStatus};
use crate::errors::DeseqError;
use crate::normalization::Offsets;
use crate::numeric::math::ProfileMath;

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
    log_offsets: Vec<f64>,
    rows: Vec<usize>,
    active: Vec<usize>,
    own_effects: Vec<f64>,
    own_nuisance: Vec<f64>,
    own_losses: Vec<f64>,
    information: Vec<f64>,
    nuisance: Vec<f64>,
    others_nuisance: Vec<f64>,
}

/// Logarithms of size factors, which all transcripts share. `None` with
/// factors for each cell.
pub(super) fn log_size_factors(offsets: Offsets<'_>) -> Option<Vec<f64>> {
    match offsets {
        Offsets::PerSample(factors) => Some(factors.iter().map(|factor| factor.ln_p()).collect()),
        Offsets::PerCell(_) => None,
    }
}

pub(super) fn test_gene(
    input: UsageInput<'_>,
    effect: &TestedEffect,
    log_size_factors: Option<&[f64]>,
    members: &[usize],
    options: &UsageOptions,
    scratch: &mut GeneScratch,
) -> Result<GeneOutput, DeseqError> {
    let glm = input.glm;
    let samples = effect.samples;
    let q = effect.others;
    let GeneScratch {
        fit: fit_scratch,
        first,
        log_offsets,
        rows,
        active,
        own_effects,
        own_nuisance,
        own_losses,
        information,
        nuisance,
        others_nuisance,
    } = scratch;
    rows.clear();
    for &row in members {
        let dispersion = glm.dispersions[row];
        if dispersion.is_finite()
            && dispersion > 0.0
            && glm.counts.row(row)?.iter().any(|&count| count > 0)
        {
            rows.push(row);
        }
    }
    let n = rows.len();
    if n < 2 {
        return Ok(GeneOutput {
            status: UsageStatus::SingleTranscript,
            ..GeneOutput::default()
        });
    }
    log_offsets.clear();
    if let Offsets::PerCell(factors) = glm.offsets {
        for &row in rows.iter() {
            log_offsets.extend(factors.row(row)?.iter().map(|factor| factor.ln_p()));
        }
    }
    let transcripts = rows
        .iter()
        .enumerate()
        .map(|(index, &row)| {
            Ok(Transcript {
                counts: glm.counts.row(row)?,
                log_offsets: log_size_factors
                    .unwrap_or_else(|| &log_offsets[index * samples..(index + 1) * samples]),
                weights: glm.weights.map(|weights| weights.row(row)).transpose()?,
                dispersion: glm.dispersions[row],
            })
        })
        .collect::<Result<Vec<_>, DeseqError>>()?;
    let not_converged = || GeneOutput {
        status: UsageStatus::NotConverged,
        ..GeneOutput::default()
    };

    let problem = Problem {
        effect,
        transcripts: &transcripts,
        max_iterations: options.max_iterations,
    };

    // Alternative: each transcript has its own effect.
    own_effects.clear();
    information.clear();
    own_nuisance.resize(n * q, 0.0);
    own_losses.clear();
    for (index, &row) in rows.iter().enumerate() {
        let columns = index * q..(index + 1) * q;
        let start = effect.start(input.beta.row(row)?, &mut own_nuisance[columns.clone()]);
        let mut fit = Coefficients {
            shared: start,
            nuisance: &mut own_nuisance[..n * q],
        };
        let mut solve = |fit: &mut Coefficients<'_>| {
            fit_shared_effect(problem, &[index], fit, None, true, fit_scratch)
        };
        let mut value = solve(&mut fit);
        if value.is_none() {
            // The stored coefficients may be unusable; start from no effect.
            fit.shared = 0.0;
            fit.nuisance[columns].fill(0.0);
            value = solve(&mut fit);
        }
        let Some(Optimum {
            information: own_information,
            loss: Some(loss),
        }) = value
        else {
            return Ok(not_converged());
        };
        own_effects.push(fit.shared);
        information.push(own_information);
        own_losses.push(loss);
    }

    // Null: all transcripts share the effect. Start at the average weighted
    // by information, where uninformative infinite effects do not count.
    let (sum, total) = own_effects
        .iter()
        .zip(information.iter())
        .fold((0.0, 0.0), |(sum, total), (effect, weight)| {
            (sum + effect * weight, total + weight)
        });
    nuisance.clear();
    nuisance.extend_from_slice(&own_nuisance[..n * q]);
    active.clear();
    active.extend(0..n);
    let mut fit = Coefficients {
        shared: sum / total,
        nuisance,
    };
    if fit_shared_effect(problem, active, &mut fit, None, false, fit_scratch).is_none() {
        return Ok(not_converged());
    }
    let shared = fit.shared;
    if first
        .prepare(effect, &transcripts, &fit, fit_scratch)
        .is_none()
    {
        return Ok(not_converged());
    }
    let null_loss = first.losses.iter().sum::<f64>();
    let own_loss = own_losses.iter().sum::<f64>();
    let statistic = |null: f64, alternative: f64| (2.0 * (null - alternative)).max(0.0);
    let gene_stat = statistic(null_loss, own_loss);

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
                own_effects[index] - shared,
                statistic(first.losses[index], own_losses[index]),
                UsageMethod::Approximate,
            );
        }
    } else {
        for index in 0..n {
            active.clear();
            active.extend((0..n).filter(|&other| other != index));
            others_nuisance.clear();
            others_nuisance.extend_from_slice(fit.nuisance);
            let mut others = Coefficients {
                shared,
                nuisance: others_nuisance,
            };
            let optimum =
                fit_shared_effect(problem, active, &mut others, Some(first), true, fit_scratch);
            let Some(Optimum {
                loss: Some(others_loss),
                ..
            }) = optimum
            else {
                return Ok(not_converged());
            };
            let consensus = others.shared;
            let alternative = others_loss + own_losses[index];
            push(
                index,
                own_effects[index] - consensus,
                statistic(null_loss, alternative),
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
