//! Fit of several transcripts that share the tested effect.
//!
//! With fixed dispersions and a log link the negative-binomial log likelihood
//! is concave, so Newton steps with halving reach the only maximum. The
//! information matrix couples transcripts only through the shared effect. Its
//! Schur complement leaves one small system per transcript, and the time per
//! step grows linearly with their number.
use super::kernels::{exp_all, exp_m1_all, ln_scale_growth, sum};
use super::reparam::TestedEffect;
use crate::numeric::math::ProfileMath;

/// Ridge on each log2 coefficient, the one that DESeq2's fits use. It keeps
/// coefficients finite when all counts of a group are zero.
const RIDGE: f64 = 1e-6 / (std::f64::consts::LN_2 * std::f64::consts::LN_2);

/// Newton decrement (twice the expected gain in log likelihood) below which
/// one more full step ends the fit. The error then left is of its square.
const LAST_STEP: f64 = 1e-10;

/// Largest change of a linear predictor for which a full Newton step needs no
/// check that it goes downhill.
///
/// The third derivative of a sample's loss in its predictor is `1 - 2p` times
/// the second, with `p = dispersion mean / (1 + dispersion mean)`, so it is
/// never the larger one. If no predictor changes by more than `r`, the
/// curvature grows by at most `exp(r)`, and a full step with decrement `d`
/// changes the objective by at most `d ((exp(r) - r - 1) / r^2 - 1)`, which is
/// negative up to `r = 1.79`.
const DOWNHILL_CHANGE: f64 = 1.0;

/// Data of the transcripts of one gene, with the samples in the order of
/// [`TestedEffect::order`]. One row per transcript.
#[derive(Default)]
pub(super) struct GeneData {
    samples: usize,
    counts: Vec<f64>,
    factors: Vec<f64>,
    weights: Vec<f64>,
    dispersions: Vec<f64>,
}

/// One transcript's data.
#[derive(Clone, Copy)]
struct Transcript<'a> {
    counts: &'a [f64],
    factors: &'a [f64],
    weights: Option<&'a [f64]>,
    dispersion: f64,
}

impl GeneData {
    pub(super) fn clear(&mut self, samples: usize) {
        self.samples = samples;
        for values in [
            &mut self.counts,
            &mut self.factors,
            &mut self.weights,
            &mut self.dispersions,
        ] {
            values.clear();
        }
    }

    pub(super) fn push(
        &mut self,
        effect: &TestedEffect,
        counts: &[u32],
        factors: &[f64],
        weights: Option<&[f64]>,
        dispersion: f64,
    ) {
        let order = effect.order.iter();
        self.counts
            .extend(order.clone().map(|&sample| f64::from(counts[sample])));
        self.factors
            .extend(order.clone().map(|&sample| factors[sample]));
        if let Some(weights) = weights {
            self.weights.extend(order.map(|&sample| weights[sample]));
        }
        self.dispersions.push(dispersion);
    }

    pub(super) fn len(&self) -> usize {
        self.dispersions.len()
    }

    fn transcript(&self, index: usize) -> Transcript<'_> {
        let cells = index * self.samples..(index + 1) * self.samples;
        Transcript {
            counts: &self.counts[cells.clone()],
            factors: &self.factors[cells.clone()],
            weights: (!self.weights.is_empty()).then(|| &self.weights[cells]),
            dispersion: self.dispersions[index],
        }
    }
}

/// A transcript's contribution to the Newton step of the shared effect, after
/// its own coefficients are eliminated.
#[derive(Clone, Copy, Default)]
struct Reduced {
    information: f64,
    gradient: f64,
    decrement: f64,
}

/// Coefficients in natural logarithms; `nuisance` has one row per transcript of
/// the gene, whether active or not.
#[derive(Clone, Default)]
pub(super) struct Coefficients {
    pub(super) shared: f64,
    pub(super) nuisance: Vec<f64>,
}

/// Working memory, reused from fit to fit.
#[derive(Default)]
pub(super) struct FitScratch {
    /// Means of the transcripts at the coefficients `at_means`.
    means: Vec<f64>,
    pub(super) at_means: Coefficients,
    trial_nuisance: Vec<f64>,
    // Per transcript: solutions of its block for the border and the score.
    border: Vec<f64>,
    score: Vec<f64>,
    block: Vec<f64>,
    // Per sample of the transcript in hand.
    residuals: Vec<f64>,
    curvatures: Vec<f64>,
    // Per distinct design row of the transcript in hand.
    row_values: Vec<f64>,
    row_curvatures: Vec<f64>,
}

/// What stays the same in all fits of a gene.
#[derive(Clone, Copy)]
pub(super) struct Problem<'a> {
    pub(super) effect: &'a TestedEffect,
    pub(super) data: &'a GeneData,
    pub(super) max_iterations: usize,
}

/// A converged fit. Its likelihood is that at [`FitScratch::at_means`] plus
/// `gain`.
#[derive(Clone, Copy)]
pub(super) struct Optimum {
    /// Information about the shared effect.
    pub(super) information: f64,
    /// Log likelihood gained after the last calculation of the means.
    pub(super) gain: f64,
}

/// State at the null solution: the means, and the first Newton step of the
/// fits that start there.
///
/// Leaving a transcript out does not change the blocks of the others, so all
/// leave-one-out fits of a gene share these.
#[derive(Default)]
pub(super) struct FirstStep {
    reduced: Vec<Reduced>,
    border: Vec<f64>,
    score: Vec<f64>,
    means: Vec<f64>,
    pub(super) fit: Coefficients,
}

impl FirstStep {
    pub(super) fn prepare(
        &mut self,
        problem: Problem<'_>,
        fit: &Coefficients,
        scratch: &mut FitScratch,
    ) -> Option<()> {
        scratch.resize(problem);
        self.reduced.clear();
        for index in 0..problem.data.len() {
            fill_means(problem, index, fit.shared, &fit.nuisance, scratch);
            self.reduced.push(reduce(problem, index, fit, scratch)?);
        }
        self.border.clone_from(&scratch.border);
        self.score.clone_from(&scratch.score);
        self.means.clone_from(&scratch.means);
        self.fit.shared = fit.shared;
        self.fit.nuisance.clone_from(&fit.nuisance);
        Some(())
    }

    /// Log likelihood of a transcript at the coefficients `at` minus that at
    /// the null solution.
    ///
    /// Calculated from the differences of the coefficients, so that it stays
    /// precise for large counts.
    pub(super) fn gain(
        &self,
        problem: Problem<'_>,
        index: usize,
        at: &Coefficients,
        scratch: &mut GainScratch,
    ) -> f64 {
        let Problem { effect, data, .. } = problem;
        let (q, samples) = (effect.others, effect.samples);
        let transcript = data.transcript(index);
        let GainScratch {
            nuisance,
            changes,
            growths,
            cells,
            terms,
        } = scratch;
        let own = index * q..(index + 1) * q;
        nuisance.clear();
        nuisance.extend(
            at.nuisance[own.clone()]
                .iter()
                .zip(&self.fit.nuisance[own])
                .map(|(new, old)| new - old),
        );
        changes.resize(effect.members.len(), 0.0);
        effect.predictors(at.shared - self.fit.shared, nuisance, changes);
        growths.clone_from(changes);
        exp_m1_all(growths);
        let growths = if changes.len() == samples {
            &*growths
        } else {
            cells.resize(samples, 0.0);
            for (growth, members) in growths.iter().zip(&effect.members) {
                cells[members.clone()].fill(*growth);
            }
            &*cells
        };
        terms.resize(samples, 0.0);
        let means = &self.means[index * samples..(index + 1) * samples];
        ln_scale_growth(means, growths, transcript.dispersion, terms);
        let size = transcript.dispersion.recip();
        for (change, members) in changes.iter().zip(&effect.members) {
            let counts = &transcript.counts[members.clone()];
            for (term, count) in terms[members.clone()].iter_mut().zip(counts) {
                *term = count * change - (count + size) * *term;
            }
        }
        if let Some(weights) = transcript.weights {
            for (term, weight) in terms.iter_mut().zip(weights) {
                *term *= weight;
            }
        }
        sum(terms)
    }
}

/// Working memory of [`FirstStep::gain`].
#[derive(Default)]
pub(super) struct GainScratch {
    nuisance: Vec<f64>,
    /// Change of the linear predictor and growth of the mean, for each distinct
    /// design row.
    changes: Vec<f64>,
    growths: Vec<f64>,
    /// Growths and terms of the samples.
    cells: Vec<f64>,
    terms: Vec<f64>,
}

impl FitScratch {
    fn resize(&mut self, problem: Problem<'_>) {
        let Problem { effect, data, .. } = problem;
        let (q, transcripts) = (effect.others, data.len());
        self.means.resize(transcripts * effect.samples, 0.0);
        self.block.resize(q * q, 0.0);
        self.residuals.resize(effect.samples, 0.0);
        self.curvatures.resize(effect.samples, 0.0);
        self.row_values.resize(effect.members.len(), 0.0);
        self.row_curvatures.resize(effect.members.len(), 0.0);
        for values in [
            &mut self.at_means.nuisance,
            &mut self.trial_nuisance,
            &mut self.border,
            &mut self.score,
        ] {
            values.resize(transcripts * q, 0.0);
        }
    }
}

/// Maximize the likelihood of the `active` transcripts with a shared effect.
///
/// `first` holds the step at the starting values, if it is known. Returns `None`
/// without convergence. Afterwards the scratch has means close to the solution
/// and the coefficients they belong to.
pub(super) fn fit_shared_effect(
    problem: Problem<'_>,
    active: &[usize],
    fit: &mut Coefficients,
    first: Option<&FirstStep>,
    scratch: &mut FitScratch,
) -> Option<Optimum> {
    let Problem {
        effect,
        max_iterations,
        ..
    } = problem;
    let q = effect.others;
    scratch.resize(problem);
    for &index in active {
        match first {
            Some(first) => {
                let columns = index * q..(index + 1) * q;
                scratch.border[columns.clone()].copy_from_slice(&first.border[columns.clone()]);
                scratch.score[columns.clone()].copy_from_slice(&first.score[columns]);
            }
            None => fill_means(problem, index, fit.shared, &fit.nuisance, scratch),
        }
    }
    // Objective at the current coefficients, calculated only for steps that
    // may go uphill.
    let mut current = None;
    for iteration in 0..max_iterations {
        let mut sum = Reduced::default();
        for &index in active {
            let part = match first {
                Some(first) if iteration == 0 => first.reduced[index],
                _ => reduce(problem, index, fit, scratch)?,
            };
            sum.information += part.information;
            sum.gradient += part.gradient;
            sum.decrement += part.decrement;
        }
        if sum.information <= 0.0 || !sum.information.is_finite() {
            return None;
        }
        let change = sum.gradient / sum.information;
        let decrement = sum.decrement + sum.gradient * change;
        let last = decrement <= LAST_STEP;
        // The means belong to the current coefficients unless the step came
        // from the common start.
        if last && (iteration > 0 || first.is_none()) {
            let mut penalty = 0.0;
            for &index in active {
                let columns = index * q..(index + 1) * q;
                let own = &mut fit.nuisance[columns.clone()];
                scratch.at_means.nuisance[columns.clone()].copy_from_slice(own);
                penalty -= ridge(fit.shared, own);
                for (value, (score, border)) in own.iter_mut().zip(
                    scratch.score[columns.clone()]
                        .iter()
                        .zip(&scratch.border[columns]),
                ) {
                    *value += score - border * change;
                }
                penalty += ridge(fit.shared + change, own);
            }
            scratch.at_means.shared = fit.shared;
            fit.shared += change;
            // The quadratic model gives the gain of a step this small to
            // rounding error, without another pass over the samples.
            return Some(Optimum {
                information: sum.information,
                gain: 0.5 * decrement + penalty,
            });
        }
        if largest_change(effect, active, change, scratch) <= DOWNHILL_CHANGE {
            fit.shared += change;
            for &index in active {
                for column in index * q..(index + 1) * q {
                    fit.nuisance[column] += scratch.score[column] - scratch.border[column] * change;
                }
                fill_means(problem, index, fit.shared, &fit.nuisance, scratch);
            }
            current = None;
        } else {
            let start = match current {
                Some(value) => value,
                None => total_objective(problem, active, fit.shared, &fit.nuisance, scratch),
            };
            if !start.is_finite() {
                return None;
            }
            let mut trial_nuisance = std::mem::take(&mut scratch.trial_nuisance);
            let mut step = 1.0_f64;
            let accepted = loop {
                for &index in active {
                    let columns = index * q..(index + 1) * q;
                    let steps = scratch.score[columns.clone()]
                        .iter()
                        .zip(&scratch.border[columns.clone()])
                        .map(|(score, border)| score - border * change);
                    let values = fit.nuisance[columns.clone()].iter().zip(steps);
                    for (trial, (value, own)) in trial_nuisance[columns].iter_mut().zip(values) {
                        *trial = value + step * own;
                    }
                }
                let shared = fit.shared + step * change;
                let trial = total_objective(problem, active, shared, &trial_nuisance, scratch);
                // Near the solution the gain is below the rounding of the sum.
                let rounding = 1e-13 * start.abs().max(1.0);
                if trial.is_finite() && (last || trial <= start + rounding) {
                    break Some((shared, trial));
                }
                step *= 0.5;
                if step < 1e-12 {
                    break None;
                }
            };
            for &index in active {
                let columns = index * q..(index + 1) * q;
                fit.nuisance[columns.clone()].copy_from_slice(&trial_nuisance[columns]);
            }
            scratch.trial_nuisance = trial_nuisance;
            let (shared, objective) = accepted?;
            fit.shared = shared;
            current = Some(objective);
        }
        if last {
            scratch.at_means.shared = fit.shared;
            for &index in active {
                let columns = index * q..(index + 1) * q;
                scratch.at_means.nuisance[columns.clone()].copy_from_slice(&fit.nuisance[columns]);
            }
            return Some(Optimum {
                information: sum.information,
                gain: 0.0,
            });
        }
    }
    None
}

/// Bound on the change of any linear predictor in a full step.
fn largest_change(
    effect: &TestedEffect,
    active: &[usize],
    change: f64,
    scratch: &FitScratch,
) -> f64 {
    let q = effect.others;
    let mut largest = 0.0_f64;
    for &index in active {
        let columns = index * q..(index + 1) * q;
        let others = scratch.score[columns.clone()]
            .iter()
            .zip(&scratch.border[columns])
            .zip(&effect.nuisance_limits)
            .map(|((score, border), limit)| (score - border * change).abs() * limit)
            .sum::<f64>();
        // A missing value must not pass as a small change.
        if others.is_nan() {
            return f64::INFINITY;
        }
        largest = largest.max(others);
    }
    largest + change.abs() * effect.tested_limit
}

/// Eliminate a transcript's own coefficients from the Newton system.
///
/// Its block `A` and border `b` become the Schur complement `a - b'A^-1 b`.
/// The solutions for border and score go to the scratch rows of `index`.
fn reduce(
    problem: Problem<'_>,
    index: usize,
    fit: &Coefficients,
    scratch: &mut FitScratch,
) -> Option<Reduced> {
    let Problem { effect, data, .. } = problem;
    let (q, samples) = (effect.others, effect.samples);
    let nuisance = &fit.nuisance[index * q..(index + 1) * q];
    let border = &mut scratch.border[index * q..(index + 1) * q];
    let score = &mut scratch.score[index * q..(index + 1) * q];
    let means = &scratch.means[index * samples..(index + 1) * samples];
    let block = &mut scratch.block;
    derivatives(
        data.transcript(index),
        means,
        &mut scratch.residuals,
        &mut scratch.curvatures,
    );
    // Samples with the same design row enter the sums below together.
    let (residuals, curvatures) = (&mut scratch.row_values, &mut scratch.row_curvatures);
    let (residuals, curvatures) = if effect.members.len() == samples {
        (&scratch.residuals, &scratch.curvatures)
    } else {
        for (row, members) in effect.members.iter().enumerate() {
            residuals[row] = sum(&scratch.residuals[members.clone()]);
            curvatures[row] = sum(&scratch.curvatures[members.clone()]);
        }
        (&*residuals, &*curvatures)
    };
    border.fill(0.0);
    block.fill(0.0);
    for (row, (score, value)) in score.iter_mut().zip(nuisance).enumerate() {
        *score = -RIDGE * value;
        block[row * q + row] = RIDGE;
    }
    let sums = Sums {
        information: RIDGE,
        gradient: -RIDGE * fit.shared,
        border,
        score,
        block,
    };
    match q {
        1 => sums.reduce::<1>(effect, residuals, curvatures),
        2 => sums.reduce::<2>(effect, residuals, curvatures),
        3 => sums.reduce::<3>(effect, residuals, curvatures),
        4 => sums.reduce::<4>(effect, residuals, curvatures),
        _ => sums.reduce_any(effect, residuals, curvatures),
    }
}

/// Weighted first and negative second derivatives of the log likelihood of each
/// sample in its linear predictor.
fn derivatives(
    transcript: Transcript<'_>,
    means: &[f64],
    residuals: &mut [f64],
    curvatures: &mut [f64],
) {
    let dispersion = transcript.dispersion;
    let cells = transcript.counts.iter().zip(means);
    for ((&count, &mean), (residual, curvature)) in
        cells.zip(residuals.iter_mut().zip(curvatures.iter_mut()))
    {
        let scale = (1.0 + dispersion * mean).recip();
        *residual = (count - mean) * scale;
        *curvature = (mean * scale) * ((1.0 + dispersion * count) * scale);
    }
    if let Some(weights) = transcript.weights {
        for (weight, (residual, curvature)) in
            weights.iter().zip(residuals.iter_mut().zip(curvatures))
        {
            *residual *= weight;
            *curvature *= weight;
        }
    }
}

/// Information and score of a transcript, summed over the samples.
struct Sums<'a> {
    information: f64,
    gradient: f64,
    border: &'a mut [f64],
    score: &'a mut [f64],
    block: &'a mut [f64],
}

impl Sums<'_> {
    /// Add all samples and eliminate the transcript's own `Q` coefficients.
    fn reduce<const Q: usize>(
        self,
        effect: &TestedEffect,
        residuals: &[f64],
        curvatures: &[f64],
    ) -> Option<Reduced> {
        let (rows, _) = effect.nuisance.as_chunks::<Q>();
        // Local sums stay in registers.
        let (mut information, mut gradient) = (self.information, self.gradient);
        let (mut border, mut score) = ([0.0; Q], [0.0; Q]);
        let mut block = [[0.0; Q]; Q];
        border.copy_from_slice(self.border);
        score.copy_from_slice(self.score);
        block.as_flattened_mut().copy_from_slice(self.block);
        for (((&residual, &curvature), &x), row) in residuals
            .iter()
            .zip(curvatures)
            .zip(&effect.tested)
            .zip(rows)
        {
            information += curvature * x * x;
            gradient += residual * x;
            for i in 0..Q {
                score[i] += residual * row[i];
                border[i] += curvature * row[i] * x;
                for j in 0..=i {
                    block[i][j] += curvature * row[i] * row[j];
                }
            }
        }
        let reduced = eliminate(
            (information, gradient),
            block.as_flattened_mut(),
            Q,
            &mut border,
            &mut score,
        );
        self.border.copy_from_slice(&border);
        self.score.copy_from_slice(&score);
        reduced
    }

    /// [`Self::reduce`] for any number of coefficients.
    fn reduce_any(
        mut self,
        effect: &TestedEffect,
        residuals: &[f64],
        curvatures: &[f64],
    ) -> Option<Reduced> {
        let q = effect.others;
        for (sample, (&residual, &curvature)) in residuals.iter().zip(curvatures).enumerate() {
            let x = effect.tested[sample];
            self.information += curvature * x * x;
            self.gradient += residual * x;
            let row = &effect.nuisance[sample * q..(sample + 1) * q];
            for (i, &left) in row.iter().enumerate() {
                let weighted = curvature * left;
                self.border[i] += weighted * x;
                self.score[i] += residual * left;
                for (target, right) in self.block[i * q..].iter_mut().zip(&row[..=i]) {
                    *target += weighted * right;
                }
            }
        }
        let sums = (self.information, self.gradient);
        eliminate(sums, self.block, q, self.border, self.score)
    }
}

/// Schur complement of a transcript's block, and its solutions for the border
/// and the score in their place.
#[inline(always)]
fn eliminate(
    (mut information, mut gradient): (f64, f64),
    block: &mut [f64],
    q: usize,
    border: &mut [f64],
    score: &mut [f64],
) -> Option<Reduced> {
    factor(block, q)?;
    // With A = L L', the products of L^-1 b and L^-1 g give the Schur
    // complement without a second solve.
    solve_lower(block, q, border);
    solve_lower(block, q, score);
    information -= dot(border, border);
    gradient -= dot(border, score);
    let decrement = dot(score, score);
    solve_upper(block, q, border);
    solve_upper(block, q, score);
    Some(Reduced {
        information,
        gradient,
        decrement,
    })
}

/// Means of a transcript at the given coefficients. The linear predictors
/// without offsets stay in `row_curvatures`.
fn fill_means(
    problem: Problem<'_>,
    index: usize,
    shared: f64,
    nuisance: &[f64],
    scratch: &mut FitScratch,
) {
    let Problem { effect, data, .. } = problem;
    let (q, samples) = (effect.others, effect.samples);
    let nuisance = &nuisance[index * q..(index + 1) * q];
    let predictors = &mut scratch.row_curvatures;
    effect.predictors(shared, nuisance, predictors);
    scratch.row_values.copy_from_slice(predictors);
    exp_all(&mut scratch.row_values);
    let means = &mut scratch.means[index * samples..(index + 1) * samples];
    let factors = data.transcript(index).factors;
    if effect.members.len() == samples {
        for ((mean, factor), value) in means.iter_mut().zip(factors).zip(&scratch.row_values) {
            *mean = factor * value;
        }
        return;
    }
    for (value, members) in scratch.row_values.iter().zip(&effect.members) {
        for (mean, factor) in means[members.clone()]
            .iter_mut()
            .zip(&factors[members.clone()])
        {
            *mean = factor * value;
        }
    }
}

fn total_objective(
    problem: Problem<'_>,
    active: &[usize],
    shared: f64,
    nuisance: &[f64],
    scratch: &mut FitScratch,
) -> f64 {
    active
        .iter()
        .map(|&index| objective(problem, index, shared, nuisance, scratch))
        .sum()
}

/// Penalized negative log likelihood of a transcript without the terms that do
/// not depend on the coefficients; fills its means.
fn objective(
    problem: Problem<'_>,
    index: usize,
    shared: f64,
    nuisance: &[f64],
    scratch: &mut FitScratch,
) -> f64 {
    fill_means(problem, index, shared, nuisance, scratch);
    let Problem { effect, data, .. } = problem;
    let (q, samples) = (effect.others, effect.samples);
    let transcript = data.transcript(index);
    let size = transcript.dispersion.recip();
    let means = &scratch.means[index * samples..(index + 1) * samples];
    let mut total = ridge(shared, &nuisance[index * q..(index + 1) * q]);
    for (predictor, members) in scratch.row_curvatures.iter().zip(&effect.members) {
        for cell in members.clone() {
            let count = transcript.counts[cell];
            let term = (count + size) * (transcript.dispersion * means[cell]).ln_1p_p();
            total += transcript.weights.map_or(1.0, |weights| weights[cell])
                * (term - count * predictor);
        }
    }
    total
}

/// Each transcript carries the ridge of its effect, shared or not, so that the
/// models stay nested.
fn ridge(shared: f64, nuisance: &[f64]) -> f64 {
    0.5 * RIDGE * (shared * shared + dot(nuisance, nuisance))
}

#[inline(always)]
fn dot(left: &[f64], right: &[f64]) -> f64 {
    left.iter().zip(right).map(|(a, b)| a * b).sum()
}

/// Cholesky factor of the lower triangle, in place.
#[inline(always)]
fn factor(matrix: &mut [f64], size: usize) -> Option<()> {
    for column in 0..size {
        for row in column..size {
            let (upper, lower) = (column * size, row * size);
            let sum = (0..column)
                .map(|k| matrix[lower + k] * matrix[upper + k])
                .sum::<f64>();
            let value = matrix[lower + column] - sum;
            matrix[lower + column] = if row == column {
                if value <= 0.0 || !value.is_finite() {
                    return None;
                }
                value.sqrt()
            } else {
                value / matrix[upper + column]
            };
        }
    }
    Some(())
}

#[inline(always)]
fn solve_lower(factor: &[f64], size: usize, values: &mut [f64]) {
    for row in 0..size {
        let sum = dot(&factor[row * size..row * size + row], &values[..row]);
        values[row] = (values[row] - sum) / factor[row * size + row];
    }
}

#[inline(always)]
fn solve_upper(factor: &[f64], size: usize, values: &mut [f64]) {
    for row in (0..size).rev() {
        let sum = (row + 1..size)
            .map(|k| factor[k * size + row] * values[k])
            .sum::<f64>();
        values[row] = (values[row] - sum) / factor[row * size + row];
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::glm::nbinom_log_pmf;

    /// Deterministic values in (0, 1).
    fn values(seed: u64) -> impl FnMut() -> f64 {
        let mut state = seed;
        move || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            (state >> 33) as f64 / (1_u64 << 31) as f64
        }
    }

    #[test]
    fn gains_are_differences_of_log_likelihoods() {
        const SAMPLES: usize = 9;
        let rows = (0..SAMPLES)
            .flat_map(|sample| [1.0, (sample % 2) as f64, (sample % 3) as f64])
            .collect();
        let design = crate::design::DesignMatrix::from_row_major(SAMPLES, 3, rows, None).unwrap();
        let effect = TestedEffect::new(&design, &[0.0, 1.0, 0.0]).unwrap();
        let mut next = values(5);
        for dispersion in [1e-5, 0.02, 0.7, 12.0] {
            let counts = (0..SAMPLES)
                .map(|_| (next() * 9.0).exp() as u32 - 1)
                .collect::<Vec<_>>();
            let factors = (0..SAMPLES).map(|_| 0.5 + next()).collect::<Vec<_>>();
            let mut data = GeneData::default();
            data.clear(SAMPLES);
            data.push(&effect, &counts, &factors, None, dispersion);
            let problem = Problem {
                effect: &effect,
                data: &data,
                max_iterations: 9,
            };
            let mut scratch = FitScratch::default();
            let mut first = FirstStep::default();
            let null = Coefficients {
                shared: 0.3,
                nuisance: vec![3.0, -0.2],
            };
            first.prepare(problem, &null, &mut scratch).unwrap();
            for shift in [1e-4, 0.1, 1.5] {
                let at = Coefficients {
                    shared: 0.3 + shift,
                    nuisance: vec![3.0 - shift, 0.5 * shift],
                };
                let before = scratch.means.clone();
                fill_means(problem, 0, at.shared, &at.nuisance, &mut scratch);
                let actual = first.gain(problem, 0, &at, &mut GainScratch::default());
                let log_likelihood = |means: &[f64]| {
                    let cells = data.counts.iter().zip(means);
                    cells
                        .map(|(&count, &mean)| {
                            nbinom_log_pmf(count as u32, mean, dispersion).unwrap()
                        })
                        .sum::<f64>()
                };
                let expected = log_likelihood(&scratch.means) - log_likelihood(&first.means);
                let scale = log_likelihood(&first.means).abs().max(1.0);
                // The likelihood itself loses digits at small dispersions.
                let bound = if dispersion < 1e-3 { 1e-9 } else { 1e-12 };
                assert!(
                    (actual - expected).abs() < bound * scale,
                    "{dispersion} {shift}: {actual} {expected}"
                );
                scratch.means = before;
            }
        }
    }

    #[test]
    fn triangular_solves_invert_the_block() {
        let mut matrix = [4.0, 0.0, 0.0, 1.0, 3.0, 0.0, 0.5, -1.0, 2.0];
        factor(&mut matrix, 3).unwrap();
        let mut values = [1.0, 2.0, 3.0];
        solve_lower(&matrix, 3, &mut values);
        solve_upper(&matrix, 3, &mut values);
        let back = [
            4.0 * values[0] + values[1] + 0.5 * values[2],
            values[0] + 3.0 * values[1] - values[2],
            0.5 * values[0] - values[1] + 2.0 * values[2],
        ];
        for (back, expected) in back.iter().zip([1.0, 2.0, 3.0]) {
            assert!((back - expected).abs() < 1e-14);
        }
        assert!(factor(&mut [0.0], 1).is_none());
    }

    #[test]
    fn fixed_and_general_sizes_reduce_alike() {
        const SAMPLES: usize = 12;
        for q in 1..=4 {
            let mut next = values(q as u64);
            let rows = (0..SAMPLES * (q + 1)).map(|_| next()).collect();
            let design =
                crate::design::DesignMatrix::from_row_major(SAMPLES, q + 1, rows, None).unwrap();
            let mut contrast = vec![0.0; q + 1];
            contrast[0] = 1.0;
            let effect = TestedEffect::new(&design, &contrast).unwrap();
            assert_eq!(effect.members.len(), SAMPLES);
            let residuals = (0..SAMPLES).map(|_| next() - 0.5).collect::<Vec<_>>();
            let curvatures = (0..SAMPLES).map(|_| next()).collect::<Vec<_>>();
            let run = |fixed: bool| {
                let (mut border, mut score) = (vec![0.0; q], vec![0.1; q]);
                let mut block = vec![0.0; q * q];
                for index in 0..q {
                    block[index * q + index] = RIDGE;
                }
                let sums = Sums {
                    information: RIDGE,
                    gradient: 0.3,
                    border: &mut border,
                    score: &mut score,
                    block: &mut block,
                };
                let reduced = match (fixed, q) {
                    (true, 1) => sums.reduce::<1>(&effect, &residuals, &curvatures),
                    (true, 2) => sums.reduce::<2>(&effect, &residuals, &curvatures),
                    (true, 3) => sums.reduce::<3>(&effect, &residuals, &curvatures),
                    (true, 4) => sums.reduce::<4>(&effect, &residuals, &curvatures),
                    _ => sums.reduce_any(&effect, &residuals, &curvatures),
                }
                .unwrap();
                (
                    [reduced.information, reduced.gradient, reduced.decrement],
                    border,
                    score,
                )
            };
            assert_eq!(run(true), run(false), "{q}");
        }
    }

    #[test]
    fn unchecked_steps_go_downhill() {
        // One sample, one coefficient: the least favourable case of the bound.
        let loss = |count: f64, dispersion: f64, predictor: f64| {
            (count + dispersion.recip()) * (dispersion * predictor.exp()).ln_1p()
                - count * predictor
        };
        let mut next = values(9);
        let mut checked = 0;
        for _ in 0..200_000 {
            let count = (next() * 9.0).exp().floor() - 1.0;
            let dispersion = (next() * 14.0 - 11.0).exp();
            let predictor = next() * 16.0 - 6.0;
            let mean = predictor.exp();
            let scale = 1.0 + dispersion * mean;
            let step =
                (count - mean) / scale / ((mean / scale) * ((1.0 + dispersion * count) / scale));
            if step.abs() <= DOWNHILL_CHANGE && step.abs() > 1e-3 {
                checked += 1;
                let before = loss(count, dispersion, predictor);
                let after = loss(count, dispersion, predictor + step);
                assert!(
                    after <= before + 1e-12 * before.abs(),
                    "{count} {dispersion} {predictor}"
                );
            }
        }
        assert!(checked > 10_000);
    }
}
