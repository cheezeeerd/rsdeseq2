//! Fit of several transcripts that share the tested effect.
//!
//! With fixed dispersions and a log link the negative-binomial log likelihood
//! is concave, so Newton steps with halving reach the only maximum. The
//! information matrix couples transcripts only through the shared effect. Its
//! Schur complement leaves one small system per transcript, and the time per
//! step grows linearly with their number.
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

/// One transcript's data.
#[derive(Clone, Copy)]
pub(super) struct Transcript<'a> {
    pub(super) counts: &'a [u32],
    pub(super) log_offsets: &'a [f64],
    pub(super) weights: Option<&'a [f64]>,
    pub(super) dispersion: f64,
}

/// A transcript's contribution to the Newton step of the shared effect, after
/// its own coefficients are eliminated.
#[derive(Clone, Copy, Default)]
pub(super) struct Reduced {
    information: f64,
    gradient: f64,
    decrement: f64,
}

/// Working memory, reused from fit to fit.
#[derive(Default)]
pub(super) struct FitScratch {
    means: Vec<f64>,
    trial_nuisance: Vec<f64>,
    // Per transcript: solutions of its block for the border and the score.
    border: Vec<f64>,
    score: Vec<f64>,
    block: Vec<f64>,
    // Per sample of the transcript in hand.
    residuals: Vec<f64>,
    curvatures: Vec<f64>,
}

/// Coefficients in natural logarithms; `nuisance` and `losses` have one row
/// per transcript of the gene, whether active or not.
pub(super) struct Coefficients<'a> {
    pub(super) shared: f64,
    pub(super) nuisance: &'a mut [f64],
}

/// What stays the same in all fits of a gene.
#[derive(Clone, Copy)]
pub(super) struct Problem<'a> {
    pub(super) effect: &'a TestedEffect,
    pub(super) transcripts: &'a [Transcript<'a>],
    pub(super) max_iterations: usize,
}

/// A converged fit.
#[derive(Clone, Copy)]
pub(super) struct Optimum {
    /// Information about the shared effect.
    pub(super) information: f64,
    /// Sum of the half deviances of the fitted transcripts, if asked for.
    pub(super) loss: Option<f64>,
}

/// State at the null solution: each transcript's half deviance, and the first
/// Newton step of the fits that start there.
///
/// Leaving a transcript out does not change the blocks of the others, so all
/// leave-one-out fits of a gene share these.
#[derive(Default)]
pub(super) struct FirstStep {
    reduced: Vec<Reduced>,
    border: Vec<f64>,
    score: Vec<f64>,
    /// Half deviance of each transcript at the common solution.
    pub(super) losses: Vec<f64>,
}

impl FirstStep {
    pub(super) fn prepare(
        &mut self,
        effect: &TestedEffect,
        transcripts: &[Transcript<'_>],
        fit: &Coefficients<'_>,
        scratch: &mut FitScratch,
    ) -> Option<()> {
        scratch.resize(effect, transcripts.len());
        self.reduced.clear();
        self.losses.clear();
        for index in 0..transcripts.len() {
            fill_means(
                effect,
                transcripts,
                index,
                fit.shared,
                fit.nuisance,
                &mut scratch.means,
            );
            self.losses
                .push(loss(effect, &transcripts[index], index, &scratch.means));
            self.reduced
                .push(reduce(effect, transcripts, index, fit, scratch)?);
        }
        self.border.clone_from(&scratch.border);
        self.score.clone_from(&scratch.score);
        Some(())
    }
}

impl FitScratch {
    fn resize(&mut self, effect: &TestedEffect, transcripts: usize) {
        let q = effect.others;
        self.means.resize(transcripts * effect.samples, 0.0);
        self.block.resize(q * q, 0.0);
        self.residuals.resize(effect.samples, 0.0);
        self.curvatures.resize(effect.samples, 0.0);
        for values in [&mut self.trial_nuisance, &mut self.border, &mut self.score] {
            values.resize(transcripts * q, 0.0);
        }
    }
}

/// Maximize the likelihood of the `active` transcripts with a shared effect.
///
/// `first` holds the step at the starting values, if it is known. Returns `None`
/// without convergence.
pub(super) fn fit_shared_effect(
    problem: Problem<'_>,
    active: &[usize],
    fit: &mut Coefficients<'_>,
    first: Option<&FirstStep>,
    with_loss: bool,
    scratch: &mut FitScratch,
) -> Option<Optimum> {
    let Problem {
        effect,
        transcripts,
        max_iterations,
    } = problem;
    let losses = |scratch: &FitScratch| {
        active
            .iter()
            .map(|&index| loss(effect, &transcripts[index], index, &scratch.means))
            .sum::<f64>()
    };
    let q = effect.others;
    scratch.resize(effect, transcripts.len());
    match first {
        Some(first) => {
            for &index in active {
                let columns = index * q..(index + 1) * q;
                scratch.border[columns.clone()].copy_from_slice(&first.border[columns.clone()]);
                scratch.score[columns.clone()].copy_from_slice(&first.score[columns]);
            }
        }
        None => {
            for &index in active {
                fill_means(
                    effect,
                    transcripts,
                    index,
                    fit.shared,
                    fit.nuisance,
                    &mut scratch.means,
                );
            }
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
                _ => reduce(effect, transcripts, index, fit, scratch)?,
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
            let before = with_loss.then(|| {
                active
                    .iter()
                    .map(|&index| {
                        loss(effect, &transcripts[index], index, &scratch.means)
                            + ridge(fit.shared, &fit.nuisance[index * q..(index + 1) * q])
                    })
                    .sum::<f64>()
            });
            fit.shared += change;
            let mut penalty = 0.0;
            for &index in active {
                let columns = index * q..(index + 1) * q;
                for column in columns.clone() {
                    fit.nuisance[column] += scratch.score[column] - scratch.border[column] * change;
                }
                penalty += ridge(fit.shared, &fit.nuisance[columns]);
            }
            // The quadratic model gives the gain of a step this small to
            // rounding error, without another pass over the samples.
            return Some(Optimum {
                information: sum.information,
                loss: before.map(|before| before - 0.5 * decrement - penalty),
            });
        }
        if largest_change(effect, active, change, scratch) <= DOWNHILL_CHANGE {
            fit.shared += change;
            for &index in active {
                for column in index * q..(index + 1) * q {
                    fit.nuisance[column] += scratch.score[column] - scratch.border[column] * change;
                }
                fill_means(
                    effect,
                    transcripts,
                    index,
                    fit.shared,
                    fit.nuisance,
                    &mut scratch.means,
                );
            }
            current = None;
            if last {
                return Some(Optimum {
                    information: sum.information,
                    loss: with_loss.then(|| losses(scratch)),
                });
            }
            continue;
        }
        let start = match current {
            Some(value) => value,
            None => total_objective(
                effect,
                transcripts,
                active,
                fit.shared,
                fit.nuisance,
                &mut scratch.means,
            ),
        };
        if !start.is_finite() {
            return None;
        }
        let mut step = 1.0_f64;
        loop {
            for &index in active {
                for column in index * q..(index + 1) * q {
                    scratch.trial_nuisance[column] = fit.nuisance[column]
                        + step * (scratch.score[column] - scratch.border[column] * change);
                }
            }
            let shared = fit.shared + step * change;
            let trial = total_objective(
                effect,
                transcripts,
                active,
                shared,
                &scratch.trial_nuisance,
                &mut scratch.means,
            );
            // Near the solution the gain is below the rounding of the sum.
            let rounding = 1e-13 * start.abs().max(1.0);
            if trial.is_finite() && (last || trial <= start + rounding) {
                for &index in active {
                    let columns = index * q..(index + 1) * q;
                    fit.nuisance[columns.clone()].copy_from_slice(&scratch.trial_nuisance[columns]);
                }
                fit.shared = shared;
                current = Some(trial);
                break;
            }
            step *= 0.5;
            if step < 1e-12 {
                return None;
            }
        }
        if last {
            return Some(Optimum {
                information: sum.information,
                loss: with_loss.then(|| losses(scratch)),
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
    effect: &TestedEffect,
    transcripts: &[Transcript<'_>],
    index: usize,
    fit: &Coefficients<'_>,
    scratch: &mut FitScratch,
) -> Option<Reduced> {
    let (q, samples) = (effect.others, effect.samples);
    let transcript = &transcripts[index];
    let nuisance = &fit.nuisance[index * q..(index + 1) * q];
    let border = &mut scratch.border[index * q..(index + 1) * q];
    let score = &mut scratch.score[index * q..(index + 1) * q];
    let means = &scratch.means[index * samples..(index + 1) * samples];
    let block = &mut scratch.block;
    let (residuals, curvatures) = (&mut scratch.residuals, &mut scratch.curvatures);
    derivatives(transcript, means, residuals, curvatures);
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

fn total_objective(
    effect: &TestedEffect,
    transcripts: &[Transcript<'_>],
    active: &[usize],
    shared: f64,
    nuisance: &[f64],
    means: &mut [f64],
) -> f64 {
    active
        .iter()
        .map(|&index| objective(effect, transcripts, index, shared, nuisance, means))
        .sum()
}

/// Weighted first and negative second derivatives of the log likelihood of each
/// sample in its linear predictor.
fn derivatives(
    transcript: &Transcript<'_>,
    means: &[f64],
    residuals: &mut [f64],
    curvatures: &mut [f64],
) {
    let dispersion = transcript.dispersion;
    let cells = transcript.counts.iter().zip(means);
    let targets = residuals.iter_mut().zip(curvatures);
    match transcript.weights {
        None => {
            for ((&count, &mean), (residual, curvature)) in cells.zip(targets) {
                let count = f64::from(count);
                let scale = 1.0 + dispersion * mean;
                *residual = (count - mean) / scale;
                *curvature = (mean / scale) * ((1.0 + dispersion * count) / scale);
            }
        }
        Some(weights) => {
            for (((&count, &mean), &weight), (residual, curvature)) in
                cells.zip(weights).zip(targets)
            {
                let count = f64::from(count);
                let scale = 1.0 + dispersion * mean;
                *residual = weight * (count - mean) / scale;
                *curvature = weight * (mean / scale) * ((1.0 + dispersion * count) / scale);
            }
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

/// Means of a transcript at the given coefficients.
fn fill_means(
    effect: &TestedEffect,
    transcripts: &[Transcript<'_>],
    index: usize,
    shared: f64,
    nuisance: &[f64],
    means: &mut [f64],
) {
    let (q, samples) = (effect.others, effect.samples);
    let nuisance = &nuisance[index * q..(index + 1) * q];
    let means = &mut means[index * samples..(index + 1) * samples];
    let offsets = transcripts[index].log_offsets;
    match q {
        1 => predictors::<1>(effect, offsets, shared, nuisance, means),
        2 => predictors::<2>(effect, offsets, shared, nuisance, means),
        3 => predictors::<3>(effect, offsets, shared, nuisance, means),
        4 => predictors::<4>(effect, offsets, shared, nuisance, means),
        _ => {
            for (sample, mean) in means.iter_mut().enumerate() {
                let row = &effect.nuisance[sample * q..(sample + 1) * q];
                *mean = offsets[sample] + effect.tested[sample] * shared + dot(row, nuisance);
            }
        }
    }
    for mean in means {
        *mean = mean.exp_p();
    }
}

/// Linear predictors for a design with `Q` other coefficients.
fn predictors<const Q: usize>(
    effect: &TestedEffect,
    offsets: &[f64],
    shared: f64,
    nuisance: &[f64],
    predictors: &mut [f64],
) {
    let (rows, _) = effect.nuisance.as_chunks::<Q>();
    let Some(nuisance) = nuisance.first_chunk::<Q>() else {
        return;
    };
    for (((predictor, offset), x), row) in predictors
        .iter_mut()
        .zip(offsets)
        .zip(&effect.tested)
        .zip(rows)
    {
        *predictor = offset + x * shared + dot(row, nuisance);
    }
}

/// Penalized negative log likelihood of a transcript without the terms that do
/// not depend on the coefficients; fills its means.
fn objective(
    effect: &TestedEffect,
    transcripts: &[Transcript<'_>],
    index: usize,
    shared: f64,
    nuisance: &[f64],
    means: &mut [f64],
) -> f64 {
    let (q, samples) = (effect.others, effect.samples);
    let transcript = &transcripts[index];
    let nuisance = &nuisance[index * q..(index + 1) * q];
    let size = transcript.dispersion.recip();
    let mut total = ridge(shared, nuisance);
    let means = &mut means[index * samples..(index + 1) * samples];
    for (sample, mean) in means.iter_mut().enumerate() {
        let row = &effect.nuisance[sample * q..(sample + 1) * q];
        let predictor =
            transcript.log_offsets[sample] + effect.tested[sample] * shared + dot(row, nuisance);
        *mean = predictor.exp_p();
        let count = f64::from(transcript.counts[sample]);
        let weight = transcript.weights.map_or(1.0, |weights| weights[sample]);
        if weight > 0.0 {
            let term = (count + size) * (transcript.dispersion * *mean).ln_1p_p();
            total += weight * (term - count * predictor);
        }
    }
    total
}

/// Each transcript carries the ridge of its effect, shared or not, so that the
/// models stay nested.
fn ridge(shared: f64, nuisance: &[f64]) -> f64 {
    0.5 * RIDGE * (shared * shared + dot(nuisance, nuisance))
}

/// Half deviance of a transcript at its means.
fn loss(effect: &TestedEffect, transcript: &Transcript<'_>, index: usize, means: &[f64]) -> f64 {
    let samples = effect.samples;
    let means = &means[index * samples..(index + 1) * samples];
    let (dispersion, size) = (transcript.dispersion, transcript.dispersion.recip());
    let cells = transcript.counts.iter().zip(means);
    match transcript.weights {
        None => cells
            .map(|(&count, &mean)| half_deviance(f64::from(count), mean, dispersion, size))
            .sum(),
        Some(weights) => cells
            .zip(weights)
            .map(|((&count, &mean), &weight)| {
                if weight > 0.0 {
                    weight * half_deviance(f64::from(count), mean, dispersion, size)
                } else {
                    0.0
                }
            })
            .sum(),
    }
}

/// Log likelihood of a perfect fit minus that at `mean`; `size` is the inverse
/// of the dispersion.
///
/// Both logarithms are taken of ratios to the perfect fit, so the difference
/// of two values keeps its precision for large counts.
#[inline]
fn half_deviance(count: f64, mean: f64, dispersion: f64, size: f64) -> f64 {
    if count == 0.0 {
        return (dispersion * mean).ln_1p_p() / dispersion;
    }
    let distance = mean - count;
    let log_ratio = if mean < 0.5 * count {
        (mean / count).ln_p()
    } else {
        (distance / count).ln_1p_p()
    };
    (count + size) * (dispersion * distance / (1.0 + dispersion * count)).ln_1p_p()
        - count * log_ratio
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

    #[test]
    fn half_deviances_are_differences_of_log_likelihoods() {
        for count in [0_u32, 1, 7, 40, 3000] {
            for dispersion in [1e-8, 0.02, 0.7, 12.0] {
                let value = |mean| nbinom_log_pmf(count, mean, dispersion).unwrap();
                for (a, b) in [(0.2, 3.0), (45.0, 38.0), (3000.0, 3100.0)] {
                    let expected = value(a) - value(b);
                    let y = f64::from(count);
                    let actual = half_deviance(y, b, dispersion, dispersion.recip())
                        - half_deviance(y, a, dispersion, dispersion.recip());
                    let scale = value(a).abs().max(value(b).abs()).max(1.0);
                    // The likelihood itself loses digits at tiny dispersions.
                    let bound = if dispersion < 1e-6 { 1e-6 } else { 1e-11 };
                    assert!(
                        (actual - expected).abs() < bound * scale,
                        "{count} {dispersion} {a} {b}: {actual} {expected}"
                    );
                }
            }
        }
        assert_eq!(half_deviance(5.0, 5.0, 0.1, 10.0), 0.0);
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
