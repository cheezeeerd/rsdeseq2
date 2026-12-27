//! The tested contrast as one design column.
use crate::design::DesignMatrix;
use crate::errors::{DeseqError, invalid_dimensions, invalid_options};
use std::collections::HashMap;
use std::ops::Range;

/// Design rewritten so that its first coefficient is the tested effect.
///
/// For a contrast `c` with largest entry `c[j]`, the coefficient `b[j]` is
/// replaced by `e = c'b`: `b[j] = (e - sum(c[k] b[k])) / c[j]`. The column of
/// `e` is then `X[j] / c[j]` and column `k` becomes `X[k] - X[j] c[k] / c[j]`.
///
/// Samples with the same design row have the same linear predictor up to their
/// offset, so the design is kept as its distinct rows and the samples are taken
/// in groups that share one.
pub(super) struct TestedEffect {
    pub(super) samples: usize,
    /// Number of the other coefficients.
    pub(super) others: usize,
    /// Value of the tested effect in each distinct row.
    pub(super) tested: Vec<f64>,
    /// Other columns of the distinct rows, one after the other.
    pub(super) nuisance: Vec<f64>,
    /// Samples in the order of their distinct rows.
    pub(super) order: Vec<usize>,
    /// Places in `order` of each distinct row's samples.
    pub(super) members: Vec<Range<usize>>,
    /// Largest absolute value of `tested` and of each column of `nuisance`.
    pub(super) tested_limit: f64,
    pub(super) nuisance_limits: Vec<f64>,
    contrast: Vec<f64>,
    pivot: usize,
}

impl TestedEffect {
    pub(super) fn new(design: &DesignMatrix, contrast: &[f64]) -> Result<Self, DeseqError> {
        let coefficients = design.n_coefficients();
        if contrast.len() != coefficients {
            return Err(invalid_dimensions(
                "usage contrast",
                coefficients,
                contrast.len(),
            ));
        }
        if contrast.iter().any(|value| !value.is_finite()) {
            return Err(invalid_options("the usage contrast must be finite"));
        }
        let mut pivot = 0;
        for (index, value) in contrast.iter().enumerate() {
            if value.abs() > contrast[pivot].abs() {
                pivot = index;
            }
        }
        let scale = contrast[pivot];
        if scale == 0.0 {
            return Err(invalid_options(
                "the usage contrast must have a non-zero entry",
            ));
        }
        let samples = design.n_samples();
        let mut tested = Vec::new();
        let mut nuisance = Vec::new();
        let mut groups: Vec<Vec<usize>> = Vec::new();
        let mut known = HashMap::new();
        for sample in 0..samples {
            let row = design.matrix().row(sample)?;
            let key = row.iter().map(|value| value.to_bits()).collect::<Vec<_>>();
            let group = *known.entry(key).or_insert(groups.len());
            if group < groups.len() {
                groups[group].push(sample);
                continue;
            }
            groups.push(vec![sample]);
            let column = row[pivot] / scale;
            tested.push(column);
            for (index, value) in row.iter().enumerate() {
                if index != pivot {
                    nuisance.push(if contrast[index] == 0.0 {
                        *value
                    } else {
                        value - column * contrast[index]
                    });
                }
            }
        }
        let mut members = Vec::with_capacity(groups.len());
        let mut start = 0;
        for group in &groups {
            members.push(start..start + group.len());
            start += group.len();
        }
        let others = coefficients - 1;
        let limit = |values: &mut dyn Iterator<Item = &f64>| {
            values.fold(0.0_f64, |largest, value| largest.max(value.abs()))
        };
        Ok(Self {
            tested_limit: limit(&mut tested.iter()),
            nuisance_limits: (0..others)
                .map(|column| limit(&mut nuisance.iter().skip(column).step_by(others)))
                .collect(),
            samples,
            others,
            tested,
            nuisance,
            order: groups.concat(),
            members,
            contrast: contrast.to_vec(),
            pivot,
        })
    }

    /// Linear predictor of each distinct row.
    pub(super) fn predictors(&self, shared: f64, nuisance: &[f64], predictors: &mut [f64]) {
        match self.others {
            1 => self.fixed_predictors::<1>(shared, nuisance, predictors),
            2 => self.fixed_predictors::<2>(shared, nuisance, predictors),
            3 => self.fixed_predictors::<3>(shared, nuisance, predictors),
            4 => self.fixed_predictors::<4>(shared, nuisance, predictors),
            others => {
                for (row, (predictor, x)) in predictors.iter_mut().zip(&self.tested).enumerate() {
                    let row = &self.nuisance[row * others..(row + 1) * others];
                    let others = row.iter().zip(nuisance).map(|(x, value)| x * value);
                    *predictor = x * shared + others.sum::<f64>();
                }
            }
        }
    }

    fn fixed_predictors<const Q: usize>(
        &self,
        shared: f64,
        nuisance: &[f64],
        predictors: &mut [f64],
    ) {
        let (rows, _) = self.nuisance.as_chunks::<Q>();
        let Some(nuisance) = nuisance.first_chunk::<Q>() else {
            return;
        };
        for ((predictor, x), row) in predictors.iter_mut().zip(&self.tested).zip(rows) {
            let others = row.iter().zip(nuisance).map(|(x, value)| x * value);
            *predictor = x * shared + others.sum::<f64>();
        }
    }

    /// Tested effect and other coefficients of a fitted row, in natural
    /// logarithms. Missing coefficients start at zero.
    pub(super) fn start(&self, beta: &[f64], nuisance: &mut [f64]) -> f64 {
        let natural = |value: f64| {
            if value.is_finite() {
                value * std::f64::consts::LN_2
            } else {
                0.0
            }
        };
        let others = beta
            .iter()
            .enumerate()
            .filter(|(index, _)| *index != self.pivot);
        for (target, (_, value)) in nuisance.iter_mut().zip(others) {
            *target = natural(*value);
        }
        self.contrast
            .iter()
            .zip(beta)
            .filter(|(weight, _)| **weight != 0.0)
            .map(|(weight, value)| weight * natural(*value))
            .sum()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_contrast_becomes_the_first_coefficient() {
        let rows = vec![1.0, 0.0, 0.5, 1.0, 1.0, -2.0, 1.0, 1.0, 3.0];
        let design = DesignMatrix::from_row_major(3, 3, rows.clone(), None).unwrap();
        let contrast = [0.0, -2.0, 1.0];
        let effect = TestedEffect::new(&design, &contrast).unwrap();
        let beta = [0.3, -1.2, 0.7];
        let mut nuisance = [0.0; 2];
        let tested = effect.start(&beta, &mut nuisance) / std::f64::consts::LN_2;
        assert!((tested - 3.1).abs() < 1e-14);
        for sample in 0..3 {
            let expected: f64 = (0..3).map(|k| rows[sample * 3 + k] * beta[k]).sum();
            let actual = effect.tested[sample] * tested
                + (0..2)
                    .map(|k| effect.nuisance[sample * 2 + k] * nuisance[k] / std::f64::consts::LN_2)
                    .sum::<f64>();
            assert!((actual - expected).abs() < 1e-14);
        }
    }

    #[test]
    fn samples_are_grouped_by_design_row() {
        let rows = vec![1.0, 0.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 0.0];
        let design = DesignMatrix::from_row_major(5, 2, rows, None).unwrap();
        let effect = TestedEffect::new(&design, &[0.0, 1.0]).unwrap();
        assert_eq!(effect.order, [0, 2, 4, 1, 3]);
        assert_eq!(effect.members, [0..3, 3..5]);
        assert_eq!(effect.tested, [0.0, 1.0]);
        assert_eq!(effect.nuisance, [1.0, 1.0]);
    }

    #[test]
    fn unusable_contrasts_are_errors() {
        let design = DesignMatrix::from_row_major(2, 2, vec![1.0, 0.0, 1.0, 1.0], None).unwrap();
        for contrast in [vec![0.0, 0.0], vec![1.0], vec![f64::NAN, 1.0]] {
            assert!(TestedEffect::new(&design, &contrast).is_err());
        }
    }
}
