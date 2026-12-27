//! The tested contrast as one design column.
use crate::design::DesignMatrix;
use crate::errors::{DeseqError, invalid_dimensions, invalid_options};

/// Design rewritten so that its first coefficient is the tested effect.
///
/// For a contrast `c` with largest entry `c[j]`, the coefficient `b[j]` is
/// replaced by `e = c'b`: `b[j] = (e - sum(c[k] b[k])) / c[j]`. The column of
/// `e` is then `X[j] / c[j]` and column `k` becomes `X[k] - X[j] c[k] / c[j]`.
pub(super) struct TestedEffect {
    pub(super) samples: usize,
    /// Number of the other coefficients.
    pub(super) others: usize,
    /// Column of the tested effect.
    pub(super) tested: Vec<f64>,
    /// Other columns, one row per sample.
    pub(super) nuisance: Vec<f64>,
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
        let mut tested = Vec::with_capacity(samples);
        let mut nuisance = Vec::with_capacity(samples * (coefficients - 1));
        for sample in 0..samples {
            let row = design.matrix().row(sample)?;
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
            contrast: contrast.to_vec(),
            pivot,
        })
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
    fn unusable_contrasts_are_errors() {
        let design = DesignMatrix::from_row_major(2, 2, vec![1.0, 0.0, 1.0, 1.0], None).unwrap();
        for contrast in [vec![0.0, 0.0], vec![1.0], vec![f64::NAN, 1.0]] {
            assert!(TestedEffect::new(&design, &contrast).is_err());
        }
    }
}
