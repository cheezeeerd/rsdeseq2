//! Effective transcript lengths as normalization factors.
use crate::errors::{DeseqError, ErrorKind, Requirement, invalid_dimensions, invalid_parameter};
use crate::matrix::{CountMatrix, RowMajorMatrix, try_alloc_matrix};
use crate::normalization::estimate_size_factors_beside_factors;
use crate::numeric::math::ProfileMath;
use crate::options::SizeFactorMethod;
use rayon::prelude::*;

/// Fewest rows worth a task of their own.
const MIN_ROWS: usize = 1024;

/// Largest difference between an annotated and an effective length that marks
/// the effective length as not estimated.
const NOT_ESTIMATED: f64 = 0.5;

/// How a transcript's effective length varies over the samples.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct LengthStatistics {
    /// Geometric mean over the samples.
    pub average: f64,
    /// Largest divided by smallest.
    pub max_to_min: f64,
}

/// Replace effective lengths that the quantification tool could not estimate.
///
/// For a transcript too short for the fragment length distribution of a
/// sample, Salmon and kallisto report the annotated length. Such a value is
/// replaced by the smallest estimated effective length of the transcript in
/// the other samples. A transcript without any estimate keeps its lengths,
/// which are equal and so leave the normalization factors unchanged.
pub fn impute_effective_lengths(
    effective: &mut RowMajorMatrix<f64>,
    annotated: &[f64],
) -> Result<(), DeseqError> {
    if annotated.len() != effective.n_rows() {
        return Err(invalid_dimensions(
            "annotated transcript lengths",
            effective.n_rows(),
            annotated.len(),
        ));
    }
    validate_lengths(effective)?;
    let samples = effective.n_cols();
    for (row, &length) in effective
        .as_mut_slice()
        .chunks_exact_mut(samples)
        .zip(annotated)
    {
        let missing = |value: f64| length - value < NOT_ESTIMATED;
        let smallest = row
            .iter()
            .copied()
            .filter(|&value| !missing(value))
            .fold(f64::INFINITY, f64::min);
        if smallest.is_finite() {
            for value in row.iter_mut().filter(|value| missing(**value)) {
                *value = smallest;
            }
        }
    }
    Ok(())
}

/// Average and range of each transcript's effective length.
pub fn length_statistics(
    effective: &RowMajorMatrix<f64>,
) -> Result<Vec<LengthStatistics>, DeseqError> {
    validate_lengths(effective)?;
    Ok(effective
        .as_slice()
        .par_chunks_exact(effective.n_cols())
        .with_min_len(MIN_ROWS)
        .map(|row| {
            let (low, high) = row
                .iter()
                .fold((f64::INFINITY, 0.0_f64), |(low, high), &value| {
                    (low.min(value), high.max(value))
                });
            LengthStatistics {
                average: geometric_mean(row),
                max_to_min: high / low,
            }
        })
        .collect())
}

/// Normalization factors that control for effective length and library size.
///
/// This is DESeq2's treatment of tximport's `avgTxLength`: lengths are divided
/// by their geometric mean over the samples, size factors are estimated from
/// the counts divided by these relative lengths, and the products are scaled
/// to a geometric mean of 1 in each row.
pub fn length_normalization_factors(
    counts: &CountMatrix,
    effective: &RowMajorMatrix<f64>,
    method: SizeFactorMethod,
    control_genes: Option<&[usize]>,
) -> Result<RowMajorMatrix<f64>, DeseqError> {
    validate_lengths(effective)?;
    let (rows, samples) = (effective.n_rows(), effective.n_cols());
    let mut relative = try_alloc_matrix(rows, samples, "relative lengths")?;
    relative.extend_from_slice(effective.as_slice());
    let mut factors = RowMajorMatrix::from_row_major(rows, samples, relative)?;
    factors
        .as_mut_slice()
        .par_chunks_exact_mut(samples)
        .with_min_len(MIN_ROWS)
        .for_each(divide_by_geometric_mean);
    let size_factors =
        estimate_size_factors_beside_factors(counts, &factors, method, control_genes)?;
    factors
        .as_mut_slice()
        .par_chunks_exact_mut(samples)
        .with_min_len(MIN_ROWS)
        .for_each(|row| {
            for (value, size_factor) in row.iter_mut().zip(&size_factors) {
                *value *= size_factor;
            }
            divide_by_geometric_mean(row);
        });
    Ok(factors)
}

fn divide_by_geometric_mean(row: &mut [f64]) {
    let mean = geometric_mean(row);
    for value in row {
        *value /= mean;
    }
}

fn geometric_mean(row: &[f64]) -> f64 {
    // Neumaier's sum stands in for the extended precision of rowMeans().
    let (mut sum, mut correction) = (0.0_f64, 0.0_f64);
    for value in row {
        let term = value.ln_p();
        let next = sum + term;
        correction += if sum.abs() >= term.abs() {
            (sum - next) + term
        } else {
            (term - next) + sum
        };
        sum = next;
    }
    ((sum + correction) / row.len() as f64).exp_p()
}

fn validate_lengths(lengths: &RowMajorMatrix<f64>) -> Result<(), DeseqError> {
    match lengths
        .as_slice()
        .iter()
        .position(|value| !value.is_finite() || *value <= 0.0)
    {
        Some(index) => Err(invalid_parameter(
            ErrorKind::Normalization,
            format!(
                "effective length at transcript {}, sample {}",
                index / lengths.n_cols(),
                index % lengths.n_cols()
            ),
            Requirement::FiniteAndPositive,
        )),
        None => Ok(()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unestimated_lengths_take_the_smallest_estimate() {
        let mut lengths =
            RowMajorMatrix::from_row_major(2, 3, vec![100.0, 40.0, 60.0, 90.0, 90.0, 90.0])
                .unwrap();
        impute_effective_lengths(&mut lengths, &[100.0, 90.0]).unwrap();
        assert_eq!(lengths.as_slice(), [40.0, 40.0, 60.0, 90.0, 90.0, 90.0]);
        let statistics = length_statistics(&lengths).unwrap();
        assert_eq!(statistics[0].max_to_min, 1.5);
        assert!((statistics[1].average - 90.0).abs() < 1e-12);
    }

    #[test]
    fn factors_have_unit_geometric_means_and_ignore_the_length_scale() {
        let counts = CountMatrix::from_row_major_u32(3, 2, vec![10, 20, 30, 66, 5, 9]).unwrap();
        let lengths = vec![100.0, 200.0, 50.0, 50.0, 80.0, 40.0];
        let fit = |values: Vec<f64>| {
            let lengths = RowMajorMatrix::from_row_major(3, 2, values).unwrap();
            length_normalization_factors(&counts, &lengths, SizeFactorMethod::Ratio, None).unwrap()
        };
        let factors = fit(lengths.clone());
        let longer = fit(lengths.iter().map(|value| 8.0 * value).collect());
        for (a, b) in factors.as_slice().iter().zip(longer.as_slice()) {
            assert!((a / b - 1.0).abs() < 1e-14);
        }
        for row in factors.as_slice().as_chunks::<2>().0 {
            assert!((row[0] * row[1] - 1.0).abs() < 1e-14);
        }
        // The second row has equal lengths, so its ratio is that of the size factors.
        let size_ratio = factors.as_slice()[3] / factors.as_slice()[2];
        assert!((factors.as_slice()[1] / factors.as_slice()[0] / size_ratio - 2.0).abs() < 1e-13);
    }

    #[test]
    fn zero_lengths_are_rejected() {
        let zero = RowMajorMatrix::from_row_major(1, 2, vec![0.0, 1.0]).unwrap();
        assert!(length_statistics(&zero).is_err());
        assert!(impute_effective_lengths(&mut zero.clone(), &[5.0]).is_err());
    }
}
