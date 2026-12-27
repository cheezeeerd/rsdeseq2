//! Counts divided by the read-to-transcript ambiguity overdispersion.
use crate::errors::{DeseqError, invalid_dimensions};
use crate::matrix::{CountMatrix, RowMajorMatrix, try_alloc_matrix};

/// Divide each transcript's counts by its overdispersion.
///
/// If a count has variance `overdispersion * mean + dispersion * mean^2`, the
/// divided count has the mean-variance relation of a negative binomial with
/// the same biological dispersion. An observation weight would not do this: it
/// also scales the quadratic term.
pub fn divided_values(
    counts: &RowMajorMatrix<f64>,
    overdispersion: &[f64],
) -> Result<RowMajorMatrix<f64>, DeseqError> {
    if overdispersion.len() != counts.n_rows() {
        return Err(invalid_dimensions(
            "transcript overdispersions",
            counts.n_rows(),
            overdispersion.len(),
        ));
    }
    if let Some(row) = overdispersion
        .iter()
        .position(|value| !value.is_finite() || *value < 1.0)
    {
        return Err(DeseqError::InvalidOptions {
            reason: format!("overdispersion of transcript {row} must be finite and at least 1"),
        });
    }
    let (rows, samples) = (counts.n_rows(), counts.n_cols());
    let mut values = try_alloc_matrix(rows, samples, "divided counts")?;
    for (row, (counts, scale)) in counts
        .as_slice()
        .chunks_exact(samples)
        .zip(overdispersion)
        .enumerate()
    {
        if let Some(sample) = counts
            .iter()
            .position(|value| !value.is_finite() || *value < 0.0)
        {
            return Err(DeseqError::InvalidCounts {
                reason: format!(
                    "estimated count at transcript {row}, sample {sample} must be finite and non-negative"
                ),
            });
        }
        values.extend(counts.iter().map(|count| count / scale));
    }
    Ok(RowMajorMatrix::from_row_major(rows, samples, values)?)
}

/// [`divided_values`] rounded to integers, ready for
/// [`DeseqBuilder`](crate::core::DeseqBuilder).
///
/// Halves round to even, as R's `round()` does.
pub fn divided_counts(
    counts: &RowMajorMatrix<f64>,
    overdispersion: &[f64],
    transcripts: Option<Vec<String>>,
    samples: Option<Vec<String>>,
) -> Result<CountMatrix, DeseqError> {
    let divided = divided_values(counts, overdispersion)?;
    let mut rounded = try_alloc_matrix(divided.n_rows(), divided.n_cols(), "rounded counts")?;
    for (index, value) in divided.as_slice().iter().enumerate() {
        let value = value.round_ties_even();
        if value > f64::from(u32::MAX) {
            return Err(DeseqError::InvalidCounts {
                reason: format!("divided count at index {index} exceeds u32::MAX"),
            });
        }
        rounded.push(value as u32);
    }
    CountMatrix::from_row_major_u32_with_names(
        divided.n_rows(),
        divided.n_cols(),
        rounded,
        transcripts,
        samples,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn counts_are_divided_and_halves_round_to_even() {
        let counts = RowMajorMatrix::from_row_major(2, 3, vec![5.0, 15.0, 0.0, 7.0, 1.0, 3.2]);
        let counts = counts.unwrap();
        let divided = divided_counts(&counts, &[10.0, 1.0], None, None).unwrap();
        assert_eq!(divided.as_slice(), [0, 2, 0, 7, 1, 3]);
    }

    #[test]
    fn invalid_input_is_rejected() {
        let one = |value| RowMajorMatrix::from_row_major(1, 1, vec![value]).unwrap();
        assert!(divided_counts(&one(1.0), &[0.5], None, None).is_err());
        assert!(divided_counts(&one(1.0), &[1.0, 1.0], None, None).is_err());
        assert!(divided_counts(&one(-1.0), &[1.0], None, None).is_err());
        assert!(divided_counts(&one(1e10), &[1.0], None, None).is_err());
    }
}
