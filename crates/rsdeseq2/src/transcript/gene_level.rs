//! Transcript quantifications summarized to genes.
use super::FeatureGroups;
use crate::errors::{DeseqError, invalid_dimensions, validate_matrix_shape};
use crate::matrix::{RowMajorMatrix, try_alloc_matrix};

/// Sum the rows of each gene's transcripts, in input order.
pub fn sum_by_group(
    values: &RowMajorMatrix<f64>,
    groups: &FeatureGroups,
) -> Result<RowMajorMatrix<f64>, DeseqError> {
    validate_groups(values, groups)?;
    let samples = values.n_cols();
    let mut sums = try_alloc_matrix(groups.n_groups(), samples, "gene sums")?;
    for group in 0..groups.n_groups() {
        let start = sums.len();
        sums.resize(start + samples, 0.0);
        for &member in groups.members(group) {
            for (sum, value) in sums[start..].iter_mut().zip(values.row(member)?) {
                *sum += value;
            }
        }
    }
    Ok(RowMajorMatrix::from_row_major(
        groups.n_groups(),
        samples,
        sums,
    )?)
}

/// Transcripts per million from counts and effective lengths.
pub fn transcript_abundance(
    counts: &RowMajorMatrix<f64>,
    effective: &RowMajorMatrix<f64>,
) -> Result<RowMajorMatrix<f64>, DeseqError> {
    validate_matrix_shape(
        "effective lengths",
        (counts.n_rows(), counts.n_cols()),
        (effective.n_rows(), effective.n_cols()),
    )?;
    let samples = counts.n_cols();
    let mut values = counts
        .as_slice()
        .iter()
        .zip(effective.as_slice())
        .map(|(count, length)| count / length)
        .collect::<Vec<_>>();
    let mut totals = vec![0.0_f64; samples];
    for row in values.chunks_exact(samples) {
        for (total, value) in totals.iter_mut().zip(row) {
            *total += value;
        }
    }
    for row in values.chunks_exact_mut(samples) {
        for (value, total) in row.iter_mut().zip(&totals) {
            if *total > 0.0 {
                *value *= 1e6 / total;
            }
        }
    }
    Ok(RowMajorMatrix::from_row_major(
        counts.n_rows(),
        samples,
        values,
    )?)
}

/// Average effective length of each gene in each sample.
///
/// The transcripts are weighted by their abundance in the sample (Soneson,
/// Love and Robinson 2015). In a sample where the gene is not detected, the
/// weights are the mean abundances over all samples, and for a gene never
/// detected the average is unweighted.
pub fn gene_effective_lengths(
    effective: &RowMajorMatrix<f64>,
    abundance: &RowMajorMatrix<f64>,
    groups: &FeatureGroups,
) -> Result<RowMajorMatrix<f64>, DeseqError> {
    validate_groups(effective, groups)?;
    validate_matrix_shape(
        "transcript abundances",
        (effective.n_rows(), effective.n_cols()),
        (abundance.n_rows(), abundance.n_cols()),
    )?;
    let samples = effective.n_cols();
    let mut lengths = try_alloc_matrix(groups.n_groups(), samples, "gene lengths")?;
    for group in 0..groups.n_groups() {
        let members = groups.members(group);
        for sample in 0..samples {
            let average = |weight: &dyn Fn(usize) -> f64| {
                let (sum, total) = members.iter().fold((0.0, 0.0), |(sum, total), &member| {
                    let weight = weight(member);
                    let length = effective.as_slice()[member * samples + sample];
                    (sum + weight * length, total + weight)
                });
                (total > 0.0).then_some(sum / total)
            };
            let cell = |member: usize| abundance.as_slice()[member * samples + sample];
            let row_total = |member: usize| {
                abundance.as_slice()[member * samples..(member + 1) * samples]
                    .iter()
                    .sum()
            };
            let length = average(&cell)
                .or_else(|| average(&row_total))
                .or_else(|| average(&|_| 1.0));
            lengths.push(length.unwrap_or(1.0));
        }
    }
    Ok(RowMajorMatrix::from_row_major(
        groups.n_groups(),
        samples,
        lengths,
    )?)
}

fn validate_groups(values: &RowMajorMatrix<f64>, groups: &FeatureGroups) -> Result<(), DeseqError> {
    if values.n_rows() != groups.n_features() {
        return Err(invalid_dimensions(
            "transcripts in the gene map",
            values.n_rows(),
            groups.n_features(),
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn genes_sum_counts_and_average_lengths_by_abundance() {
        let groups = FeatureGroups::from_labels(&[Some("a"), Some("b"), Some("a"), None]).unwrap();
        let matrix = |values: Vec<f64>| RowMajorMatrix::from_row_major(4, 2, values).unwrap();
        let counts = matrix(vec![10.0, 0.0, 5.0, 5.0, 30.0, 0.0, 1.0, 1.0]);
        let sums = sum_by_group(&counts, &groups).unwrap();
        assert_eq!(sums.as_slice(), [40.0, 0.0, 5.0, 5.0]);
        let lengths = matrix(vec![100.0, 200.0, 50.0, 50.0, 300.0, 400.0, 10.0, 10.0]);
        let abundance = matrix(vec![1.0, 0.0, 0.0, 0.0, 3.0, 0.0, 1.0, 1.0]);
        let genes = gene_effective_lengths(&lengths, &abundance, &groups).unwrap();
        assert_eq!(genes.as_slice(), [250.0, 350.0, 50.0, 50.0]);
    }

    #[test]
    fn abundances_sum_to_a_million() {
        let counts = RowMajorMatrix::from_row_major(2, 1, vec![10.0, 30.0]).unwrap();
        let lengths = RowMajorMatrix::from_row_major(2, 1, vec![100.0, 100.0]).unwrap();
        let tpm = transcript_abundance(&counts, &lengths).unwrap();
        assert_eq!(tpm.as_slice(), [250_000.0, 750_000.0]);
    }
}
