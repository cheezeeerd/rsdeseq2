//! Transcript-level exports: overdispersion, divided counts, length factors
//! and usage tests. Every calculation is in the standalone core.
use super::*;
use rsdeseq2::transcript::{
    FeatureGroups, MatrixResamples, ResampleKind, ResampleSummary, RtaAccumulator, UsageInput,
    UsageMethod, UsageOptions, UsageStatus, differential_usage, divided_counts,
    length_normalization_factors,
};

/// # Safety
/// `matrices` holds S pointers, each to F×`resamples[s]` readable doubles, and
/// `resamples` S sizes. Outputs are distinct: three F-double arrays and one
/// double. C keeps the inputs alive throughout this synchronous call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rsdeseq2_r_rta_overdispersion(
    features: usize,
    samples: usize,
    matrices: *const *const f64,
    resamples: *const usize,
    gibbs: i32,
    missing: f64,
    overdispersion: *mut f64,
    raw: *mut f64,
    df: *mut f64,
    prior: *mut f64,
) -> i32 {
    run_backend(|| {
        let kind = if gibbs == 0 {
            ResampleKind::Bootstrap
        } else {
            ResampleKind::Gibbs
        };
        // SAFETY: the C caller passes a readable buffer of these dimensions that stays valid for this call (see the export's safety contract).
        let matrices = unsafe { input_slice(matrices, samples, "resample matrices")? };
        // SAFETY: the C caller passes a readable buffer of these dimensions that stays valid for this call (see the export's safety contract).
        let resamples = unsafe { input_slice(resamples, samples, "resample numbers")? };
        let mut rta = RtaAccumulator::new(features);
        for (&matrix, &count) in matrices.iter().zip(resamples) {
            let length = features
                .checked_mul(count)
                .ok_or("resample dimensions overflow")?;
            // SAFETY: the C caller passes a readable buffer of these dimensions that stays valid for this call (see the export's safety contract).
            let values = unsafe { input_slice(matrix, length, "resamples")? };
            // One column per resample, so the column-major matrix is in order.
            let mut source =
                MatrixResamples::new(values, features, kind).map_err(|e| e.to_string())?;
            let summary = ResampleSummary::from_source(&mut source, None);
            rta.add(&summary.map_err(|e| e.to_string())?)
                .map_err(|e| e.to_string())?;
        }
        let result = rta.finish().map_err(|e| e.to_string())?;
        // SAFETY: the C caller passes a writable buffer of this length, uniquely borrowed for this call (see the export's safety contract).
        let overdispersion = unsafe { output_slice(overdispersion, features, "overdispersion")? };
        overdispersion.write_copy_of_slice(&result.overdispersion);
        // SAFETY: the C caller passes a writable buffer of this length, uniquely borrowed for this call (see the export's safety contract).
        let raw = unsafe { output_slice(raw, features, "raw overdispersion")? };
        // SAFETY: the C caller passes a writable buffer of this length, uniquely borrowed for this call (see the export's safety contract).
        let df = unsafe { output_slice(df, features, "overdispersion df")? };
        for feature in 0..features {
            raw[feature].write(result.raw[feature].unwrap_or(missing));
            df[feature].write(result.df[feature] as f64);
        }
        // SAFETY: the C caller passes a writable buffer of this length, uniquely borrowed for this call (see the export's safety contract).
        let prior = unsafe { output_slice(prior, 1, "overdispersion prior")? };
        prior[0].write(result.prior);
        Ok(())
    })
}

/// # Safety
/// Counts reference F×N readable doubles, overdispersions F, and the distinct
/// output F×N writable doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rsdeseq2_r_divided_counts(
    features: usize,
    samples: usize,
    counts: *const f64,
    overdispersion: *const f64,
    output: *mut f64,
) -> i32 {
    run_backend(|| {
        // SAFETY: the C caller passes a readable buffer of these dimensions that stays valid for this call (see the export's safety contract).
        let counts = unsafe { row_major_from_column_major(features, samples, counts)? };
        // SAFETY: the C caller passes a readable buffer of these dimensions that stays valid for this call (see the export's safety contract).
        let scale = unsafe { input_slice(overdispersion, features, "overdispersion")? };
        let divided = divided_counts(&counts, scale, None, None).map_err(|e| e.to_string())?;
        let length = features
            .checked_mul(samples)
            .ok_or("count dimensions overflow")?;
        // SAFETY: the C caller passes a writable buffer of this length, uniquely borrowed for this call (see the export's safety contract).
        copy_counts_to_r(&divided, unsafe {
            output_slice(output, length, "divided counts")?
        })
    })
}

/// # Safety
/// Counts and lengths reference F×N readable doubles and the distinct output
/// F×N writable doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rsdeseq2_r_length_factors(
    features: usize,
    samples: usize,
    counts: *const f64,
    lengths: *const f64,
    poscounts: i32,
    output: *mut f64,
) -> i32 {
    run_backend(|| {
        // SAFETY: the C caller passes a readable buffer of these dimensions that stays valid for this call (see the export's safety contract).
        let counts = unsafe { counts_from_r(features, samples, counts)? };
        // SAFETY: the C caller passes a readable buffer of these dimensions that stays valid for this call (see the export's safety contract).
        let lengths = unsafe { row_major_from_column_major(features, samples, lengths)? };
        let method = if poscounts == 0 {
            SizeFactorMethod::Ratio
        } else {
            SizeFactorMethod::PosCounts
        };
        let factors = length_normalization_factors(&counts, &lengths, method, None)
            .map_err(|e| e.to_string())?;
        // SAFETY: the C caller passes a writable buffer of this length, uniquely borrowed for this call (see the export's safety contract).
        unsafe { copy_matrix_to_r(&factors, output) }
    })
}

/// # Safety
/// Counts, optional factors and optional weights reference F×N doubles, the
/// design N×P, size factors N, coefficients F×P, the contrast P, dispersions
/// and base means F doubles. `gene` holds F integers from 1 to G, or 0 for no
/// gene. Outputs are distinct: F×4 and G×7 doubles, F×2 and G×2 integers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rsdeseq2_r_usage(
    features: usize,
    samples: usize,
    coefficients: usize,
    genes: usize,
    counts: *const f64,
    design: *const f64,
    size_factors: *const f64,
    normalization_factors: *const f64,
    weights: *const f64,
    dispersions: *const f64,
    beta: *const f64,
    base_mean: *const f64,
    gene: *const i32,
    contrast: *const f64,
    exact_limit: usize,
    threads: usize,
    missing: f64,
    transcript_values: *mut f64,
    transcript_codes: *mut i32,
    gene_values: *mut f64,
    gene_codes: *mut i32,
) -> i32 {
    run_backend(|| {
        // SAFETY: the C caller passes a readable buffer of these dimensions that stays valid for this call (see the export's safety contract).
        let counts = unsafe { counts_from_r(features, samples, counts)? };
        // SAFETY: the C caller passes a readable buffer of these dimensions that stays valid for this call (see the export's safety contract).
        let design = unsafe { row_major_from_column_major(samples, coefficients, design)? };
        let design =
            DesignMatrix::from_row_major(samples, coefficients, design.into_values(), None)
                .map_err(|e| e.to_string())?;
        // SAFETY: the C caller passes a readable buffer of these dimensions that stays valid for this call (see the export's safety contract).
        let beta = unsafe { row_major_from_column_major(features, coefficients, beta)? };
        let factors = if normalization_factors.is_null() {
            None
        } else {
            // SAFETY: the C caller passes a readable buffer of these dimensions that stays valid for this call (see the export's safety contract).
            Some(unsafe { row_major_from_column_major(features, samples, normalization_factors)? })
        };
        let offsets = match &factors {
            Some(factors) => Offsets::PerCell(factors),
            // SAFETY: the C caller passes a readable buffer of these dimensions that stays valid for this call (see the export's safety contract).
            None => {
                // SAFETY: the C caller passes a readable buffer of these dimensions that stays valid for this call (see the export's safety contract).
                let factors = unsafe { input_slice(size_factors, samples, "size factors")? };
                Offsets::PerSample(factors)
            }
        };
        let weights = if weights.is_null() {
            None
        } else {
            // SAFETY: the C caller passes a readable buffer of these dimensions that stays valid for this call (see the export's safety contract).
            let weights = unsafe { row_major_from_column_major(features, samples, weights)? };
            let prepared = preprocess_observation_weights(&weights, &design);
            Some(prepared.map_err(|e| e.to_string())?.weights)
        };
        // SAFETY: the C caller passes a readable buffer of these dimensions that stays valid for this call (see the export's safety contract).
        let dispersions = unsafe { input_slice(dispersions, features, "dispersions")? };
        // SAFETY: the C caller passes a readable buffer of these dimensions that stays valid for this call (see the export's safety contract).
        let base_mean = unsafe { input_slice(base_mean, features, "base means")? };
        // SAFETY: the C caller passes a readable buffer of these dimensions that stays valid for this call (see the export's safety contract).
        let gene = unsafe { input_slice(gene, features, "gene index")? };
        // SAFETY: the C caller passes a readable buffer of these dimensions that stays valid for this call (see the export's safety contract).
        let contrast = unsafe { input_slice(contrast, coefficients, "contrast")? };
        let groups = FeatureGroups::from_indices(
            gene.iter()
                .map(|&gene| {
                    usize::try_from(gene)
                        .ok()
                        .and_then(|gene| gene.checked_sub(1))
                })
                .collect(),
            (1..=genes).map(|gene| gene.to_string()).collect(),
        )
        .map_err(|e| e.to_string())?;
        let mut glm = GlmInput::new(&counts, offsets, dispersions);
        if let Some(weights) = &weights {
            glm = glm.weights(weights);
        }
        let input = UsageInput::new(glm, &design, &beta, base_mean);
        let options = UsageOptions::contrast(contrast.to_vec()).exact_limit(exact_limit);
        let results = DeseqBuilder::new()
            .threads(threads.max(1))
            .with_execution_context(|| differential_usage(input, &groups, &options))
            .and_then(|results| results)
            .map_err(|e| e.to_string())?;

        let status = |status| match status {
            UsageStatus::Tested => 1,
            UsageStatus::NoGene => 2,
            UsageStatus::NotFitted => 3,
            UsageStatus::SingleTranscript => 4,
            _ => 5,
        };
        let cells = |rows: usize, columns: usize| {
            rows.checked_mul(columns)
                .ok_or("usage table dimensions overflow")
        };
        // SAFETY: the C caller passes a writable buffer of this length, uniquely borrowed for this call (see the export's safety contract).
        let values =
            unsafe { output_slice(transcript_values, cells(features, 4)?, "transcript table")? };
        // SAFETY: the C caller passes a writable buffer of this length, uniquely borrowed for this call (see the export's safety contract).
        let codes =
            unsafe { output_slice(transcript_codes, cells(features, 2)?, "transcript codes")? };
        for (index, row) in results.transcripts.iter().enumerate() {
            let columns = [row.log2_fold_change, row.stat, row.pvalue, row.padj];
            for (column, value) in columns.into_iter().enumerate() {
                values[index + column * features].write(value.unwrap_or(missing));
            }
            codes[index].write(match row.method {
                Some(UsageMethod::Exact) => 1,
                Some(UsageMethod::Approximate) => 2,
                Some(UsageMethod::Pair) => 3,
                _ => 0,
            });
            codes[index + features].write(status(row.status));
        }
        // SAFETY: the C caller passes a writable buffer of this length, uniquely borrowed for this call (see the export's safety contract).
        let values = unsafe { output_slice(gene_values, cells(genes, 7)?, "gene table")? };
        // SAFETY: the C caller passes a writable buffer of this length, uniquely borrowed for this call (see the export's safety contract).
        let codes = unsafe { output_slice(gene_codes, cells(genes, 2)?, "gene codes")? };
        for (index, row) in results.genes.iter().enumerate() {
            let columns = [
                row.stat,
                row.df.map(|df| df as f64),
                row.pvalue,
                row.padj,
                row.simes_pvalue,
                row.simes_padj,
                row.bonferroni_pvalue,
            ];
            for (column, value) in columns.into_iter().enumerate() {
                values[index + column * genes].write(value.unwrap_or(missing));
            }
            codes[index].write(i32::try_from(row.n_transcripts).map_err(|e| e.to_string())?);
            codes[index + genes].write(status(row.status));
        }
        Ok(())
    })
}
