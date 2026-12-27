//! Differential transcript usage from nested negative-binomial models.
//!
//! For the transcripts of one gene, the null model gives all of them the same
//! tested effect; the alternative gives each its own. All other coefficients
//! and the dispersions belong to the transcript. Twice the difference of the
//! log likelihoods is referred to a chi-square distribution, as in DESeq2's
//! likelihood-ratio test. A second set of tests compares each transcript with
//! the shared effect of the others.

mod gene;
mod reparam;
mod shared_fit;
mod summary;

use super::FeatureGroups;
use crate::core::{CountMatrix, DeseqFit};
use crate::design::DesignMatrix;
use crate::errors::{
    DeseqError, ErrorKind, invalid_dimensions, invalid_options, missing_prerequisite,
    validate_matrix_shape,
};
use crate::glm::GlmInput;
use crate::matrix::RowMajorMatrix;
use gene::{GeneOutput, GeneScratch, log_size_factors, test_gene};
use rayon::prelude::*;
use reparam::TestedEffect;

/// Data of the transcript-level fit that the usage tests build on.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct UsageInput<'a> {
    /// Counts, offsets, final dispersions and optional observation weights.
    /// Transcripts without a finite positive dispersion are left out.
    pub glm: GlmInput<'a>,
    /// Design of the transcript-level fit.
    pub design: &'a DesignMatrix,
    /// Fitted log2 coefficients, used as starting values.
    pub beta: &'a RowMajorMatrix<f64>,
    /// Mean of normalized counts, copied to the results.
    pub base_mean: &'a [f64],
}

impl<'a> UsageInput<'a> {
    /// Describe a transcript-level fit.
    pub fn new(
        glm: GlmInput<'a>,
        design: &'a DesignMatrix,
        beta: &'a RowMajorMatrix<f64>,
        base_mean: &'a [f64],
    ) -> Self {
        Self {
            glm,
            design,
            beta,
            base_mean,
        }
    }
}

/// Options of the usage tests.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct UsageOptions {
    /// Tested effect as a numeric contrast of the design coefficients.
    pub contrast: Vec<f64>,
    /// Largest number of transcripts for which the transcript tests refit the
    /// gene without each transcript. Larger genes use the shared effect of all
    /// transcripts in its place.
    pub exact_limit: usize,
    /// Newton iterations allowed for one fit.
    pub max_iterations: usize,
}

impl UsageOptions {
    /// Default limit for exact transcript tests.
    pub const DEFAULT_EXACT_LIMIT: usize = 10;

    /// Test a numeric contrast with the default limits.
    pub fn contrast(contrast: Vec<f64>) -> Self {
        Self {
            contrast,
            exact_limit: Self::DEFAULT_EXACT_LIMIT,
            max_iterations: 100,
        }
    }

    /// Test one design coefficient with the default limits.
    pub fn coefficient(index: usize, n_coefficients: usize) -> Result<Self, DeseqError> {
        if index >= n_coefficients {
            return Err(invalid_dimensions(
                "usage coefficient index",
                n_coefficients,
                index,
            ));
        }
        let mut contrast = vec![0.0; n_coefficients];
        contrast[index] = 1.0;
        Ok(Self::contrast(contrast))
    }

    /// Set [`Self::exact_limit`].
    pub fn exact_limit(mut self, limit: usize) -> Self {
        self.exact_limit = limit;
        self
    }
}

/// How a transcript test was calculated.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[non_exhaustive]
pub enum UsageMethod {
    /// The gene was refitted without the transcript.
    Exact,
    /// The shared effect of all transcripts stood in for that of the others.
    Approximate,
    /// The gene has two transcripts, so both tests equal the gene test.
    Pair,
}

impl UsageMethod {
    /// Lower-case label.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Exact => "exact",
            Self::Approximate => "approximate",
            Self::Pair => "pair",
        }
    }
}

/// Whether a transcript or gene was tested, and if not, why.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
#[non_exhaustive]
pub enum UsageStatus {
    /// Tested.
    Tested,
    /// The transcript has no gene in the map.
    NoGene,
    /// The transcript has no counts or no dispersion; the gene is tested
    /// without it.
    #[default]
    NotFitted,
    /// The gene has fewer than two transcripts with a fit.
    SingleTranscript,
    /// A fit did not converge.
    NotConverged,
}

impl UsageStatus {
    /// Label used in result tables.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Tested => "tested",
            Self::NoGene => "noGene",
            Self::NotFitted => "notFitted",
            Self::SingleTranscript => "singleTranscript",
            Self::NotConverged => "notConverged",
        }
    }
}

/// Usage test of one transcript.
#[derive(Clone, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct TranscriptUsageRow {
    /// Row of the count matrix.
    pub transcript: usize,
    /// Index into [`FeatureGroups::names`].
    pub gene: Option<usize>,
    /// Mean of normalized counts.
    pub base_mean: f64,
    /// Log2 fold change minus the shared log2 fold change of the gene's other
    /// transcripts.
    pub log2_fold_change: Option<f64>,
    /// Likelihood-ratio statistic with one degree of freedom.
    pub stat: Option<f64>,
    /// Chi-square p-value.
    pub pvalue: Option<f64>,
    /// Benjamini-Hochberg adjustment over all tested transcripts.
    pub padj: Option<f64>,
    /// How the test was calculated.
    pub method: Option<UsageMethod>,
    /// Whether and why it was not tested.
    pub status: UsageStatus,
}

/// Usage tests of one gene.
#[derive(Clone, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct GeneUsageRow {
    /// Index into [`FeatureGroups::names`].
    pub gene: usize,
    /// Number of transcripts tested together.
    pub n_transcripts: usize,
    /// Likelihood-ratio statistic of equal effects.
    pub stat: Option<f64>,
    /// Degrees of freedom, one less than the number of transcripts.
    pub df: Option<usize>,
    /// Chi-square p-value.
    pub pvalue: Option<f64>,
    /// Benjamini-Hochberg adjustment over all tested genes.
    pub padj: Option<f64>,
    /// Simes combination of the transcript p-values.
    pub simes_pvalue: Option<f64>,
    /// Benjamini-Hochberg adjustment of the Simes p-values.
    pub simes_padj: Option<f64>,
    /// Smallest transcript p-value times the number of transcripts. The tests
    /// of a pair are the same, so theirs is not multiplied.
    pub bonferroni_pvalue: Option<f64>,
    /// Whether and why it was not tested.
    pub status: UsageStatus,
}

/// Usage tables in input order.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct UsageResults {
    /// One row per row of the count matrix.
    pub transcripts: Vec<TranscriptUsageRow>,
    /// One row per gene.
    pub genes: Vec<GeneUsageRow>,
}

/// Test differential transcript usage.
///
/// Genes are independent, so the tables do not depend on the number of
/// workers of the current Rayon pool.
pub fn differential_usage(
    input: UsageInput<'_>,
    groups: &FeatureGroups,
    options: &UsageOptions,
) -> Result<UsageResults, DeseqError> {
    validate(input, groups, options)?;
    let effect = TestedEffect::new(input.design, &options.contrast)?;
    let log_size_factors = log_size_factors(input.glm.offsets);
    let outputs = (0..groups.n_groups())
        .into_par_iter()
        .map_init(GeneScratch::default, |scratch, group| {
            let members = groups.members(group);
            test_gene(
                input,
                &effect,
                log_size_factors.as_deref(),
                members,
                options,
                scratch,
            )
        })
        .collect::<Result<Vec<GeneOutput>, _>>()?;
    summary::assemble(input, groups, outputs)
}

fn validate(
    input: UsageInput<'_>,
    groups: &FeatureGroups,
    options: &UsageOptions,
) -> Result<(), DeseqError> {
    let counts = input.glm.counts;
    let (rows, samples) = (counts.n_genes(), counts.n_samples());
    let coefficients = input.design.n_coefficients();
    for (context, expected, actual) in [
        ("transcripts in the gene map", rows, groups.n_features()),
        ("usage design samples", samples, input.design.n_samples()),
        ("usage dispersions", rows, input.glm.dispersions.len()),
        ("usage base means", rows, input.base_mean.len()),
    ] {
        if expected != actual {
            return Err(invalid_dimensions(context, expected, actual));
        }
    }
    validate_matrix_shape(
        "usage coefficients",
        (rows, coefficients),
        (input.beta.n_rows(), input.beta.n_cols()),
    )?;
    if let Some(weights) = input.glm.weights {
        validate_matrix_shape(
            "usage weights",
            (rows, samples),
            (weights.n_rows(), weights.n_cols()),
        )?;
        if weights
            .as_slice()
            .iter()
            .any(|weight| !weight.is_finite() || *weight < 0.0)
        {
            return Err(invalid_options(
                "observation weights must be finite and non-negative",
            ));
        }
    }
    match input.glm.offsets {
        crate::normalization::Offsets::PerSample(factors) => {
            crate::normalization::validate_size_factors(factors, samples)?;
        }
        crate::normalization::Offsets::PerCell(factors) => {
            crate::normalization::validate_normalization_factors(counts, factors)?;
        }
    }
    input.design.validate_full_rank("usage")?;
    if options.max_iterations == 0 {
        return Err(invalid_options("max_iterations must be positive"));
    }
    Ok(())
}

impl DeseqFit {
    /// Test whether the transcripts of each gene share the tested effect.
    ///
    /// `counts` must be the matrix this fit was made from, with one row per
    /// transcript. Fit without Cook's replacement, so that counts, dispersions
    /// and coefficients belong together.
    pub fn differential_usage(
        &self,
        counts: &CountMatrix,
        groups: &FeatureGroups,
        options: &UsageOptions,
    ) -> Result<UsageResults, DeseqError> {
        let missing = |what| missing_prerequisite(ErrorKind::Options, "a usage test", what);
        let design = self.design.as_ref().ok_or_else(|| missing("a design"))?;
        let beta = self.beta.as_ref().ok_or_else(|| missing("coefficients"))?;
        let dispersions = self
            .dispersion
            .as_deref()
            .ok_or_else(|| missing("final dispersions"))?;
        differential_usage(
            UsageInput {
                glm: GlmInput {
                    counts,
                    offsets: self.offsets(),
                    dispersions,
                    weights: self.observation_weights.as_ref(),
                },
                design,
                beta,
                base_mean: &self.base_mean,
            },
            groups,
            options,
        )
    }
}
