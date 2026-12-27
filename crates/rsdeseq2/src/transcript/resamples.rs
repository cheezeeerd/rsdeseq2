//! Technical resamples of one sample, reduced to one statistic per transcript.
use super::FeatureGroups;
use crate::errors::{DeseqError, invalid_dimensions, invalid_options};

/// How the quantification tool drew its resamples.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[non_exhaustive]
pub enum ResampleKind {
    /// Bootstrap resamples of the reads.
    Bootstrap,
    /// Gibbs samples of the posterior distribution.
    Gibbs,
}

impl ResampleKind {
    /// Lower-case label.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Bootstrap => "bootstrap",
            Self::Gibbs => "gibbs",
        }
    }
}

/// The technical resamples of one sample, one at a time.
pub trait ResampleSource {
    /// Number of transcripts in each resample.
    fn n_transcripts(&self) -> usize;
    /// Number of resamples.
    fn n_resamples(&self) -> usize;
    /// How the resamples were drawn.
    fn kind(&self) -> ResampleKind;
    /// Call `visit` once per resample with one count per transcript.
    fn visit(
        &mut self,
        visit: &mut dyn FnMut(&[f64]) -> Result<(), DeseqError>,
    ) -> Result<(), DeseqError>;
}

/// Resamples held in memory, one after the other.
#[derive(Clone, Copy, Debug)]
pub struct MatrixResamples<'a> {
    values: &'a [f64],
    n_transcripts: usize,
    kind: ResampleKind,
}

impl<'a> MatrixResamples<'a> {
    /// Use each run of `n_transcripts` values as one resample.
    pub fn new(
        values: &'a [f64],
        n_transcripts: usize,
        kind: ResampleKind,
    ) -> Result<Self, DeseqError> {
        if n_transcripts == 0 || !values.len().is_multiple_of(n_transcripts) {
            return Err(invalid_dimensions(
                "resampled values",
                n_transcripts,
                values.len(),
            ));
        }
        Ok(Self {
            values,
            n_transcripts,
            kind,
        })
    }
}

impl ResampleSource for MatrixResamples<'_> {
    fn n_transcripts(&self) -> usize {
        self.n_transcripts
    }
    fn n_resamples(&self) -> usize {
        self.values.len() / self.n_transcripts
    }
    fn kind(&self) -> ResampleKind {
        self.kind
    }
    fn visit(
        &mut self,
        visit: &mut dyn FnMut(&[f64]) -> Result<(), DeseqError>,
    ) -> Result<(), DeseqError> {
        self.values
            .chunks_exact(self.n_transcripts)
            .try_for_each(visit)
    }
}

/// One sample's Pearson sums, `sum((u - mean)^2) / mean` over its resamples.
///
/// A transcript whose resamples are all zero has no information in this
/// sample and is marked by a missing sum.
#[derive(Clone, Debug, PartialEq)]
pub struct ResampleSummary {
    pub(super) pearson: Vec<Option<f64>>,
    pub(super) df: u64,
    pub(super) kind: ResampleKind,
}

/// Welford's update of means and centred sums of squares with the `count`-th
/// value of each.
fn update_moments(mean: &mut [f64], squares: &mut [f64], values: &[f64], count: f64) {
    for ((mean, squares), value) in mean.iter_mut().zip(squares).zip(values) {
        let before = value - *mean;
        let after = *mean + before / count;
        *mean = after;
        *squares += before * (value - after);
    }
}

impl ResampleSummary {
    /// Summarize the resamples of one sample.
    ///
    /// With `groups`, each resample is first summed over the transcripts of a
    /// gene and the summary has one value per gene. Memory use is two values
    /// per feature, whatever the number of resamples.
    pub fn from_source(
        source: &mut dyn ResampleSource,
        groups: Option<&FeatureGroups>,
    ) -> Result<Self, DeseqError> {
        let transcripts = source.n_transcripts();
        let kind = source.kind();
        if let Some(groups) = groups
            && groups.n_features() != transcripts
        {
            return Err(invalid_dimensions(
                "transcripts in the gene map",
                transcripts,
                groups.n_features(),
            ));
        }
        let features = groups.map_or(transcripts, FeatureGroups::n_groups);
        let mut mean = vec![0.0_f64; features];
        let mut squares = vec![0.0_f64; features];
        let mut sums = vec![0.0_f64; if groups.is_some() { features } else { 0 }];
        let mut seen = 0_u64;
        source.visit(&mut |resample| {
            if resample.len() != transcripts {
                return Err(invalid_dimensions(
                    "transcripts in a resample",
                    transcripts,
                    resample.len(),
                ));
            }
            let valid = |value: f64| (0.0..=f64::MAX).contains(&value);
            // Looks at all values, so that it runs on several at once.
            let all_valid = resample
                .iter()
                .fold(true, |valid_so_far, &value| valid_so_far & valid(value));
            if !all_valid && let Some(index) = resample.iter().position(|&value| !valid(value)) {
                return Err(DeseqError::InvalidCounts {
                    reason: format!(
                        "resampled count of transcript {index} must be finite and non-negative"
                    ),
                });
            }
            seen += 1;
            let values = match groups {
                Some(groups) => {
                    sums.fill(0.0);
                    for (transcript, value) in resample.iter().enumerate() {
                        if let Some(group) = groups.group_of(transcript) {
                            sums[group] += value;
                        }
                    }
                    &sums
                }
                None => resample,
            };
            update_moments(&mut mean, &mut squares, values, seen as f64);
            Ok(())
        })?;
        if seen < 2 {
            return Err(invalid_options(
                "at least two resamples per sample are needed to estimate the overdispersion",
            ));
        }
        Ok(Self {
            pearson: mean
                .iter()
                .zip(&squares)
                .map(|(&mean, &squares)| (mean > 0.0).then_some(squares / mean))
                .collect(),
            df: seen - 1,
            kind,
        })
    }

    /// Summarize a sample known only by the mean and standard deviation of its
    /// Gibbs samples, as RSEM reports them.
    pub fn from_moments(mean: &[f64], sd: &[f64], n_resamples: u64) -> Result<Self, DeseqError> {
        if mean.len() != sd.len() {
            return Err(invalid_dimensions(
                "resample standard deviations",
                mean.len(),
                sd.len(),
            ));
        }
        if n_resamples < 2 {
            return Err(invalid_options(
                "the number of resamples must be at least 2",
            ));
        }
        if mean
            .iter()
            .chain(sd)
            .any(|value| !value.is_finite() || *value < 0.0)
        {
            return Err(DeseqError::InvalidCounts {
                reason: "resample means and standard deviations must be finite and non-negative"
                    .to_string(),
            });
        }
        let df = n_resamples - 1;
        Ok(Self {
            pearson: mean
                .iter()
                .zip(sd)
                .map(|(&mean, &sd)| (mean > 0.0).then_some(df as f64 * sd * sd / mean))
                .collect(),
            df,
            kind: ResampleKind::Gibbs,
        })
    }

    /// Number of transcripts or genes.
    pub fn n_features(&self) -> usize {
        self.pearson.len()
    }

    /// How the resamples were drawn.
    pub fn kind(&self) -> ResampleKind {
        self.kind
    }

    /// Number of resamples.
    pub fn n_resamples(&self) -> u64 {
        self.df + 1
    }
}
