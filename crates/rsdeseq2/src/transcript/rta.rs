//! Read-to-transcript ambiguity overdispersion, pooled over samples.
use super::{ResampleKind, ResampleSummary};
use crate::errors::{
    DeseqError, ErrorKind, invalid_dimensions, invalid_options, missing_prerequisite,
};
use crate::math::median::median_in_place;
use crate::numeric::math::ProfileMath;
use crate::numeric::special::ln_beta;

/// Prior degrees of freedom of the moderated overdispersion.
pub const PRIOR_DF: f64 = 3.0;

/// Pools [`ResampleSummary`] values over samples.
///
/// Add samples in a fixed order; the sums are taken in that order, so the
/// result does not depend on how the summaries were computed.
#[derive(Clone, Debug)]
pub struct RtaAccumulator {
    pearson: Vec<f64>,
    df: Vec<u64>,
    kind: Option<ResampleKind>,
}

/// Variance inflation of each transcript or gene from quantification.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct RtaOverdispersion {
    /// Moderated overdispersion, at least 1.
    pub overdispersion: Vec<f64>,
    /// Estimate before moderation; missing without any information.
    pub raw: Vec<Option<f64>>,
    /// Degrees of freedom of each estimate.
    pub df: Vec<u64>,
    /// Overdispersion that the estimates are moderated towards.
    pub prior: f64,
    /// How the resamples were drawn.
    pub kind: ResampleKind,
}

impl RtaAccumulator {
    /// Start with no samples.
    pub fn new(n_features: usize) -> Self {
        Self {
            pearson: vec![0.0; n_features],
            df: vec![0; n_features],
            kind: None,
        }
    }

    /// Add one sample.
    pub fn add(&mut self, summary: &ResampleSummary) -> Result<(), DeseqError> {
        if summary.pearson.len() != self.pearson.len() {
            return Err(invalid_dimensions(
                "resample summary features",
                self.pearson.len(),
                summary.pearson.len(),
            ));
        }
        match self.kind {
            Some(kind) if kind != summary.kind => {
                return Err(invalid_options(
                    "bootstrap and Gibbs resamples cannot be combined in one analysis",
                ));
            }
            _ => self.kind = Some(summary.kind),
        }
        for ((total, df), value) in self
            .pearson
            .iter_mut()
            .zip(&mut self.df)
            .zip(&summary.pearson)
        {
            if let Some(value) = value {
                *total += value;
                *df += summary.df;
            }
        }
        Ok(())
    }

    /// Moderate the pooled estimates.
    ///
    /// The prior is the median estimate divided by the median of an F
    /// distribution with the median degrees of freedom and [`PRIOR_DF`], and
    /// at least 1 (Baldoni et al. 2024). Without samples this is an error, so
    /// that counts are never divided by an overdispersion nobody estimated.
    pub fn finish(self) -> Result<RtaOverdispersion, DeseqError> {
        let missing = || {
            missing_prerequisite(
                ErrorKind::Options,
                "the read-to-transcript ambiguity overdispersion",
                "bootstrap or Gibbs resamples with non-zero counts",
            )
        };
        let kind = self.kind.ok_or_else(missing)?;
        let raw = self
            .pearson
            .iter()
            .zip(&self.df)
            .map(|(&sum, &df)| (df > 0).then_some(sum / df as f64))
            .collect::<Vec<_>>();
        let mut estimates = raw.iter().copied().flatten().collect::<Vec<_>>();
        let mut freedoms = self
            .df
            .iter()
            .filter(|&&df| df > 0)
            .map(|&df| df as f64)
            .collect::<Vec<_>>();
        if estimates.is_empty() {
            return Err(missing());
        }
        let median_estimate = median_in_place(&mut estimates)?;
        let median_df = median_in_place(&mut freedoms)?;
        let prior = (median_estimate / f_median_three_df(median_df)).max(1.0);
        let overdispersion = raw
            .iter()
            .zip(&self.df)
            .map(|(raw, &df)| match raw {
                Some(raw) => {
                    let df = df as f64;
                    ((PRIOR_DF * prior + df * raw) / (PRIOR_DF + df)).max(1.0)
                }
                None => prior,
            })
            .collect();
        Ok(RtaOverdispersion {
            overdispersion,
            raw,
            df: self.df,
            prior,
            kind,
        })
    }
}

/// Median of the F distribution with `df` and 3 degrees of freedom.
///
/// If F has this distribution, `3 / (3 + df F)` is beta(3/2, df/2). With
/// `u = s^2` the density of `s` is `2 s^2 (1 - s^2)^(df/2 - 1) / B`, which is
/// smooth up to the median, so Gauss–Legendre panels and Newton steps reach
/// rounding error.
fn f_median_three_df(df: f64) -> f64 {
    let b = 0.5 * df;
    let log_scale = std::f64::consts::LN_2 - ln_beta(1.5, b);
    let density = |s: f64| s * s * ((b - 1.0) * (-s * s).ln_1p_p() + log_scale).exp_p();
    let probability = |s: f64| {
        const PANELS: usize = 32;
        let half = 0.5 * s / PANELS as f64;
        let mut sum = 0.0;
        for panel in 0..PANELS {
            let centre = (2 * panel + 1) as f64 * half;
            for (node, weight) in GAUSS_LEGENDRE {
                sum += weight * (density(centre - half * node) + density(centre + half * node));
            }
        }
        sum * half
    };
    let (mut low, mut high) = (0.0_f64, 1.0_f64);
    // Median of u is near 2.37 / (df + 2.37) for every df.
    let mut s = (2.37 / (df + 2.37)).sqrt();
    for _ in 0..100 {
        let excess = probability(s) - 0.5;
        if excess > 0.0 {
            high = s;
        } else {
            low = s;
        }
        let next = s - excess / density(s);
        let next = if next > low && next < high {
            next
        } else {
            0.5 * (low + high)
        };
        let done = (next - s).abs() <= 4.0 * f64::EPSILON * s;
        s = next;
        if done {
            break;
        }
    }
    let u = s * s;
    (1.0 - u) / u * PRIOR_DF / df
}

/// Positive nodes and weights of the eight-point Gauss–Legendre rule.
#[allow(clippy::excessive_precision)]
const GAUSS_LEGENDRE: [(f64, f64); 4] = [
    (0.183_434_642_495_649_804_94, 0.362_683_783_378_361_982_97),
    (0.525_532_409_916_328_985_82, 0.313_706_645_877_887_287_34),
    (0.796_666_477_413_626_739_59, 0.222_381_034_453_374_470_54),
    (0.960_289_856_497_536_231_68, 0.101_228_536_290_376_259_15),
];

#[cfg(test)]
mod tests {
    use super::*;
    use statrs::distribution::{ContinuousCDF, FisherSnedecor};

    #[test]
    fn f_median_halves_the_distribution() {
        for df in [1.0, 2.0, 3.0, 19.0, 114.0, 594.5, 9_900.0] {
            let half = FisherSnedecor::new(df, 3.0)
                .unwrap()
                .cdf(f_median_three_df(df));
            assert!((half - 0.5).abs() < 1e-11, "df {df}: {half}");
        }
        // As df grows the limit is 3 over the median of chi-square with 3 df.
        let limit = 3.0 / 2.365_973_884_375_338;
        assert!((f_median_three_df(1e9) - limit).abs() < 1e-8);
        assert!((f_median_three_df(3.0) - 1.0).abs() < 1e-13);
    }

    fn summary(pearson: Vec<Option<f64>>, df: u64) -> ResampleSummary {
        ResampleSummary {
            pearson,
            df,
            kind: ResampleKind::Gibbs,
        }
    }

    #[test]
    fn pooling_and_moderation_follow_the_formula() {
        let mut rta = RtaAccumulator::new(3);
        rta.add(&summary(vec![Some(40.0), None, Some(4.0)], 10))
            .unwrap();
        rta.add(&summary(vec![Some(20.0), None, None], 5)).unwrap();
        let fit = rta.finish().unwrap();
        assert_eq!(fit.raw, [Some(4.0), None, Some(0.4)]);
        assert_eq!(fit.df, [15, 0, 10]);
        let prior = 2.2 / f_median_three_df(12.5);
        assert_eq!(fit.prior, prior);
        assert_eq!(fit.overdispersion[0], (3.0 * prior + 60.0) / 18.0);
        assert_eq!(fit.overdispersion[1], prior);
        assert_eq!(fit.overdispersion[2], 1.0);
    }

    #[test]
    fn missing_or_mixed_resamples_are_errors() {
        assert!(RtaAccumulator::new(2).finish().is_err());
        let mut rta = RtaAccumulator::new(1);
        rta.add(&summary(vec![None], 4)).unwrap();
        assert!(rta.clone().finish().is_err());
        let mut other = summary(vec![Some(1.0)], 4);
        other.kind = ResampleKind::Bootstrap;
        assert!(rta.add(&other).is_err());
        assert!(rta.add(&summary(vec![Some(1.0); 2], 4)).is_err());
    }
}
