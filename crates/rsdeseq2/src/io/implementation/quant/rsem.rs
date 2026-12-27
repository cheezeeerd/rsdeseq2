//! RSEM's `isoforms.results` tables.
use super::{Columns, Quantification, Resamples, invalid_data, read_columns};
use crate::errors::DeseqError;
use std::path::Path;

pub(super) fn read(path: &Path, gibbs_samples: u64) -> Result<Quantification, DeseqError> {
    let text = std::fs::read(path)?;
    let mean = "posterior_mean_count";
    let sd = "posterior_standard_deviation_of_count";
    let sampled = text
        .split(|&byte| byte == b'\n')
        .next()
        .is_some_and(|header| {
            header
                .split(|&byte| byte == b'\t')
                .any(|f| f == mean.as_bytes())
        });
    let mut columns = vec![
        "transcript_id",
        "length",
        "effective_length",
        "expected_count",
    ];
    if sampled {
        columns.extend([mean, sd]);
    }
    let Columns { names, values } = read_columns(path, &text, &columns)?;
    let mut values = values.into_iter();
    let mut next = || {
        values
            .next()
            .ok_or_else(|| invalid_data(path, "missing columns"))
    };
    let lengths = next()?;
    // RSEM reports zero for a transcript shorter than its fragments. A tiny
    // length would make the relative lengths of the samples meaningless, so
    // such a transcript keeps the shortest length that can hold a fragment.
    let effective_lengths = next()?.into_iter().map(|length| length.max(1.0)).collect();
    let counts = next()?;
    let resamples = if sampled {
        Resamples::Moments {
            mean: next()?,
            sd: next()?,
            draws: gibbs_samples,
        }
    } else {
        Resamples::None
    };
    Ok(Quantification {
        transcripts: names,
        lengths,
        effective_lengths,
        counts,
        resamples,
    })
}
