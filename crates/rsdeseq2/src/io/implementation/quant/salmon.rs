//! Output directories of Salmon.
use super::{Columns, Quantification, Resamples, invalid_data, read_columns, read_gzip};
use crate::errors::DeseqError;
use crate::transcript::{ResampleKind, ResampleSource};
use serde_json::Value;
use std::path::{Path, PathBuf};

/// Resamples in `bootstraps.gz`: one double per transcript, resample after
/// resample, little-endian.
#[derive(Clone, Debug)]
pub(super) struct Draws {
    path: PathBuf,
    transcripts: usize,
    count: usize,
    kind: ResampleKind,
}

pub(super) fn read(directory: &Path) -> Result<Quantification, DeseqError> {
    let path = directory.join("quant.sf");
    let columns = ["Name", "Length", "EffectiveLength", "NumReads"];
    let Columns { names, values } = read_columns(&path, &std::fs::read(&path)?, &columns)?;
    let [lengths, effective_lengths, counts] =
        <[Vec<f64>; 3]>::try_from(values).map_err(|_| invalid_data(&path, "missing columns"))?;
    let resamples = find_draws(&directory.join(auxiliary_directory(directory)?), &names)?;
    Ok(Quantification {
        transcripts: names,
        lengths,
        effective_lengths,
        counts,
        resamples: resamples.map_or(Resamples::None, Resamples::Salmon),
    })
}

fn read_json(path: &Path) -> Result<Value, DeseqError> {
    serde_json::from_slice(&std::fs::read(path)?)
        .map_err(|error| invalid_data(path, &error.to_string()))
}

/// Salmon's `--auxDir`, recorded in `cmd_info.json`.
fn auxiliary_directory(directory: &Path) -> Result<PathBuf, DeseqError> {
    let command = directory.join("cmd_info.json");
    let recorded = if command.is_file() {
        read_json(&command)?["auxDir"].as_str().map(PathBuf::from)
    } else {
        None
    };
    Ok(recorded.unwrap_or_else(|| PathBuf::from("aux_info")))
}

fn find_draws(auxiliary: &Path, names: &[String]) -> Result<Option<Draws>, DeseqError> {
    let meta = auxiliary.join("meta_info.json");
    if !meta.is_file() {
        return Ok(None);
    }
    let info = read_json(&meta)?;
    let count = info["num_bootstraps"].as_u64().unwrap_or(0);
    let count = usize::try_from(count).map_err(|_| invalid_data(&meta, "too many resamples"))?;
    if count == 0 {
        return Ok(None);
    }
    let kind = match info["samp_type"].as_str() {
        Some("bootstrap") => ResampleKind::Bootstrap,
        Some("gibbs") => ResampleKind::Gibbs,
        other => {
            return Err(invalid_data(
                &meta,
                &format!("unknown samp_type {}", other.unwrap_or("(missing)")),
            ));
        }
    };
    let order = auxiliary.join("bootstrap").join("names.tsv.gz");
    if order.is_file() {
        let text = read_gzip(&order)?;
        let text = String::from_utf8_lossy(&text);
        if !text.split_whitespace().eq(names.iter().map(String::as_str)) {
            return Err(invalid_data(
                &order,
                "resampled transcripts differ from those of quant.sf",
            ));
        }
    }
    Ok(Some(Draws {
        path: auxiliary.join("bootstrap").join("bootstraps.gz"),
        transcripts: names.len(),
        count,
        kind,
    }))
}

impl ResampleSource for Draws {
    fn n_transcripts(&self) -> usize {
        self.transcripts
    }
    fn n_resamples(&self) -> usize {
        self.count
    }
    fn kind(&self) -> ResampleKind {
        self.kind
    }
    fn visit(
        &mut self,
        visit: &mut dyn FnMut(&[f64]) -> Result<(), DeseqError>,
    ) -> Result<(), DeseqError> {
        use std::io::Read;
        let file = std::io::BufReader::new(std::fs::File::open(&self.path)?);
        let mut reader = flate2::read::MultiGzDecoder::new(file);
        let mut bytes = vec![0_u8; 8 * self.transcripts];
        let mut values = vec![0.0_f64; self.transcripts];
        for _ in 0..self.count {
            reader
                .read_exact(&mut bytes)
                .map_err(|error| invalid_data(&self.path, &error.to_string()))?;
            for (value, bytes) in values.iter_mut().zip(bytes.as_chunks::<8>().0) {
                *value = f64::from_le_bytes(*bytes);
            }
            visit(&values)?;
        }
        if reader.read(&mut bytes[..1])? != 0 {
            return Err(invalid_data(
                &self.path,
                "more values than num_bootstraps doubles per transcript",
            ));
        }
        Ok(())
    }
}
