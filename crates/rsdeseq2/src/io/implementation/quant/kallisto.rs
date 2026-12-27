//! Output directories of kallisto and kallistors.
use super::inflate::DeflatedDoubles;
use super::{Columns, Names, Resamples, Sample, invalid_data, read_columns};
use crate::errors::DeseqError;
use crate::transcript::{ResampleKind, ResampleSource};
use hdf5_pure::{Dataset, Datatype, File, StringPadding};
use std::path::{Path, PathBuf};

const TABLE_COLUMNS: [&str; 4] = ["target_id", "length", "eff_length", "est_counts"];

/// Bootstrap estimates in `abundance.h5` or in `bs_abundance_*.tsv`.
#[derive(Clone, Debug)]
pub(super) struct Bootstraps {
    location: Location,
    transcripts: usize,
    count: usize,
}

#[derive(Clone, Debug)]
enum Location {
    Hdf5(PathBuf),
    Tables(PathBuf),
}

pub(super) fn read(directory: &Path) -> Result<Sample, DeseqError> {
    let hdf5 = directory.join("abundance.h5");
    if hdf5.is_file() {
        read_hdf5(hdf5)
    } else {
        read_tables(directory)
    }
}

fn read_hdf5(path: PathBuf) -> Result<Sample, DeseqError> {
    let failed = |error: hdf5_pure::Error| invalid_data(&path, &error.to_string());
    let file = File::open(&path).map_err(failed)?;
    let names = file
        .dataset("aux/ids")
        .and_then(|data| read_names(&data))
        .map_err(failed)?;
    let numbers = |name: &str| -> Result<Vec<f64>, DeseqError> {
        checked(
            &path,
            file.dataset(name)
                .and_then(|data| data.read_f64())
                .map_err(failed)?,
        )
    };
    let lengths = file
        .dataset("aux/lengths")
        .and_then(|data| data.read_i32())
        .map_err(failed)?;
    let effective_lengths = numbers("aux/eff_lengths")?;
    let counts = numbers("est_counts")?;
    let count = file
        .dataset("aux/num_bootstrap")
        .and_then(|data| data.read_i32())
        .map_err(failed)?
        .first()
        .and_then(|&count| usize::try_from(count).ok())
        .ok_or_else(|| invalid_data(&path, "no valid aux/num_bootstrap"))?;
    let resamples = if count == 0 {
        Resamples::None
    } else {
        Resamples::Kallisto(Bootstraps {
            transcripts: names.len(),
            count,
            location: Location::Hdf5(path),
        })
    };
    Ok(Sample {
        names,
        lengths: lengths.into_iter().map(f64::from).collect(),
        effective_lengths,
        counts,
        resamples,
    })
}

/// Read a string dataset. kallisto writes strings of a fixed width.
fn read_names(data: &Dataset) -> Result<Names, hdf5_pure::Error> {
    let mut names = Names::default();
    if let Datatype::String { size, padding, .. } = data.datatype()?
        && size > 0
    {
        for name in data.read_raw()?.chunks(size as usize) {
            let end = match padding {
                StringPadding::NullTerminate => name.iter().position(|&byte| byte == 0),
                StringPadding::NullPad => trimmed(name, 0),
                StringPadding::SpacePad => trimmed(name, b' '),
            };
            names.push(&String::from_utf8_lossy(&name[..end.unwrap_or(name.len())]));
        }
    } else {
        for name in data.read_string()? {
            names.push(&name);
        }
    }
    Ok(names)
}

fn trimmed(name: &[u8], padding: u8) -> Option<usize> {
    Some(
        name.iter()
            .rposition(|&byte| byte != padding)
            .map_or(0, |last| last + 1),
    )
}

fn read_tables(directory: &Path) -> Result<Sample, DeseqError> {
    let path = directory.join("abundance.tsv");
    let Columns { names, values } = read_columns(&path, &std::fs::read(&path)?, &TABLE_COLUMNS)?;
    let count = (0..)
        .take_while(|index| bootstrap_table(directory, *index).is_file())
        .count();
    let [lengths, effective_lengths, counts] =
        <[Vec<f64>; 3]>::try_from(values).map_err(|_| invalid_data(&path, "missing columns"))?;
    Ok(Sample {
        resamples: if count == 0 {
            Resamples::None
        } else {
            Resamples::Kallisto(Bootstraps {
                transcripts: names.len(),
                count,
                location: Location::Tables(directory.to_path_buf()),
            })
        },
        names,
        lengths,
        effective_lengths,
        counts,
    })
}

fn bootstrap_table(directory: &Path, index: usize) -> PathBuf {
    directory.join(format!("bs_abundance_{index}.tsv"))
}

fn checked(path: &Path, values: Vec<f64>) -> Result<Vec<f64>, DeseqError> {
    if values
        .iter()
        .any(|value| !value.is_finite() || *value < 0.0)
    {
        return Err(invalid_data(path, "negative or non-finite values"));
    }
    Ok(values)
}

impl ResampleSource for Bootstraps {
    fn n_transcripts(&self) -> usize {
        self.transcripts
    }
    fn n_resamples(&self) -> usize {
        self.count
    }
    fn kind(&self) -> ResampleKind {
        ResampleKind::Bootstrap
    }
    fn visit(
        &mut self,
        visit: &mut dyn FnMut(&[f64]) -> Result<(), DeseqError>,
    ) -> Result<(), DeseqError> {
        match &self.location {
            Location::Hdf5(path) => {
                let failed = |error: hdf5_pure::Error| invalid_data(path, &error.to_string());
                let file = File::open(path).map_err(failed)?;
                let mut reader = DeflatedDoubles::open(path)?;
                let mut values = vec![0.0; self.transcripts];
                for index in 0..self.count {
                    let data = file
                        .dataset(&format!("bootstrap/bs{index}"))
                        .map_err(failed)?;
                    if reader.read(&data, &mut values)? {
                        visit(&values)?;
                    } else {
                        visit(&data.read_f64().map_err(failed)?)?;
                    }
                }
            }
            Location::Tables(directory) => {
                for index in 0..self.count {
                    let path = bootstrap_table(directory, index);
                    let columns = [TABLE_COLUMNS[0], TABLE_COLUMNS[3]];
                    let table = read_columns(&path, &std::fs::read(&path)?, &columns)?;
                    visit(&table.values[0])?;
                }
            }
        }
        Ok(())
    }
}
