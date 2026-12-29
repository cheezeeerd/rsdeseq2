use crate::errors::DeseqError;
use csv_core::{ReadRecordResult, WriteResult};
use rayon::prelude::*;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

#[derive(Default)]
pub(super) struct Record<'a> {
    text: &'a str,
    ends: &'a [usize],
}

impl<'a> Record<'a> {
    pub(super) fn len(&self) -> usize {
        self.ends.len()
    }

    pub(super) fn get(&self, index: usize) -> Option<&'a str> {
        let &end = self.ends.get(index)?;
        let start = if index == 0 { 0 } else { self.ends[index - 1] };
        Some(&self.text[start..end])
    }

    pub(super) fn iter(&self) -> impl Iterator<Item = &'a str> + '_ {
        std::iter::once(0)
            .chain(self.ends.iter().copied())
            .zip(self.ends.iter().copied())
            .map(|(start, end)| &self.text[start..end])
    }
}

pub(super) struct TsvReader<R> {
    source: BufReader<R>,
    records: Records,
}

struct Records {
    parser: csv_core::Reader,
    data: Vec<u8>,
    fields: Vec<usize>,
    width: Option<usize>,
    line: u64,
    after_cr: bool,
}

impl<R: Read> TsvReader<R> {
    pub(super) fn new(source: R) -> Self {
        Self {
            source: BufReader::new(source),
            records: Records {
                parser: csv_core::ReaderBuilder::new().delimiter(b'\t').build(),
                data: vec![0; 512],
                fields: vec![0; 32],
                width: None,
                line: 1,
                after_cr: false,
            },
        }
    }

    pub(super) fn next_record(&mut self) -> Result<Option<Record<'_>>, DeseqError> {
        if self.records.width.is_none() {
            let first = self.source.fill_buf()?;
            if !first.is_empty() && b"\xef\xbb\xbf".starts_with(first) {
                // csv-core needs the whole UTF-8 BOM and one more byte.
                // With only the BOM in the first slice it reports EOF.
                let mut prefix = Vec::new();
                self.source.by_ref().take(4).read_to_end(&mut prefix)?;
                return self.records.read(prefix.as_slice().chain(&mut self.source));
            }
        }
        self.records.read(&mut self.source)
    }
}

impl Records {
    fn read(&mut self, mut source: impl BufRead) -> Result<Option<Record<'_>>, DeseqError> {
        let mut start = None;
        let mut nbytes = 0;
        let mut nfields = 0;
        loop {
            let input = source.fill_buf()?;
            let (status, consumed, produced, fields) = self.parser.read_record(
                input,
                &mut self.data[nbytes..],
                &mut self.fields[nfields..],
            );
            // csv-core skips blank lines before the record and counts LF only.
            // Keep the first physical line, even if a quoted cell spans several.
            let mut bytes = &input[..consumed];
            if self.line == 1 && start.is_none() {
                bytes = bytes.strip_prefix(b"\xef\xbb\xbf").unwrap_or(bytes);
            }
            if self.after_cr && bytes.starts_with(b"\n") {
                bytes = &bytes[1..];
                self.after_cr = false;
            }
            // A complete unquoted record uses one delimiter per field.
            if status == ReadRecordResult::Record
                && start.is_none()
                && bytes.len() == produced + fields
            {
                start = Some(self.line);
                self.line += 1;
                self.after_cr = bytes.ends_with(b"\r");
            } else {
                for &byte in bytes {
                    match byte {
                        b'\r' => self.line += 1,
                        b'\n' => self.line += u64::from(!self.after_cr),
                        _ => {
                            start.get_or_insert(self.line);
                        }
                    }
                    self.after_cr = byte == b'\r';
                }
            }
            source.consume(consumed);
            nbytes += produced;
            nfields += fields;
            match status {
                ReadRecordResult::InputEmpty => {}
                ReadRecordResult::OutputFull => self.data.resize(self.data.len() * 2, 0),
                ReadRecordResult::OutputEndsFull => self.fields.resize(self.fields.len() * 2, 0),
                ReadRecordResult::Record => break,
                ReadRecordResult::End => return Ok(None),
            }
        }

        let line = start.unwrap_or(self.line);
        let expected = *self.width.get_or_insert(nfields);
        if expected != nfields {
            return Err(DeseqError::InvalidTableWidth {
                line,
                expected,
                actual: nfields,
            });
        }
        let text = std::str::from_utf8(&self.data[..nbytes])
            .map_err(|_| DeseqError::InvalidTableEncoding { line })?;
        let ends = &self.fields[..nfields];
        if ends.iter().any(|&end| !text.is_char_boundary(end)) {
            return Err(DeseqError::InvalidTableEncoding { line });
        }
        Ok(Some(Record { text, ends }))
    }
}

pub(crate) struct TsvWriter<W = BufWriter<File>> {
    destination: W,
    writer: csv_core::Writer,
    buffer: [u8; 8192],
    width: Option<usize>,
}

impl TsvWriter {
    pub(crate) fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        Ok(Self::new(BufWriter::new(File::create(path)?), None))
    }
}

impl<W: Write> TsvWriter<W> {
    fn new(destination: W, width: Option<usize>) -> Self {
        Self {
            destination,
            writer: csv_core::WriterBuilder::new().delimiter(b'\t').build(),
            buffer: [0; 8192],
            width,
        }
    }

    /// Write the records `format` makes of the rows `0..rows`, in order.
    ///
    /// The workers format blocks of rows, a few blocks at a time to bound the
    /// memory. `S` is scratch space that a block reuses for its rows.
    pub(crate) fn write_rows<S: Default>(
        &mut self,
        rows: usize,
        format: impl Fn(usize, &mut S, &mut TsvWriter<Vec<u8>>) -> io::Result<()> + Sync,
    ) -> io::Result<()> {
        const BLOCK: usize = 1024;
        let width = self.width;
        let blocks = rows.div_ceil(BLOCK);
        let together = 2 * rayon::current_num_threads();
        for first in (0..blocks).step_by(together) {
            let formatted: Vec<io::Result<Vec<u8>>> = (first..blocks.min(first + together))
                .into_par_iter()
                .map(|block| {
                    let mut writer = TsvWriter::new(Vec::new(), width);
                    let mut scratch = S::default();
                    for row in block * BLOCK..rows.min((block + 1) * BLOCK) {
                        format(row, &mut scratch, &mut writer)?;
                    }
                    Ok(writer.destination)
                })
                .collect();
            for block in formatted {
                self.destination.write_all(&block?)?;
            }
        }
        Ok(())
    }

    pub(crate) fn write_record(
        &mut self,
        record: impl IntoIterator<Item = impl AsRef<[u8]>>,
    ) -> io::Result<()> {
        let mut row = self.row();
        for field in record {
            row.text(field)?;
        }
        row.end()
    }

    /// Start a record that is written field by field.
    pub(crate) fn row(&mut self) -> Row<'_, W> {
        Row {
            writer: self,
            width: 0,
        }
    }

    pub(crate) fn flush(&mut self) -> io::Result<()> {
        self.destination.flush()
    }
}

/// A record under construction.
pub(crate) struct Row<'a, W> {
    writer: &'a mut TsvWriter<W>,
    width: usize,
}

impl<W: Write> Row<'_, W> {
    fn delimit(&mut self) -> io::Result<()> {
        let TsvWriter {
            destination,
            writer,
            buffer,
            ..
        } = &mut *self.writer;
        if self.width != 0 {
            let (_, written) = writer.delimiter(buffer);
            destination.write_all(&buffer[..written])?;
        }
        self.width += 1;
        Ok(())
    }

    /// Add a field that is quoted if it needs to be.
    pub(crate) fn text(&mut self, field: impl AsRef<[u8]>) -> io::Result<()> {
        self.delimit()?;
        let TsvWriter {
            destination,
            writer,
            buffer,
            ..
        } = &mut *self.writer;
        let mut input = field.as_ref();
        loop {
            let (status, consumed, written) = writer.field(input, buffer);
            destination.write_all(&buffer[..written])?;
            if status == WriteResult::InputEmpty {
                return Ok(());
            }
            input = &input[consumed..];
        }
    }

    /// Add a number. It must not be the first field.
    pub(crate) fn number(&mut self, value: impl std::fmt::Display) -> io::Result<()> {
        self.delimit()?;
        // Numbers never need quotes.
        write!(self.writer.destination, "{value}")
    }

    /// End the record.
    pub(crate) fn end(self) -> io::Result<()> {
        let Self { writer, width } = self;
        if width != *writer.width.get_or_insert(width) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "table output record width differs from its header",
            ));
        }
        let (_, written) = writer.writer.terminator(&mut writer.buffer);
        writer.destination.write_all(&writer.buffer[..written])
    }
}
