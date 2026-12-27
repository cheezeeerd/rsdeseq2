//! Tables of transcript-level overdispersion and usage tests.
use super::*;
use crate::transcript::{FeatureGroups, LengthStatistics, RtaOverdispersion, UsageResults};

/// A number, or `NA` for a missing or non-finite one.
struct Number(Option<f64>);

impl std::fmt::Display for Number {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self.0.filter(|value| value.is_finite()) {
            Some(value) => value.fmt(formatter),
            None => formatter.write_str("NA"),
        }
    }
}

/// Write the overdispersion and length statistics of transcripts or genes.
///
/// `label` names the first column, `transcript` or `gene`.
pub fn write_overdispersion_tsv(
    path: impl AsRef<Path>,
    label: &str,
    names: &[String],
    lengths: &[LengthStatistics],
    rta: &RtaOverdispersion,
) -> Result<(), DeseqError> {
    for (context, actual) in [
        ("overdispersion names", names.len()),
        ("overdispersion length statistics", lengths.len()),
    ] {
        if actual != rta.overdispersion.len() {
            return Err(invalid_dimensions(
                context,
                rta.overdispersion.len(),
                actual,
            ));
        }
    }
    let mut writer = TsvWriter::from_path(path)?;
    writer.write_record([
        label,
        "averageEffectiveLength",
        "maxToMinEffectiveLength",
        "overdispersion",
        "rawOverdispersion",
        "df",
    ])?;
    writer.write_rows(names.len(), |row, _: &mut (), writer| {
        let mut fields = writer.row();
        fields.text(&names[row])?;
        for value in [
            Some(lengths[row].average),
            Some(lengths[row].max_to_min),
            Some(rta.overdispersion[row]),
            rta.raw[row],
        ] {
            fields.number(Number(value))?;
        }
        fields.number(rta.df[row])?;
        fields.end()
    })?;
    writer.flush()?;
    Ok(())
}

/// Write the usage test of every transcript, in the order of the counts.
pub fn write_transcript_usage_tsv(
    path: impl AsRef<Path>,
    transcripts: Option<&[String]>,
    groups: &FeatureGroups,
    results: &UsageResults,
) -> Result<(), DeseqError> {
    let rows = &results.transcripts;
    validate_optional_names("usage transcript names", transcripts, rows.len())?;
    let mut writer = TsvWriter::from_path(path)?;
    writer.write_record([
        "transcript",
        "gene",
        "baseMean",
        "log2FoldChange",
        "stat",
        "pvalue",
        "padj",
        "method",
        "status",
    ])?;
    writer.write_rows(rows.len(), |index, _: &mut (), writer| {
        let row = &rows[index];
        let gene = row.gene.and_then(|gene| groups.names().get(gene));
        let mut fields = writer.row();
        match transcripts {
            Some(names) => fields.text(&names[index])?,
            None => fields.text(matrix_row_name(None, index, "transcript"))?,
        }
        fields.text(gene.map_or("NA", String::as_str))?;
        for value in [
            Some(row.base_mean),
            row.log2_fold_change,
            row.stat,
            row.pvalue,
            row.padj,
        ] {
            fields.number(Number(value))?;
        }
        fields.text(row.method.map_or("NA", |method| method.as_str()))?;
        fields.text(row.status.as_str())?;
        fields.end()
    })?;
    writer.flush()?;
    Ok(())
}

/// Write the usage tests of every gene, in the order of their transcripts.
pub fn write_gene_usage_tsv(
    path: impl AsRef<Path>,
    groups: &FeatureGroups,
    results: &UsageResults,
) -> Result<(), DeseqError> {
    let rows = &results.genes;
    if rows.len() != groups.n_groups() {
        return Err(invalid_dimensions(
            "usage genes",
            groups.n_groups(),
            rows.len(),
        ));
    }
    let mut writer = TsvWriter::from_path(path)?;
    writer.write_record([
        "gene",
        "nTranscripts",
        "stat",
        "df",
        "pvalue",
        "padj",
        "simesPvalue",
        "simesPadj",
        "bonferroniPvalue",
        "status",
    ])?;
    writer.write_rows(rows.len(), |index, _: &mut (), writer| {
        let row = &rows[index];
        let mut fields = writer.row();
        fields.text(&groups.names()[row.gene])?;
        fields.number(row.n_transcripts)?;
        fields.number(Number(row.stat))?;
        fields.number(Number(row.df.map(|df| df as f64)))?;
        for value in [
            row.pvalue,
            row.padj,
            row.simes_pvalue,
            row.simes_padj,
            row.bonferroni_pvalue,
        ] {
            fields.number(Number(value))?;
        }
        fields.text(row.status.as_str())?;
        fields.end()
    })?;
    writer.flush()?;
    Ok(())
}
