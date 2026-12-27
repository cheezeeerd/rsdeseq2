//! Tables of transcript-level overdispersion and usage tests.
use super::*;
use crate::transcript::{FeatureGroups, LengthStatistics, RtaOverdispersion, UsageResults};

fn number(value: Option<f64>) -> String {
    match value.filter(|value| value.is_finite()) {
        Some(value) => value.to_string(),
        None => "NA".to_string(),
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
        writer.write_record([
            names[row].clone(),
            number(Some(lengths[row].average)),
            number(Some(lengths[row].max_to_min)),
            number(Some(rta.overdispersion[row])),
            number(rta.raw[row]),
            rta.df[row].to_string(),
        ])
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
        writer.write_record([
            matrix_row_name(transcripts, index, "transcript"),
            gene.map_or_else(|| "NA".to_string(), Clone::clone),
            number(Some(row.base_mean)),
            number(row.log2_fold_change),
            number(row.stat),
            number(row.pvalue),
            number(row.padj),
            row.method
                .map_or("NA", |method| method.as_str())
                .to_string(),
            row.status.as_str().to_string(),
        ])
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
        writer.write_record([
            groups.names()[row.gene].clone(),
            row.n_transcripts.to_string(),
            number(row.stat),
            row.df.map_or_else(|| "NA".to_string(), |df| df.to_string()),
            number(row.pvalue),
            number(row.padj),
            number(row.simes_pvalue),
            number(row.simes_padj),
            number(row.bonferroni_pvalue),
            row.status.as_str().to_string(),
        ])
    })?;
    writer.flush()?;
    Ok(())
}
