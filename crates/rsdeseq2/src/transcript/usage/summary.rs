//! P-values and tables from the statistics of all genes.
use super::gene::GeneOutput;
use super::{GeneUsageRow, TranscriptUsageRow, UsageInput, UsageResults, UsageStatus};
use crate::errors::DeseqError;
use crate::glm::lrt_pvalues_from_statistics;
use crate::multiple_testing::bh_adjust;
use crate::transcript::FeatureGroups;

pub(super) fn assemble(
    input: UsageInput<'_>,
    groups: &FeatureGroups,
    outputs: Vec<GeneOutput>,
) -> Result<UsageResults, DeseqError> {
    let mut transcripts = (0..input.base_mean.len())
        .map(|row| {
            let gene = groups.group_of(row);
            TranscriptUsageRow {
                transcript: row,
                gene,
                base_mean: input.base_mean[row],
                status: if gene.is_none() {
                    UsageStatus::NoGene
                } else {
                    UsageStatus::NotFitted
                },
                ..TranscriptUsageRow::default()
            }
        })
        .collect::<Vec<_>>();
    let mut genes = Vec::with_capacity(outputs.len());
    let mut ordered = Vec::new();
    for (gene, output) in outputs.into_iter().enumerate() {
        let mut row = GeneUsageRow {
            gene,
            status: output.status,
            ..GeneUsageRow::default()
        };
        if output.status != UsageStatus::Tested {
            for &member in groups.members(gene) {
                let dispersion = input.glm.dispersions[member];
                let fitted = dispersion.is_finite()
                    && dispersion > 0.0
                    && input.glm.counts.row(member)?.iter().any(|&count| count > 0);
                if fitted {
                    transcripts[member].status = output.status;
                    row.n_transcripts += 1;
                }
            }
            genes.push(row);
            continue;
        }
        let n = output.transcripts.len();
        row.n_transcripts = n;
        row.stat = Some(output.stat);
        row.df = Some(n - 1);
        row.pvalue = lrt_pvalues_from_statistics(&[output.stat], &[(n - 1) as f64])?[0];
        let stats = output
            .transcripts
            .iter()
            .map(|transcript| transcript.stat)
            .collect::<Vec<_>>();
        let pvalues = lrt_pvalues_from_statistics(&stats, &[1.0])?;
        for (transcript, pvalue) in output.transcripts.into_iter().zip(&pvalues) {
            let target = &mut transcripts[transcript.row];
            target.log2_fold_change = Some(transcript.log2_fold_change);
            target.stat = Some(transcript.stat);
            target.pvalue = *pvalue;
            target.method = Some(transcript.method);
            target.status = UsageStatus::Tested;
        }
        ordered.clear();
        ordered.extend(pvalues.iter().flatten());
        ordered.sort_by(f64::total_cmp);
        row.simes_pvalue = simes(&ordered);
        // The two tests of a pair are the same test.
        let tests = if n == 2 { 1.0 } else { n as f64 };
        row.bonferroni_pvalue = ordered.first().map(|p| (tests * p).min(1.0));
        genes.push(row);
    }
    adjust(
        &mut transcripts,
        |row| row.pvalue,
        |row, value| row.padj = value,
    );
    adjust(&mut genes, |row| row.pvalue, |row, value| row.padj = value);
    adjust(
        &mut genes,
        |row| row.simes_pvalue,
        |row, value| row.simes_padj = value,
    );
    Ok(UsageResults { transcripts, genes })
}

/// Simes' (1986) p-value of ascending p-values.
fn simes(ordered: &[f64]) -> Option<f64> {
    let n = ordered.len() as f64;
    ordered
        .iter()
        .enumerate()
        .map(|(index, p)| p * (n / (index + 1) as f64))
        .min_by(f64::total_cmp)
}

fn adjust<T>(
    rows: &mut [T],
    read: impl Fn(&T) -> Option<f64>,
    write: impl Fn(&mut T, Option<f64>),
) {
    let pvalues = rows.iter().map(read).collect::<Vec<_>>();
    for (row, value) in rows.iter_mut().zip(bh_adjust(&pvalues)) {
        write(row, value);
    }
}

#[cfg(test)]
mod tests {
    use super::simes;

    #[test]
    fn simes_takes_the_smallest_scaled_pvalue() {
        assert_eq!(simes(&[0.02, 0.03, 0.9]), Some(0.045));
        assert_eq!(simes(&[]), None);
    }
}
