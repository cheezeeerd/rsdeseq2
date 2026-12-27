use super::*;
use crate::errors::invalid_options;
use crate::io::{
    QuantificationSet, QuantificationTool, read_transcript_genes_tsv, split_gencode_name,
    write_count_matrix_tsv, write_normalization_factors_tsv, write_overdispersion_tsv,
};
use crate::transcript::{
    FeatureGroups, RtaAccumulator, divided_counts, gene_effective_lengths,
    impute_effective_lengths, length_normalization_factors, length_statistics, sum_by_group,
    transcript_abundance,
};
use std::path::Path;

const RSEM_SUFFIX: &str = ".isoforms.results";

// Read quantifications and write what the fitting commands take as input.
pub(super) fn run_transcripts(args: TranscriptsArgs) -> Result<(), DeseqError> {
    let (paths, tool) = match (args.kallisto, args.salmon, args.rsem) {
        (Some(paths), None, None) => (paths, QuantificationTool::Kallisto),
        (None, Some(paths), None) => (paths, QuantificationTool::Salmon),
        (None, None, Some(paths)) => (
            paths,
            QuantificationTool::Rsem {
                gibbs_samples: args.rsem_gibbs_samples,
            },
        ),
        _ => {
            return Err(invariant(
                "clap requires exactly one kind of quantification",
            ));
        }
    };
    let sample_names = sample_names(&paths, args.sample_names)?;
    let mut set = QuantificationSet::read(&paths, tool)?;
    impute_effective_lengths(&mut set.effective_lengths, &set.lengths)?;

    let genes = match &args.tx2gene {
        Some(path) => Some(read_transcript_genes_tsv(path, &set.transcripts)?),
        None => gencode_genes(&mut set.transcripts),
    };
    if let (Some(path), Some(genes)) = (&args.tx2gene_output, &genes) {
        write_gene_map(path, &set.transcripts, genes)?;
    } else if args.tx2gene_output.is_some() {
        return Err(invalid_options(
            "--tx2gene-output needs --tx2gene or GENCODE transcript names",
        ));
    }
    let groups = match args.level {
        LevelArg::Transcript => None,
        LevelArg::Gene => {
            let genes = genes.as_deref().ok_or_else(|| {
                invalid_options("--level gene needs --tx2gene or GENCODE transcript names")
            })?;
            let missing = genes.iter().filter(|gene| gene.is_none()).count();
            if missing == genes.len() {
                return Err(invalid_options(
                    "--tx2gene lists none of the quantified transcripts",
                ));
            }
            if missing > 0 {
                eprintln!(
                    "warning: {missing} of {} transcripts have no gene and are left out.",
                    genes.len()
                );
            }
            Some(FeatureGroups::from_labels(genes)?)
        }
    };

    let summaries = set.resample_summaries(groups.as_ref())?;
    let features = groups
        .as_ref()
        .map_or(set.transcripts.len(), FeatureGroups::n_groups);
    let mut rta = RtaAccumulator::new(features);
    let mut resamples = 0;
    for summary in summaries.iter().flatten() {
        rta.add(summary)?;
        resamples += summary.n_resamples();
    }
    let rta = rta.finish()?;
    if resamples < 200 && !matches!(tool, QuantificationTool::Rsem { .. }) {
        eprintln!(
            "note: the samples have {resamples} resamples in total. At least 200 are recommended \
             for a precise overdispersion."
        );
    }

    let (label, names, counts, lengths) = match &groups {
        None => (
            "transcript",
            set.transcripts,
            set.counts,
            set.effective_lengths,
        ),
        Some(groups) => {
            let abundance = transcript_abundance(&set.counts, &set.effective_lengths)?;
            (
                "gene",
                groups.names().to_vec(),
                sum_by_group(&set.counts, groups)?,
                gene_effective_lengths(&set.effective_lengths, &abundance, groups)?,
            )
        }
    };
    let divided = divided_counts(
        &counts,
        &rta.overdispersion,
        Some(names),
        Some(sample_names),
    )?;
    let (names, sample_names) = (divided.gene_names(), divided.sample_names());
    if let (Some(path), Some(names)) = (&args.overdispersion_output, names) {
        write_overdispersion_tsv(path, label, names, &length_statistics(&lengths)?, &rta)?;
    }
    if let Some(path) = &args.normalization_factors_output {
        let factors = length_normalization_factors(&divided, &lengths, args.method.into(), None)?;
        write_normalization_factors_tsv(path, names, sample_names, &factors)?;
    }
    for (path, values) in [
        (&args.estimated_counts_output, &counts),
        (&args.effective_lengths_output, &lengths),
    ] {
        if let Some(path) = path {
            write_normalized_counts_tsv(path, names, sample_names, values)?;
        }
    }
    write_count_matrix_tsv(args.counts_output, &divided)
}

// GENCODE FASTA names hold the gene; shorten them to the transcript.
fn gencode_genes(transcripts: &mut [String]) -> Option<Vec<Option<String>>> {
    if !transcripts
        .iter()
        .all(|name| split_gencode_name(name).is_some())
    {
        return None;
    }
    Some(
        transcripts
            .iter_mut()
            .map(|name| {
                let (transcript, gene) = split_gencode_name(name)?;
                let (transcript, gene) = (transcript.to_string(), gene.to_string());
                *name = transcript;
                Some(gene)
            })
            .collect(),
    )
}

fn write_gene_map(
    path: &Path,
    transcripts: &[String],
    genes: &[Option<String>],
) -> Result<(), DeseqError> {
    let mut writer = crate::io::TsvWriter::from_path(path)?;
    writer.write_record(["transcript", "gene"])?;
    for (transcript, gene) in transcripts.iter().zip(genes) {
        if let Some(gene) = gene {
            writer.write_record([transcript, gene])?;
        }
    }
    writer.flush()?;
    Ok(())
}

fn sample_names(
    paths: &[PathBuf],
    supplied: Option<Vec<String>>,
) -> Result<Vec<String>, DeseqError> {
    let names = match supplied {
        Some(names) if names.len() == paths.len() => names,
        Some(names) => {
            return Err(crate::errors::invalid_dimensions(
                "sample names",
                paths.len(),
                names.len(),
            ));
        }
        None => paths
            .iter()
            .map(|path| {
                // A path such as `.` has no file name of its own.
                let path = path.canonicalize()?;
                let name = path
                    .file_name()
                    .map(|name| name.to_string_lossy().into_owned())
                    .unwrap_or_default();
                Ok(name.strip_suffix(RSEM_SUFFIX).unwrap_or(&name).to_string())
            })
            .collect::<Result<Vec<_>, DeseqError>>()?,
    };
    let mut seen = HashSet::new();
    match names
        .iter()
        .find(|name| name.is_empty() || !seen.insert(name.as_str()))
    {
        Some(name) => Err(invalid_options(format!(
            "sample name '{name}' is empty or not unique; set --sample-names"
        ))),
        None => Ok(names),
    }
}
