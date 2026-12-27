use super::*;
use crate::errors::invalid_options;
use crate::io::{read_transcript_genes_tsv, write_gene_usage_tsv, write_transcript_usage_tsv};
use crate::transcript::{FeatureGroups, UsageOptions, UsageStatus};

// Fit the transcripts, then compare effects within genes.
pub(super) fn run_usage(args: UsageArgs) -> Result<(), DeseqError> {
    let counts = read_count_matrix_tsv(args.counts)?;
    let design = read_cli_design_matrix(args.design, &counts)?;
    let transcripts = counts
        .gene_names()
        .ok_or_else(|| invariant("count tables have row names"))?;
    let genes = read_transcript_genes_tsv(args.tx2gene, transcripts)?;
    let missing = genes.iter().filter(|gene| gene.is_none()).count();
    if missing == genes.len() {
        return Err(invalid_options(
            "--tx2gene lists none of the transcripts in --counts",
        ));
    }
    if missing > 0 {
        eprintln!(
            "warning: {missing} of {} transcripts have no gene and are not tested.",
            genes.len()
        );
    }
    let groups = FeatureGroups::from_labels(&genes)?;
    let options = usage_options(&args.target, &design)?.exact_limit(args.exact_limit);

    let builder = DeseqBuilder::new()
        .automatic_dispersion_means()
        .size_factor_method(args.normalization.method.into())
        .fit_type(args.normalization.fit_type.into())
        .cox_reid_determinant(args.precision.determinant());
    let builder = apply_cli_normalization_inputs(
        builder,
        &counts,
        args.normalization.normalization_factors,
        args.normalization.size_factors,
    )?;
    let mut builder = apply_cli_size_factor_controls(
        builder,
        &counts,
        args.normalization.geometric_means,
        args.normalization.control_genes,
    )?;
    if let Some(path) = args.normalization.observation_weights {
        builder = builder.observation_weights(read_cli_observation_weights(path, &counts)?);
    }
    // Counts, dispersions and coefficients must belong together, so outlier
    // counts are not replaced.
    let analysis = Analysis::new(&counts, &design)
        .replacement(Replacement::Off)
        .precision(args.precision.into());
    if !matches!(args.precision, PrecisionArg::Converged) {
        report_unscaled_covariates(&design);
    }
    let output = builder.run(&analysis)?;
    let results = output
        .original_fit()
        .differential_usage(&counts, &groups, &options)?;
    let failed = results
        .genes
        .iter()
        .filter(|row| row.status == UsageStatus::NotConverged)
        .count();
    if failed > 0 {
        eprintln!(
            "warning: the usage test of {failed} genes did not converge (status notConverged)."
        );
    }
    if let Some(path) = args.gene_output {
        write_gene_usage_tsv(path, &groups, &results)?;
    }
    write_transcript_usage_tsv(
        args.transcript_output,
        counts.gene_names(),
        &groups,
        &results,
    )
}

fn usage_options(
    target: &ResultTargetArgs,
    design: &crate::design::DesignMatrix,
) -> Result<UsageOptions, DeseqError> {
    let coefficients = design.n_coefficients();
    match (
        &target.contrast,
        &target.coefficient_name,
        target.coefficient,
    ) {
        (Some(contrast), None, None) => Ok(UsageOptions::contrast(contrast.clone())),
        (None, Some(name), None) => {
            UsageOptions::coefficient(resolve_coefficient_index(design, name)?, coefficients)
        }
        (None, None, Some(index)) => UsageOptions::coefficient(index, coefficients),
        (None, None, None) => {
            UsageOptions::coefficient(default_cli_coefficient(design)?, coefficients)
        }
        _ => Err(invalid_options(
            "give only one of --coefficient, --coefficient-name and --contrast",
        )),
    }
}
