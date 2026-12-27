//! Differential usage against a 50-digit oracle and edgeR's `diffSplice`.
use crate::transcripts::{design, divided_fixture, genes, number, table};
use rsdeseq2::glm::GlmInput;
use rsdeseq2::matrix::{CountMatrix, RowMajorMatrix};
use rsdeseq2::normalization::Offsets;
use rsdeseq2::prelude::{Analysis, DeseqBuilder, DesignMatrix, Replacement};
use rsdeseq2::transcript::*;
use serde_json::Value;

struct Case {
    counts: CountMatrix,
    offsets: RowMajorMatrix<f64>,
    dispersions: Vec<f64>,
    weights: Option<RowMajorMatrix<f64>>,
    design: DesignMatrix,
}

fn doubles(value: &Value) -> Vec<f64> {
    match value {
        Value::Array(values) => values.iter().flat_map(doubles).collect(),
        Value::String(text) => vec![text.parse().unwrap()],
        other => vec![other.as_f64().unwrap()],
    }
}

impl Case {
    fn read(value: &Value) -> Self {
        let rows = value["counts"].as_array().unwrap().len();
        let design = doubles(&value["design"]);
        let samples = value["design"].as_array().unwrap().len();
        let matrix = |name: &str| {
            RowMajorMatrix::from_row_major(rows, samples, doubles(&value[name])).unwrap()
        };
        let counts = doubles(&value["counts"])
            .iter()
            .map(|v| *v as u32)
            .collect();
        Self {
            counts: CountMatrix::from_row_major_u32(rows, samples, counts).unwrap(),
            offsets: matrix("offsets"),
            dispersions: doubles(&value["dispersions"]),
            weights: value.get("weights").map(|_| matrix("weights")),
            design: DesignMatrix::from_row_major(samples, design.len() / samples, design, None)
                .unwrap(),
        }
    }

    fn test(&self, groups: &FeatureGroups, options: &UsageOptions) -> UsageResults {
        let rows = self.counts.n_genes();
        let beta = RowMajorMatrix::from_elem(rows, self.design.n_coefficients(), 0.0).unwrap();
        let glm = GlmInput::new(
            &self.counts,
            Offsets::PerCell(&self.offsets),
            &self.dispersions,
        );
        differential_usage(
            UsageInput::new(
                match &self.weights {
                    Some(weights) => glm.weights(weights),
                    None => glm,
                },
                &self.design,
                &beta,
                &vec![1.0; rows],
            ),
            groups,
            options,
        )
        .unwrap()
    }

    fn one_gene(&self) -> FeatureGroups {
        FeatureGroups::from_labels(&vec![Some("g"); self.counts.n_genes()]).unwrap()
    }
}

fn oracle() -> Vec<Value> {
    serde_json::from_str(include_str!("data/usage_oracle.json")).unwrap()
}

#[test]
fn statistics_and_effects_equal_the_oracle() {
    for (index, value) in oracle().iter().enumerate() {
        let case = Case::read(value);
        let options = UsageOptions::coefficient(1, case.design.n_coefficients()).unwrap();
        let close = |actual: Option<f64>, expected: f64, bound: f64, label: &str| {
            let actual = actual.unwrap();
            let gap = (actual - expected).abs() / expected.abs().max(1.0);
            assert!(gap < bound, "case {index} {label}: {actual} {expected}");
        };
        for (limit, name) in [(10, "exact"), (1, "approximate")] {
            let results = case.test(&case.one_gene(), &options.clone().exact_limit(limit));
            let gene = &results.genes[0];
            close(
                gene.stat,
                doubles(&value["expected"]["stat"])[0],
                1e-10,
                "gene",
            );
            assert_eq!(gene.df, Some(case.counts.n_genes() - 1));
            // A pair uses the closed form, which equals the exact test.
            let name = if results.transcripts.len() == 2 {
                "exact"
            } else {
                name
            };
            let expected = doubles(&value["expected"][name]);
            for (row, expected) in results.transcripts.iter().zip(expected.as_chunks::<2>().0) {
                close(row.stat, expected[0], 1e-10, name);
                close(row.log2_fold_change, expected[1], 1e-8, "effect");
            }
        }
    }
}

#[test]
fn a_contrast_equals_the_same_effect_as_a_coefficient() {
    let case = Case::read(&oracle()[2]);
    let baseline = case.test(&case.one_gene(), &UsageOptions::coefficient(1, 2).unwrap());
    // Group means in place of intercept and difference; the ridge differs slightly.
    let samples = case.design.n_samples();
    let rows = (0..samples)
        .flat_map(|i| [f64::from(i < 3), f64::from(i >= 3)])
        .collect();
    let means = Case {
        design: DesignMatrix::from_row_major(samples, 2, rows, None).unwrap(),
        ..case
    };
    let contrast = means.test(&means.one_gene(), &UsageOptions::contrast(vec![-1.0, 1.0]));
    for (a, b) in baseline.transcripts.iter().zip(&contrast.transcripts) {
        assert!((a.stat.unwrap() - b.stat.unwrap()).abs() < 1e-3);
        assert!((a.log2_fold_change.unwrap() - b.log2_fold_change.unwrap()).abs() < 1e-3);
    }
}

#[test]
fn statistics_equal_edgers_deviances() {
    let (counts, factors) = divided_fixture();
    let names = counts.gene_names().unwrap().to_vec();
    let groups = genes(&names);
    let reference = table("reference/deseq2.tsv");
    let dispersions = names
        .iter()
        .map(|name| number(&reference[name], "dispersion").unwrap_or(f64::NAN))
        .collect::<Vec<_>>();
    let design = design();
    let beta = RowMajorMatrix::from_elem(names.len(), 2, 0.0).unwrap();
    let results = differential_usage(
        UsageInput::new(
            GlmInput::new(&counts, Offsets::PerCell(&factors), &dispersions),
            &design,
            &beta,
            &vec![1.0; names.len()],
        ),
        &groups,
        &UsageOptions::coefficient(1, 2).unwrap(),
    )
    .unwrap();
    // edgeR stops its fits at a tolerance near 1e-6.
    let close = |a: f64, b: f64| (a - b).abs() < 2e-4 * b.abs().max(1.0);
    let genes = table("reference/usage_genes.tsv");
    let mut compared = 0;
    for row in results
        .genes
        .iter()
        .filter(|row| row.status == UsageStatus::Tested)
    {
        let expected = &genes[&groups.names()[row.gene]];
        assert_eq!(row.df.unwrap() as f64, number(expected, "df").unwrap());
        assert!(close(row.stat.unwrap(), number(expected, "stat").unwrap()));
        compared += 1;
    }
    assert_eq!(compared, genes.len());
    let transcripts = table("reference/usage_transcripts.tsv");
    let mut methods = [0; 3];
    for row in results
        .transcripts
        .iter()
        .filter(|row| row.status == UsageStatus::Tested)
    {
        let expected = &transcripts[&names[row.transcript]];
        assert!(close(row.stat.unwrap(), number(expected, "stat").unwrap()));
        let effect = number(expected, "log2FoldChange").unwrap();
        // Without counts in one group the estimate is infinite.
        if effect.abs() < 8.0 && row.log2_fold_change.unwrap().abs() < 8.0 {
            assert!((row.log2_fold_change.unwrap() - effect).abs() < 2e-3);
        }
        methods[row.method.unwrap() as usize] += 1;
    }
    assert_eq!(methods.iter().sum::<i32>() as usize, transcripts.len());
    assert!(methods.iter().all(|&count| count > 0));
}

fn fitted_usage(threads: usize) -> (UsageResults, FeatureGroups) {
    let (counts, factors) = divided_fixture();
    let groups = genes(counts.gene_names().unwrap());
    let design = design();
    let builder = DeseqBuilder::new()
        .automatic_dispersion_means()
        .normalization_factors(factors);
    let request = Analysis::new(&counts, &design).replacement(Replacement::Off);
    let output = builder.run(&request).unwrap();
    let options = UsageOptions::coefficient(1, 2).unwrap();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .unwrap();
    let results = pool
        .install(|| {
            output
                .original_fit()
                .differential_usage(&counts, &groups, &options)
        })
        .unwrap();
    (results, groups)
}

#[test]
fn switched_genes_are_found_with_any_number_of_workers() {
    let (results, groups) = fitted_usage(1);
    assert_eq!(results, fitted_usage(4).0);
    let truth = table("truth.tsv");
    let (mut found, mut wrong) = (0, 0);
    for row in results
        .genes
        .iter()
        .filter(|row| row.padj.is_some_and(|p| p < 0.05))
    {
        match truth[&groups.names()[row.gene]]["usage_switched"].as_str() {
            "1" => found += 1,
            _ => wrong += 1,
        }
    }
    assert!(found >= 11 && wrong <= 1, "{found} {wrong}");
}

#[test]
fn order_and_unrelated_genes_do_not_matter() {
    let values = oracle();
    let case = Case::read(&values[4]);
    let options = UsageOptions::coefficient(1, 3).unwrap();
    let baseline = case.test(&case.one_gene(), &options);
    let (rows, samples) = (case.counts.n_genes(), case.counts.n_samples());
    // Reverse the transcripts and add a gene of one, an unmapped transcript
    // and a transcript without counts.
    let order = (0..rows).rev().chain([0, 1, 2]).collect::<Vec<_>>();
    let mut counts = Vec::new();
    let mut offsets = Vec::new();
    for &row in &order {
        counts.extend_from_slice(case.counts.row(row).unwrap());
        offsets.extend_from_slice(case.offsets.row(row).unwrap());
    }
    counts[(rows + 2) * samples..].fill(0);
    let extended = Case {
        counts: CountMatrix::from_row_major_u32(rows + 3, samples, counts).unwrap(),
        offsets: RowMajorMatrix::from_row_major(rows + 3, samples, offsets).unwrap(),
        dispersions: order.iter().map(|&row| case.dispersions[row]).collect(),
        weights: None,
        design: case.design.clone(),
    };
    let mut labels = vec![Some("g"); rows];
    labels.extend([Some("single"), None, Some("g")]);
    let groups = FeatureGroups::from_labels(&labels).unwrap();
    let results = extended.test(&groups, &options);
    for index in 0..rows {
        let (a, b) = (
            &baseline.transcripts[index],
            &results.transcripts[rows - 1 - index],
        );
        assert!((a.stat.unwrap() - b.stat.unwrap()).abs() < 1e-10);
        assert!((a.log2_fold_change.unwrap() - b.log2_fold_change.unwrap()).abs() < 1e-10);
        assert_eq!(b.method, Some(UsageMethod::Exact));
    }
    let status = |index: usize| results.transcripts[index].status;
    assert_eq!(status(rows), UsageStatus::SingleTranscript);
    assert_eq!(status(rows + 1), UsageStatus::NoGene);
    assert_eq!(status(rows + 2), UsageStatus::NotFitted);
    assert!(results.transcripts[rows].pvalue.is_none());
    assert_eq!(results.genes[0].n_transcripts, rows);
    assert_eq!(results.genes[1].status, UsageStatus::SingleTranscript);
    assert_eq!(results.genes[1].n_transcripts, 1);
}

#[test]
fn a_gene_with_hundreds_of_transcripts_is_tested() {
    let value = &oracle()[7];
    let case = Case::read(value);
    let copies = 60;
    let repeat = |values: &[f64]| values.repeat(copies);
    let rows = case.counts.n_genes() * copies;
    let large = Case {
        counts: CountMatrix::from_row_major_u32(rows, 6, case.counts.as_slice().repeat(copies))
            .unwrap(),
        offsets: RowMajorMatrix::from_row_major(rows, 6, repeat(case.offsets.as_slice())).unwrap(),
        dispersions: repeat(&case.dispersions),
        weights: None,
        design: case.design.clone(),
    };
    let results = large.test(&large.one_gene(), &UsageOptions::coefficient(1, 2).unwrap());
    // Copies leave the shared effect where it is, so the statistic scales.
    let expected = copies as f64 * doubles(&value["expected"]["stat"])[0];
    assert!((results.genes[0].stat.unwrap() / expected - 1.0).abs() < 1e-10);
    assert_eq!(results.genes[0].pvalue, Some(0.0));
}

#[test]
fn inputs_must_fit_together() {
    let case = Case::read(&oracle()[1]);
    let options = UsageOptions::coefficient(1, 2).unwrap();
    assert!(UsageOptions::coefficient(2, 2).is_err());
    let run = |groups: &FeatureGroups, options: &UsageOptions| {
        let beta = RowMajorMatrix::from_elem(3, 2, f64::NAN).unwrap();
        differential_usage(
            UsageInput::new(
                GlmInput::new(
                    &case.counts,
                    Offsets::PerCell(&case.offsets),
                    &case.dispersions,
                ),
                &case.design,
                &beta,
                &[1.0; 3],
            ),
            groups,
            options,
        )
    };
    // Missing starting values are not an error.
    assert_eq!(
        run(&case.one_gene(), &options).unwrap().genes[0].status,
        UsageStatus::Tested
    );
    let short = FeatureGroups::from_labels(&[Some("g"); 2]).unwrap();
    assert!(run(&short, &options).is_err());
    assert!(run(&case.one_gene(), &UsageOptions::contrast(vec![1.0])).is_err());
}
