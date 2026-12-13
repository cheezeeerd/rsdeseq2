# ![rsdeseq2](docs/rsdeseq2.svg)

**DESeq2-compatible differential expression in Rust.** Analyze RNA-seq counts
from the command line, a Rust application, or R. The CLI and Rust library
run without R or DESeq2.

[CLI guide](docs/cli.md) · [Rust API](https://docs.rs/rsdeseq2) ·
[R guide](docs/r-wrapper.md) · [Examples](#compare-treated-and-control-samples) ·
[Compatibility](docs/compatibility.md) · [Benchmarks](#release-build-benchmark)

## Installation

[Download the CLI for Linux, macOS, or Windows](https://github.com/deminden/rsdeseq2/releases)
or install from [crates.io](https://crates.io/crates/rsdeseq2) with
**Rust 1.96.0 or newer** and Cargo.

### Command line

```sh
cargo install rsdeseq2 --locked
```

### Rust library

```sh
cargo add rsdeseq2
```

### R package

With Rust, R, and the native build tools installed, run this from the
repository root.

```sh
R CMD INSTALL r-pkg/rsdeseq2
```

<details>
<summary>Build the CLI or Rust library from a local checkout</summary>

Install the CLI from the repository root.

```sh
cargo install --path crates/rsdeseq2 --locked
```

To use a local copy of the library, run this in your Rust project.

```sh
cargo add rsdeseq2 --path /path/to/rsdeseq2/crates/rsdeseq2
```

</details>

## Compare treated and control samples

Use the same sample IDs in both files.

| File | Contents |
| --- | --- |
| `counts.tsv` | A `gene` column followed by one column of raw counts per sample |
| `samples.tsv` | A `sample` column and a `condition` column with values `control` or `treated` |

Both examples write per-gene log2 fold changes and adjusted p-values to
`differential_expression.tsv`. Positive log2 fold changes mean higher
expression in the treated group.

<a name="rust"></a>
<details>
<summary><strong>Rust</strong> · Compare samples with <code>DeseqBuilder</code></summary>

Save this as `src/main.rs` in your Rust project. Run `cargo run` from the
project directory with both TSV files there.

```rust
use rsdeseq2::io::{
    align_sample_levels_to_samples, read_count_matrix_tsv, read_sample_levels_tsv,
    write_deseq_results_tsv,
};
use rsdeseq2::prelude::{Analysis, DeseqBuilder, DesignMatrix, ResultColumn};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let counts = read_count_matrix_tsv("counts.tsv")?;
    let samples = read_sample_levels_tsv("samples.tsv")?;
    let sample_names = counts.sample_names().ok_or("missing sample names")?;
    let conditions = align_sample_levels_to_samples(&samples, sample_names)?;

    // Each row is an intercept followed by the treated-group indicator.
    let mut values = Vec::with_capacity(2 * conditions.len());
    for condition in conditions {
        let treated = match condition.as_str() {
            "control" => 0.0,
            "treated" => 1.0,
            _ => return Err(format!("unknown condition: {condition}").into()),
        };
        values.extend([1.0, treated]);
    }
    let design = DesignMatrix::from_row_major(
        counts.n_samples(),
        2,
        values,
        Some(vec!["Intercept".into(), "treated_vs_control".into()]),
    )?;

    let analysis = Analysis::new(&counts, &design)
        .result(ResultColumn::Name("treated_vs_control"));
    let output = DeseqBuilder::new().run(&analysis)?;
    let results = output.results().ok_or("analysis returned no results")?;
    write_deseq_results_tsv("differential_expression.tsv", results)?;
    Ok(())
}
```

Use `DeseqBuilder::run(&Analysis)` to run a full analysis or stop after a
specific stage. [Analysis API](docs/design/run-entry-point.md) ·
[Example with a design matrix](crates/rsdeseq2/README.md#rust-usage)

</details>

<a name="r"></a>
<details>
<summary><strong>R</strong> · Compare samples with <code>rsdeseq2::DESeq</code></summary>

Run this in the directory containing both TSV files.

```r
counts <- as.matrix(read.delim("counts.tsv", row.names = 1, check.names = FALSE))
samples <- read.delim("samples.tsv", row.names = 1)
stopifnot(all(colnames(counts) %in% rownames(samples)))
samples <- samples[colnames(counts), , drop = FALSE]
samples$condition <- factor(samples$condition, levels = c("control", "treated"))

design <- model.matrix(~ condition, data = samples)
fit <- rsdeseq2::DESeq(counts, design = design)
res <- as.data.frame(rsdeseq2::results(fit, name = "conditiontreated"))

write.table(
  data.frame(gene = rownames(res), res),
  "differential_expression.tsv",
  sep = "\t", quote = FALSE, row.names = FALSE
)
```

The R package also accepts lists, formulas, and supported `DESeqDataSet`
inputs. [R usage guide](docs/r-wrapper.md)

</details>

For the command-line workflow, see the [CLI guide](docs/cli.md).

## Supported workflows

- **Normalization** with ratio or `poscounts` size factors, or supplied
  normalization factors.
- **Differential expression** with dispersion estimation, negative-binomial
  Wald or likelihood-ratio tests, coefficients, contrasts, and adjusted p-values.
- **Outlier handling** with Cook's distance diagnostics, count replacement,
  and refitting. Independent filtering is also available.
- **Transformations and shrinkage** with VST, rlog, normal shrinkage, and
  the documented `ashr`- and `apeglm`-style workflows.

The R package supports selected Bioconductor result objects. Formula
evaluation covers the documented R-style terms. Custom formula functions,
`glmGamPoi`, and plotting are outside the supported workflows.

[Compatibility guide](docs/compatibility.md) ·
[Supported methods by interface](docs/native-supported-contract.md)

## Validation and performance

The default mode in rsdeseq2 0.8.0 targets [DESeq2 1.54.0](https://bioconductor.org/packages/3.24/bioc/html/DESeq2.html)
in Bioconductor 3.24. Across 11 GTEx v8 Kidney Cortex Wald contrasts,
**no genes changed significance** at adjusted p-value cutoffs of 0.05 or 0.1.
Missing values matched the independent DESeq2 reference in every result column.

| Result | Maximum absolute difference |
| --- | ---: |
| Log2 fold change | `4.97e-6` |
| Standard error | `2.83e-5` |
| p-value | `2.16e-5` |
| Adjusted p-value | `4.15e-4` |

The comparison used Compatible mode with the Portable profile. The fits
estimated normalization and dispersions with Cook's masking, count
replacement, and independent filtering disabled.

[Precision report](docs/reports/precision-deseq2-1.54.0.md) ·
[Per-contrast measurements](docs/data/precision_1.54.0_compatible.tsv) ·
[Significance checks](docs/data/precision_1.54.0_significance.tsv)

### Release-build benchmark

The 0.8.0 release build ran the same 11 contrasts in Compatible mode on an
Apple M5. Wall time sums the median time for each contrast across three
alternating pairs. Peak memory is the highest resident set size recorded
for any one run.

| Workers | Wall time | Peak memory |
| ---: | ---: | ---: |
| 1 | 34.04 s | 249.59 MiB |
| 4 | 12.12 s | 252.62 MiB |

[Benchmark procedure](docs/benchmarks.md#080-release-build-comparison) ·
[Raw timings](docs/data/precision_0.8.0_release_timings.tsv)

## Documentation

- [All guides](docs/README.md) · [0.8.0 release notes](docs/releases/0.8.0.md)
- [Algorithms](docs/algorithms.md) · [Benchmarks](docs/benchmarks.md) · [Reproducibility](docs/reproducibility.md)
- [Development](docs/development.md) · [Contributing](CONTRIBUTING.md) · [Release checklist](docs/release.md)

## Support and citation

[Report an issue](https://github.com/deminden/rsdeseq2/issues) with the
rsdeseq2 version, the command or API call, and the input dimensions.
For differences from DESeq2, include the R and DESeq2 versions.

Cite the exact rsdeseq2 release you used. For the statistical method, cite
Love, Huber, and Anders (2014),
[Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2](https://doi.org/10.1186/s13059-014-0550-8).

## License

rsdeseq2 is an independent implementation released under the [MIT license](LICENSE).
The [provenance ledger](docs/provenance/ledger.md) records the papers,
documentation, and black-box R runs behind each source file.
The [third-party notices](THIRD_PARTY_NOTICES.md) list the published
coefficients and public-domain tables used by the project.

All [Rust dependencies](docs/provenance/dependencies.md) of the crates, CLI,
and R package are available under MIT, the Unlicense, or Zlib across all
feature combinations. The project's `rcompat-collate` crate handles locale
collation. External validation datasets retain their own terms.
