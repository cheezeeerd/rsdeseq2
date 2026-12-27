//! From quantifications to expression and usage tables on the command line.
use super::numerical_assertions::read_export;
use super::*;

fn fixture(name: &str) -> String {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/transcripts");
    path.join(name).to_str().unwrap().to_string()
}

fn samples(tool: &str, count: usize) -> Vec<String> {
    (1..=count)
        .map(|sample| fixture(&format!("{tool}/sample{sample}")))
        .collect()
}

fn run(args: &[String]) -> (bool, String) {
    let output = Command::new(env!("CARGO_BIN_EXE_rsdeseq2"))
        .args(args)
        .output()
        .unwrap();
    let text = String::from_utf8(output.stderr).unwrap();
    (output.status.success(), text)
}

fn strings(args: &[&str]) -> Vec<String> {
    args.iter().map(ToString::to_string).collect()
}

fn column(path: &Path, name: &str) -> Vec<String> {
    let (header, rows) = read_export(path);
    let index = header.iter().position(|field| field == name).unwrap();
    rows.into_iter().map(|row| row[index].clone()).collect()
}

#[test]
fn quantifications_lead_to_usage_tables() {
    let dir = temp_dir("usage");
    let path = |name: &str| dir.join(name).to_str().unwrap().to_string();
    let mut args = strings(&["transcripts", "--salmon"]);
    args.extend(samples("salmon_gibbs", 6));
    args.extend(["--counts-output".into(), path("counts.tsv")]);
    args.extend(["--normalization-factors-output".into(), path("factors.tsv")]);
    args.extend(["--overdispersion-output".into(), path("rta.tsv")]);
    let (success, message) = run(&args);
    assert!(success, "{message}");
    assert!(message.contains("120 resamples in total"), "{message}");
    let (header, rows) = read_export(&dir.join("counts.tsv"));
    assert_eq!(header.last().unwrap(), "sample6");
    assert_eq!(rows.len(), 292);
    assert!(
        column(&dir.join("rta.tsv"), "overdispersion")
            .iter()
            .all(|value| value.parse::<f64>().unwrap() >= 1.0)
    );

    let mut args = strings(&["usage", "--counts"]);
    args.push(path("counts.tsv"));
    args.extend(["--normalization-factors".into(), path("factors.tsv")]);
    args.extend(["--design".into(), fixture("design.tsv")]);
    args.extend(["--tx2gene".into(), fixture("tx2gene.tsv")]);
    args.extend(["--transcript-output".into(), path("transcripts.tsv")]);
    args.extend(["--gene-output".into(), path("genes.tsv")]);
    let (success, message) = run(&args);
    assert!(success, "{message}");
    let called = |name: &str| {
        column(&dir.join(name), "padj")
            .iter()
            .filter(|value| value.parse::<f64>().is_ok_and(|p| p < 0.05))
            .count()
    };
    assert!(called("genes.tsv") >= 11);
    let baseline = fs::read_to_string(dir.join("transcripts.tsv")).unwrap();
    // The named coefficient, its index and its contrast are the default test.
    for target in [
        ["--coefficient-name", "treated"],
        ["--coefficient", "1"],
        ["--contrast", "0,1"],
    ] {
        let mut args = args.clone();
        args.extend(strings(&target));
        assert!(run(&args).0);
        let text = fs::read_to_string(dir.join("transcripts.tsv")).unwrap();
        assert_eq!(text, baseline, "{target:?}");
    }
    args.extend(strings(&["--coefficient", "1", "--contrast", "0,1"]));
    let (success, message) = run(&args);
    assert!(!success && message.contains("only one of"), "{message}");
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn gene_level_counts_need_a_gene_map() {
    let dir = temp_dir("gene-level");
    let output = dir.join("counts.tsv").to_str().unwrap().to_string();
    let mut args = strings(&["transcripts", "--kallisto"]);
    args.extend(samples("kallisto", 2));
    args.extend(strings(&["--sample-names", "a,b", "--level", "gene"]));
    args.extend(["--counts-output".into(), output.clone()]);
    let (success, message) = run(&args);
    assert!(!success && message.contains("--tx2gene"), "{message}");
    assert!(!Path::new(&output).exists());
    args.extend(["--tx2gene".into(), fixture("tx2gene.tsv")]);
    let (success, message) = run(&args);
    assert!(success, "{message}");
    let (header, rows) = read_export(Path::new(&output));
    assert_eq!(header, ["gene", "a", "b"]);
    assert_eq!(rows.len(), 124);
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn rsem_and_gencode_names_are_read() {
    let dir = temp_dir("rsem");
    let path = |name: &str| dir.join(name).to_str().unwrap().to_string();
    let inputs = [1, 2].map(|sample| {
        let text = fs::read_to_string(fixture(&format!("rsem/sample{sample}.isoforms.results")));
        // Give the transcripts names as in a GENCODE FASTA file.
        let text = text.unwrap();
        let mut lines = text.lines();
        let mut renamed = format!("{}\n", lines.next().unwrap());
        for line in lines {
            let (name, rest) = line.split_once('\t').unwrap();
            let gene = name.split('.').next().unwrap();
            renamed.push_str(&format!(
                "{name}|{gene}|-|-|{name}|{gene}|100|lncRNA|\t{rest}\n"
            ));
        }
        let name = path(&format!("s{sample}.isoforms.results"));
        fs::write(&name, renamed).unwrap();
        name
    });
    let mut args = strings(&["transcripts", "--rsem-gibbs-samples", "200", "--rsem"]);
    args.extend(inputs);
    args.extend(["--counts-output".into(), path("counts.tsv")]);
    args.extend(["--tx2gene-output".into(), path("map.tsv")]);
    args.extend(["--estimated-counts-output".into(), path("estimated.tsv")]);
    args.extend(["--effective-lengths-output".into(), path("lengths.tsv")]);
    let (success, message) = run(&args);
    assert!(success, "{message}");
    let (header, rows) = read_export(&dir.join("counts.tsv"));
    assert_eq!(header, ["gene", "s1", "s2"]);
    assert_eq!(rows[0][0], "tx001.1");
    let map = fs::read_to_string(dir.join("map.tsv")).unwrap();
    assert!(map.starts_with("transcript\tgene\ntx001.1\ttx001\n"));
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn quantifications_without_resamples_are_rejected() {
    let dir = temp_dir("no-resamples");
    let table = "target_id\tlength\teff_length\test_counts\ttpm\nt1\t100\t50\t6\t1\n";
    fs::write(dir.join("abundance.tsv"), table).unwrap();
    let output = dir.join("counts.tsv");
    let args = [
        "transcripts",
        "--kallisto",
        dir.to_str().unwrap(),
        "--counts-output",
        output.to_str().unwrap(),
    ];
    let (success, message) = run(&strings(&args));
    assert!(!success && message.contains("resamples"), "{message}");
    assert!(!output.exists());
    fs::remove_dir_all(dir).unwrap();
}
