use anyhow::Result;
use assert_cmd::Command;
use flate2::write::GzEncoder;
use flate2::Compression;
use predicates::prelude::*;
use std::fs;
use std::io::{BufWriter, Write as IoWrite};
use std::path::{Path, PathBuf};
use tempfile::TempDir;

// ── Helpers ──────────────────────────────────────────────────────────────

fn binary() -> Command {
    Command::cargo_bin("hammer_fastx").unwrap()
}

fn create_test_fasta(dir: &TempDir, name: &str, content: &[(&str, &str)]) -> Result<String> {
    let path = dir.path().join(name);
    let mut file = fs::File::create(&path)?;
    for (id, seq) in content {
        writeln!(file, ">{}", id)?;
        writeln!(file, "{}", seq)?;
    }
    Ok(path.to_string_lossy().to_string())
}

fn create_test_fastq(dir: &TempDir, name: &str, content: &[(&str, &str)]) -> Result<String> {
    let path = dir.path().join(name);
    let mut file = fs::File::create(&path)?;
    for (id, seq) in content {
        writeln!(file, "@{}", id)?;
        writeln!(file, "{}", seq)?;
        writeln!(file, "+")?;
        writeln!(file, "{}", "I".repeat(seq.len()))?;
    }
    Ok(path.to_string_lossy().to_string())
}

fn create_gz_fasta(dir: &TempDir, name: &str, content: &[(&str, &str)]) -> Result<PathBuf> {
    let path = dir.path().join(name);
    let file = fs::File::create(&path)?;
    let mut enc = GzEncoder::new(BufWriter::new(file), Compression::default());
    for (id, seq) in content {
        writeln!(enc, ">{}", id)?;
        writeln!(enc, "{}", seq)?;
    }
    enc.finish()?;
    Ok(path)
}

fn fixture_path(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures").join(name)
}

// ── Stats ────────────────────────────────────────────────────────────────

#[test]
fn test_stats_fasta() -> Result<()> {
    let tmp = TempDir::new()?;
    let fasta = create_test_fasta(&tmp, "test.fasta", &[
        ("seq1", "ATCG"),
        ("seq2", "ATCGATCG"),
        ("seq3", "ATCG"),
    ])?;

    binary()
        .args(["stats", "--inputfile", &fasta])
        .assert()
        .success()
        .stdout(predicate::str::contains("Total Seqs"))
        .stdout(predicate::str::contains("Total Bases"));

    Ok(())
}

#[test]
fn test_stats_with_csv_export() -> Result<()> {
    let tmp = TempDir::new()?;
    let fasta = create_test_fasta(&tmp, "test.fasta", &[
        ("seq1", "ATCG"),
        ("seq2", "GGGG"),
        ("seq3", "ATCG"),
    ])?;
    let csv_out = tmp.path().join("out.csv");

    binary()
        .args(["stats", "--inputfile", &fasta, "--outfile"])
        .arg(&csv_out)
        .assert()
        .success();

    let csv = fs::read_to_string(&csv_out)?;
    assert!(csv.contains("filename,sequence,count"));
    assert!(csv.contains("ATCG,2"));
    assert!(csv.contains("GGGG,1"));

    Ok(())
}

#[test]
fn test_stats_fastq_input() -> Result<()> {
    let tmp = TempDir::new()?;
    let fastq = create_test_fastq(&tmp, "test.fastq", &[
        ("r1", "ACGT"),
        ("r2", "TTTT"),
    ])?;

    binary()
        .args(["stats", "--inputfile", &fastq])
        .assert()
        .success()
        .stdout(predicate::str::contains("Total Seqs"));

    Ok(())
}

#[test]
fn test_stats_gz_fasta() -> Result<()> {
    let tmp = TempDir::new()?;
    let gz = create_gz_fasta(&tmp, "test.fasta.gz", &[
        ("s1", "ACGT"),
        ("s2", "TTTT"),
    ])?;

    binary()
        .args(["stats", "--inputfile", &gz.to_string_lossy()])
        .assert()
        .success()
        .stdout(predicate::str::contains("Total Seqs"));

    Ok(())
}

#[test]
fn test_stats_multiple_files() -> Result<()> {
    let tmp = TempDir::new()?;
    let f1 = create_test_fasta(&tmp, "a.fasta", &[("s1", "ACGT")])?;
    let f2 = create_test_fasta(&tmp, "b.fasta", &[("s2", "TTTT")])?;

    binary()
        .args(["stats", "--inputfile", &f1, &f2])
        .assert()
        .success()
        .stdout(predicate::str::contains("Total Seqs"));

    Ok(())
}

// ── merge_file ───────────────────────────────────────────────────────────

#[test]
fn test_merge_file_basic() -> Result<()> {
    let tmp = TempDir::new()?;
    let f1 = create_test_fastq(&tmp, "a.fastq", &[("r1", "ATCG")])?;
    let f2 = create_test_fastq(&tmp, "b.fastq", &[("r2", "GGGG")])?;
    let out = tmp.path().join("merged.fastq");

    binary()
        .args(["merge_file", "--input-files", &f1, &f2, "--outfile"])
        .arg(&out)
        .assert()
        .success();

    let content = fs::read_to_string(&out)?;
    assert!(content.contains("@r1"));
    assert!(content.contains("@r2"));

    Ok(())
}

#[test]
fn test_merge_file_keep_order() -> Result<()> {
    let tmp = TempDir::new()?;
    let f1 = create_test_fastq(&tmp, "a.fastq", &[("r1", "AAAA")])?;
    let f2 = create_test_fastq(&tmp, "b.fastq", &[("r2", "CCCC")])?;
    let out = tmp.path().join("merged.fastq");

    binary()
        .args(["merge_file", "--input-files", &f1, &f2, "--keep-order", "--outfile"])
        .arg(&out)
        .assert()
        .success();

    let content = fs::read_to_string(&out)?;
    assert!(content.contains("@r1"));
    assert!(content.contains("@r2"));
    // In keep-order mode, r1 should appear before r2
    let pos_r1 = content.find("@r1").unwrap();
    let pos_r2 = content.find("@r2").unwrap();
    assert!(pos_r1 < pos_r2, "r1 should appear before r2 in keep-order mode");

    Ok(())
}

#[test]
fn test_merge_file_shuffle() -> Result<()> {
    let tmp = TempDir::new()?;
    let f1 = create_test_fastq(&tmp, "a.fastq", &[("r1", "AAAA")])?;
    let f2 = create_test_fastq(&tmp, "b.fastq", &[("r2", "CCCC")])?;
    let out = tmp.path().join("merged.fastq");

    binary()
        .args(["merge_file", "--input-files", &f1, &f2, "--shuffle", "--outfile"])
        .arg(&out)
        .assert()
        .success();

    let content = fs::read_to_string(&out)?;
    // Both reads must be present regardless of shuffle order
    assert!(content.contains("@r1"));
    assert!(content.contains("@r2"));

    Ok(())
}

#[test]
fn test_merge_file_fastq_to_fasta() -> Result<()> {
    let tmp = TempDir::new()?;
    let f1 = create_test_fastq(&tmp, "a.fastq", &[("r1", "ACGT")])?;
    let out = tmp.path().join("out.fasta");

    binary()
        .args(["merge_file", "--input-files", &f1, "--fastq-to-fasta", "--outfile"])
        .arg(&out)
        .assert()
        .success();

    let content = fs::read_to_string(&out)?;
    assert!(content.starts_with('>'), "FASTQ→FASTA output should start with '>'");

    Ok(())
}

#[test]
fn test_merge_file_gz_output() -> Result<()> {
    let tmp = TempDir::new()?;
    let f1 = create_test_fastq(&tmp, "a.fastq", &[("r1", "ACGT")])?;
    let f2 = create_test_fastq(&tmp, "b.fastq", &[("r2", "TTTT")])?;
    let out = tmp.path().join("merged.fastq.gz");

    binary()
        .args(["merge_file", "--input-files", &f1, &f2, "--outfile"])
        .arg(&out)
        .assert()
        .success();

    // Verify it's a valid gzip file by reading first 2 bytes (gzip magic number)
    let data = fs::read(&out)?;
    assert_eq!(&data[0..2], &[0x1f, 0x8b], "Output should be valid gzip");

    Ok(())
}

// ── find_seq ─────────────────────────────────────────────────────────────

#[test]
fn test_find_seq_with_flanks() -> Result<()> {
    let tmp = TempDir::new()?;
    let fasta = create_test_fasta(&tmp, "test.fasta", &[
        ("seq1", "AAAATCGATCGTTTT"),
        ("seq2", "GGGGCGATTTTTTT"),
    ])?;
    let csv_out = tmp.path().join("motifs.csv");

    binary()
        .args(["find_seq", "--inputfile", &fasta, "--output"])
        .arg(&csv_out)
        .args(["--motif", "ATCG", "--up-flank", "2", "--down-flank", "2"])
        .assert()
        .success();

    let csv = fs::read_to_string(&csv_out)?;
    assert!(csv.contains("Sequence,UpFlank,DownFlank,ReadsCount"));

    Ok(())
}

#[test]
fn test_find_seq_default_flanks() -> Result<()> {
    let tmp = TempDir::new()?;
    // Use a long sequence so default 40/40 flanks still fit
    let long_seq = "A".repeat(40) + "ATCG" + &"T".repeat(40);
    let fasta = create_test_fasta(&tmp, "test.fasta", &[("seq1", &long_seq)])?;
    let csv_out = tmp.path().join("motifs.csv");

    binary()
        .args(["find_seq", "--inputfile", &fasta, "--output"])
        .arg(&csv_out)
        .args(["--motif", "ATCG"])
        .assert()
        .success();

    assert!(csv_out.exists());

    Ok(())
}

// ── filter ───────────────────────────────────────────────────────────────

#[test]
fn test_filter_by_length() -> Result<()> {
    let tmp = TempDir::new()?;
    let fasta = create_test_fasta(&tmp, "input.fasta", &[
        ("short", "AC"),      // 4bp -> filtered out (< 5)
        ("medium", "ACGTACGT"), // 8bp -> kept
        ("long", "ACGTACGTACGTACGTACGT"), // 20bp -> filtered out (> 10)
    ])?;
    let out = tmp.path().join("filtered.fasta");

    binary()
        .args(["filter", "--input-files", &fasta, "--outfile"])
        .arg(&out)
        .args(["-m", "5", "-M", "10"])
        .assert()
        .success();

    let content = fs::read_to_string(&out)?;
    assert!(content.contains("medium"));
    assert!(!content.contains("short"));
    assert!(!content.contains("long"));

    Ok(())
}

// ── count_AA ─────────────────────────────────────────────────────────────

#[test]
fn test_count_aa_basic() -> Result<()> {
    let tmp = TempDir::new()?;

    // Reference protein
    let ref_path = tmp.path().join("ref.fasta");
    fs::write(&ref_path, ">reference\nMDSLKIRSNFKGLRNYKLPVL\n")?;

    // Input directory with matching reads
    let input_dir = tmp.path().join("input");
    fs::create_dir_all(&input_dir)?;
    fs::write(input_dir.join("sample1.fasta"), ">r1\nMDSLKIRSNF\n>r2\nKIRSNFKGLR\n")?;

    // Output directory
    let output_dir = tmp.path().join("output");
    fs::create_dir_all(&output_dir)?;

    binary()
        .args([
            "count_AA",
            "-r", &ref_path.to_string_lossy(),
            "-i", &input_dir.to_string_lossy(),
            "-o", &output_dir.to_string_lossy(),
            "--match-len", "6",
            "--threads", "2",
        ])
        .assert()
        .success();

    // Verify output CSV exists
    let csv_path = output_dir.join("sample1_mutation.csv");
    assert!(csv_path.exists(), "Mutation CSV should be created");
    let content = fs::read_to_string(&csv_path)?;
    assert!(content.contains("Mutation,Count"));

    Ok(())
}

// ── DNA2AA ───────────────────────────────────────────────────────────────

#[test]
fn test_dna2aa_basic() -> Result<()> {
    let tmp = TempDir::new()?;

    // Input directory with DNA FASTA
    let input_dir = tmp.path().join("dna_input");
    fs::create_dir_all(&input_dir)?;
    // ATGTGGTAA translates to MW (stop at TAA) — only 2 AA
    fs::write(input_dir.join("gene1.fasta"), ">gene1\nATGTGGTAA\n")?;

    // Output directory
    let output_dir = tmp.path().join("dna_output");
    fs::create_dir_all(&output_dir)?;

    binary()
        .args([
            "DNA2AA",
            "-i", &input_dir.to_string_lossy(),
            "-o", &output_dir.to_string_lossy(),
            "--aa-length", "2",
        ])
        .assert()
        .success();

    // Output file is named <stem>_protein.fasta
    let output_file = output_dir.join("gene1_protein.fasta");
    assert!(output_file.exists(), "Output protein file should be created");
    let content = fs::read_to_string(&output_file)?;
    assert!(content.contains("MW"), "Translation should produce 'MW' from ATGTGGTAA");

    Ok(())
}

// ── CLI flags ────────────────────────────────────────────────────────────

#[test]
fn test_help_command() {
    binary()
        .arg("--help")
        .assert()
        .success()
        .stdout(predicate::str::contains("Hammer_fastx"))
        .stdout(predicate::str::contains("stats"))
        .stdout(predicate::str::contains("filter"))
        .stdout(predicate::str::contains("find_seq"));
}

#[test]
fn test_verbose_flag() -> Result<()> {
    let tmp = TempDir::new()?;
    let fasta = create_test_fasta(&tmp, "test.fasta", &[("seq1", "ACGT")])?;

    binary()
        .args(["-v", "stats", "--inputfile", &fasta])
        .assert()
        .success()
        .stdout(predicate::str::contains("Starting Hammer_fastx"));

    Ok(())
}
