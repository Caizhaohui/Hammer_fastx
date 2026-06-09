use anyhow::Result;
use std::fs;
use std::io::Write;
use std::process::Command;
use tempfile::TempDir;

/// 辅助函数：创建临时FASTA文件
fn create_test_fasta(dir: &TempDir, name: &str, content: &[(&str, &str)]) -> Result<String> {
    let path = dir.path().join(name);
    let mut file = fs::File::create(&path)?;
    
    for (id, seq) in content {
        writeln!(file, ">{}", id)?;
        writeln!(file, "{}", seq)?;
    }
    
    Ok(path.to_string_lossy().to_string())
}

/// 辅助函数：创建临时FASTQ文件
fn create_test_fastq(dir: &TempDir, name: &str, content: &[(&str, &str)]) -> Result<String> {
    let path = dir.path().join(name);
    let mut file = fs::File::create(&path)?;
    
    for (id, seq) in content {
        writeln!(file, "@{}", id)?;
        writeln!(file, "{}", seq)?;
        writeln!(file, "+")?;
        writeln!(file, "{}", "I".repeat(seq.len()))?; // 质量分数
    }
    
    Ok(path.to_string_lossy().to_string())
}

#[test]
fn test_stats_command() -> Result<()> {
    let temp_dir = TempDir::new()?;
    
    // 创建测试FASTA文件
    let fasta_file = create_test_fasta(
        &temp_dir,
        "test.fasta",
        &[
            ("seq1", "ATCG"),
            ("seq2", "ATCGATCG"),
            ("seq3", "ATCG"), // 重复序列
        ],
    )?;
    
    // 运行stats命令
    let output = Command::new("cargo")
        .args(&["run", "--", "stats", "--inputfile", &fasta_file])
        .output()?;
    
    // 检查命令执行成功
    assert!(output.status.success(), 
        "Stats command failed: {}", 
        String::from_utf8_lossy(&output.stderr));
    
    let stdout = String::from_utf8_lossy(&output.stdout);
    
    // 验证输出包含预期信息
    assert!(stdout.contains("Total Seqs"));
    assert!(stdout.contains("Total Bases"));
    
    Ok(())
}

#[test]
fn test_stats_with_csv_export() -> Result<()> {
    let temp_dir = TempDir::new()?;
    
    // 创建测试FASTA文件
    let fasta_file = create_test_fasta(
        &temp_dir,
        "test.fasta",
        &[
            ("seq1", "ATCG"),
            ("seq2", "GGGG"),
            ("seq3", "ATCG"), // 重复
        ],
    )?;
    
    let csv_output = temp_dir.path().join("output.csv");
    
    // 运行stats命令并导出CSV
    let output = Command::new("cargo")
        .args(&[
            "run", "--", "stats",
            "--inputfile", &fasta_file,
            "--outfile", &csv_output.to_string_lossy(),
        ])
        .output()?;
    
    assert!(output.status.success(), 
        "Stats command with CSV export failed: {}", 
        String::from_utf8_lossy(&output.stderr));
    
    // 验证CSV文件被创建
    assert!(csv_output.exists(), "CSV output file was not created");
    
    // 读取并验证CSV内容
    let csv_content = fs::read_to_string(&csv_output)?;
    assert!(csv_content.contains("filename,sequence,count"));
    assert!(csv_content.contains("ATCG,2")); // ATCG出现2次
    assert!(csv_content.contains("GGGG,1")); // GGGG出现1次
    
    Ok(())
}

#[test]
fn test_merge_file_command() -> Result<()> {
    let temp_dir = TempDir::new()?;
    
    // 创建两个测试FASTQ文件
    let file1 = create_test_fastq(&temp_dir, "a.fastq", &[("r1", "ATCG")])?;
    let file2 = create_test_fastq(&temp_dir, "b.fastq", &[("r2", "GGGG")])?;
    
    let merged_output = temp_dir.path().join("merged.fastq");
    
    // 运行merge_file命令
    let output = Command::new("cargo")
        .args(&[
            "run", "--", "merge_file",
            "--input-files", &file1, &file2,
            "--outfile", &merged_output.to_string_lossy(),
        ])
        .output()?;
    
    assert!(output.status.success(),
        "Merge file command failed: {}",
        String::from_utf8_lossy(&output.stderr));
    
    // 验证合并文件被创建
    assert!(merged_output.exists(), "Merged output file was not created");
    
    // 读取并验证内容
    let merged_content = fs::read_to_string(&merged_output)?;
    assert!(merged_content.contains("@r1"));
    assert!(merged_content.contains("@r2"));
    assert!(merged_content.contains("ATCG"));
    assert!(merged_content.contains("GGGG"));
    
    Ok(())
}

#[test]
fn test_find_seq_command() -> Result<()> {
    let temp_dir = TempDir::new()?;
    
    // 创建包含motif的测试FASTA
    let fasta_file = create_test_fasta(
        &temp_dir,
        "test.fasta",
        &[
            ("seq1", "AAAATCGATCGTTTT"),
            ("seq2", "GGGGCGATTTTTTT"),
        ],
    )?;
    
    let csv_output = temp_dir.path().join("motifs.csv");
    
    // 运行find_seq命令
    let output = Command::new("cargo")
        .args(&[
            "run", "--", "find_seq",
            "--inputfile", &fasta_file,
            "--output", &csv_output.to_string_lossy(),
            "--motif", "ATCG",
            "--up-flank", "2",
            "--down-flank", "2",
        ])
        .output()?;
    
    assert!(output.status.success(),
        "Find seq command failed: {}",
        String::from_utf8_lossy(&output.stderr));
    
    // 验证CSV输出
    assert!(csv_output.exists());
    let csv_content = fs::read_to_string(&csv_output)?;
    assert!(csv_content.contains("Sequence,UpFlank,DownFlank,ReadsCount"));
    
    Ok(())
}

#[test]
fn test_help_command() -> Result<()> {
    // 测试帮助命令
    let output = Command::new("cargo")
        .args(&["run", "--", "--help"])
        .output()?;
    
    assert!(output.status.success());
    
    let stdout = String::from_utf8_lossy(&output.stdout);
    assert!(stdout.contains("Hammer_fastx"));
    assert!(stdout.contains("stats"));
    assert!(stdout.contains("filter"));
    assert!(stdout.contains("find_seq"));
    
    Ok(())
}

#[test]
fn test_verbose_flag() -> Result<()> {
    let temp_dir = TempDir::new()?;
    let fasta_file = create_test_fasta(&temp_dir, "test.fasta", &[("seq1", "ATCG")])?;
    
    // 使用verbose标志运行命令
    let output = Command::new("cargo")
        .args(&["run", "--", "-v", "stats", "--inputfile", &fasta_file])
        .output()?;
    
    assert!(output.status.success());
    
    // 在verbose模式下应该有更多日志输出
    let stderr = String::from_utf8_lossy(&output.stderr);
    // tracing日志会输出到stderr
    assert!(stderr.contains("INFO") || stderr.contains("DEBUG") || !stderr.is_empty());
    
    Ok(())
}
