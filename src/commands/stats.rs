use crate::utils::{detect_format, Format};
use anyhow::Result;
use bio::io::{fasta, fastq};
use clap::Parser;
use csv::Writer;
use flate2::bufread::MultiGzDecoder;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use tracing::{info, warn};

#[derive(Parser, Debug)]
pub struct Args {
    #[arg(long, help = "One or more input files (wildcards supported, e.g., '*.fasta')", required = true, num_args = 1..)]
    pub inputfile: Vec<PathBuf>,
    #[arg(long, help = "Output CSV file for per-sequence counts")]
    pub outfile: Option<PathBuf>,
}

struct FileStats {
    filename: String,
    count: u64,
    total_len: u64,
    min_len: usize,
    max_len: usize,
}

fn get_sample_name(path: &Path) -> Result<String> {
    let filename = path
        .file_name()
        .and_then(|n| n.to_str())
        .ok_or_else(|| anyhow::anyhow!("Invalid filename: {:?}", path))?;

    let stem1 = Path::new(filename)
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or(filename);
    
    if stem1.ends_with(".fastq") || stem1.ends_with(".fa") || stem1.ends_with(".fasta") || stem1.ends_with(".fq") {
        Ok(Path::new(stem1)
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or(stem1)
            .to_string())
    } else {
        Ok(stem1.to_string())
    }
}

fn print_stats_table(stats: &[FileStats]) {
    if stats.is_empty() {
        warn!("No files processed or no sequences found.");
        return;
    }

    println!("\n====================================== Sequence Statistics Summary ======================================");
    println!("{:<30} {:>15} {:>18} {:>10} {:>10} {:>12}",
             "Sample Name", "Total Seqs", "Total Bases", "Min Length", "Max Length", "Avg Length");
    println!("{:-<30} {:-<15} {:-<18} {:-<10} {:-<10} {:-<12}",
             "", "", "", "", "", "");

    for s in stats {
        let avg_len = if s.count > 0 {
            s.total_len as f64 / s.count as f64
        } else {
            0.0
        };
        println!("{:<30} {:>15} {:>18} {:>10} {:>10} {:<12.2}",
                 s.filename, s.count, s.total_len, s.min_len, s.max_len, avg_len);
    }
    println!("===================================================================================================");
}

pub fn run(args: Args) -> Result<()> {
    let mut all_stats: Vec<FileStats> = Vec::new();
    let mut wtr_opt: Option<Writer<File>> = if let Some(path) = args.outfile.clone() {
        let mut w = Writer::from_path(path)?;
        w.write_record(["filename", "sequence", "count"])?;
        Some(w)
    } else { 
        None 
    };

    for input_path in &args.inputfile {
        info!("Processing: {}", input_path.display());
        let format = detect_format(input_path)?;

        let file = File::open(input_path)?;
        let buf_reader = BufReader::new(file);
        let input_reader: Box<dyn BufRead> =
            if input_path.extension().map_or(false, |ext| ext == "gz") {
                Box::new(BufReader::new(MultiGzDecoder::new(buf_reader)))
            } else {
                Box::new(buf_reader)
            };

        let mut count = 0;
        let mut total_len = 0;
        let mut min_len = usize::MAX;
        let mut max_len = 0;
        let mut seq_counts: HashMap<String, u64> = HashMap::new();

        match format {
            Format::Fasta => {
                let reader = fasta::Reader::new(input_reader);
                for result in reader.records() {
                    let record = result?;
                    count += 1;
                    let len = record.seq().len();
                    total_len += len as u64;
                    if len < min_len { min_len = len; }
                    if len > max_len { max_len = len; }
                    
                    let seq = String::from_utf8(record.seq().to_vec())
                        .unwrap_or_else(|_| String::from("INVALID_SEQUENCE"))
                        .trim()
                        .to_uppercase();
                    *seq_counts.entry(seq).or_insert(0) += 1;
                }
            }
            Format::Fastq => {
                let reader = fastq::Reader::new(input_reader);
                for result in reader.records() {
                    let record = result?;
                    count += 1;
                    let len = record.seq().len();
                    total_len += len as u64;
                    if len < min_len { min_len = len; }
                    if len > max_len { max_len = len; }
                    
                    let seq = String::from_utf8(record.seq().to_vec())
                        .unwrap_or_else(|_| String::from("INVALID_SEQUENCE"))
                        .trim()
                        .to_uppercase();
                    *seq_counts.entry(seq).or_insert(0) += 1;
                }
            }
        };

        if let Some(wtr) = wtr_opt.as_mut() {
            let fname = get_sample_name(input_path)?;
            let mut entries: Vec<(String, u64)> = seq_counts.into_iter().collect();
            entries.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
            for (seq, c) in entries {
                wtr.write_record([fname.clone(), seq, c.to_string()])?;
            }
        }
        
        all_stats.push(FileStats {
            filename: get_sample_name(input_path)?,
            count,
            total_len,
            min_len: if count > 0 { min_len } else { 0 },
            max_len,
        });
    }

    if let Some(wtr) = wtr_opt.as_mut() { 
        wtr.flush()?; 
    }
    print_stats_table(&all_stats);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use tempfile::NamedTempFile;

    #[test]
    fn test_get_sample_name() -> Result<()> {
        let path = Path::new("/path/to/sample.fasta.gz");
        let name = get_sample_name(path)?;
        assert_eq!(name, "sample");
        Ok(())
    }

    #[test]
    fn test_stats_basic() -> Result<()> {
        let mut temp_file = NamedTempFile::new()?;
        writeln!(temp_file, ">seq1")?;
        writeln!(temp_file, "ATCG")?;
        writeln!(temp_file, ">seq2")?;
        writeln!(temp_file, "ATCGATCG")?;
        temp_file.flush()?;

        let args = Args {
            inputfile: vec![temp_file.path().to_path_buf()],
            outfile: None,
        };

        // 这里只是测试不会panic
        run(args)?;
        Ok(())
    }
}
