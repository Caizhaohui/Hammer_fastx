use anyhow::{anyhow, Result};
use flate2::bufread::MultiGzDecoder;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Format {
    Fasta,
    Fastq,
}

/// 检测文件格式（FASTA或FASTQ），支持.gz压缩文件
pub fn detect_format(path: &Path) -> Result<Format> {
    let file = File::open(path)?;
    let buf_reader = BufReader::new(file);
    let mut first_char_reader: Box<dyn BufRead> =
        if path.extension().map_or(false, |ext| ext == "gz") {
            Box::new(BufReader::new(MultiGzDecoder::new(buf_reader)))
        } else {
            Box::new(buf_reader)
        };
    let mut buf = [0; 1];
    match first_char_reader.read_exact(&mut buf) {
        Ok(_) => match buf[0] {
            b'>' => Ok(Format::Fasta),
            b'@' => Ok(Format::Fastq),
            _ => Err(anyhow!(
                "Cannot identify file format for {:?}. Please ensure it starts with '>' (FASTA) or '@' (FASTQ).",
                path
            )),
        },
        Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => {
            Err(anyhow!("File is empty or unreadable: {:?}", path))
        }
        Err(e) => Err(e.into()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use tempfile::NamedTempFile;

    #[test]
    fn test_detect_fasta_format() -> Result<()> {
        let mut temp_file = NamedTempFile::new()?;
        writeln!(temp_file, ">seq1")?;
        writeln!(temp_file, "ATCG")?;
        
        let format = detect_format(temp_file.path())?;
        assert_eq!(format, Format::Fasta);
        Ok(())
    }

    #[test]
    fn test_detect_fastq_format() -> Result<()> {
        let mut temp_file = NamedTempFile::new()?;
        writeln!(temp_file, "@seq1")?;
        writeln!(temp_file, "ATCG")?;
        writeln!(temp_file, "+")?;
        writeln!(temp_file, "!!!!")?;
        
        let format = detect_format(temp_file.path())?;
        assert_eq!(format, Format::Fastq);
        Ok(())
    }
}
