//! Convert a same-version CHFPIDX1 file to CHFPIDX2 without overwriting files.
//! Usage: cargo run -p chematic-fp --example migrate_fingerprint_snapshot -- INPUT OUTPUT MAX_ENTRIES
use chematic_fp::search::migrate_legacy_snapshot;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Write};
use std::path::Path;

fn run() -> io::Result<()> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 3 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "usage: INPUT OUTPUT MAX_ENTRIES",
        ));
    }
    let max_entries = args[2]
        .to_str()
        .and_then(|n| n.parse::<usize>().ok())
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "invalid MAX_ENTRIES"))?;
    migrate(Path::new(&args[0]), Path::new(&args[1]), max_entries)
}

fn migrate(source_path: &Path, destination: &Path, max_entries: usize) -> io::Result<()> {
    let source = File::open(source_path)?;
    let parent = destination
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let mut temporary = tempfile::NamedTempFile::new_in(parent)?;
    {
        let mut writer = BufWriter::new(temporary.as_file_mut());
        migrate_legacy_snapshot(BufReader::new(source), &mut writer, max_entries)?;
        writer.flush()?;
    }
    temporary.as_file().sync_all()?;
    temporary
        .persist_noclobber(destination)
        .map_err(|e| e.error)?;
    Ok(())
}

fn main() {
    if let Err(error) = run() {
        eprintln!("migration failed: {error}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_fp::search::{FpType, PreparedFingerprintIndex};

    #[test]
    fn migrate_publishes_once_and_leaves_destination_on_failure() {
        let dir = tempfile::tempdir().unwrap();
        let input = dir.path().join("old.idx");
        let output = dir.path().join("new.idx");
        let index = PreparedFingerprintIndex::new(&[], FpType::Ecfp4);
        let mut bytes = Vec::new();
        index.write_snapshot(&mut bytes).unwrap();
        std::fs::write(&input, &bytes).unwrap();
        migrate(&input, &output, 0).unwrap();
        let result = std::fs::read(&output).unwrap();
        assert!(result.starts_with(b"CHFPIDX2"));
        assert!(migrate(&input, &output, 0).is_err());
        assert_eq!(std::fs::read(&output).unwrap(), result);
        let corrupt = dir.path().join("bad.idx");
        bytes.pop();
        std::fs::write(&corrupt, bytes).unwrap();
        let missing = dir.path().join("missing.idx");
        assert!(migrate(&corrupt, &missing, 0).is_err());
        assert!(!missing.exists());
    }
}
