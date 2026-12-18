//! Verify every legacy fingerprint against ordered SMILES before migration.
//! Usage: cargo run -p chematic-fp --example migrate_fingerprint_snapshot_verified -- INPUT.idx ORIGINAL.smi OUTPUT.idx MAX_ENTRIES
use chematic_fp::search::{
    PreparedFingerprintIndex, inspect_snapshot_header, migrate_legacy_snapshot_against,
};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;

fn run() -> io::Result<()> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 4 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "usage: INPUT.idx ORIGINAL.smi OUTPUT.idx MAX_ENTRIES",
        ));
    }
    let max = args[3]
        .to_str()
        .and_then(|s| s.parse::<usize>().ok())
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "invalid MAX_ENTRIES"))?;
    migrate(
        Path::new(&args[0]),
        Path::new(&args[1]),
        Path::new(&args[2]),
        max,
    )
}

fn migrate(source: &Path, smiles: &Path, destination: &Path, max: usize) -> io::Result<()> {
    let header = inspect_snapshot_header(BufReader::new(File::open(source)?))?;
    if header.format_version != 1 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "expected CHFPIDX1 input",
        ));
    }
    if header.entries > max as u64 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "input exceeds MAX_ENTRIES",
        ));
    }
    let mut rebuilt =
        PreparedFingerprintIndex::try_new(&[], header.profile).map_err(io::Error::other)?;
    for (line_number, line) in BufReader::new(File::open(smiles)?).lines().enumerate() {
        if rebuilt.len() >= max {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "SMILES exceed MAX_ENTRIES",
            ));
        }
        let line = line?;
        let molecule = chematic_smiles::parse(&line).map_err(|e| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("SMILES line {}: {e}", line_number + 1),
            )
        })?;
        rebuilt.try_push(&molecule).map_err(io::Error::other)?;
    }
    let parent = destination
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let mut temporary = tempfile::NamedTempFile::new_in(parent)?;
    let version;
    {
        let mut writer = BufWriter::new(temporary.as_file_mut());
        version = migrate_legacy_snapshot_against(
            BufReader::new(File::open(source)?),
            &mut writer,
            &rebuilt,
            max,
        )?;
        writer.flush()?;
    }
    temporary.as_file().sync_all()?;
    temporary
        .persist_noclobber(destination)
        .map_err(|e| e.error)?;
    println!(
        "verified {} fingerprints from producer {version}",
        rebuilt.len()
    );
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
    use sha2::{Digest, Sha256};

    #[test]
    fn migration_requires_the_same_order_and_preserves_existing_output() {
        let dir = tempfile::tempdir().unwrap();
        let source = dir.path().join("old.idx");
        let smiles = dir.path().join("molecules.smi");
        let output = dir.path().join("new.idx");
        let molecules: Vec<_> = ["CCO", "C"]
            .iter()
            .map(|s| chematic_smiles::parse(s).unwrap())
            .collect();
        let index = PreparedFingerprintIndex::try_new(&molecules, FpType::RdkitEcfp4).unwrap();
        let mut data = Vec::new();
        index.write_snapshot(&mut data).unwrap();
        // Emulate an older producer with a valid checksum and identical bits.
        data[9] = b'X';
        let end = data.len() - 32;
        let digest = Sha256::digest(&data[..end]);
        data[end..].copy_from_slice(&digest);
        std::fs::write(&source, &data).unwrap();
        std::fs::write(&smiles, "C\nCCO\n").unwrap();
        assert!(migrate(&source, &smiles, &output, 2).is_err());
        assert!(!output.exists());
        std::fs::write(&smiles, "CCO\nC\n").unwrap();
        assert!(migrate(&source, &smiles, &output, 1).is_err());
        assert!(!output.exists());
        migrate(&source, &smiles, &output, 2).unwrap();
        let saved = std::fs::read(&output).unwrap();
        let restored = PreparedFingerprintIndex::read_snapshot(saved.as_slice(), 2).unwrap();
        assert_eq!(
            index.search(&molecules[0], 2),
            restored.search(&molecules[0], 2)
        );
        assert!(migrate(&source, &smiles, &output, 2).is_err());
        assert_eq!(std::fs::read(&output).unwrap(), saved);
    }
}
