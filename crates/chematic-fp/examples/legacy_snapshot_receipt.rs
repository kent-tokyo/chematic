//! Save trusted per-index compatibility evidence, or reopen a certified index.
//! Usage: certify INPUT.idx ORIGINAL.smi RECEIPT.json MAX_ENTRIES
//!        load INPUT.idx RECEIPT.json MAX_ENTRIES
use chematic_fp::search::{
    LegacySnapshotReceipt, PreparedFingerprintIndex, certify_legacy_snapshot_against,
    inspect_snapshot_header,
};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

fn number(arg: &std::ffi::OsStr) -> io::Result<usize> {
    arg.to_str()
        .and_then(|s| s.parse().ok())
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "invalid MAX_ENTRIES"))
}
fn certify(source: &Path, smiles: &Path, receipt_path: &Path, max: usize) -> io::Result<()> {
    let header = inspect_snapshot_header(BufReader::new(File::open(source)?))?;
    if header.format_version != 1 || header.entries > max as u64 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "unsupported legacy snapshot or entry limit",
        ));
    }
    let mut expected =
        PreparedFingerprintIndex::try_new(&[], header.profile).map_err(io::Error::other)?;
    for line in BufReader::new(File::open(smiles)?).lines() {
        if expected.len() >= max {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "SMILES exceed MAX_ENTRIES",
            ));
        }
        let mol = chematic_smiles::parse(&line?).map_err(io::Error::other)?;
        expected.try_push(&mol).map_err(io::Error::other)?;
    }
    let receipt =
        certify_legacy_snapshot_against(BufReader::new(File::open(source)?), &expected, max)?;
    let parent = receipt_path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let mut temp = tempfile::NamedTempFile::new_in(parent)?;
    {
        let mut output = BufWriter::new(temp.as_file_mut());
        serde_json::to_writer(&mut output, &receipt)?;
        output.flush()?;
    }
    temp.as_file().sync_all()?;
    temp.persist_noclobber(receipt_path).map_err(|e| e.error)?;
    println!(
        "certified {} fingerprints; protect the receipt from modification",
        expected.len()
    );
    Ok(())
}
fn load(source: &Path, receipt_path: &Path, max: usize) -> io::Result<()> {
    let mut input = File::open(receipt_path)?.take(4097);
    let mut bytes = Vec::new();
    input.read_to_end(&mut bytes)?;
    if bytes.len() > 4096 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "receipt exceeds size limit",
        ));
    }
    let receipt: LegacySnapshotReceipt = serde_json::from_slice(&bytes)?;
    let index = PreparedFingerprintIndex::read_legacy_snapshot_with_receipt(
        BufReader::new(File::open(source)?),
        max,
        &receipt,
    )?;
    println!("loaded {} fingerprints using trusted receipt", index.len());
    Ok(())
}
fn run() -> io::Result<()> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    match args.as_slice() {
        [mode, input, smiles, receipt, max] if mode == "certify" => certify(
            Path::new(input),
            Path::new(smiles),
            Path::new(receipt),
            number(max)?,
        ),
        [mode, input, receipt, max] if mode == "load" => {
            load(Path::new(input), Path::new(receipt), number(max)?)
        }
        _ => Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "usage: certify INPUT SMILES RECEIPT MAX or load INPUT RECEIPT MAX",
        )),
    }
}
fn main() {
    if let Err(error) = run() {
        eprintln!("legacy snapshot: {error}");
        std::process::exit(1);
    }
}
