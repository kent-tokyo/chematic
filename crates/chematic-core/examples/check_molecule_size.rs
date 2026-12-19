//! Report the inline Molecule size, optionally checking a platform-specific baseline.
//!
//! Run `cargo run -p chematic-core --example check_molecule_size -- 288`.
//! The baseline must be measured for the same Rust compiler, target and features.
use chematic_core::Molecule;
use std::process::ExitCode;

fn main() -> ExitCode {
    let mut args = std::env::args().skip(1);
    let expected = match args.next() {
        Some(s) => match s.parse::<usize>() {
            Ok(n) => Some(n),
            Err(_) => {
                eprintln!("expected an integer byte count");
                return ExitCode::from(2);
            }
        },
        None => None,
    };
    if args.next().is_some() {
        eprintln!("expected at most one byte count");
        return ExitCode::from(2);
    }
    let actual = std::mem::size_of::<Molecule>();
    println!(
        "target_os={} target_arch={} molecule_bytes={actual}",
        std::env::consts::OS,
        std::env::consts::ARCH
    );
    if let Some(expected) = expected
        && actual != expected
    {
        eprintln!("Molecule size changed: expected {expected}, got {actual}");
        return ExitCode::FAILURE;
    }
    ExitCode::SUCCESS
}
