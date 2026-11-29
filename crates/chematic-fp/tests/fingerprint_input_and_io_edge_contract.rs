//! Input and I/O edges of fingerprint helpers: RDKit-parity ECFP4 halogen
//! oxoacid eligibility, FPS header provenance lines and read errors, and the
//! RDKit path fingerprint without hydrogen paths.

use std::io::{BufReader, Read};

use chematic_fp::{
    FpsError, FpsHeader, FpsReader, FpsWriter, RdkitRdkConfig, rdkit_morgan_ecfp4_bitvec,
    rdkit_rdk_config,
};

fn mol(smiles: &str) -> chematic_core::Molecule {
    chematic_smiles::parse(smiles).unwrap_or_else(|e| panic!("{smiles}: {e:?}"))
}

#[test]
fn halogens_outside_the_oxoacid_shape_are_left_alone() {
    for smiles in ["CCl", "ClCl", "OCl(=O)C", "[O-]Cl(=O)=O", "OI(=O)(=O)=O"] {
        let bits = rdkit_morgan_ecfp4_bitvec(&mol(smiles));
        assert!(bits.is_ok(), "{smiles}: {bits:?}");
    }
}

#[test]
fn fps_header_writes_source_and_comment_lines() {
    let mut header = FpsHeader::new(8);
    header.source.push("set-a.smi".to_string());
    header.comments.push("unit test".to_string());
    let mut out = Vec::new();
    FpsWriter::new(&mut out, &header).unwrap();
    let text = String::from_utf8(out).unwrap();
    assert!(text.contains("#source=set-a.smi\n"), "{text}");
    assert!(text.contains("#comment=unit test\n"), "{text}");
}

struct FailAfter {
    data: &'static [u8],
}

impl Read for FailAfter {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        if self.data.is_empty() {
            return Err(std::io::Error::other("disk gone"));
        }
        let n = buf.len().min(self.data.len());
        buf[..n].copy_from_slice(&self.data[..n]);
        self.data = &self.data[n..];
        Ok(n)
    }
}

#[test]
fn fps_reader_surfaces_io_errors_and_then_stops() {
    let inner = BufReader::with_capacity(
        4,
        FailAfter {
            data: b"#FPS1\n#num_bits=8\nff\tone\n",
        },
    );
    let mut reader = match FpsReader::new(inner) {
        Ok(reader) => reader,
        Err(FpsError::Io(_)) => return,
        Err(e) => panic!("{e:?}"),
    };
    let mut saw_error = false;
    for item in reader.by_ref() {
        if let Err(FpsError::Io(_)) = item {
            saw_error = true;
        }
    }
    assert!(saw_error);
    assert!(reader.next().is_none());
}

#[test]
fn rdk_paths_skip_explicit_hydrogens_without_use_hs() {
    let m = mol("[H]C([H])([H])C(=O)O");
    let with_hs = rdkit_rdk_config(&m, &RdkitRdkConfig::default()).unwrap();
    let without = rdkit_rdk_config(
        &m,
        &RdkitRdkConfig {
            use_hs: false,
            ..RdkitRdkConfig::default()
        },
    )
    .unwrap();
    assert_ne!(format!("{with_hs:?}"), format!("{without:?}"));
}
