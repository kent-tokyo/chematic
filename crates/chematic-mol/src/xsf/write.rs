//! XSF / AXSF writer.

use std::fmt::Write as _;

use super::{
    XsfCoordinates, XsfError, XsfLimits, XsfRecord, XsfVectors, error, number, species_element,
};

/// Write a record. Layout: comments, `ANIMSTEPS`, periodicity, global
/// cells, then each frame (its own cells first), then the verbatim blocks.
/// Reading the output gives the same record back.
pub fn write_xsf(record: &XsfRecord) -> Result<String, XsfError> {
    validate(record, &XsfLimits::default())?;
    let mut out = String::new();
    for comment in &record.comments {
        let _ = writeln!(out, "#{comment}");
    }
    if let Some(steps) = record.animsteps {
        let _ = writeln!(out, "ANIMSTEPS {steps}");
    }
    if let Some(periodicity) = record.periodicity {
        let _ = writeln!(out, "{}", periodicity.keyword());
    }
    vectors(&mut out, "PRIMVEC", None, record.primvec.as_ref());
    vectors(&mut out, "CONVVEC", None, record.convvec.as_ref());
    for frame in &record.frames {
        vectors(&mut out, "PRIMVEC", frame.step, frame.primvec.as_ref());
        vectors(&mut out, "CONVVEC", frame.step, frame.convvec.as_ref());
        let keyword = match &frame.coordinates {
            XsfCoordinates::Atoms => "ATOMS",
            XsfCoordinates::Primcoord { .. } => "PRIMCOORD",
        };
        out.push_str(keyword);
        if let Some(step) = frame.step {
            let _ = write!(out, " {step}");
        }
        out.push('\n');
        if let XsfCoordinates::Primcoord { flag } = &frame.coordinates {
            let _ = writeln!(out, " {} {flag}", frame.atoms.len());
        }
        for atom in &frame.atoms {
            let _ = write!(out, " {}", atom.species);
            for token in atom.position.iter().chain(atom.force.iter().flatten()) {
                let _ = write!(out, " {token}");
            }
            out.push('\n');
        }
    }
    for block in &record.blocks {
        for line in block {
            out.push_str(line);
            out.push('\n');
        }
    }
    Ok(out)
}

fn vectors(out: &mut String, keyword: &str, step: Option<usize>, v: Option<&XsfVectors>) {
    let Some(v) = v else { return };
    out.push_str(keyword);
    if let Some(step) = step {
        let _ = write!(out, " {step}");
    }
    out.push('\n');
    for row in v {
        let _ = writeln!(out, " {} {} {}", row[0], row[1], row[2]);
    }
}

/// Check that `record` writes to a file that reads back as itself.
pub(super) fn validate(record: &XsfRecord, limits: &XsfLimits) -> Result<(), XsfError> {
    for comment in &record.comments {
        if comment.contains(['\n', '\r']) {
            return Err(error(0, "comment contains a line break"));
        }
    }
    if record.frames.len() > limits.max_frames {
        return Err(error(0, "frame limit exceeded"));
    }
    let check_vectors = |v: &Option<XsfVectors>| -> Result<(), XsfError> {
        for token in v.iter().flatten().flatten() {
            token_ok(token)?;
        }
        Ok(())
    };
    check_vectors(&record.primvec)?;
    check_vectors(&record.convvec)?;
    let mut atoms = 0usize;
    for (index, frame) in record.frames.iter().enumerate() {
        if frame.step.is_none() && (frame.primvec.is_some() || frame.convvec.is_some()) {
            return Err(error(
                0,
                format!("frame {index} has its own cell but no step"),
            ));
        }
        check_vectors(&frame.primvec)?;
        check_vectors(&frame.convvec)?;
        if let XsfCoordinates::Primcoord { flag } = &frame.coordinates
            && (flag.is_empty() || flag.contains(char::is_whitespace))
        {
            return Err(error(0, format!("frame {index}: invalid PRIMCOORD flag")));
        }
        if matches!(frame.coordinates, XsfCoordinates::Atoms) && frame.atoms.is_empty() {
            return Err(error(
                0,
                format!("frame {index}: an ATOMS section needs atoms"),
            ));
        }
        validate_atoms(&frame.atoms)?;
        atoms += frame.atoms.len();
        if atoms > limits.max_atoms {
            return Err(error(0, "atom limit exceeded"));
        }
    }
    for block in &record.blocks {
        validate_block(block)?;
    }
    Ok(())
}

fn validate_block(block: &[String]) -> Result<(), XsfError> {
    let first = block.first().map(|l| l.trim().to_ascii_uppercase());
    let last = block.last().map(|l| l.trim().to_ascii_uppercase());
    let (Some(first), Some(last)) = (first, last) else {
        return Err(error(0, "empty block"));
    };
    let begins = first == "BEGIN_INFO" || first.starts_with("BEGIN_BLOCK_DATAGRID");
    if !begins || block.len() < 2 || last != first.replacen("BEGIN", "END", 1) {
        return Err(error(
            0,
            "block must start with BEGIN_… and end with its END_…",
        ));
    }
    if block.iter().any(|l| l.contains(['\n', '\r'])) {
        return Err(error(0, "block line contains a line break"));
    }
    Ok(())
}

fn validate_atoms(atoms: &[super::XsfAtom]) -> Result<(), XsfError> {
    for atom in atoms {
        if species_element(&atom.species).is_none() {
            return Err(error(0, format!("unknown species '{}'", atom.species)));
        }
        for token in atom.position.iter().chain(atom.force.iter().flatten()) {
            token_ok(token)?;
        }
    }
    Ok(())
}

fn token_ok(token: &str) -> Result<(), XsfError> {
    number(token, 0).map(|_| ())
}
