//! Q-Chem Cartesian molecule and REM input sections.
use serde::{Deserialize, Serialize};

/// Atomic numbers and Cartesian positions in angstroms.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct QchemAtom {
    pub atomic_number: u8,
    pub position: [f64; 3],
}

/// The molecule and user-supplied REM keywords for a Q-Chem job.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct QchemInput {
    pub charge: i32,
    pub multiplicity: u32,
    pub atoms: Vec<QchemAtom>,
    /// Ordered keyword lines without section delimiters.
    pub rem: Vec<String>,
}

/// Serialize a single Cartesian job, rejecting invalid and ambiguous fields.
pub fn write_qchem_input(input: &QchemInput) -> Result<String, String> {
    use std::fmt::Write;
    if input.multiplicity == 0
        || input.atoms.is_empty()
        || input.atoms.len() > 100_000
        || input.rem.len() > 10_000
    {
        return Err("invalid multiplicity or atom count".into());
    }
    let mut output = format!("$molecule\n{} {}\n", input.charge, input.multiplicity);
    for atom in &input.atoms {
        if !(1..=118).contains(&atom.atomic_number) || atom.position.iter().any(|x| !x.is_finite())
        {
            return Err("invalid atomic number or coordinate".into());
        }
        writeln!(
            output,
            "{} {} {} {}",
            atom.atomic_number, atom.position[0], atom.position[1], atom.position[2]
        )
        .unwrap();
    }
    output.push_str("$end\n\n$rem\n");
    let mut rem_bytes = 0usize;
    for line in &input.rem {
        rem_bytes = rem_bytes
            .checked_add(line.len())
            .ok_or("REM input exceeds size limit")?;
        let key = line
            .split(|c: char| c.is_ascii_whitespace() || c == '=')
            .next()
            .unwrap_or("");
        if key.eq_ignore_ascii_case("input_bohr")
            || key.is_empty()
            || !key.chars().all(|c| c.is_ascii_alphanumeric() || c == '_')
            || line.len() > 1024
            || rem_bytes > 1_000_000
            || line.trim().is_empty()
            || line.contains('$')
            || line.chars().any(char::is_control)
            || line.contains('#')
        {
            return Err("invalid or unsupported REM keyword line".into());
        }
        writeln!(output, "{line}").unwrap();
    }
    output.push_str("$end\n");
    Ok(output)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn water_and_invalid_input() {
        let mut input = QchemInput {
            charge: -1,
            multiplicity: 2,
            atoms: vec![
                QchemAtom {
                    atomic_number: 8,
                    position: [0.0, 1.25, -0.5],
                },
                QchemAtom {
                    atomic_number: 1,
                    position: [0.0, 0.0, 0.0],
                },
            ],
            rem: vec!["method hf".into(), "basis sto-3g".into()],
        };
        assert_eq!(
            write_qchem_input(&input).unwrap(),
            "$molecule\n-1 2\n8 0 1.25 -0.5\n1 0 0 0\n$end\n\n$rem\nmethod hf\nbasis sto-3g\n$end\n"
        );
        input.rem.push("$end".into());
        assert!(write_qchem_input(&input).is_err());
        input.rem.clear();
        input.rem.push("InPuT_bOhR = TRUE".into());
        assert!(write_qchem_input(&input).is_err());
        input.rem.clear();
        input.atoms[0].position[0] = f64::NAN;
        assert!(write_qchem_input(&input).is_err());
    }
}
