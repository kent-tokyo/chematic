//! Cartesian coordinate blocks for ADF and Molpro input files.
use chematic_core::Element;

fn validate_atoms(atoms: &[(u8, [f64; 3])]) -> Result<(), String> {
    if atoms.is_empty() || atoms.len() > 100_000 {
        return Err("invalid atom count".into());
    }
    for (number, position) in atoms {
        if Element::from_atomic_number(*number).is_none() || position.iter().any(|v| !v.is_finite())
        {
            return Err("invalid atomic number or coordinate".into());
        }
    }
    Ok(())
}

/// Write the `Atoms` block of an AMS system in angstroms.
pub fn write_adf_atoms(atoms: &[(u8, [f64; 3])]) -> Result<String, String> {
    use std::fmt::Write;
    validate_atoms(atoms)?;
    let mut output = String::from("Atoms\n");
    for (number, position) in atoms {
        let symbol = Element::from_atomic_number(*number)
            .expect("validated element")
            .symbol();
        writeln!(
            output,
            "  {} {} {} {}",
            symbol, position[0], position[1], position[2]
        )
        .unwrap();
    }
    output.push_str("End\n");
    Ok(output)
}

/// Write Open Babel's ADF Cartesian input format, including charge and unpaired spins.
pub fn write_openbabel_adf(
    atoms: &[(u8, [f64; 3])],
    charge: i32,
    multiplicity: u32,
) -> Result<String, String> {
    use std::fmt::Write;
    validate_atoms(atoms)?;
    if multiplicity == 0 || multiplicity > i32::MAX as u32 {
        return Err("invalid multiplicity".into());
    }
    let mut output = format!(
        "TITLE\n\nCHARGE {} {}\n\nNumber of atoms\n {}\n\nATOMS Cartesian\n",
        charge,
        multiplicity - 1,
        atoms.len()
    );
    for (number, position) in atoms {
        let symbol = Element::from_atomic_number(*number)
            .expect("validated element")
            .symbol();
        writeln!(
            output,
            "{} {} {} {}",
            symbol, position[0], position[1], position[2]
        )
        .unwrap();
    }
    output.push_str("End\n\nBasis\nEnd\n\nGeometry\nEnd\n\n\n");
    Ok(output)
}

/// Write a Molpro Cartesian geometry declaration in angstroms.
pub fn write_molpro_geometry(atoms: &[(u8, [f64; 3])]) -> Result<String, String> {
    use std::fmt::Write;
    validate_atoms(atoms)?;
    let mut output = format!(
        "geomtyp=xyz\nangstrom\ngeometry={{\n{}\nCartesian geometry\n",
        atoms.len()
    );
    for (number, position) in atoms {
        let symbol = Element::from_atomic_number(*number)
            .expect("validated element")
            .symbol();
        writeln!(
            output,
            "{} {} {} {}",
            symbol, position[0], position[1], position[2]
        )
        .unwrap();
    }
    output.push_str("}\n");
    Ok(output)
}
