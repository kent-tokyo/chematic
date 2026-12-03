//! Bond orders of standard PDB residues by atom name (the double bonds RDKit
//! and Open Babel assign from residue templates).

fn protein(res: &str) -> bool {
    matches!(
        res,
        "ACE"
            | "ALA"
            | "ARG"
            | "ASN"
            | "ASP"
            | "CYS"
            | "GLN"
            | "GLU"
            | "GLY"
            | "HIS"
            | "ILE"
            | "LEU"
            | "LYS"
            | "MET"
            | "PHE"
            | "PRO"
            | "SER"
            | "THR"
            | "TRP"
            | "TYR"
            | "VAL"
    )
}

fn nucleic(res: &str) -> Option<char> {
    match res {
        "A" | "DA" => Some('A'),
        "G" | "DG" => Some('G'),
        "C" | "DC" => Some('C'),
        "T" | "DT" => Some('T'),
        "U" | "DU" => Some('U'),
        _ => None,
    }
}

/// The residue's bond orders come from its template.
pub(in crate::hub) fn is_standard(res: &str) -> bool {
    let res = res.trim();
    protein(res) || nucleic(res).is_some() || matches!(res, "HOH" | "WAT")
}

/// Whether atoms `a` and `b` (trimmed names) of standard residue `res` are
/// double bonded.
pub(in crate::hub) fn is_double_bond(res: &str, a: &str, b: &str) -> bool {
    let res = res.trim();
    let (a, b) = (a.trim(), b.trim());
    let is = |x: &str, y: &str| (a == x && b == y) || (a == y && b == x);
    if protein(res) {
        if is("C", "O") {
            return true;
        }
        return match res {
            "ARG" => is("CZ", "NH2"),
            "ASN" | "ASP" => is("CG", "OD1"),
            "GLN" | "GLU" => is("CD", "OE1"),
            "HIS" => is("CD2", "CG") || is("CE1", "ND1"),
            "PHE" | "TYR" => is("CD1", "CG") || is("CD2", "CE2") || is("CE1", "CZ"),
            "TRP" => is("CD1", "CG") || is("CD2", "CE2") || is("CE3", "CZ3") || is("CH2", "CZ2"),
            _ => false,
        };
    }
    match nucleic(res) {
        Some(base @ ('A' | 'G')) => {
            (if base == 'G' {
                is("C6", "O6")
            } else {
                is("C6", "N1")
            }) || is("C2", "N3")
                || is("C4", "C5")
                || is("C8", "N7")
                || is("OP1", "P")
        }
        Some(base) => {
            is("C2", "O2")
                || if base == 'C' {
                    is("C4", "N3")
                } else {
                    is("C4", "O4")
                }
                || is("C5", "C6")
                || is("OP1", "P")
        }
        None => false,
    }
}
