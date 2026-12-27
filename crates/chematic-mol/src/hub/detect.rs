//! Format detection from a file name and/or content.

use super::registry::hub_format;

/// Hub format ID of the program that wrote a quantum-chemistry output,
/// from banner lines near the start of the text.
pub fn hub_detect_output_program(text: &str) -> Option<&'static str> {
    // Banners appear in the first lines; cap the scan for huge outputs.
    let mut end = text.len().min(200_000);
    while !text.is_char_boundary(end) {
        end -= 1;
    }
    let head = &text[..end];
    // Order matters: ORCA credits mention "Gaussian", NWChem/Q-Chem outputs
    // can quote other programs.
    const SIGNATURES: &[(&str, &str)] = &[
        ("* O   R   C   A *", "orca"),
        ("Northwest Computational Chemistry Package", "nwo"),
        ("Welcome to Q-Chem", "qcout"),
        ("Q-Chem, Inc.", "qcout"),
        ("PROGRAM SYSTEM MOLPRO", "mpo"),
        ("Jaguar version", "jout"),
        ("Amsterdam Density Functional", "adfout"),
        ("Program PWSCF", "pwscf"),
        ("Entering Gaussian System", "g09"),
        ("Gaussian, Inc.", "g09"),
        ("GAMESS-UK", "gukout"),
        ("Dalton - An Electronic Structure Program", "dallog"),
        ("Psi4: An Open-Source Ab Initio", "psi4"),
        ("x T B", "xtbout"),
        ("Invoking FHI-aims", "aimsout"),
        ("CP2K| version string", "cp2kout"),
        ("CFOUR Coupled-Cluster", "acesout"),
        ("ACES2", "acesout"),
        ("TURBOMOLE", "aoforce"),
        ("This run of MOLCAS", "molcas"),
        ("MOLCAS", "molcas"),
        ("GAMESS VERSION", "gamout"),
        ("Firefly version", "gamout"),
        ("PC GAMESS version", "gamout"),
    ];
    if let Some(&(_, id)) = SIGNATURES.iter().find(|(s, _)| head.contains(s)) {
        return Some(id);
    }
    if head.contains("MOPAC") && head.contains("Stewart") {
        return Some("mopout");
    }
    // CASTEP prints its name as a block-letter banner and in "CASTEP version".
    if head.contains("CASTEP version") || head.contains("CCC   AA    SSS  TTTTT  EEEEE  PPPP") {
        return Some("castep");
    }
    None
}

/// Hub format ID for a file, from its name (extension or a conventional
/// name such as `coord` or `geometry.in`) and, when that is missing or
/// generic (`.log`, `.out`), from its content.
pub fn hub_detect_format(file_name: Option<&str>, text: &str) -> Option<&'static str> {
    if let Some(name) = file_name {
        let base = name.rsplit(['/', '\\']).next().unwrap_or(name);
        let lower = base.to_ascii_lowercase();
        // Strip a compression suffix the caller has already decoded.
        let lower = lower.strip_suffix(".gz").unwrap_or(&lower).to_string();
        match lower.as_str() {
            "coord" => return Some("tmol"),
            "geometry.in" => return Some("fhiaims"),
            "config" | "revcon" => return Some("config"),
            _ => {}
        }
        // VASP's fixed output names and their suffixed copies.
        for id in ["xdatcar", "outcar", "vasprun"] {
            if lower.starts_with(id) {
                return Some(id);
            }
        }
        // POSCAR, CONTCAR and their numbered or suffixed copies.
        if ["poscar", "contcar"].iter().any(|p| lower.starts_with(p)) {
            return Some("vasp");
        }
        if let Some((_, ext)) = lower.rsplit_once('.') {
            // `.inp` and `.in` are shared by many programs.
            if matches!(ext, "inp" | "in")
                && let Some(id) = input_deck(text)
            {
                return Some(id);
            }
            if let Some(f) = hub_format(ext)
                && f.id != "log"
            {
                return Some(f.id);
            }
            if matches!(ext, "log" | "out" | "output" | "dat") {
                return hub_detect_output_program(text).or_else(|| sniff(text));
            }
        }
    }
    sniff(text)
}

/// CP2K and `pw.x` input decks, by their section names.
fn input_deck(text: &str) -> Option<&'static str> {
    let upper = text.to_ascii_uppercase();
    if upper.contains("&FORCE_EVAL") {
        return Some("cp2k");
    }
    if upper.contains("&SYSTEM") && upper.contains("ATOMIC_POSITIONS") {
        return Some("pwi");
    }
    None
}

/// Maestro, RDKit JSON and LAMMPS dump heads.
fn sniff_exchange(head: &str) -> Option<&'static str> {
    if head.contains("s_m_m2io_version") || head.starts_with("f_m_ct") {
        Some("mae")
    } else if head.contains("\"rdkitjson\"") || head.contains("\"commonchem\"") {
        Some("rdjson")
    } else if head.starts_with("ITEM: TIMESTEP") {
        Some("lammpstrj")
    } else {
        None
    }
}

/// Content-only detection for the formats with a reliable marker.
fn sniff(text: &str) -> Option<&'static str> {
    if let Some(p) = hub_detect_output_program(text) {
        return Some(p);
    }
    if let Some(id) = input_deck(text) {
        return Some(id);
    }
    let head: String = text.chars().take(4096).collect();
    if head.contains("<modeling>") {
        return Some("vasprun");
    }
    if head.contains("@<TRIPOS>MOLECULE") {
        return Some("mol2");
    }
    if head.contains("<CDXML") {
        return Some("cdxml");
    }
    if head.contains("<cml") || head.contains("xml-cml.org") {
        let reaction = text.contains("<reaction") || text.contains(":reaction");
        return Some(if reaction && !head.contains("MDocument") {
            "cmlr"
        } else {
            "cml"
        });
    }
    if text.contains("\nM  END") || text.contains("\n$$$$") {
        return Some("sdf");
    }
    if head.contains("\"chemicalJson\"") || head.contains("\"chemical json\"") {
        return Some("cjson");
    }
    if head.trim_start().starts_with("InChI=") {
        return Some("inchi");
    }
    if let Some(id) = sniff_exchange(&head) {
        return Some(id);
    }
    if head.starts_with("$coord") {
        return Some("tmol");
    }
    if head.contains("[Molden Format]") {
        return Some("molden");
    }
    if text
        .lines()
        .any(|l| l.starts_with("ATOM  ") || l.starts_with("HETATM"))
    {
        return Some("pdb");
    }
    let first = text.lines().next().unwrap_or("").trim();
    if !first.is_empty() && first.parse::<usize>().is_ok() {
        return Some("xyz");
    }
    None
}
