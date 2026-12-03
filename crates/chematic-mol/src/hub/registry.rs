//! Registered formats of the conversion hub.

/// A format the hub can read and/or write.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct HubFormat {
    /// Primary ID (Open Babel's ID where Open Babel has the format).
    pub id: &'static str,
    /// Other IDs and file extensions accepted for this format.
    pub aliases: &'static [&'static str],
    /// Human-readable name.
    pub description: &'static str,
    /// The hub can read it.
    pub read: bool,
    /// The hub can write it.
    pub write: bool,
}

const fn rw(
    id: &'static str,
    aliases: &'static [&'static str],
    description: &'static str,
) -> HubFormat {
    HubFormat {
        id,
        aliases,
        description,
        read: true,
        write: true,
    }
}

const fn r(
    id: &'static str,
    aliases: &'static [&'static str],
    description: &'static str,
) -> HubFormat {
    HubFormat {
        id,
        aliases,
        description,
        read: true,
        write: false,
    }
}

/// Every registered format, sorted by ID.
pub static HUB_FORMATS: &[HubFormat] = &[
    r("adfout", &[], "ADF output"),
    rw("can", &[], "Canonical SMILES"),
    r("castep", &[], "CASTEP output"),
    rw("cdxml", &[], "ChemDraw CDXML"),
    rw("cjson", &[], "Chemical JSON"),
    rw("cml", &[], "Chemical Markup Language"),
    rw("dmol", &["outmol"], "DMol3 coordinates"),
    rw("exyz", &[], "Extended XYZ (Open Babel profile)"),
    r("fchk", &["fch", "fck"], "Gaussian formatted checkpoint"),
    rw("fhiaims", &["in_aims"], "FHI-aims geometry.in"),
    r(
        "g09",
        &["g03", "g16", "g92", "g94", "g98", "gal"],
        "Gaussian output",
    ),
    r("gamout", &["gam", "gamess"], "GAMESS output"),
    rw("gjf", &["com", "gau", "gjc"], "Gaussian input (Cartesian)"),
    r("jout", &[], "Jaguar output"),
    r(
        "log",
        &["out", "output", "dat"],
        "Program output, detected from its content",
    ),
    rw("mol2", &["ml2", "sy2"], "Tripos MOL2"),
    r("molden", &["mold", "molf"], "Molden"),
    rw("mop", &["mopcrt", "mpc"], "MOPAC Cartesian input"),
    r("mpo", &[], "Molpro output"),
    r("nwo", &[], "NWChem output"),
    r("orca", &[], "ORCA output"),
    rw("pdb", &["ent"], "Protein Data Bank"),
    rw("pdbqt", &[], "AutoDock PDBQT"),
    r("pwscf", &[], "Quantum ESPRESSO pw.x output"),
    r("qcout", &[], "Q-Chem output"),
    rw("sdf", &["sd", "mol", "mdl"], "MDL MOL / SD file"),
    rw("smi", &["smiles"], "SMILES"),
    rw("tmol", &["coord"], "Turbomole coord"),
    r("txyz", &[], "Tinker XYZ"),
    r("xsf", &["axsf"], "XCrySDen structure"),
    rw("xyz", &[], "XYZ Cartesian coordinates"),
];

/// Look up a format by ID or alias (case-insensitive, leading `.` ignored).
pub fn hub_format(name: &str) -> Option<&'static HubFormat> {
    let key = name.trim().trim_start_matches('.').to_ascii_lowercase();
    HUB_FORMATS.iter().find(|f| {
        f.id.eq_ignore_ascii_case(&key) || f.aliases.iter().any(|a| a.eq_ignore_ascii_case(&key))
    })
}
