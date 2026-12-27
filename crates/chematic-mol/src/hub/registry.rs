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

macro_rules! fmt {
    ($read:expr, $write:expr, $id:expr, $aliases:expr, $description:expr $(,)?) => {
        HubFormat {
            id: $id,
            aliases: $aliases,
            description: $description,
            read: $read,
            write: $write,
        }
    };
}

macro_rules! rw {
    ($($t:tt)*) => { fmt!(true, true, $($t)*) };
}

macro_rules! w {
    ($($t:tt)*) => { fmt!(false, true, $($t)*) };
}

macro_rules! r {
    ($($t:tt)*) => { fmt!(true, false, $($t)*) };
}

/// Every registered format, sorted by ID.
pub static HUB_FORMATS: &[HubFormat] = &[
    r!("abinit", &[], "ABINIT output"),
    w!("acesin", &[], "ACES II input"),
    r!("acesout", &[], "ACES II / CFOUR output"),
    w!("adf", &[], "ADF input"),
    r!("adfout", &[], "ADF output"),
    r!("aimsout", &[], "FHI-aims output"),
    rw!("alc", &[], "Alchemy"),
    r!("aoforce", &[], "Turbomole program output"),
    r!("bcif", &[], "BinaryCIF (binary; base64 in the text API)"),
    rw!("bgf", &[], "BIOGRF / MSI BGF"),
    w!("box", &[], "Bounding box corners as PDB records"),
    rw!("bs", &[], "Ball and Stick"),
    rw!("c3d1", &[], "Chem3D Cartesian 1"),
    rw!("c3d2", &[], "Chem3D Cartesian 2"),
    w!("cac", &["cache"], "CAChe MolStruct"),
    rw!("caccrt", &[], "Cacao Cartesian"),
    rw!("can", &[], "Canonical SMILES"),
    rw!("car", &["arc"], "Biosym / Materials Studio CAR"),
    r!("castep", &[], "CASTEP output"),
    rw!("cdjson", &[], "ChemDoodle JSON"),
    rw!("cdx", &[], "ChemDraw CDX (binary; base64 in the text API)"),
    rw!("cdxml", &[], "ChemDraw CDXML"),
    rw!("cell", &[], "CASTEP input structure"),
    rw!("cif", &[], "Crystallographic Information File"),
    rw!("cjson", &[], "Chemical JSON"),
    rw!("cml", &[], "Chemical Markup Language"),
    rw!("cmlr", &[], "CML reaction"),
    rw!("cof", &[], "Culgi object file"),
    rw!("config", &["revcon"], "DL_POLY CONFIG"),
    rw!("cp2k", &[], "CP2K input structure"),
    r!("cp2kout", &[], "CP2K output"),
    rw!("crd", &["cor"], "CHARMM CARD coordinates"),
    rw!("crk2d", &[], "Chemical Resource Kit 2D"),
    rw!("crk3d", &[], "Chemical Resource Kit 3D"),
    rw!("cssr", &[], "CSD CSSR"),
    rw!("ct", &[], "ChemDraw connection table"),
    r!("cube", &["cub"], "Gaussian cube (atoms only)"),
    r!("dallog", &[], "DALTON output"),
    rw!("dalmol", &["dal"], "DALTON molecule input"),
    rw!("dmol", &["outmol"], "DMol3 coordinates"),
    rw!("extxyz", &[], "ASE extended XYZ"),
    rw!("exyz", &[], "Extended XYZ (Open Babel profile)"),
    rw!("fasta", &["fa", "fsa"], "FASTA sequence"),
    r!("fchk", &["fch", "fck"], "Gaussian formatted checkpoint"),
    rw!("fdf", &[], "SIESTA fdf input structure"),
    rw!("feat", &[], "Feature format"),
    w!("fh", &[], "Fenske-Hall Z-matrix"),
    rw!("fhiaims", &["in_aims"], "FHI-aims geometry.in"),
    w!("fix", &[], "SMILES in input atom order, without titles"),
    w!(
        "fps",
        &[],
        "chemfp FPS fingerprints (RDKit Morgan, radius 2, 2048 bits)"
    ),
    w!(
        "fpt",
        &[],
        "Fingerprint similarity to the first structure (Tanimoto)"
    ),
    rw!("fract", &[], "Free Form Fractional"),
    r!(
        "g09",
        &["g03", "g16", "g92", "g94", "g98", "gal"],
        "Gaussian output",
    ),
    r!("gamout", &["gam", "gamess"], "GAMESS output"),
    rw!("gen", &[], "DFTB+ geometry"),
    rw!("gjf", &["com", "gau", "gjc"], "Gaussian input (Cartesian)"),
    r!("got", &["gout"], "GULP output"),
    rw!("gpr", &[], "Ghemical"),
    rw!("gr96", &["g96"], "GROMOS96 (nm)"),
    rw!("gro", &[], "GROMACS GRO"),
    rw!("gukin", &[], "GAMESS-UK input"),
    r!("gukout", &[], "GAMESS-UK output"),
    rw!("gzmat", &[], "Gaussian Z-matrix input"),
    rw!("hin", &[], "HyperChem HIN"),
    r!("history", &[], "DL_POLY HISTORY trajectory"),
    rw!("inchi", &[], "InChI"),
    w!("inchikey", &[], "InChIKey"),
    rw!("inp", &["gamin"], "GAMESS input"),
    r!("ins", &["res"], "SHELX instruction / result file"),
    rw!("jin", &[], "Jaguar input"),
    r!("jout", &[], "Jaguar output"),
    w!("k", &[], "InChI of each structure compared with the first"),
    rw!("ket", &[], "Ketcher KET"),
    r!("lammpstrj", &["dump"], "LAMMPS dump"),
    rw!("lmpdat", &[], "LAMMPS data"),
    r!(
        "log",
        &["out", "output", "dat"],
        "Program output, detected from its content",
    ),
    rw!("lpmd", &[], "LPMD trajectory"),
    rw!("mae", &[], "Schrodinger Maestro"),
    rw!("mdff", &["contff", "posff"], "MDFF structure"),
    rw!("mmcif", &["mcif"], "Macromolecular CIF"),
    rw!("mmd", &["mmod"], "MacroModel"),
    w!(
        "mna",
        &[],
        "Multilevel Neighborhoods of Atoms descriptors (level 2)"
    ),
    rw!("mol2", &["ml2", "sy2"], "Tripos MOL2"),
    r!("molcas", &["molcasout"], "OpenMolcas output"),
    r!("molden", &["mold", "molf"], "Molden"),
    w!("molreport", &[], "Open Babel-style molecule report"),
    rw!("mop", &["mopcrt", "mpc"], "MOPAC Cartesian input"),
    rw!("mopin", &[], "MOPAC internal coordinates"),
    r!("mopout", &["moo", "mopac"], "MOPAC output"),
    w!("mp", &[], "Molpro input"),
    w!("mpd", &[], "MolPrint2D atom environment descriptors"),
    r!("mpo", &[], "Molpro output"),
    w!("mpqcin", &[], "MPQC input"),
    rw!("mrv", &[], "ChemAxon Marvin"),
    r!("msi", &[], "Cerius II MSI"),
    w!(
        "msms",
        &[],
        "MSMS input (coordinates and van der Waals radii)"
    ),
    w!("nul", &[], "No output (read and discard)"),
    rw!("nw", &["nwchem"], "NWChem input (geometry)"),
    r!("nwo", &[], "NWChem output"),
    r!("orca", &[], "ORCA output"),
    rw!("orcainp", &[], "ORCA input"),
    r!("outcar", &[], "VASP OUTCAR"),
    w!("paint", &[], "Painter drawing commands (2D depiction)"),
    r!("pc", &[], "PubChem XML"),
    r!("pcjson", &[], "PubChem JSON"),
    rw!("pcm", &[], "PCModel"),
    rw!("pdb", &["ent"], "Protein Data Bank"),
    rw!("pdbqt", &[], "AutoDock PDBQT"),
    w!("png", &[], "PNG depiction (binary; base64 in the text API)"),
    w!("pointcloud", &[], "Points on the van der Waals surface"),
    r!("pos", &[], "POS cartesian coordinates"),
    w!("pov", &[], "POV-Ray scene (ball and stick)"),
    rw!("pqr", &[], "PQR"),
    rw!("pqs", &[], "PQS input"),
    r!("prep", &["prepi", "prepc"], "Amber PREP"),
    r!("psi4", &["psi4out"], "Psi4 output"),
    rw!("pwi", &["qein"], "Quantum ESPRESSO pw.x input"),
    r!("pwscf", &[], "Quantum ESPRESSO pw.x output"),
    rw!("qcin", &[], "Q-Chem input"),
    r!("qcout", &[], "Q-Chem output"),
    rw!("rdjson", &[], "RDKit JSON / CommonChem"),
    w!(
        "report",
        &[],
        "Open Babel-style report: distances, charges, angles, torsions"
    ),
    w!("rinchi", &[], "Reaction InChI (RInChI 1.00)"),
    rw!("rsmi", &[], "Reaction SMILES"),
    rw!("rxn", &[], "MDL RXN"),
    rw!("sdf", &["sd", "mol", "mdl"], "MDL MOL / SD file"),
    rw!("selfies", &[], "SELFIES strings"),
    r!("siesta", &[], "SIESTA output"),
    rw!("smi", &["smiles"], "SMILES"),
    w!(
        "stl",
        &[],
        "STL mesh of the atom spheres (binary; base64 in the text API)"
    ),
    w!("svg", &[], "SVG depiction"),
    rw!("tmol", &["coord"], "Turbomole coord"),
    w!("txt", &[], "Titles only, one per line"),
    r!("txyz", &[], "Tinker XYZ"),
    rw!("unixyz", &[], "UniChem XYZ"),
    rw!("vasp", &["poscar", "contcar"], "VASP POSCAR / CONTCAR"),
    r!("vasprun", &[], "VASP vasprun.xml"),
    rw!("vmol", &[], "ViewMol"),
    r!("xdatcar", &[], "VASP XDATCAR trajectory"),
    w!("xed", &[], "XED force-field input"),
    rw!("xsf", &["axsf"], "XCrySDen structure"),
    r!("xtbout", &[], "xtb output"),
    rw!("xyz", &[], "XYZ Cartesian coordinates"),
    w!("zin", &[], "ZINDO input"),
];

/// Look up a format by ID or alias (case-insensitive, leading `.` ignored).
pub fn hub_format(name: &str) -> Option<&'static HubFormat> {
    let key = name.trim().trim_start_matches('.').to_ascii_lowercase();
    HUB_FORMATS.iter().find(|f| {
        f.id.eq_ignore_ascii_case(&key) || f.aliases.iter().any(|a| a.eq_ignore_ascii_case(&key))
    })
}
