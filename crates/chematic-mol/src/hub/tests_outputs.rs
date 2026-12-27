//! VASP XDATCAR, OUTCAR and vasprun.xml, FHI-aims and CP2K output. The
//! texts are our own, in the layout of each program.

use super::*;

const EV: f64 = 27.211_386_245_988;

fn all(format: &str, text: &str) -> Vec<HubStructure> {
    let o = HubOptions {
        frames: HubFrames::All,
        ..HubOptions::default()
    };
    hub_read(format, text, &o).unwrap_or_else(|e| panic!("{format}: {e}"))
}

fn fails(format: &str, text: &str, part: &str) {
    let e = hub_read(format, text, &HubOptions::default())
        .err()
        .unwrap_or_else(|| panic!("{format} accepted {text:?}"))
        .to_string();
    assert!(e.contains(part), "{format}: {e}");
}

fn x(s: &HubStructure, atom: usize) -> f64 {
    s.positions.as_ref().unwrap()[atom][0]
}

fn ev(s: &HubStructure) -> f64 {
    s.energy_hartree.unwrap() * EV
}

const XDATCAR: &str = "run\n2.0\n2 0 0\n0 2 0\n0 0 2\n Na Cl\n 1 1\n\
Direct configuration= 1\n0 0 0\n0.5 0.5 0.5\n\nDirect configuration= 2\n0.25 0 0\n0.5 0.5 0.5\n";

#[test]
fn xdatcar_frames_and_variable_cells() {
    let frames = all("xdatcar", XDATCAR);
    assert_eq!(frames.len(), 2);
    assert_eq!(frames[0].atomic_numbers, [11, 17]);
    assert_eq!((x(&frames[0], 1), x(&frames[1], 0)), (2.0, 1.0));
    // The header repeats when the cell changes.
    let header = &XDATCAR[..XDATCAR.find("Direct").unwrap()];
    let variable = format!(
        "{XDATCAR}{}Direct configuration= 3\n0.5 0 0\n0 0 0\n",
        header.replace("2.0\n", "4.0\n")
    );
    let frames = all("xdatcar", &variable);
    assert_eq!(x(&frames[2], 0), 4.0);
    assert_eq!(
        hub_read("xdatcar", XDATCAR, &HubOptions::default())
            .unwrap()
            .len(),
        1
    );
    fails("xdatcar", "x\n", "bad header");
    fails("xdatcar", &XDATCAR.replace(" Na Cl\n", ""), "bad header");
    fails(
        "xdatcar",
        &XDATCAR.replace(" 1 1\n", " 1 900\n"),
        "bad header",
    );
    fails(
        "xdatcar",
        &XDATCAR.replace("0.25 0 0", "0.25 0"),
        "bad coordinate",
    );
    fails(
        "xdatcar",
        &format!("{XDATCAR}Direct configuration= 3\n"),
        "cut short",
    );
    fails("xdatcar", &format!("{XDATCAR}junk\n"), "unexpected");
    fails("xdatcar", header, "no structure");
}

const OUTCAR: &str = " VRHFIN =Na: s1\n VRHFIN =Cl: s2p5\n   ions per type =   1   1\n\
      direct lattice vectors                 reciprocal lattice vectors\n\
  4 0 0  0.25 0 0\n  0 4 0  0 0.25 0\n  0 0 4  0 0 0.25\n\
  energy without entropy =       9.0  energy(sigma->0) =       9.0\n\
 POSITION                                       TOTAL-FORCE (eV/Angst)\n -----\n\
  0.0 0.0 0.0  0 0 0\n  2.0 2.0 2.0  0 0 0\n -----\n\
  energy  without entropy=      -7.0  energy(sigma->0) =      -7.5\n";

#[test]
fn outcar_steps_energies_and_ml_blocks() {
    let frames = all("outcar", OUTCAR);
    assert_eq!(frames.len(), 1);
    assert_eq!(frames[0].atomic_numbers, [11, 17]);
    assert_eq!(x(&frames[0], 1), 2.0);
    assert_eq!(frames[0].cell.unwrap()[2], [0.0, 0.0, 4.0]);
    assert!((ev(&frames[0]) + 7.5).abs() < 1e-9);
    let ml = " POSITION   TOTAL-FORCE (eV/Angst) (ML)\n -----\n 1 0 0 0 0 0\n 2 0 0 0 0 0\n\
  ML energy  without entropy=  -1.0  ML energy(sigma->0) =  -1.5\n";
    // An ab initio step wins over predicted ones.
    assert_eq!(all("outcar", &format!("{OUTCAR}{ml}")).len(), 1);
    let only_ml = format!("{}{ml}", &OUTCAR[..OUTCAR.find("POSITION").unwrap()]);
    let frames = all("outcar", &only_ml);
    assert!((ev(&frames[0]) + 1.5).abs() < 1e-9);
    // A step cut off inside its block is dropped.
    let cut = format!("{OUTCAR} POSITION   TOTAL-FORCE\n -----\n  0 0 0\n");
    assert_eq!(all("outcar", &cut).len(), 1);
    let garbled = format!("{OUTCAR} POSITION   TOTAL-FORCE\n -----\n x\n y\n -----\n");
    assert_eq!(all("outcar", &garbled).len(), 1);
    fails("outcar", "", "ions per type");
    fails("outcar", &OUTCAR.replace("=Cl", "=Qq"), "names no element");
    fails(
        "outcar",
        &OUTCAR.replace(" VRHFIN =Cl: s2p5\n", ""),
        "fewer VRHFIN",
    );
    fails(
        "outcar",
        &OUTCAR.replace("=   1   1", "=   x"),
        "bad 'ions per type'",
    );
    fails(
        "outcar",
        &OUTCAR.replace("=   1   1", "=   13   13"),
        "more ions",
    );
}

const VASPRUN: &str = r#"<?xml version="1.0"?>
<modeling><atominfo><array name="atoms"><set>
<rc><c>Na</c><c>1</c></rc><rc><c>Cl</c><c>2</c></rc></set></array></atominfo>
<structure name="initialpos"/>
<calculation>
<scstep><energy><i name="e_fr_energy">-6.0</i><i name="e_0_energy">-6.25</i></energy></scstep>
<structure><crystal><varray name="basis"><v>4 0 0</v><v>0 4 0</v><v>0 0 4</v></varray></crystal>
<varray name="positions"><v>0 0 0</v><v>0.5 0.5 0.5</v></varray></structure>
<energy><i name="e_fr_energy">-7.0</i><i name="e_0_energy">-99</i></energy>
</calculation>
<calculation><scstep/></calculation>
</modeling>"#;

#[test]
fn vasprun_positions_and_corrected_energy() {
    let frames = all("vasprun", VASPRUN);
    assert_eq!(frames.len(), 1);
    assert_eq!(x(&frames[0], 1), 2.0);
    assert!((ev(&frames[0]) + 7.25).abs() < 1e-9);
    assert_eq!(hub_detect_format(None, VASPRUN), Some("vasprun"));
    fails("vasprun", "<modeling>", "vasprun.xml");
    fails("vasprun", "<modeling/>", "atom list");
    fails(
        "vasprun",
        &VASPRUN.replace("name=\"basis\"", "name=\"b\""),
        "lattice basis",
    );
    fails(
        "vasprun",
        &VASPRUN.replace("<v>0.5 0.5 0.5</v>", ""),
        "do not match",
    );
}

const AIMS: &str = "          Invoking FHI-aims ...\n  Input geometry:\n  | Unit cell:\n\
  |   5 0 0\n  |   0 5 0\n  |   0 0 5\n  | Atomic structure:\n\
  |       Atom    x [A]   y [A]   z [A]\n  |    1: Species O   0 0 0\n  |    2: Species H   1 0 0\n\n\
  | Total energy corrected        :         -10.0 eV  <-- note\n\
  Updated atomic structure:\n  x [A] y [A] z [A]\n  atom 0.5 0 0 O\n  atom 1.5 0 0 H\n  ---\n\
  | Total energy corrected        :         -11.0 eV\n\
  Atomic structure (and velocities) as used in the preceding time step:\n\
  x [A] y [A] z [A] Atom\n  atom 0.75 0 0 O\n  velocity 1 1 1\n  atom 1.75 0 0 H\n  velocity 1 1 1\n  ---\n";

#[test]
fn aims_relaxation_and_dynamics_geometries() {
    let frames = all("aimsout", AIMS);
    assert_eq!(frames.len(), 2);
    assert_eq!(frames[0].atomic_numbers, [8, 1]);
    assert_eq!((x(&frames[0], 1), x(&frames[1], 1)), (1.0, 1.75));
    assert_eq!(frames[1].cell.unwrap()[0], [5.0, 0.0, 0.0]);
    assert!((ev(&frames[1]) + 11.0).abs() < 1e-9);
    assert_eq!(hub_detect_format(Some("a.out"), AIMS), Some("aimsout"));
    // Without a finished step the input geometry is returned.
    let unfinished = &AIMS[..AIMS.find("| Total").unwrap()];
    assert_eq!(all("aimsout", unfinished)[0].energy_hartree, None);
    fails(
        "aimsout",
        "| Total energy corrected : -1 eV\n",
        "before any geometry",
    );
    fails("aimsout", "nothing\n", "no structure");
}

const CP2K_OUT: &str = " CP2K| version string: CP2K version 2024.1\n\
 CELL| Vector a [angstrom]:  5 0 0  |a| = 5\n CELL| Vector b [angstrom]:  0 5 0  |b| = 5\n\
 CELL| Vector c [angstrom]:  0 0 5  |c| = 5\n\
 MODULE QUICKSTEP:  ATOMIC COORDINATES IN angstrom\n\n\
  Atom  Kind  Element       X           Y           Z          Z(eff)       Mass\n\n\
       1     1 O    8    0.0    0.0    0.0      6.00      15.9994\n\
       2     2 H    1    1.0    0.0    0.0      1.00       1.0079\n\n\
 ENERGY| Total FORCE_EVAL ( QS ) energy [hartree] -17.25\n";

#[test]
fn cp2k_coordinates_cell_and_energy() {
    let frames = all("cp2kout", CP2K_OUT);
    assert_eq!(frames[0].atomic_numbers, [8, 1]);
    assert_eq!(x(&frames[0], 1), 1.0);
    assert_eq!(frames[0].energy_hartree, Some(-17.25));
    assert_eq!(frames[0].cell.unwrap()[1], [0.0, 5.0, 0.0]);
    assert_eq!(hub_detect_format(Some("a.log"), CP2K_OUT), Some("cp2kout"));
    let open = CP2K_OUT.replace("CELL| Vector c", "CELL_TOP| Vector c");
    assert!(all("cp2kout", &open)[0].cell.is_none());
    fails(
        "cp2kout",
        &CP2K_OUT.replace("IN angstrom", "IN bohr"),
        "not in angstrom",
    );
    fails(
        "cp2kout",
        &CP2K_OUT.replace("O    8", "O    x"),
        "no element",
    );
    fails(
        "cp2kout",
        &CP2K_OUT.replace("8    0.0", "8    x"),
        "bad coordinates",
    );
    fails("cp2kout", " CP2K| version string: x\n", "no structure");
}

#[test]
fn vasp_output_names_are_detected() {
    assert_eq!(hub_detect_format(Some("run/XDATCAR"), ""), Some("xdatcar"));
    assert_eq!(hub_detect_format(Some("OUTCAR.1"), ""), Some("outcar"));
    assert_eq!(hub_detect_format(Some("vasprun.xml"), ""), Some("vasprun"));
}

#[test]
fn partial_output_files_are_refused_or_kept_as_far_as_they_go() {
    // A species line that does not match the counts.
    fails("xdatcar", &XDATCAR.replace(" 1 1\n", " 1 1 1\n"), "header");
    // An AIMS block with a lattice vector, an atom line of a bad element and
    // a species line.
    let aims = AIMS.replace("  Input geometry:\n", "  Input geometry:\n  | Unit cell:\n");
    assert!(!all("aimsout", &aims).is_empty());
    let updated = format!(
        "{AIMS}  Updated atomic structure:\n  x\n            lattice_vector 9 0 0\n\
         lattice_vector 0 9 0\n lattice_vector 0 0 9\n atom 0 0 0 Qq\n atom 0 0 0 Na\n\
         atom 1 1 1 Cl\n\n  | Total energy corrected : -1.0 eV\n"
    );
    assert!(!all("aimsout", &updated).is_empty());
}
