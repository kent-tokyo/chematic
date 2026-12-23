
use crate::mol2000::{MolMetadata, read_mol_with_diagnostics, write_mol};
use crate::mol3000::{read_mol_v3000_with_diagnostics, write_mol_v3000};
use chematic_smiles::{canonical_smiles, parse};

const CASES: &[&str] = &[
    "N[C@@H](C)C(=O)O",
    "N[C@H](C)C(=O)O",
    "F/C=C/F",
    "F/C=C\\F",
    "C/C=C/[C@H](O)CC",
    "C[C@H]1CC[C@@H](O)CC1",
    "C[C@@]12CC[C@H]3[C@@H](CC=C4C[C@@H](O)CC[C@@]43C)[C@@H]1CC[C@@H]2O",
    "O[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
    "C/C(F)=C(\\Cl)Br",
    "CC(=O)O[C@@H]1C[C@H](N)C1",
    // Macrocycle trans double bonds (a regular polygon draws them cis).
    "C1CCCCC/C=C/CCCC1",
    "O=C1CCCCC/C=C/C=C\\CCCCO1",
    // Bridged systems whose layout puts two bonds of a centre in nearly
    // one direction; neighbouring centres whose wedges meet.
    "CC12N[C@H](CC3=C1CCCC3)c1ccccc12",
    "O=C(O)[C@@H]1[C@H](C(=O)O)[C@H]2CC[C@@H]1O2",
    // Pentacyclic: the last fused ring used to fall to the fallback
    // placement with two stretched bonds.
    "CCOC(=O)[C@]12CCC(C)(C)CC1C1C(=O)C=C3[C@@]4(C)C=C(C#N)C(=O)C(C)(C)[C@@H]4CC[C@@]3(C)[C@]1(C)CC2",
    // A bridgehead and a cage spiro centre whose layout leaves two
    // neighbours 9 and 12 degrees apart: wedged with the narrower
    // fallback separation (RDKit 2026.03.6 reads both as declared).
    "O=C1OC(=O)[C@@H]2[C@H]1[C@@H]1O[C@H]2C[C@@H]1COC(=O)[C@@H]1C[C@H]1c1ccccc1",
    "CC1CC(=O)OC[C@]23C[C@@H](O)[C@H](C)C[C@H]2O[C@@H]2C[C@@H](OC(=O)/C=C\\C=C\\C(C(C)O)O[C@@H](O)C1)[C@@]3(C)C21CO1",
    // Bryostatin (ChEMBL 5k row 3533): the macrocycle's trans ring double
    // bond cannot be flipped on the first layout, only on the layout of
    // the reversed atom order.
    "CCC/C=C/C=C/C(=O)O[C@H]1/C(=C/C(=O)OC)C[C@H]2CC([C@@H](C)O)OC(=O)C[C@H](O)C[C@@H]3C[C@H](OC(C)=O)C(C)(C)[C@](O)(C[C@@H]4C/C(=C/C(=O)OC)C[C@H](/C=C/C(C)(C)[C@]1(O)O2)O4)O3",
];

#[test]
fn stereo_report_lists_what_a_block_cannot_carry() {
    let meta = MolMetadata::default();
    for smi in CASES {
        let mol = parse(smi).unwrap();
        let (block, loss) = crate::mol2000::write_mol_with_stereo_report(&mol, &meta, &[]);
        assert!(loss.is_empty(), "{smi}: {loss}");
        assert_eq!(block, write_mol(&mol, &meta));
        let (block3, loss3) = crate::mol3000::write_mol_v3000_with_stereo_report(&mol, &meta, &[]);
        assert!(loss3.is_empty(), "{smi}: {loss3}");
        assert_eq!(block3, write_mol_v3000(&mol, &meta, &[]));
    }
    let sp = parse("F[Pt@SP1](Cl)(Br)I").unwrap();
    let loss = crate::mol2000::write_mol_with_stereo_report(&sp, &meta, &[]).1;
    assert_eq!(
        loss.non_tetrahedral_centres,
        vec![chematic_core::AtomIdx(1)]
    );
    assert!(!loss.is_empty());
    assert!(loss.to_string().contains("square-planar"), "{loss}");

    // Coordinates that put every bond of the centre on one line: no
    // wedge can express it, and the report says so.
    let mol = parse("N[C@@H](C)C(=O)O").unwrap();
    let line: Vec<(f64, f64)> = (0..mol.atom_count())
        .map(|i| (i as f64 * 1.5, 0.0))
        .collect();
    let loss = crate::mol2000::write_mol_with_stereo_report(&mol, &meta, &line).1;
    assert_eq!(loss.centres, vec![chematic_core::AtomIdx(1)], "{loss}");

    // V2000 has no field for enhanced stereo groups; V3000 does.
    let v3 = "\n  test\n\n  0  0  0  0  0  0  0  0  0  0999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 5 4 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 2 C 1.3 0.75 0 0\nM  V30 3 F 2.6 0 0 0\nM  V30 4 Cl 1.3 2.25 0 0\nM  V30 5 Br 0 1.5 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 1 1 2\nM  V30 2 1 2 3\nM  V30 3 1 2 4 CFG=1\nM  V30 4 1 2 5\nM  V30 END BOND\nM  V30 BEGIN COLLECTION\nM  V30 MDLV30/STERAC1 ATOMS=(1 2)\nM  V30 END COLLECTION\nM  V30 END CTAB\nM  END\n";
    let grouped = read_mol_v3000_with_diagnostics(v3).unwrap().mol;
    assert!(!grouped.stereo_groups().is_empty());
    let v2_loss = crate::mol2000::write_mol_with_stereo_report(&grouped, &meta, &[]).1;
    assert!(v2_loss.stereo_groups_dropped, "{v2_loss}");
    let v3_loss = crate::mol3000::write_mol_v3000_with_stereo_report(&grouped, &meta, &[]).1;
    assert!(!v3_loss.stereo_groups_dropped, "{v3_loss}");
}

#[test]
fn mol_blocks_without_coords_keep_tetrahedral_and_ez_stereo() {
    for smi in CASES {
        let mol = parse(smi).unwrap();
        let want = canonical_smiles(&mol);
        let v2 = write_mol(&mol, &MolMetadata::default());
        let got2 = canonical_smiles(&read_mol_with_diagnostics(&v2).unwrap().mol);
        assert_eq!(got2, want, "V2000 {smi}\n{v2}");
        let v3 = write_mol_v3000(&mol, &MolMetadata::default(), &[]);
        let got3 = canonical_smiles(&read_mol_v3000_with_diagnostics(&v3).unwrap().mol);
        assert_eq!(got3, want, "V3000 {smi}\n{v3}");
    }
}

#[test]
fn conjugated_and_branched_ez_round_trip() {
    // Methyl-branched polyene (retinoid) and an amidine whose ends are
    // conjugated: the reader used to reject both.
    for smi in [
        "CC1=C(/C=C/C(C)=C/C=C/C(C)=C/C(=O)O)C(C)(C)CCC1",
        "CN/C(=N/C1=CC(C)(C)Oc2ccc(C#N)cc21)NC#N",
        "C/C=C/C=C\\C=C\\C",
    ] {
        let mol = parse(smi).unwrap();
        let v2 = write_mol(&mol, &MolMetadata::default());
        let back = read_mol_with_diagnostics(&v2).unwrap().mol;
        assert_eq!(
            canonical_smiles(&back),
            canonical_smiles(&mol),
            "{smi}\n{v2}"
        );
    }
}

#[test]
fn ring_double_bond_stereo_is_expressed_by_the_macrocycle_layout() {
    // A macrocyclic E/Z bond cannot be set by reflecting one side. The
    // layout draws it with the requested geometry, so the bond is not
    // left to the "either" (bond stereo 3) fallback and round-trips.
    let mol = parse("C1CCCC/C=C/CCCCC1").unwrap();
    let d = super::stereo_depiction(&mol, &[]);
    assert!(d.unexpressed_double_bonds.is_empty());
    let v2 = write_mol(&mol, &MolMetadata::default());
    let back = canonical_smiles(&read_mol_with_diagnostics(&v2).unwrap().mol);
    assert_eq!(back, canonical_smiles(&mol), "{v2}");
}

#[test]
fn unspecified_stereo_double_bond_is_written_as_either() {
    // No E/Z declared: the drawn geometry must not become stereo.
    let mol = parse("CC=CC[C@H](N)C(=O)O").unwrap();
    let v2 = write_mol(&mol, &MolMetadata::default());
    let back = read_mol_with_diagnostics(&v2).unwrap().mol;
    assert_eq!(canonical_smiles(&back), canonical_smiles(&mol), "{v2}");
}

#[test]
fn laid_out_molecule_without_stereo_marks_undeclared_double_bonds_either() {
    // A molecule with no stereo at all takes the plain layout, which
    // still draws each double bond cis or trans. Readers (RDKit among
    // them) take that drawn geometry as E/Z unless the bond is "either":
    // 533 of the exposed 10k rows read back with an invented E/Z.
    use crate::mol2000::{write_laid_out_mol, write_mol_with_coords};
    for smi in [
        "CC=CC",
        "CN(C)N=Nc1ccccc1",
        "O=C(Nc1ccccc1)C(=NNc1ccccc1)N=Nc1ccccc1",
    ] {
        let mol = parse(smi).unwrap();
        assert!(!super::needs_stereo_depiction(&mol));
        let (v2, loss) = write_laid_out_mol(&mol, &MolMetadata::default());
        assert!(loss.is_empty(), "{smi}");
        let either = super::undeclared_stereo_double_bonds(&mol);
        assert!(!either.is_empty(), "{smi}");
        for &b in &either {
            let line = v2.lines().nth(4 + mol.atom_count() + b.0 as usize).unwrap();
            assert_eq!(line[9..12].trim(), "3", "{v2}");
        }
        let back = read_mol_with_diagnostics(&v2).unwrap().mol;
        assert_eq!(canonical_smiles(&back), canonical_smiles(&mol), "{v2}");
        // Caller-supplied coordinates are data: that contract is unchanged.
        let coords = super::mol_block_coords(&mol);
        let plain = write_mol_with_coords(&mol, &MolMetadata::default(), &coords);
        for &b in &either {
            let line = plain
                .lines()
                .nth(4 + mol.atom_count() + b.0 as usize)
                .unwrap();
            assert_eq!(line[9..12].trim(), "0", "{plain}");
        }
    }
    // Symmetric ends and small rings are not stereo bonds.
    for smi in ["CC(C)=C(C)C", "C1=CCCCC1", "C=CC"] {
        let mol = parse(smi).unwrap();
        assert!(
            super::undeclared_stereo_double_bonds(&mol).is_empty(),
            "{smi}"
        );
    }
}

/// A bridgehead `[N@@]` (lone pair, three ring bonds) gets a wedge, as
/// RDKit 2026.03 writes and reads one back (checked against RDKit for
/// both enantiomers of this amine and of exposed-10k row 2960).
#[test]
fn bridgehead_nitrogen_is_wedged() {
    for smiles in [
        "C[C@@]2(C[N@@]3CC[C@@H]2C3)O",
        "C[C@@]2(C[N@]3CC[C@@H]2C3)O",
    ] {
        let m = chematic_smiles::parse(smiles).unwrap();
        let coords = super::mol_block_coords(&m);
        let sd = super::stereo_depiction(&m, &coords);
        assert!(sd.unexpressed_centres.is_empty(), "{smiles}");
        assert!(
            sd.wedges
                .values()
                .any(|w| m.atom(w.start).element.atomic_number() == 7)
        );
    }
}

#[test]
fn one_wedge_per_centre_and_no_wedge_codes_for_ez() {
    let mol = parse("F/C=C/F").unwrap();
    let v2 = write_mol(&mol, &MolMetadata::default());
    let bond_lines: Vec<&str> = v2
        .lines()
        .skip(4 + mol.atom_count())
        .take(mol.bond_count())
        .collect();
    assert!(bond_lines.iter().all(|l| l[9..12].trim() == "0"), "{v2}");

    let mol = parse("N[C@@H](C)C(=O)O").unwrap();
    let v2 = write_mol(&mol, &MolMetadata::default());
    let bond_lines: Vec<&str> = v2
        .lines()
        .skip(4 + mol.atom_count())
        .take(mol.bond_count())
        .collect();
    let wedged: Vec<&&str> = bond_lines
        .iter()
        .filter(|l| l[9..12].trim() != "0")
        .collect();
    assert_eq!(wedged.len(), 1, "{v2}");
    // drawn from the stereocentre (atom 2, 1-based)
    assert_eq!(wedged[0][0..3].trim(), "2", "{v2}");
}

/// The depiction (SVG, depict data) shows the declared E/Z geometry and
/// a wedge from the centre, and draws SMILES `/` `\` as plain bonds.
#[test]
fn stereo_depiction_does_not_stack_atoms() {
    use chematic_core::AtomIdx;
    // Tamoxifen's cis aryl rings (drawn on each other when the alkene's
    // substituents were 60° apart) and a terminal OH of a fused-ring
    // centre (moved into the widest gap, onto a ring atom).
    for smi in [
        "CC/C(=C(\\c1ccccc1)c1ccc(OCCN(C)C)cc1)c1ccccc1",
        "Cc1cc(=O)n(C(=O)OC(C)(C)C)c2c3c(ccc12)OC(C)(C)[C@H](O)[C@@H]3O",
    ] {
        let mol = parse(smi).unwrap();
        let d = super::stereo_depiction(&mol, &[]);
        assert!(d.unexpressed_centres.is_empty() && d.unexpressed_double_bonds.is_empty());
        let n = mol.atom_count();
        for i in 0..n {
            for j in i + 1..n {
                let (a, b) = (AtomIdx(i as u32), AtomIdx(j as u32));
                let (p, q) = (d.coords[i], d.coords[j]);
                let dist = ((p.0 - q.0).powi(2) + (p.1 - q.1).powi(2)).sqrt();
                assert!(
                    mol.bond_between(a, b).is_some() || dist >= 0.6,
                    "{smi}: atoms {i} and {j} {dist:.2} Å apart"
                );
            }
        }
    }
}

#[test]
fn depiction_shows_declared_stereo() {
    use chematic_core::{AtomIdx, BondOrder};
    let side = |q: chematic_depict::Point, a: chematic_depict::Point, b: chematic_depict::Point| {
        (b.x - a.x) * (q.y - a.y) - (b.y - a.y) * (q.x - a.x)
    };
    for (smi, cis) in [("F/C=C\\F", true), ("F/C=C/F", false)] {
        let mol = parse(smi).unwrap();
        let (copy, layout) = super::depiction_with_stereo(&mol);
        let copy = copy.unwrap();
        let p = |i: u32| layout.coords[i as usize];
        assert_eq!(
            side(p(0), p(1), p(2)) * side(p(3), p(1), p(2)) > 0.0,
            cis,
            "{smi}"
        );
        assert!(
            copy.bonds()
                .all(|(_, b)| !matches!(b.order, BondOrder::Up | BondOrder::Down)),
            "{smi}"
        );
    }
    let mol = parse("N[C@@H](C)C(=O)O").unwrap();
    let (copy, _) = super::depiction_with_stereo(&mol);
    let wedges: Vec<_> = copy
        .unwrap()
        .bonds()
        .filter(|(_, b)| matches!(b.order, BondOrder::Up | BondOrder::Down))
        .map(|(_, b)| b.atom1)
        .collect();
    assert_eq!(wedges, vec![AtomIdx(1)]);
    assert!(
        super::depiction_with_stereo(&parse("CCO").unwrap())
            .0
            .is_none()
    );
}
