//! The configuration a stored tetrahedral tag stands for.

use chematic_core::{AtomIdx, Chirality, Molecule};

/// A neutral trivalent nitrogen read from SMILES with one ring-closure bond
/// stores its tag in the reader's lone-pair convention (see
/// `Molecule::has_smiles_trivalent_nitrogen_parity`); return the
/// configuration the tag stands for, as the CIP and SMILES writers read it.
pub(super) fn declared_chirality(mol: &Molecule, centre: AtomIdx) -> Chirality {
    let stored = mol.atom(centre).chirality;
    if !(mol.has_smiles_trivalent_nitrogen_parity(centre)
        && mol.smiles_ring_closure_count(centre) == 1)
    {
        return stored;
    }
    match stored {
        Chirality::Clockwise => Chirality::CounterClockwise,
        Chirality::CounterClockwise => Chirality::Clockwise,
        other => other,
    }
}

/// `declared` (the centre's stored neighbour order) and `order` (the order a
/// wedge reading returned) in one form. A lone-pair centre (`[N@@]` with
/// three neighbours) from SMILES records three neighbours, read as seen from
/// the lone pair (verified by RDKit round trips of asymmetric bridgehead
/// amines); one read from a drawing (MOL, CDX, CDXML) records the lone pair
/// as an explicit last entry, while the wedge reading may return three.
pub(super) fn aligned_orders(declared: &[u32], mut order: Vec<u32>) -> (Vec<u32>, Vec<u32>) {
    let lone_pair = u32::MAX;
    if declared.len() == 3 && order.len() == 4 && order.contains(&lone_pair) {
        let mut with_lone_pair = vec![lone_pair];
        with_lone_pair.extend_from_slice(declared);
        return (with_lone_pair, order);
    }
    if declared.len() == 4 && declared.contains(&lone_pair) && order.len() == 3 {
        order.push(lone_pair);
    }
    (declared.to_vec(), order)
}

/// Store each tag of `mol` in `copy` as the configuration it declares: a copy
/// keeps no ring-closure provenance, so the lone-pair convention is lost.
pub(super) fn store_declared(mol: &Molecule, copy: &mut Molecule) {
    for (idx, atom) in mol.atoms() {
        let declared = declared_chirality(mol, idx);
        if declared != atom.chirality {
            copy.set_chirality(idx, declared);
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::mol2000::{MolMetadata, read_mol_with_diagnostics, write_laid_out_mol};
    use chematic_smiles::{canonical_smiles, parse};

    /// A bridgehead `[N@@]` opened by a ring bond is stored in the SMILES
    /// reader's lone-pair convention. 1.3.0 drew its wedge from the raw tag,
    /// so RDKit and chematic read the MOL block back as the other nitrogen
    /// configuration (exposed-10k row with `C[N@@]4CC[C@@H]3C4`). RDKit
    /// 2026.03.6 reads all four blocks written here back as their input.
    #[test]
    fn bridgehead_nitrogen_wedge_reads_back_as_declared() {
        for smi in [
            "Cn1cc(C2=NC[C@@]3(C[N@@]4CC[C@@H]3C4)O2)c2ccccc21",
            "Cn1cc(C2=NC[C@@]3(C[N@]4CC[C@@H]3C4)O2)c2ccccc21",
            "C[C@@]2(C[N@@]3CC[C@@H]2C3)O",
            "C[C@@]2(C[N@]3CC[C@@H]2C3)O",
        ] {
            let mol = parse(smi).unwrap();
            let (v2, _) = write_laid_out_mol(&mol, &MolMetadata::default());
            let back = read_mol_with_diagnostics(&v2).unwrap().mol;
            assert_eq!(
                canonical_smiles(&back),
                canonical_smiles(&mol),
                "{smi}\n{v2}"
            );
        }
    }

    /// The drawing-format preparation rebuilds the graph without SMILES
    /// ring-closure provenance; the nitrogen's tag must keep its meaning.
    #[test]
    fn drawn_molecule_keeps_bridgehead_nitrogen_configuration() {
        for smi in [
            "C[C@@]2(C[N@@]3CC[C@@H]2C3)O",
            "C[C@@]2(C[N@]3CC[C@@H]2C3)O",
        ] {
            let mol = parse(smi).unwrap();
            let (drawn, _) = crate::stereo_depiction::drawn(&mol, None);
            assert_eq!(canonical_smiles(&drawn), canonical_smiles(&mol), "{smi}");
        }
    }
}
