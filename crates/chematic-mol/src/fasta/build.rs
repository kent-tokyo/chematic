//! Assemble a residue chain from the generated templates.

use std::sync::OnceLock;

use chematic_core::annotated::AnnotatedMolecule;
use chematic_core::{
    Atom, AtomIdx, BondOrder, Element, Molecule, MoleculeBuilder, STEREO_H_SENTINEL,
};

use super::templates::{DNA, PROTEIN_D, PROTEIN_L, RNA};
use super::{
    ATOM_NAME_PROPERTY, CHAIN_ID_PROPERTY, FastaError, RESIDUE_NAME_PROPERTY,
    RESIDUE_NUMBER_PROPERTY, SequenceFlavor, residue_source,
};

/// One residue as RDKit's sequence builder lays it out.
///
/// `smiles` holds the residue without the peptide `OXT` / nucleotide 3′
/// phosphate; nucleotides include the 5′ `OP3-P(OP1)(OP2)` group, which the
/// builder trims by position. `names[i]` names the `i`-th SMILES atom and
/// `rank[i]` is that atom's position in RDKit's residue atom order.
pub(super) struct ResidueTemplate {
    pub code: char,
    pub residue: &'static str,
    pub smiles: &'static str,
    pub names: &'static [&'static str],
    pub rank: &'static [u8],
}

#[derive(Clone, Copy)]
enum Table {
    ProteinL,
    ProteinD,
    Rna,
    Dna,
}

impl Table {
    fn templates(self) -> &'static [ResidueTemplate] {
        match self {
            Self::ProteinL => PROTEIN_L,
            Self::ProteinD => PROTEIN_D,
            Self::Rna => RNA,
            Self::Dna => DNA,
        }
    }

    fn parsed(self) -> &'static [Molecule] {
        static CACHE: [OnceLock<Vec<Molecule>>; 4] = [
            OnceLock::new(),
            OnceLock::new(),
            OnceLock::new(),
            OnceLock::new(),
        ];
        CACHE[self as usize].get_or_init(|| {
            self.templates()
                .iter()
                .map(|template| {
                    chematic_smiles::parse(template.smiles)
                        .expect("generated FASTA residue template SMILES parses")
                })
                .collect()
        })
    }
}

/// Template table and index for `letter` under `flavor`.
fn locate(letter: char, flavor: SequenceFlavor) -> Option<(Table, usize)> {
    let table = match flavor {
        SequenceFlavor::Protein => Table::ProteinL,
        SequenceFlavor::ProteinLowercaseD if letter.is_ascii_lowercase() => Table::ProteinD,
        SequenceFlavor::ProteinLowercaseD => Table::ProteinL,
        SequenceFlavor::Rna { .. } => Table::Rna,
        SequenceFlavor::Dna { .. } => Table::Dna,
    };
    let code = letter.to_ascii_uppercase();
    table
        .templates()
        .iter()
        .position(|template| template.code == code)
        .map(|index| (table, index))
}

pub(super) fn template_for(
    letter: char,
    flavor: SequenceFlavor,
) -> Option<&'static ResidueTemplate> {
    locate(letter, flavor).map(|(table, index)| &table.templates()[index])
}

/// One-letter code for a residue name, lower case for D-amino acids.
pub(super) fn letter_for_residue(name: &str) -> Option<char> {
    if name == "2PO" {
        return None;
    }
    for template in PROTEIN_L.iter().chain(RNA).chain(DNA) {
        if template.residue == name {
            return Some(template.code);
        }
    }
    for template in PROTEIN_D {
        if template.residue == name {
            return Some(template.code.to_ascii_lowercase());
        }
    }
    Some('X')
}

const PHOSPHATE_5: [&str; 4] = ["OP3", "P", "OP1", "OP2"];

struct Labels {
    atom_name: &'static str,
    residue: &'static str,
    number: usize,
}

/// Molecule under construction plus one label per added atom.
struct Chain {
    builder: MoleculeBuilder,
    labels: Vec<(Labels, usize)>,
    nucleic: bool,
    cap_5: bool,
}

impl Chain {
    fn push_atom(&mut self, atom: Atom, labels: Labels, ordinal: usize) -> AtomIdx {
        debug_assert_eq!(self.builder.atom_count(), self.labels.len());
        self.labels.push((labels, ordinal));
        self.builder.add_atom(atom)
    }

    /// Whether residue `ordinal` keeps template atom `name` (only the 5′
    /// phosphate of a nucleotide varies with position).
    fn keeps(&self, ordinal: usize, name: &str) -> bool {
        if !self.nucleic || !PHOSPHATE_5.contains(&name) {
            true
        } else if ordinal == 0 {
            self.cap_5
        } else {
            name != "OP3"
        }
    }

    /// Add one residue; returns its (head, tail) linking atoms. A first
    /// nucleotide without a 5′ cap has no head phosphorus.
    fn add_residue(
        &mut self,
        table: Table,
        index: usize,
        ordinal: usize,
    ) -> (Option<AtomIdx>, AtomIdx) {
        let template = &table.templates()[index];
        let mol = &table.parsed()[index];
        let mut kept: Vec<usize> = (0..template.names.len())
            .filter(|&i| self.keeps(ordinal, template.names[i]))
            .collect();
        kept.sort_by_key(|&i| template.rank[i]);
        let mut global = vec![None; template.names.len()];
        for &i in &kept {
            let labels = Labels {
                atom_name: template.names[i],
                residue: template.residue,
                number: ordinal + 1,
            };
            global[i] = Some(self.push_atom(mol.atom(AtomIdx(i as u32)).clone(), labels, ordinal));
        }
        let map = |i: AtomIdx| global[i.0 as usize];
        for (_, bond) in mol.bonds() {
            if let (Some(a), Some(b)) = (map(bond.atom1), map(bond.atom2)) {
                add_bond(&mut self.builder, a, b, bond.order);
            }
        }
        for &i in &kept {
            let Some(order) = mol.stereo_neighbor_order(AtomIdx(i as u32)) else {
                continue;
            };
            let mapped = order
                .iter()
                .map(|&n| {
                    if n == STEREO_H_SENTINEL {
                        n
                    } else {
                        map(AtomIdx(n))
                            .expect("residue templates keep every stereo neighbour")
                            .0
                    }
                })
                .collect();
            self.builder
                .set_stereo_neighbor_order(global[i].expect("kept atom"), mapped);
        }
        let named = |name: &str| {
            template
                .names
                .iter()
                .position(|&n| n == name)
                .and_then(|i| global[i])
        };
        let (head, tail) = if self.nucleic {
            ("P", "O3'")
        } else {
            ("N", "C")
        };
        (
            named(head),
            named(tail).expect("residue template has its linking atom"),
        )
    }

    /// Peptide `OXT` on the last carbonyl carbon.
    fn add_oxt(&mut self, last: AtomIdx, residues: usize) {
        let residue = self
            .labels
            .last()
            .map(|(l, _)| l.residue)
            .unwrap_or_default();
        let labels = Labels {
            atom_name: "OXT",
            residue,
            number: residues,
        };
        let oxt = self.push_atom(Atom::new(Element::O), labels, residues - 1);
        add_bond(&mut self.builder, last, oxt, BondOrder::Single);
    }

    /// 3′ phosphate as residue `2PO` on the last `O3'`.
    fn add_3_cap(&mut self, last: AtomIdx, residues: usize) {
        let label = |atom_name| Labels {
            atom_name,
            residue: "2PO",
            number: residues + 1,
        };
        let p = self.push_atom(Atom::new(Element::P), label("P"), residues - 1);
        add_bond(&mut self.builder, last, p, BondOrder::Single);
        for (name, order) in [
            ("OP1", BondOrder::Double),
            ("OP2", BondOrder::Single),
            ("OP3", BondOrder::Single),
        ] {
            let o = self.push_atom(Atom::new(Element::O), label(name), residues - 1);
            add_bond(&mut self.builder, p, o, order);
        }
    }

    fn finish(self, input: u32) -> AnnotatedMolecule {
        let mut doc = AnnotatedMolecule::new(self.builder.build(), input);
        for (index, (label, ordinal)) in self.labels.into_iter().enumerate() {
            let atom = AtomIdx(index as u32);
            doc.set_atom_property(atom, ATOM_NAME_PROPERTY, label.atom_name);
            doc.set_atom_property(atom, RESIDUE_NAME_PROPERTY, label.residue);
            doc.set_atom_property(atom, RESIDUE_NUMBER_PROPERTY, label.number.to_string());
            doc.set_atom_property(atom, CHAIN_ID_PROPERTY, "A");
            doc.set_atom_source(atom, Some(residue_source(input, ordinal)));
        }
        for index in 0..doc.molecule().bond_count() {
            doc.set_bond_source(chematic_core::BondIdx(index as u32), None);
        }
        doc
    }
}

pub(super) fn build(
    letters: &[char],
    flavor: SequenceFlavor,
    input: u32,
    record: usize,
) -> Result<AnnotatedMolecule, FastaError> {
    if letters.is_empty() {
        return Err(FastaError::EmptySequence { record });
    }
    let (nucleic, cap_5, cap_3) = match flavor {
        SequenceFlavor::Rna { cap_5, cap_3 } | SequenceFlavor::Dna { cap_5, cap_3 } => {
            (true, cap_5, cap_3)
        }
        _ => (false, false, false),
    };
    let mut chain = Chain {
        builder: MoleculeBuilder::new(),
        labels: Vec::new(),
        nucleic,
        cap_5,
    };
    // Peptide carbonyl C or nucleotide O3' of the previous residue.
    let mut link: Option<AtomIdx> = None;
    for (ordinal, &letter) in letters.iter().enumerate() {
        let (table, index) = locate(letter, flavor).ok_or(FastaError::UnknownResidue {
            record,
            line: 0,
            column: ordinal + 1,
            letter,
        })?;
        let (head, tail) = chain.add_residue(table, index, ordinal);
        if let Some(previous) = link {
            let head = head.expect("a residue after the first keeps its linking atom");
            add_bond(&mut chain.builder, previous, head, BondOrder::Single);
        }
        link = Some(tail);
    }
    let last = link.expect("non-empty sequence");
    if !nucleic {
        chain.add_oxt(last, letters.len());
    } else if cap_3 {
        chain.add_3_cap(last, letters.len());
    }
    Ok(chain.finish(input))
}

fn add_bond(builder: &mut MoleculeBuilder, a: AtomIdx, b: AtomIdx, order: BondOrder) {
    builder
        .add_bond(a, b, order)
        .expect("residue assembly adds each bond once between existing atoms");
}
