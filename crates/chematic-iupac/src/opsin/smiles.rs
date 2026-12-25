//! `SMILESFragmentBuilder`: the SMILES dialect of OPSIN's resource files.

use std::collections::HashMap;

use super::Error;
use super::chem::{
    AtomId, AtomParity, BondStereo, BondStereoValue, FragId, Molecule, Slash, StereoGroup,
};
use super::tree::NodeId;
use super::valency::{self, atomic_number};

const ORGANIC: [&str; 10] = ["B", "C", "N", "O", "P", "S", "F", "Cl", "Br", "I"];
const AROMATIC: [&str; 10] = ["c", "n", "o", "p", "s", "si", "as", "se", "sb", "te"];

#[derive(Clone)]
struct Frame {
    atom: Option<AtomId>,
    order: i32,
    slash: Option<Slash>,
    /// Where a ring closure's atom goes in the opening atom's parity.
    dummy: Option<usize>,
}

/// Stands in an atom parity for the partner of an open ring closure.
const RING_OPENING: AtomId = AtomId(u32::MAX - 2);

struct Builder<'a, 'm> {
    molecule: &'m mut Molecule,
    frag: FragId,
    smiles: &'a [u8],
    at: usize,
    stack: Vec<Frame>,
    rings: HashMap<&'a [u8], Frame>,
    first_out_valency: i32,
}

fn error(message: &str) -> Error {
    Error::new(message)
}

impl<'a> Builder<'a, '_> {
    fn peek(&self, offset: usize) -> u8 {
        self.smiles.get(self.at + offset).copied().unwrap_or(0)
    }

    fn frame(&mut self) -> Result<&mut Frame, Error> {
        self.stack.last_mut().ok_or_else(|| error("Unmatched )"))
    }

    fn create(&mut self, symbol: &str) -> Result<AtomId, Error> {
        let element = atomic_number(symbol)
            .ok_or_else(|| Error::new(format!("{symbol} is not an element")))?;
        self.molecule.create_atom(element, self.frag)
    }

    fn add_to_parity(&mut self, atom: AtomId, neighbour: AtomId) -> Result<usize, Error> {
        let Some(parity) = self.molecule.atom_mut(atom).parity.as_mut() else {
            return Ok(0);
        };
        let free = parity
            .refs
            .iter()
            .position(Option::is_none)
            .ok_or_else(|| error("Stereocentre with more than 4 atoms"))?;
        parity.refs[free] = Some(neighbour);
        Ok(free)
    }

    /// Bond a new atom to the previous one and make it current.
    fn attach(&mut self, atom: AtomId) -> Result<(), Error> {
        let frame = self.frame()?;
        let (previous, order, slash) = (frame.atom, frame.order, frame.slash);
        if let Some(previous) = previous {
            let bond = self.molecule.create_local_bond(previous, atom, order)?;
            if slash.is_some() {
                self.molecule.bond_mut(bond).slash = slash;
                self.frame()?.slash = None;
            }
            if self.molecule.atom(previous).parity.is_some() {
                self.add_to_parity(previous, atom)?;
            }
        }
        let frame = self.frame()?;
        frame.atom = Some(atom);
        frame.order = 1;
        Ok(())
    }

    fn organic_atom(&mut self, c: u8) -> Result<(), Error> {
        let mut symbol = char::from(c).to_string();
        let mut aromatic = false;
        if c.is_ascii_uppercase() {
            let pair = [c, self.peek(1)];
            match std::str::from_utf8(&pair) {
                Ok(pair) if pair.as_bytes()[1].is_ascii_lowercase() && ORGANIC.contains(&pair) => {
                    symbol = pair.to_string();
                    self.at += 1;
                }
                _ if !ORGANIC.contains(&symbol.as_str()) => {
                    return Err(Error::new(format!("{symbol} is not an organic element")));
                }
                _ => {}
            }
        } else if c.is_ascii_lowercase() {
            if !AROMATIC.contains(&symbol.as_str()) {
                return Err(Error::new(format!("{symbol} is not an aromatic element")));
            }
            symbol = char::from(c.to_ascii_uppercase()).to_string();
            aromatic = true;
        } else {
            symbol = "R".to_string();
        }
        let atom = self.create(&symbol)?;
        self.molecule.atom_mut(atom).spare_valency = aromatic;
        self.attach(atom)
    }

    fn number(&mut self) -> Result<Option<i32>, Error> {
        let start = self.at + 1;
        while self.peek(1).is_ascii_digit() {
            self.at += 1;
        }
        if self.at + 1 == start {
            return Ok(None);
        }
        std::str::from_utf8(&self.smiles[start..self.at + 1])
            .ok()
            .and_then(|t| t.parse().ok())
            .map(Some)
            .ok_or_else(|| error("Number too large"))
    }

    fn bracket_atom(&mut self) -> Result<(), Error> {
        self.at += 1;
        let end = self.smiles[self.at..]
            .iter()
            .position(|&c| c == b']')
            .map(|i| i + self.at)
            .ok_or_else(|| error("[ without matching ]"))?;
        let mut isotope = String::new();
        while self.peek(0).is_ascii_digit() {
            isotope.push(char::from(self.peek(0)));
            self.at += 1;
        }
        if self.at >= end {
            return Err(error("No element found in square brackets"));
        }
        let (symbol, aromatic) = self.element_symbol()?;
        let atom = self.create(&symbol)?;
        self.molecule.atom_mut(atom).spare_valency = aromatic;
        if !isotope.is_empty() {
            let mass: u32 = isotope.parse().map_err(|_| error("Bad isotope"))?;
            if mass < u32::from(self.molecule.atom(atom).element) {
                return Err(error("Isotopic mass below the number of protons"));
            }
            self.molecule.atom_mut(atom).isotope = Some(mass);
        }
        let previous = self.frame()?.atom;
        self.attach(atom)?;
        let mut hydrogens = Some(0);
        let mut charge = 0;
        let mut chirality_set = false;
        while self.at < end {
            match self.peek(0) {
                b'@' => {
                    if chirality_set {
                        return Err(error("Atom parity specified twice"));
                    }
                    self.parity(atom, previous);
                    chirality_set = true;
                }
                b'H' => {
                    if hydrogens != Some(0) {
                        return Err(error("Hydrogen count specified twice"));
                    }
                    hydrogens = self.hydrogen_count(atom, &symbol, aromatic)?;
                }
                sign @ (b'+' | b'-') => {
                    if charge != 0 {
                        return Err(error("Charge specified twice"));
                    }
                    charge = self.formal_charge(sign, end)?;
                    self.molecule.atom_mut(atom).charge = charge;
                }
                b'|' => {
                    let lambda = self.number()?.ok_or_else(|| error("Bad lambda"))?;
                    self.molecule.atom_mut(atom).lambda = Some(lambda);
                }
                _ => return Err(error("Unexpected character found in square bracket")),
            }
            self.at += 1;
        }
        self.molecule.atom_mut(atom).smiles_hydrogen_count = hydrogens;
        Ok(())
    }
    /// The element symbol in square brackets and whether it is aromatic.
    fn element_symbol(&mut self) -> Result<(String, bool), Error> {
        let c = self.peek(0);
        self.at += 1;
        let next = self.peek(0);
        let mut symbol = char::from(c).to_string();
        let mut aromatic = false;
        if c.is_ascii_uppercase() {
            if next.is_ascii_lowercase() {
                symbol.push(char::from(next));
                self.at += 1;
            }
        } else if c.is_ascii_lowercase() {
            let mut upper = char::from(c.to_ascii_uppercase()).to_string();
            if next.is_ascii_lowercase() {
                symbol.push(char::from(next));
                upper.push(char::from(next));
                self.at += 1;
            }
            if !AROMATIC.contains(&symbol.as_str()) {
                return Err(Error::new(format!("{symbol} is not an aromatic element")));
            }
            symbol = upper;
            aromatic = true;
        } else if c == b'*' {
            symbol = "R".to_string();
        } else {
            return Err(Error::new(format!("{symbol} is not a valid element type!")));
        }
        Ok((symbol, aromatic))
    }
    /// The count after an `H`; `None` for `H?`.
    fn hydrogen_count(
        &mut self,
        atom: AtomId,
        symbol: &str,
        aromatic: bool,
    ) -> Result<Option<i32>, Error> {
        if self.peek(1) == b'?' {
            self.at += 1;
            return Ok(None);
        }
        let count = self.number()?.unwrap_or(1);
        let carbon_like = matches!(symbol, "C" | "Si");
        if aromatic && (!carbon_like || count >= 2) {
            self.molecule
                .frag_mut(self.frag)
                .indicated_hydrogen
                .push(atom);
        }
        Ok(Some(count))
    }
    fn formal_charge(&mut self, sign: u8, end: usize) -> Result<i32, Error> {
        let unit = if sign == b'+' { 1 } else { -1 };
        let magnitude = match self.number()? {
            Some(n) => n,
            None => {
                let mut n = 1;
                while self.at + 1 < end && matches!(self.peek(1), b'+' | b'-') {
                    if self.peek(1) != sign {
                        return Err(error("Both positive and negative charges"));
                    }
                    n += 1;
                    self.at += 1;
                }
                n
            }
        };
        Ok(unit * magnitude)
    }

    fn parity(&mut self, atom: AtomId, previous: Option<AtomId>) {
        let mut parity = -1;
        if self.peek(1) == b'@' {
            parity = 1;
            self.at += 1;
        }
        let mut refs = [None; 4];
        let mut index = 0;
        if previous.is_some() {
            refs[0] = previous;
            index = 1;
        } else if self.molecule.frag(self.frag).atoms.len() == 1 && self.first_out_valency == 1 {
            refs[0] = Some(AtomId::DEOXY_HYDROGEN);
            index = 1;
        }
        if self.peek(1) == b'H' {
            refs[index] = Some(AtomId::HYDROGEN);
        }
        self.molecule.atom_mut(atom).parity = Some(AtomParity {
            refs,
            parity,
            group: StereoGroup::default(),
        });
    }

    fn ring(&mut self, c: u8) -> Result<(), Error> {
        let smiles = self.smiles;
        let label = if c == b'%' {
            if self.at + 2 < smiles.len()
                && self.peek(1).is_ascii_digit()
                && self.peek(2).is_ascii_digit()
            {
                self.at += 2;
                &smiles[self.at - 1..self.at + 1]
            } else {
                return Err(error("A ring opening after % must be two digits long"));
            }
        } else {
            &smiles[self.at..self.at + 1]
        };
        match self.rings.remove(label) {
            Some(opening) => self.close_ring(opening),
            None => self.open_ring(label),
        }
    }

    fn open_ring(&mut self, label: &'a [u8]) -> Result<(), Error> {
        let current = self.frame()?;
        let atom = current
            .atom
            .ok_or_else(|| error("A ring opening has appeared before any atom!"))?;
        let mut saved = current.clone();
        current.slash = None;
        current.order = 1;
        if self.molecule.atom(atom).parity.is_some() {
            saved.dummy = Some(self.add_to_parity(atom, RING_OPENING)?);
        }
        self.rings.insert(label, saved);
        Ok(())
    }

    fn close_ring(&mut self, opening: Frame) -> Result<(), Error> {
        let current = self.frame()?.clone();
        let (Some(here), Some(there)) = (current.atom, opening.atom) else {
            return Err(error("Ring closure without an atom"));
        };
        let mut order = 1;
        if opening.order > 1 {
            if current.order > 1 && opening.order != current.order {
                return Err(error("Ring closure has two different bond orders"));
            }
            order = opening.order;
        } else if current.order > 1 {
            order = current.order;
        }
        if let Some(slash) = current.slash {
            let bond = self.molecule.create_local_bond(here, there, order)?;
            self.molecule.bond_mut(bond).slash = Some(slash);
            if opening.slash == Some(slash) {
                return Err(error("Contradictory double bond stereoconfiguration"));
            }
            self.frame()?.slash = None;
        } else {
            let bond = self.molecule.create_local_bond(there, here, order)?;
            self.molecule.bond_mut(bond).slash = opening.slash;
        }
        if self.molecule.atom(here).parity.is_some() {
            self.add_to_parity(here, there)?;
        }
        if let Some(parity) = self.molecule.atom_mut(there).parity.as_mut() {
            let dummy = opening
                .dummy
                .ok_or_else(|| error("OPSIN bug: ring closure atom index not set"))?;
            parity.refs[dummy] = Some(here);
        }
        self.frame()?.order = 1;
        Ok(())
    }

    fn run(&mut self) -> Result<(), Error> {
        self.stack.push(Frame {
            atom: None,
            order: 1,
            slash: None,
            dummy: None,
        });
        while self.at < self.smiles.len() {
            let c = self.smiles[self.at];
            match c {
                b'(' => {
                    let mut copy = self.frame()?.clone();
                    copy.slash = None;
                    copy.dummy = None;
                    self.stack.push(copy);
                }
                b')' => {
                    self.stack.pop();
                }
                b'-' => self.frame()?.order = 1,
                b'=' | b'#' => {
                    let frame = self.frame()?;
                    if frame.order != 1 {
                        return Err(error("Bond order already defined"));
                    }
                    frame.order = if c == b'=' { 2 } else { 3 };
                }
                b'/' | b'\\' => {
                    let frame = self.frame()?;
                    if frame.slash.is_some() {
                        return Err(error("Bond configuration already defined"));
                    }
                    frame.slash = Some(if c == b'/' {
                        Slash::Forward
                    } else {
                        Slash::Back
                    });
                }
                b'.' => self.frame()?.atom = None,
                b'*' => self.organic_atom(c)?,
                b'[' => self.bracket_atom()?,
                b'0'..=b'9' | b'%' => self.ring(c)?,
                _ if c.is_ascii_alphabetic() => self.organic_atom(c)?,
                _ => return Err(error("Unexpected character in SMILES")),
            }
            self.at += 1;
        }
        if !self.rings.is_empty() {
            return Err(error("Unmatched ring opening"));
        }
        Ok(())
    }
}

/// The valency of an OPSIN SMILES's leading or trailing `-`, `=` or `#`.
fn out_valency(c: u8) -> i32 {
    match c {
        b'-' => 1,
        b'=' => 2,
        b'#' => 3,
        _ => 0,
    }
}

impl Molecule {
    /// `FragmentManager.buildSMILES`: build a managed fragment for `token`.
    pub(crate) fn build_smiles(
        &mut self,
        smiles: &str,
        token: NodeId,
        labels: &str,
    ) -> Result<FragId, Error> {
        let frag = self.build_unmanaged(smiles, token, labels)?;
        self.manage(frag);
        Ok(frag)
    }

    /// `SMILESFragmentBuilder.build`.
    pub(crate) fn build_unmanaged(
        &mut self,
        smiles: &str,
        token: NodeId,
        labels: &str,
    ) -> Result<FragId, Error> {
        let frag = self.new_fragment(token);
        if smiles.is_empty() {
            return Ok(frag);
        }
        let mut text = smiles.as_bytes();
        let first_out_valency = out_valency(text[0]);
        if first_out_valency > 0 {
            text = &text[1..];
        }
        let last_out_valency = text.last().map_or(0, |&c| out_valency(c));
        if last_out_valency > 0 {
            text = &text[..text.len() - 1];
        }
        let mut builder = Builder {
            molecule: self,
            frag,
            smiles: text,
            at: 0,
            stack: Vec::new(),
            rings: HashMap::new(),
            first_out_valency,
        };
        builder.run()?;
        let current = builder.stack.last().and_then(|f| f.atom);
        if first_out_valency > 0 {
            let atom = self.first_atom(frag)?;
            self.add_out_atom(frag, atom, first_out_valency, true);
        }
        if last_out_valency > 0 {
            let atom = current.ok_or_else(|| error("Valency without an atom"))?;
            self.add_out_atom(frag, atom, last_out_valency, true);
        }
        self.label(frag, labels)?;
        self.place_lone_pairs(frag)?;
        self.add_bond_stereo(frag)?;
        for atom in self.frag(frag).atoms.clone() {
            if self.atom(atom).smiles_hydrogen_count.is_some() && self.atom(atom).lambda.is_none() {
                self.set_up_valency(atom)?;
            }
        }
        self.assign_cycles(frag)?;
        Ok(frag)
    }

    fn label(&mut self, frag: FragId, labels: &str) -> Result<(), Error> {
        let atoms = self.frag(frag).atoms.clone();
        match labels {
            "none" | "" => {}
            "numeric" => {
                for (i, atom) in atoms.into_iter().enumerate() {
                    self.add_locant(atom, (i + 1).to_string());
                }
            }
            "fusedRing" => self.label_as_fused_ring(&atoms),
            _ => {
                let parts: Vec<&str> = labels.split('/').collect();
                if parts.len() != atoms.len() {
                    return Err(Error::new(format!(
                        "Group numbering has been invalidly defined: labels: {}, atoms: {}",
                        parts.len(),
                        atoms.len()
                    )));
                }
                for (atom, part) in atoms.into_iter().zip(parts) {
                    for locant in part.split(',').filter(|l| !l.is_empty()) {
                        self.add_locant(atom, locant);
                    }
                }
            }
        }
        Ok(())
    }

    /// Locants `1, 2, 3, 3a, 4 ...` for atoms in fused ring order.
    pub(crate) fn label_as_fused_ring(&mut self, atoms: &[AtomId]) {
        for &atom in atoms {
            self.clear_locants(atom);
        }
        let mut number = 0;
        let mut letter = b'a';
        for &atom in atoms {
            if self.atom(atom).element != 6 || self.atom(atom).bonds.len() < 3 {
                number += 1;
                letter = b'a';
                self.add_locant(atom, number.to_string());
            } else {
                self.add_locant(atom, format!("{number}{}", char::from(letter)));
                letter = letter.saturating_add(1);
            }
        }
    }

    /// Give a lone pair its place in the parity of N, S and Se.
    fn place_lone_pairs(&mut self, frag: FragId) -> Result<(), Error> {
        let atoms = self.frag(frag).atoms.clone();
        for (position, &atom) in atoms.iter().enumerate() {
            let Some(mut parity) = self.atom(atom).parity else {
                continue;
            };
            let unknown = parity.refs.iter().filter(|r| r.is_none()).count();
            if unknown == 0 {
                continue;
            }
            let hydrogen = parity.refs.contains(&Some(AtomId::HYDROGEN));
            if unknown != 1 || hydrogen || !matches!(self.atom(atom).element, 7 | 16 | 34) {
                return Err(error(
                    "Tetrahedral stereochemistry on a non tetrahedral centre",
                ));
            }
            let refs = parity.refs;
            let before = atoms.iter().position(|&a| Some(a) == refs[0]);
            parity.refs = if before.is_none_or(|i| i < position) {
                [refs[0], Some(atom), refs[1], refs[2]]
            } else {
                [Some(atom), refs[0], refs[1], refs[2]]
            };
            self.atom_mut(atom).parity = Some(parity);
        }
        Ok(())
    }

    /// Turn the slashes around double bonds into cis or trans.
    fn add_bond_stereo(&mut self, frag: FragId) -> Result<(), Error> {
        let bonds = self.frag(frag).bonds.clone();
        for &central in &bonds {
            if self.bond(central).order != 2 {
                continue;
            }
            let (atom2, atom3) = (self.bond(central).from, self.bond(central).to);
            for before in self.atom(atom2).bonds.clone() {
                let Some(first) = self.bond(before).slash else {
                    continue;
                };
                for after in self.atom(atom3).bonds.clone() {
                    let Some(second) = self.bond(after).slash else {
                        continue;
                    };
                    let atom1 = self.bond(before).other(atom2);
                    let atom4 = self.bond(after).other(atom3);
                    let up_first = (self.bond(before).to == atom2) == (first == Slash::Back);
                    let up_second = (self.bond(after).from == atom3) != (second == Slash::Back);
                    let value = if up_first == up_second {
                        BondStereoValue::Cis
                    } else {
                        BondStereoValue::Trans
                    };
                    match self.bond(central).stereo {
                        Some(stereo) if self.bond(central).has_cis_trans() => {
                            let shared = stereo.refs[0] == atom1 || stereo.refs[3] == atom4;
                            if shared == (stereo.value == value) {
                                return Err(error("Contradictory double bond stereoconfiguration"));
                            }
                        }
                        _ => {
                            self.bond_mut(central).stereo = Some(BondStereo {
                                refs: [atom1, atom2, atom3, atom4],
                                value,
                            });
                        }
                    }
                }
            }
        }
        for bond in bonds {
            self.bond_mut(bond).slash = None;
        }
        Ok(())
    }

    /// Read the charge and protons from a bracketed hydrogen count.
    fn set_up_valency(&mut self, atom: AtomId) -> Result<(), Error> {
        let hydrogens = self.atom(atom).smiles_hydrogen_count.unwrap_or(0);
        let mut used = self.incoming_valency(atom) + hydrogens + self.atom(atom).out_valency;
        let (element, charge) = (self.atom(atom).element, self.atom(atom).charge);
        let absolute = charge.abs();
        let symbol = self.symbol(atom);
        if self.atom(atom).spare_valency {
            let hw = valency::hw_valency(element).filter(|_| absolute <= 1);
            let mut hw =
                hw.ok_or_else(|| Error::new(format!("{symbol} is not expected to be aromatic!")))?;
            if absolute != 0 {
                hw = *valency::possible_valencies(element, charge)
                    .and_then(|v| v.first())
                    .ok_or_else(|| {
                        Error::new(format!(
                            "{symbol} with charge {charge} is not expected to be aromatic!"
                        ))
                    })?;
            }
            if used < hw {
                used += 1;
            }
        }
        let Some(default) = valency::default_valency(element) else {
            // Elements outside the s and p blocks get explicit hydrogens.
            let frag = self.atom(atom).frag;
            for _ in 0..hydrogens {
                let hydrogen = self.create_atom(1, frag)?;
                self.create_local_bond(atom, hydrogen, 1)?;
            }
            return Ok(());
        };
        if default == used && charge == 0 {
            return Ok(());
        }
        if (used - default).abs() == absolute {
            self.atom_mut(atom).protons = used - default;
            return Ok(());
        }
        let stable = valency::possible_valencies(element, 0).unwrap_or(&[]);
        match stable.iter().find(|&&v| (used - v).abs() == absolute) {
            Some(&v) => {
                self.atom_mut(atom).protons = used - v;
                if charge != 0 {
                    self.atom_mut(atom).lambda = Some(v);
                } else {
                    self.atom_mut(atom).minimum_valency = Some(used);
                }
            }
            // For example `[Sn]`, which expects to be bonded later.
            None => self.atom_mut(atom).minimum_valency = Some(used),
        }
        Ok(())
    }
}
