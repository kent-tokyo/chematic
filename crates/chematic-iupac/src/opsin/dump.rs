//! Canonical text of a fragment, for comparison with OPSIN.

use std::fmt::Write;

use super::chem::{AtomId, BondStereoValue, FragId, Molecule};
use super::tree::Tree;

impl Molecule {
    pub(crate) fn dump_fragment(&self, frag: FragId, out: &mut String) {
        let atoms = &self.frag(frag).atoms;
        let index = |id: AtomId| match id {
            AtomId::HYDROGEN => "H".to_string(),
            AtomId::DEOXY_HYDROGEN => "D".to_string(),
            _ => atoms
                .iter()
                .position(|&a| a == id)
                .map_or("?".to_string(), |i| i.to_string()),
        };
        let number = |n: Option<i32>| n.map_or("-".to_string(), |n| n.to_string());
        for &id in atoms {
            let a = self.atom(id);
            let _ = write!(
                out,
                "{}({},{},{},{},{},{},{},{},{}",
                self.symbol(id),
                a.charge,
                a.isotope.map_or("-".to_string(), |i| i.to_string()),
                u8::from(a.spare_valency),
                a.out_valency,
                number(a.minimum_valency),
                number(a.lambda),
                a.protons,
                u8::from(a.in_cycle),
                a.locants().join("|"),
            );
            if let Some(parity) = a.parity {
                let refs: Vec<String> = parity
                    .refs
                    .iter()
                    .map(|r| r.map_or("_".to_string(), index))
                    .collect();
                let _ = write!(out, ",@{}:{}", parity.parity, refs.join("."));
            }
            out.push(')');
            for &b in &a.bonds {
                let bond = self.bond(b);
                let _ = write!(out, " {}:{}", index(bond.other(id)), bond.order);
                if bond.from == id
                    && let Some(stereo) = bond.stereo
                {
                    let value = match stereo.value {
                        BondStereoValue::Cis => "C",
                        BondStereoValue::Trans => "T",
                        BondStereoValue::Right => "M",
                        BondStereoValue::Left => "P",
                    };
                    let refs: Vec<String> = stereo.refs.iter().map(|&r| index(r)).collect();
                    let _ = write!(out, "{value}{}", refs.join("."));
                }
            }
            out.push(';');
        }
        for o in &self.frag(frag).out_atoms {
            let _ = write!(out, "out {} {};", index(o.atom), o.valency);
        }
        for &h in &self.frag(frag).indicated_hydrogen {
            let _ = write!(out, "ih {};", index(h));
        }
    }
}

/// Build `smiles` as OPSIN would and describe the fragment.
pub fn dump_smiles(smiles: &str, labels: &str) -> String {
    let mut molecule = Molecule::new(Tree::new("molecule"));
    let token = molecule.detached_token("", "");
    match molecule.build_unmanaged(smiles, token, labels) {
        Ok(frag) => {
            let mut out = String::new();
            molecule.dump_fragment(frag, &mut out);
            out
        }
        Err(_) => "ERR".to_string(),
    }
}
