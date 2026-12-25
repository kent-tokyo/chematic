//! `FragmentManager.makeHydrogensExplicit`.

use super::HYDROGEN;
use super::{cip_neighbours, is_possibly_stereogenic};
use crate::opsin::Error;
use crate::opsin::chem::{AtomId, Molecule};

impl Molecule {
    pub(in crate::opsin) fn make_hydrogens_explicit(&mut self) -> Result<(), Error> {
        for frag in self.managed.clone() {
            for atom in self.frag(frag).atoms.clone() {
                let hydrogens = self.substitutable_hydrogens(atom);
                for _ in 0..hydrogens {
                    let hydrogen = self.create_atom(HYDROGEN, frag)?;
                    self.create_bond(atom, hydrogen, 1)?;
                }
                if self.atom(atom).parity.is_some() {
                    if hydrogens > 1 {
                        // Probably caused by deoxy.
                        self.atom_mut(atom).parity = None;
                    } else {
                        self.name_hydrogen_in_parity(atom)?;
                    }
                }
            }
        }
        Ok(())
    }

    /// Replace the placeholders for implicit and removed atoms in a parity.
    fn name_hydrogen_in_parity(&mut self, atom: AtomId) -> Result<(), Error> {
        let Some(mut parity) = self.atom(atom).parity else {
            return Ok(());
        };
        if !is_possibly_stereogenic(self, atom) {
            self.atom_mut(atom).parity = None;
            return Ok(());
        }
        let slot = |wanted: AtomId| parity.refs.iter().position(|&r| r == Some(wanted));
        let implicit = slot(AtomId::HYDROGEN);
        let deoxy = slot(AtomId::DEOXY_HYDROGEN);
        if implicit.is_none() && deoxy.is_none() {
            return Ok(());
        }
        let mut free = self.neighbours(atom);
        free.retain(|&n| !parity.refs.contains(&Some(n)));
        let unknown = || Error::new("Unable to determine which atom has substituted a hydrogen");
        match (free.as_slice(), implicit, deoxy) {
            (&[one], None, Some(d)) => parity.refs[d] = Some(one),
            (&[one], Some(i), None) => parity.refs[i] = Some(one),
            (&[one, two], Some(i), Some(d)) => {
                // The higher ranking atom is the one that replaced the oxygen.
                let (higher, lower) = match cip_neighbours(self, atom, None) {
                    Ok(order)
                        if order.iter().position(|&a| a == one)
                            <= order.iter().position(|&a| a == two) =>
                    {
                        (two, one)
                    }
                    _ => (one, two),
                };
                parity.refs[d] = Some(higher);
                parity.refs[i] = Some(lower);
            }
            _ => return Err(unknown()),
        }
        self.atom_mut(atom).parity = Some(parity);
        Ok(())
    }
}
