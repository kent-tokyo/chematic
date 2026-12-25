//! Functional replacement nomenclature (`FunctionalReplacement`).

use super::super::Error;
use super::super::build_state::BuildState;
use super::super::chem::FragId;
use super::super::tree::NodeId;

impl BuildState {
    pub(crate) fn replace_by_infixes(
        &mut self,
        suffixes: &[NodeId],
        _suffix_frags: &[FragId],
    ) -> Result<(), Error> {
        if suffixes
            .iter()
            .any(|&s| self.mol.tree.attr(s, "infix").is_some())
        {
            return Err(Error::new("Infix replacement is not yet ported"));
        }
        Ok(())
    }
}
