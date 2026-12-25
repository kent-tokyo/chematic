//! The state shared by the stages that turn a parse tree into a molecule.

use super::chem::Molecule;
use super::tree::Tree;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum WarningKind {
    AppearsAmbiguous,
    StereochemistryIgnored,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Warning {
    pub kind: WarningKind,
    pub message: String,
}

#[derive(Debug)]
pub(crate) struct BuildState {
    pub mol: Molecule,
    pub warnings: Vec<Warning>,
    /// The next number for a racemic or relative stereo group.
    pub racemic_groups: u32,
    /// Warn about a stereodescriptor that fits nothing instead of refusing
    /// the name (`warnRatherThanFailOnUninterpretableStereochemistry`).
    pub lenient_stereo: bool,
    /// The word rule of the word being processed.
    pub word_rule: String,
}

impl BuildState {
    pub(crate) fn new(tree: Tree) -> Self {
        BuildState {
            mol: Molecule::new(tree),
            warnings: Vec::new(),
            racemic_groups: 1,
            lenient_stereo: false,
            word_rule: String::new(),
        }
    }

    pub(crate) fn warn(&mut self, kind: WarningKind, message: impl Into<String>) {
        self.warnings.push(Warning {
            kind,
            message: message.into(),
        });
    }

    pub(crate) fn ambiguous(&mut self, message: impl Into<String>) {
        self.warn(WarningKind::AppearsAmbiguous, message);
    }
}
