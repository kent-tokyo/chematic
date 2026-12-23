//! Bounds on nesting and expression size: the parser, matchers and writers
//! recurse over branches and expression trees.

use std::collections::HashMap;

use super::{Parser, SmartsError};
use crate::query::{BondQuery, QueryMolecule};

/// Maximum nesting depth of branches `(…)`, counted across recursive SMARTS.
pub(super) const MAX_BRANCH_DEPTH: usize = 500;
/// Maximum number of logical operators in one atom or bond expression. The
/// parser, matchers and writers recurse over the expression tree.
const MAX_EXPR_OPERATORS: usize = 1000;

impl Parser<'_> {
    /// Count one logical operator of the current expression.
    pub(super) fn count_operator(&mut self) -> bool {
        self.expr_operators += 1;
        self.too_deep |= self.expr_operators > MAX_EXPR_OPERATORS;
        !self.too_deep
    }

    pub(super) fn operator(&mut self) -> Result<(), SmartsError> {
        if self.count_operator() {
            Ok(())
        } else {
            Err(SmartsError::RecursionDepthExceeded)
        }
    }

    /// Parse the chain inside a branch `(…)`, bounding the nesting depth.
    pub(super) fn parse_branch(
        &mut self,
        mol: &mut QueryMolecule,
        from: usize,
        bond: Option<BondQuery>,
        open_rings: &mut HashMap<u8, (usize, Option<BondQuery>, usize)>,
    ) -> Result<(), SmartsError> {
        if self.branch_depth >= MAX_BRANCH_DEPTH {
            return Err(SmartsError::RecursionDepthExceeded);
        }
        self.branch_depth += 1;
        self.parse_chain(mol, Some(from), bond, open_rings)?;
        self.branch_depth -= 1;
        Ok(())
    }
}
