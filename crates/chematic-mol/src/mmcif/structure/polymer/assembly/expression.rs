use std::collections::HashMap;

use super::{MmcifStructureError, Transform, tables};

fn invalid() -> MmcifStructureError {
    tables::invalid("pdbx_struct_assembly_gen", "oper_expression")
}

fn groups(expression: &str) -> Result<Vec<&str>, MmcifStructureError> {
    if !expression.starts_with('(') {
        return if expression.contains(['(', ')']) || expression.is_empty() {
            Err(invalid())
        } else {
            Ok(vec![expression])
        };
    }
    let mut groups = Vec::new();
    let mut rest = expression;
    while !rest.is_empty() {
        let (group, tail) = rest
            .strip_prefix('(')
            .and_then(|input| input.split_once(')'))
            .ok_or_else(invalid)?;
        if group.contains('(') || group.is_empty() {
            return Err(invalid());
        }
        groups.push(group);
        rest = tail;
    }
    Ok(groups)
}

fn choices<'a>(
    group: &str,
    operations: &'a HashMap<String, Transform>,
) -> Result<Vec<&'a str>, MmcifStructureError> {
    let mut ids = Vec::new();
    for word in group.split(',') {
        if let Some((key, _)) = operations.get_key_value(word) {
            ids.push(key.as_str());
        } else {
            let (start, end) = word
                .split_once('-')
                .and_then(|(start, end)| {
                    Some((start.parse::<u64>().ok()?, end.parse::<u64>().ok()?))
                })
                .ok_or_else(invalid)?;
            if start > end || end - start >= operations.len() as u64 {
                return Err(invalid());
            }
            for number in start..=end {
                let (key, _) = operations
                    .get_key_value(&number.to_string())
                    .ok_or_else(invalid)?;
                ids.push(key.as_str());
            }
        }
    }
    Ok(ids)
}

pub(super) struct OperationPaths<'a> {
    choices: Vec<Vec<&'a str>>,
    count: usize,
}

impl<'a> OperationPaths<'a> {
    pub(super) fn iter(&self) -> impl Iterator<Item = Vec<&'a str>> + '_ {
        (0..self.count).map(|mut index| {
            let mut path: Vec<_> = self
                .choices
                .iter()
                .rev()
                .map(|group| {
                    let choice = group[index % group.len()];
                    index /= group.len();
                    choice
                })
                .collect();
            path.reverse();
            path
        })
    }
}

pub(super) fn paths<'a>(
    expression: &str,
    operations: &'a HashMap<String, Transform>,
    atom_count: usize,
    max_atoms: usize,
) -> Result<OperationPaths<'a>, MmcifStructureError> {
    let compact: String = expression
        .chars()
        .filter(|c| !c.is_ascii_whitespace())
        .collect();
    let mut count = 1_usize;
    let mut choices_by_group = Vec::new();
    for group in groups(&compact)? {
        let mut choices = choices(group, operations)?;
        let mut seen = std::collections::HashSet::new();
        choices.retain(|choice| seen.insert(*choice));
        count = count
            .checked_mul(choices.len())
            .filter(|&n| n <= max_atoms / atom_count)
            .ok_or(MmcifStructureError::ExpandedAtomLimit(max_atoms))?;
        choices_by_group.push(choices);
    }
    Ok(OperationPaths {
        choices: choices_by_group,
        count,
    })
}
