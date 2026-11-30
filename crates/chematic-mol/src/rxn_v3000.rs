//! MDL RXN V3000 reader and writer.
//!
//! ```text
//! $RXN V3000
//! <blank line>
//! <program/date line>
//! <comment line>
//! M  V30 COUNTS nreactants nproducts [nagents]
//! M  V30 BEGIN REACTANT
//! M  V30 BEGIN CTAB
//! …
//! M  V30 END CTAB
//! M  V30 END REACTANT
//! M  V30 BEGIN PRODUCT
//! …
//! M  V30 END PRODUCT
//! [M  V30 BEGIN AGENT … M  V30 END AGENT]
//! M  END
//! ```
//!
//! Each `CTAB` block is written with the MOL V3000 writer, so tetrahedral
//! centres are carried as wedge/hash `CFG` bonds on generated 2D coordinates,
//! double-bond geometry by those coordinates, and enhanced stereo groups by
//! `STEABS`/`STEREL`/`STERAC` collections. Reading wraps each `CTAB` block in
//! a MOL V3000 envelope and uses the MOL V3000 reader, so stereo is perceived
//! exactly as for a standalone V3000 molecule.

use chematic_core::Molecule;
use chematic_rxn::Reaction;

use crate::rxn::{RxnFileParseLimits, RxnParseError};

const V3000_PREFIX: &str = "M  V30 ";

#[derive(Clone, Copy, PartialEq, Eq)]
enum Section {
    Reactant = 0,
    Product = 1,
    Agent = 2,
}

impl Section {
    fn from_token(token: &str) -> Option<Self> {
        match token {
            "REACTANT" => Some(Self::Reactant),
            "PRODUCT" => Some(Self::Product),
            "AGENT" => Some(Self::Agent),
            _ => None,
        }
    }
}

/// Whether `text` starts with the `$RXN V3000` header line.
pub(crate) fn is_rxn_v3000(text: &str) -> bool {
    text.lines().next().is_some_and(|line| {
        let mut tokens = line.split_whitespace();
        tokens.next() == Some("$RXN") && tokens.next() == Some("V3000") && tokens.next().is_none()
    })
}

fn wrap_ctab(ctab: &str) -> String {
    let mut block = String::with_capacity(ctab.len() + 128);
    block.push_str("\n  chematic\n\n");
    block.push_str("  0  0  0     0  0            999 V3000\n");
    block.push_str(ctab);
    block.push_str("M  END\n");
    block
}

fn parse_count(token: Option<&str>) -> Result<usize, RxnParseError> {
    token
        .ok_or(RxnParseError::BadCountLine)?
        .parse::<usize>()
        .map_err(|_| RxnParseError::BadCountLine)
}

fn check_limit(resource: &'static str, actual: usize, limit: usize) -> Result<(), RxnParseError> {
    if actual > limit {
        return Err(RxnParseError::ResourceLimit {
            resource,
            actual,
            limit,
        });
    }
    Ok(())
}

/// Declared component counts from `M  V30 COUNTS nr np [na]`.
fn parse_counts(line: &str, limits: RxnFileParseLimits) -> Result<[usize; 3], RxnParseError> {
    let mut tokens = line
        .trim_end()
        .strip_prefix(V3000_PREFIX)
        .ok_or(RxnParseError::BadCountLine)?
        .split_whitespace();
    if tokens.next() != Some("COUNTS") {
        return Err(RxnParseError::BadCountLine);
    }
    let n_reactants = parse_count(tokens.next())?;
    let n_products = parse_count(tokens.next())?;
    let n_agents = tokens
        .next()
        .map_or(Ok(0), |token| parse_count(Some(token)))?;
    check_limit("reactants", n_reactants, limits.max_reactants)?;
    check_limit("products", n_products, limits.max_products)?;
    let declared = n_reactants
        .saturating_add(n_products)
        .saturating_add(n_agents);
    check_limit("molecules", declared, limits.max_molecules)?;
    Ok([n_reactants, n_products, n_agents])
}

/// Line-by-line state of the RXN V3000 body after the counts line.
struct BodyParser {
    limits: RxnFileParseLimits,
    /// Reactants, products and agents, indexed like [`Section`].
    sides: [Vec<Molecule>; 3],
    section: Option<Section>,
    ctab: Option<String>,
    actual: usize,
    ended: bool,
}

impl BodyParser {
    fn line(&mut self, raw: &str) -> Result<(), RxnParseError> {
        let line = raw.trim_end();
        if self.ctab.is_some() {
            return self.ctab_line(line);
        }
        if line.trim().is_empty() {
            return Ok(());
        }
        if self.ended {
            return Err(RxnParseError::BadCountLine);
        }
        if line == "M  END" {
            self.ended = true;
            return Ok(());
        }
        let body = line
            .strip_prefix(V3000_PREFIX)
            .ok_or(RxnParseError::BadCountLine)?;
        let mut words = body.split_whitespace();
        match (words.next(), words.next(), words.next(), self.section) {
            (Some("BEGIN"), Some("CTAB"), None, Some(_)) => {
                self.ctab = Some(format!("{line}\n"));
            }
            (Some("BEGIN"), Some(kind), None, None) => {
                self.section = Some(Section::from_token(kind).ok_or(RxnParseError::BadCountLine)?);
            }
            (Some("END"), Some(kind), None, Some(open))
                if Section::from_token(kind) == Some(open) =>
            {
                self.section = None;
            }
            _ => return Err(RxnParseError::BadCountLine),
        }
        Ok(())
    }

    fn ctab_line(&mut self, line: &str) -> Result<(), RxnParseError> {
        let Some(block) = self.ctab.as_mut() else {
            return Ok(());
        };
        block.push_str(line);
        block.push('\n');
        if line != "M  V30 END CTAB" {
            return Ok(());
        }
        let block = self.ctab.take().unwrap_or_default();
        self.actual = self.actual.saturating_add(1);
        check_limit("molecules", self.actual, self.limits.max_molecules)?;
        let (mol, _meta) = crate::mol3000::parse_mol_v3000(&wrap_ctab(&block))?;
        let side = self.section.ok_or(RxnParseError::BadCountLine)? as usize;
        self.sides[side].push(mol);
        Ok(())
    }
}

/// Parse an MDL RXN V3000 string with explicit resource limits.
///
/// Reactant, product and agent `CTAB` blocks are parsed with the MOL V3000
/// reader, preserving tetrahedral, double-bond and enhanced stereo.
pub fn parse_rxn_v3000_with_limits(
    text: &str,
    limits: RxnFileParseLimits,
) -> Result<Reaction, RxnParseError> {
    check_limit("input bytes", text.len(), limits.max_input_bytes)?;
    if !is_rxn_v3000(text) {
        return Err(RxnParseError::MissingHeader);
    }
    let mut lines = text.lines().skip(4);
    let counts = parse_counts(lines.next().ok_or(RxnParseError::BadCountLine)?, limits)?;
    let declared = counts.iter().fold(0usize, |sum, n| sum.saturating_add(*n));
    let mut parser = BodyParser {
        limits,
        sides: Default::default(),
        section: None,
        ctab: None,
        actual: 0,
        ended: false,
    };
    for line in lines {
        parser.line(line)?;
    }
    let complete = parser.ctab.is_none() && parser.section.is_none() && parser.ended;
    let lengths = parser.sides.each_ref().map(Vec::len);
    if !complete || lengths != counts {
        return Err(RxnParseError::BlockCountMismatch {
            declared,
            actual: parser.actual,
        });
    }
    let [reactants, products, agents] = parser.sides;
    Ok(Reaction {
        reactants,
        agents,
        products,
    })
}

/// Parse an MDL RXN V3000 string into a [`Reaction`].
pub fn parse_rxn_v3000(text: &str) -> Result<Reaction, RxnParseError> {
    parse_rxn_v3000_with_limits(text, RxnFileParseLimits::default())
}

fn append_ctab(out: &mut String, mol: &Molecule) {
    let block = crate::mol3000::write_mol_v3000(mol, &crate::mol2000::MolMetadata::default(), &[]);
    let mut inside = false;
    for line in block.lines() {
        if line == "M  V30 BEGIN CTAB" {
            inside = true;
        }
        if inside {
            out.push_str(line);
            out.push('\n');
        }
        if line == "M  V30 END CTAB" {
            break;
        }
    }
}

fn append_section(out: &mut String, name: &str, mols: &[Molecule]) {
    out.push_str(&format!("M  V30 BEGIN {name}\n"));
    for mol in mols {
        append_ctab(out, mol);
    }
    out.push_str(&format!("M  V30 END {name}\n"));
}

/// Write a [`Reaction`] as an MDL RXN V3000 string.
///
/// Unlike [`crate::write_rxn_file`] (V2000), agents are written to an
/// `AGENT` section, and every component keeps its stereo: tetrahedral
/// centres as wedge/hash bonds on generated 2D coordinates, double bonds by
/// geometry, and enhanced stereo groups as V3000 collections.
pub fn write_rxn_v3000(rxn: &Reaction) -> String {
    let mut out = String::new();
    out.push_str("$RXN V3000\n\n      chematic\n\n");
    if rxn.agents.is_empty() {
        out.push_str(&format!(
            "M  V30 COUNTS {} {}\n",
            rxn.reactants.len(),
            rxn.products.len()
        ));
    } else {
        out.push_str(&format!(
            "M  V30 COUNTS {} {} {}\n",
            rxn.reactants.len(),
            rxn.products.len(),
            rxn.agents.len()
        ));
    }
    append_section(&mut out, "REACTANT", &rxn.reactants);
    append_section(&mut out, "PRODUCT", &rxn.products);
    if !rxn.agents.is_empty() {
        append_section(&mut out, "AGENT", &rxn.agents);
    }
    out.push_str("M  END\n");
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Component-wise canonical SMILES (`reactants>agents>products`).
    fn key(rxn: &Reaction) -> String {
        let side = |mols: &[Molecule]| {
            mols.iter()
                .map(chematic_smiles::canonical_smiles)
                .collect::<Vec<_>>()
                .join(".")
        };
        format!(
            "{}>{}>{}",
            side(&rxn.reactants),
            side(&rxn.agents),
            side(&rxn.products)
        )
    }

    fn round_trip(smiles: &str) -> String {
        let rxn = chematic_rxn::parse_reaction(smiles).unwrap();
        let block = write_rxn_v3000(&rxn);
        key(&parse_rxn_v3000(&block).unwrap())
    }

    fn canonical(smiles: &str) -> String {
        key(&chematic_rxn::parse_reaction(smiles).unwrap())
    }

    #[test]
    fn tetrahedral_stereo_survives_round_trip() {
        for smiles in [
            "F[C@](Cl)(Br)I>>F[C@@](Cl)(Br)I",
            "[C@H:1](F)(Cl)Br.[OH-:2]>>[C@@H:1](F)(Cl)[OH:2]",
            "C[C@H](N)C(=O)O>>C[C@@H](N)C(=O)O",
        ] {
            assert_eq!(round_trip(smiles), canonical(smiles), "{smiles}");
        }
    }

    #[test]
    fn double_bond_stereo_survives_round_trip() {
        for smiles in ["C/C=C/C>>C/C=C\\C", "F/C=C/Cl.O>>F/C=C\\Cl"] {
            assert_eq!(round_trip(smiles), canonical(smiles), "{smiles}");
        }
    }

    #[test]
    fn enhanced_stereo_groups_survive_round_trip() {
        for cx in [
            "O.C[C@H](O)CC>>CCC(C)=O |&1:2|",
            "C[C@H](O)CC>>C[C@@H](O)CC |o1:1,&2:6|",
            "C[C@H](O)[C@@H](C)N>>C[C@H](O)[C@@H](C)N |a:1,&1:3,o2:7,&3:9|",
        ] {
            let rxn = chematic_rxn::parse_reaction_cxsmiles(cx).unwrap();
            let back = parse_rxn_v3000(&write_rxn_v3000(&rxn)).unwrap();
            assert_eq!(
                chematic_rxn::write_reaction_cxsmiles(&back, true).unwrap(),
                chematic_rxn::write_reaction_cxsmiles(&rxn, true).unwrap(),
                "{cx}"
            );
        }
    }

    #[test]
    fn agents_round_trip() {
        let smiles = "CC=O>[Na+].[BH4-]>CCO";
        let rxn = chematic_rxn::parse_reaction(smiles).unwrap();
        let block = write_rxn_v3000(&rxn);
        assert!(block.contains("M  V30 COUNTS 1 1 2\n"));
        assert!(block.contains("M  V30 BEGIN AGENT\n"));
        let back = parse_rxn_v3000(&block).unwrap();
        assert_eq!(back.agents.len(), 2);
        assert_eq!(key(&back), canonical(smiles));
    }

    #[test]
    fn dispatch_from_parse_rxn_file() {
        let rxn = chematic_rxn::parse_reaction("F[C@](Cl)(Br)I>>F[C@@](Cl)(Br)I").unwrap();
        let back = crate::parse_rxn_file(&write_rxn_v3000(&rxn)).unwrap();
        assert_eq!(key(&back), canonical("F[C@](Cl)(Br)I>>F[C@@](Cl)(Br)I"));
    }

    #[test]
    fn rejects_malformed_input() {
        assert!(matches!(
            parse_rxn_v3000("$RXN\n"),
            Err(RxnParseError::MissingHeader)
        ));
        let rxn = chematic_rxn::parse_reaction("CC>>CO").unwrap();
        let block = write_rxn_v3000(&rxn);
        let bad_count = block.replace("COUNTS 1 1", "COUNTS 2 1");
        assert!(matches!(
            parse_rxn_v3000(&bad_count),
            Err(RxnParseError::BlockCountMismatch { .. })
        ));
        let truncated = block.replace("M  END\n", "");
        assert!(parse_rxn_v3000(&truncated).is_err());
        let unknown = block.replace("BEGIN PRODUCT", "BEGIN FOO");
        assert!(matches!(
            parse_rxn_v3000(&unknown),
            Err(RxnParseError::BadCountLine)
        ));
        let limited = parse_rxn_v3000_with_limits(
            &block,
            RxnFileParseLimits {
                max_molecules: 1,
                ..Default::default()
            },
        );
        assert!(matches!(limited, Err(RxnParseError::ResourceLimit { .. })));
    }

    #[test]
    fn reads_rdkit_style_block_without_coordinates() {
        // RDKit-style output: zero coordinates and no CFG/wedge data, so the
        // reader keeps the atom maps and invents no stereo.
        let text = "$RXN V3000\n\n      RDKit\n\nM  V30 COUNTS 1 1\nM  V30 BEGIN REACTANT\nM  V30 BEGIN CTAB\nM  V30 COUNTS 2 1 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 1\nM  V30 2 O 0 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 1 1 2\nM  V30 END BOND\nM  V30 END CTAB\nM  V30 END REACTANT\nM  V30 BEGIN PRODUCT\nM  V30 BEGIN CTAB\nM  V30 COUNTS 2 1 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 1\nM  V30 2 N 0 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 1 1 2\nM  V30 END BOND\nM  V30 END CTAB\nM  V30 END PRODUCT\nM  END\n";
        let rxn = parse_rxn_v3000(text).unwrap();
        assert_eq!(key(&rxn), "O[CH3:1]>>[CH3:1]N");
    }
}
