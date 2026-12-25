//! Stereochemistry: which atoms and bonds can carry it (`StereoAnalyser`),
//! the order of their neighbours (`CipSequenceRules`) and the application of
//! the descriptors in the name (`StereochemistryHandler`).

mod analyser;
mod cip;
mod handler;
mod hydrogens;

pub(super) use analyser::{Analyser, is_possibly_stereogenic};
pub(super) use cip::cip_neighbours;

const HYDROGEN: u8 = 1;
const CARBON: u8 = 6;
const NITROGEN: u8 = 7;
const OXYGEN: u8 = 8;
