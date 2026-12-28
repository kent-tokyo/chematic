//! Every item `chematic-ghs` 1.3.16 exported is still importable from here.
//! cargo-semver-checks cannot see through the facade's re-export, so this
//! list stands in for it.
#![allow(unused_imports)]

use chematic_ghs::Catalog as _;
use chematic_ghs::Classification as _;
use chematic_ghs::ClassificationState as _;
use chematic_ghs::Dataset as _;
use chematic_ghs::Evidence as _;
use chematic_ghs::LookupResult as _;
use chematic_ghs::LookupState as _;
use chematic_ghs::Record as _;
use chematic_ghs::Statement as _;
use chematic_ghs::normalize as _;
use chematic_ghs::validate_record as _;

#[test]
fn the_1_3_16_names_resolve() {}
