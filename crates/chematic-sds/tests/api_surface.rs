//! Every item `chematic-sds` 1.3.16 exported is still importable from here.
//! cargo-semver-checks cannot see through the facade's re-export, so this
//! list stands in for it.
#![allow(unused_imports)]

use chematic_sds::Basis as _;
use chematic_sds::Component as _;
use chematic_sds::Composition as _;
use chematic_sds::Concentration as _;
use chematic_sds::Document as _;
use chematic_sds::HazardEvidence as _;
use chematic_sds::InformationState as _;
use chematic_sds::Issue as _;
use chematic_sds::Product as _;
use chematic_sds::Property as _;
use chematic_sds::Reference as _;
use chematic_sds::RegulatoryClaim as _;
use chematic_sds::Section as _;
use chematic_sds::Severity as _;
use chematic_sds::Subject as _;
use chematic_sds::Supplier as _;
use chematic_sds::ValidationReport as _;
use chematic_sds::ValueKind as _;
use chematic_sds::validate_json as _;

#[test]
fn the_1_3_16_names_resolve() {}
