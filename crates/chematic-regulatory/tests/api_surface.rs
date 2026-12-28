//! Every item `chematic-regulatory` 1.3.16 exported is still importable from here.
//! cargo-semver-checks cannot see through the facade's re-export, so this
//! list stands in for it.
#![allow(unused_imports)]

use chematic_regulatory::Catalog as _;
use chematic_regulatory::Category as _;
use chematic_regulatory::Date as _;
use chematic_regulatory::Designation as _;
use chematic_regulatory::Error as _;
use chematic_regulatory::Identifier as _;
use chematic_regulatory::LookupResult as _;
use chematic_regulatory::Reason as _;
use chematic_regulatory::Snapshot as _;
use chematic_regulatory::Source as _;
use chematic_regulatory::Status as _;
use chematic_regulatory::Substance as _;
use chematic_regulatory::mixture as _;
use chematic_regulatory::mixture::Assessment as _;
use chematic_regulatory::mixture::Basis as _;
use chematic_regulatory::mixture::Component as _;
use chematic_regulatory::mixture::Contribution as _;
use chematic_regulatory::mixture::Conversion as _;
use chematic_regulatory::mixture::Evidence as _;
use chematic_regulatory::mixture::Fact as _;
use chematic_regulatory::mixture::Form as _;
use chematic_regulatory::mixture::Interval as _;
use chematic_regulatory::mixture::Membership as _;
use chematic_regulatory::mixture::Mixture as _;
use chematic_regulatory::mixture::Percent as _;
use chematic_regulatory::mixture::Relationship as _;
use chematic_regulatory::mixture::Report as _;
use chematic_regulatory::mixture::Rule as _;
use chematic_regulatory::mixture::RuleSet as _;
use chematic_regulatory::mixture::Target as _;
use chematic_regulatory::mixture::Threshold as _;
use chematic_regulatory::mixture::Truth as _;
use chematic_regulatory::mixture::evaluate_json as _;
use chematic_regulatory::registry as _;
use chematic_regulatory::registry::CoverageBasis as _;
use chematic_regulatory::registry::Edition as _;
use chematic_regulatory::registry::Entry as _;
use chematic_regulatory::registry::Law as _;
use chematic_regulatory::registry::Match as _;
use chematic_regulatory::registry::Period as _;
use chematic_regulatory::registry::Reason as _;
use chematic_regulatory::registry::Registry as _;
use chematic_regulatory::registry::RegistrySnapshot as _;
use chematic_regulatory::registry::Scope as _;
use chematic_regulatory::registry::Screening as _;

#[test]
fn the_1_3_16_names_resolve() {}
