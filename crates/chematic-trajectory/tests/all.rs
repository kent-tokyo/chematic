//! All chematic-trajectory integration tests in one binary, so instrumented
//! coverage builds link chematic-mol once instead of once per file.

#[path = "analysis.rs"]
mod analysis;
#[path = "dcd.rs"]
mod dcd;
#[path = "dcd_index.rs"]
mod dcd_index;
#[path = "dcd_write.rs"]
mod dcd_write;
#[path = "distribution.rs"]
mod distribution;
#[path = "dlpoly.rs"]
mod dlpoly;
#[path = "dlpoly_stream.rs"]
mod dlpoly_stream;
#[path = "gro.rs"]
mod gro;
#[path = "periodic_contacts.rs"]
mod periodic_contacts;
#[path = "periodic_geometry.rs"]
mod periodic_geometry;
#[path = "rdf.rs"]
mod rdf;
#[path = "trr.rs"]
mod trr;
#[path = "trr_from_frame.rs"]
mod trr_from_frame;
#[path = "trr_index.rs"]
mod trr_index;
#[path = "trr_write.rs"]
mod trr_write;
#[path = "weighted_alignment.rs"]
mod weighted_alignment;
#[path = "xtc.rs"]
mod xtc;
#[path = "xtc_index.rs"]
mod xtc_index;
#[path = "xtc_write.rs"]
mod xtc_write;
