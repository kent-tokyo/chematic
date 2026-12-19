//! All chematic-trajectory integration tests in one binary, so instrumented
//! coverage builds link chematic-mol once instead of once per file.

#[path = "analysis.rs"]
mod analysis;
#[path = "analysis_errors.rs"]
mod analysis_errors;
#[path = "bytes_io.rs"]
mod bytes_io;
#[path = "chemfiles_fixture_regressions.rs"]
mod chemfiles_fixture_regressions;
#[path = "coverage_gaps.rs"]
mod coverage_gaps;
#[path = "dcd.rs"]
mod dcd;
#[path = "dcd_64bit.rs"]
mod dcd_64bit;
#[path = "dcd_errors.rs"]
mod dcd_errors;
#[path = "dcd_fixed.rs"]
mod dcd_fixed;
#[path = "dcd_four_dimensional.rs"]
mod dcd_four_dimensional;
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
#[path = "dlpoly_stream_errors.rs"]
mod dlpoly_stream_errors;
#[path = "gro.rs"]
mod gro;
#[path = "gro_write.rs"]
mod gro_write;
#[path = "periodic_contacts.rs"]
mod periodic_contacts;
#[path = "periodic_errors.rs"]
mod periodic_errors;
#[path = "periodic_geometry.rs"]
mod periodic_geometry;
#[path = "rdf.rs"]
mod rdf;
#[path = "stream.rs"]
mod stream;
#[path = "trr.rs"]
mod trr;
#[path = "trr_errors.rs"]
mod trr_errors;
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
#[path = "xtc_errors.rs"]
mod xtc_errors;
#[path = "xtc_index.rs"]
mod xtc_index;
#[path = "xtc_write.rs"]
mod xtc_write;

#[path = "selection.rs"]
mod selection;
#[path = "topology.rs"]
mod topology;
