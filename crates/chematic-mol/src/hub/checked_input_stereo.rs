//! Opt-in checked conversion that also reports unresolved source MOL/SDF stereo.

use super::{
    HubCheckPolicy, HubCheckSpec, HubCheckedConversion, HubError, HubOptions,
    hub_convert_checked_with_spec, hub_format,
};
use crate::chem_diff::{DiffAspect, DiffStatus};

/// Convert MOL/SDF with the usual round-trip checks, also checking whether the
/// input reader rejected 2D wedge/hash or double-bond stereo geometry. Strict
/// and allow-loss policies reject such records as unverified; report-only
/// keeps its existing acceptance semantics. This check cannot establish stereo
/// that the input never specified and rejects 3D and non-MOL/SDF formats.
///
/// The original checked-conversion API is unchanged. Non-MOL/SDF sources are
/// rejected here rather than silently claiming that their input stereo was
/// inspected. Each SDF record is parsed twice, so this entry point costs more
/// than ordinary checked conversion.
pub fn hub_convert_checked_with_input_stereo(
    input: &[u8],
    input_format: &str,
    output_format: &str,
    options: &HubOptions,
    checks: HubCheckSpec,
) -> Result<HubCheckedConversion, HubError> {
    let format =
        hub_format(input_format).ok_or_else(|| HubError::UnknownFormat(input_format.to_owned()))?;
    if format.id != "sdf" {
        return Err(HubError::Read {
            format: format.id.to_owned(),
            message: "input stereo diagnostics are supported only for MOL/SDF".into(),
        });
    }
    let mut conversion =
        hub_convert_checked_with_spec(input, input_format, output_format, options, checks)?;
    let text = std::str::from_utf8(input).map_err(|e| HubError::Read {
        format: "sdf".into(),
        message: format!("input is not UTF-8: {e}"),
    })?;
    let reports: Vec<_> = crate::SdfRecordReader::new(text)
        .collect::<Result<_, _>>()
        .map_err(|e| HubError::Read {
            format: "sdf".into(),
            message: e.to_string(),
        })?;
    if reports.len() != conversion.records.len() {
        return Err(HubError::Read {
            format: "sdf".into(),
            message: "input stereo diagnostics do not align with conversion records".into(),
        });
    }
    for (record, report) in conversion.records.iter_mut().zip(reports) {
        // A genuine 3D conformer uses a different perception path. Do not
        // return a successful check when its source stereo was not assessed.
        if report.coordinate_dimension == crate::CoordinateDimension::ThreeD
            || report.conformer.is_some()
        {
            return Err(HubError::Read {
                format: "sdf".into(),
                message: format!(
                    "record {} has 3D coordinates; input stereo verification currently supports 2D only",
                    record.index + 1
                ),
            });
        }
        for (aspect, atoms, detail) in [
            (
                "tetrahedral_stereo",
                report
                    .stereo_diagnostics
                    .iter()
                    .map(|d| d.atom.0 as usize)
                    .collect::<Vec<_>>(),
                format!(
                    "unresolved source wedge/hash stereo: {:?}",
                    report.stereo_diagnostics
                ),
            ),
            (
                "double_bond_stereo",
                Vec::new(),
                format!(
                    "unresolved source 2D double-bond stereo: {:?}",
                    report.ez_diagnostics
                ),
            ),
        ] {
            let has_diagnostics = if aspect == "tetrahedral_stereo" {
                !report.stereo_diagnostics.is_empty()
            } else {
                !report.ez_diagnostics.is_empty()
            };
            if !has_diagnostics {
                continue;
            }
            if let Some(diff) = &mut record.diff {
                diff.same = false;
                if let Some(existing) = diff.aspects.iter_mut().find(|a| a.aspect == aspect) {
                    existing.status = existing.status.max(DiffStatus::Unverified);
                    if !existing.detail.is_empty() {
                        existing.detail.push_str("; ");
                    }
                    existing.detail.push_str(&detail);
                    existing.source_atoms.extend(atoms);
                    existing.source_atoms.sort_unstable();
                    existing.source_atoms.dedup();
                } else {
                    diff.aspects.push(DiffAspect {
                        aspect,
                        status: DiffStatus::Unverified,
                        detail,
                        source_atoms: atoms,
                    });
                }
            } else {
                record.fields.push(super::HubFieldCheck {
                    field: "source_stereo",
                    status: "unverified",
                    detail,
                });
            }
            if checks.base.chemical != HubCheckPolicy::ReportOnly {
                record.accepted = false;
            }
        }
    }
    conversion.accepted = conversion
        .records
        .iter()
        .filter(|record| record.accepted)
        .count();
    conversion.rejected = conversion.records.len() - conversion.accepted;
    Ok(conversion)
}
