//! Inspect and rewrite bounded, format-specific records without graph projection.
use clap::ValueEnum;

#[derive(Debug, Clone, Copy, ValueEnum)]
pub(super) enum RecordFormat {
    Qcin,
    Adf,
    Jin,
    Pqs,
    Dalmol,
    Crk2d,
    Crk3d,
    Bs,
    Caccrt,
    Mmd,
    Mmod,
    Pcm,
    Feat,
    Mdff,
    MdffLabeled,
    Pc,
    Cmlr,
    Fps,
    Pos,
}

/// Newline-terminated output of `serde_json::to_string_pretty`.
pub(super) fn pretty_line(json: serde_json::Result<String>) -> Result<String, String> {
    let json = json.map_err(|e| e.to_string())?;
    Ok(format!("{json}\n"))
}

/// Print a parsed record as JSON when `inspect`, else rewrite it with `write`.
pub(super) fn emit<R, E: std::fmt::Display>(
    record: Result<R, E>,
    inspect: bool,
    to_json: impl FnOnce(&R) -> serde_json::Result<String>,
    write: impl FnOnce(&R) -> Result<String, E>,
) -> Result<String, String> {
    let record = record.map_err(|e| e.to_string())?;
    if inspect {
        pretty_line(to_json(&record))
    } else {
        write(&record).map_err(|e| e.to_string())
    }
}

/// Reject JSON fields that the selected record type cannot represent.
fn reject_unrepresented(
    input: &serde_json::Value,
    normalized: &serde_json::Value,
) -> Result<(), String> {
    match (input, normalized) {
        (serde_json::Value::Object(original), serde_json::Value::Object(represented)) => {
            for (key, value) in original {
                let target = represented
                    .get(key)
                    .ok_or_else(|| format!("record JSON field {key:?} is not represented"))?;
                reject_unrepresented(value, target)?;
            }
        }
        (serde_json::Value::Array(original), serde_json::Value::Array(represented)) => {
            if original.len() != represented.len() {
                return Err("record JSON array length is not represented".into());
            }
            for (a, b) in original.iter().zip(represented) {
                reject_unrepresented(a, b)?;
            }
        }
        _ => {}
    }
    Ok(())
}
macro_rules! decode_record {
    ($text:expr, $ty:ty) => {{
        let raw: serde_json::Value =
            serde_json::from_str($text).map_err(|e| format!("invalid record JSON: {e}"))?;
        let value: $ty =
            serde_json::from_value(raw.clone()).map_err(|e| format!("invalid record JSON: {e}"))?;
        let normalized =
            serde_json::to_value(&value).map_err(|e| format!("invalid record JSON: {e}"))?;
        reject_unrepresented(&raw, &normalized)?;
        value
    }};
}

macro_rules! record {
    ($text:expr, $inspect:expr, $from_json:expr, $ty:ty, $parse:path, $write:path) => {{
        let value: $ty = if $from_json {
            decode_record!($text, $ty)
        } else {
            $parse($text)?
        };
        if $inspect {
            let json = serde_json::to_string_pretty(&value).map_err(|e| e.to_string())?;
            Ok(format!("{json}\n"))
        } else {
            $write(&value)
        }
    }};
}

pub(super) fn convert(
    text: &str,
    format: RecordFormat,
    inspect: bool,
    from_json: bool,
) -> Result<String, String> {
    use chematic_mol as mol;
    match format {
        RecordFormat::Fps => record!(
            text,
            inspect,
            from_json,
            chematic_fp::FpsDocument,
            chematic_fp::parse_fps_document,
            chematic_fp::write_fps_document
        ),
        RecordFormat::Pos => {
            if !inspect || from_json {
                return Err(
                    "POS supports --inspect only; source rewriting is not implemented".into(),
                );
            }
            let value = mol::parse_pos(text)?;
            Ok(format!(
                "{}\n",
                serde_json::to_string_pretty(&value).map_err(|e| e.to_string())?
            ))
        }
        RecordFormat::Qcin => record!(
            text,
            inspect,
            from_json,
            mol::QchemInput,
            mol::parse_qchem_input,
            mol::write_qchem_input
        ),
        RecordFormat::Adf => record!(
            text,
            inspect,
            from_json,
            mol::AdfInput,
            mol::parse_adf_input,
            mol::write_adf_input
        ),
        RecordFormat::Jin => record!(
            text,
            inspect,
            from_json,
            mol::JaguarInput,
            mol::parse_jaguar_input,
            mol::write_jaguar_input
        ),
        RecordFormat::Pqs => record!(
            text,
            inspect,
            from_json,
            mol::PqsInput,
            mol::parse_pqs,
            mol::write_pqs
        ),
        RecordFormat::Dalmol => record!(
            text,
            inspect,
            from_json,
            mol::DaltonInput,
            mol::parse_dalton_input,
            mol::write_dalton_input
        ),
        RecordFormat::Bs => record!(
            text,
            inspect,
            from_json,
            mol::BallStickRecord,
            mol::parse_ball_stick,
            mol::write_ball_stick
        ),
        RecordFormat::Caccrt => record!(
            text,
            inspect,
            from_json,
            mol::CacaoRecord,
            mol::parse_cacao,
            mol::write_cacao
        ),
        RecordFormat::Mmd | RecordFormat::Mmod => record!(
            text,
            inspect,
            from_json,
            mol::MacroModelRecord,
            mol::parse_macromodel,
            mol::write_macromodel
        ),
        RecordFormat::Pcm
        | RecordFormat::Feat
        | RecordFormat::Mdff
        | RecordFormat::MdffLabeled
        | RecordFormat::Pc
        | RecordFormat::Cmlr
        | RecordFormat::Crk2d
        | RecordFormat::Crk3d => convert_additional(text, format, inspect, from_json),
    }
}

fn convert_additional(
    text: &str,
    format: RecordFormat,
    inspect: bool,
    from_json: bool,
) -> Result<String, String> {
    use chematic_mol as mol;
    match format {
        RecordFormat::Pcm => record!(
            text,
            inspect,
            from_json,
            mol::PcmodelRecord,
            mol::parse_pcmodel,
            mol::write_pcmodel
        ),
        RecordFormat::Feat => record!(
            text,
            inspect,
            from_json,
            mol::FeatRecord,
            mol::parse_feat,
            mol::write_feat
        ),
        RecordFormat::Mdff => record!(
            text,
            inspect,
            from_json,
            mol::MdffRecord,
            mol::parse_mdff,
            mol::write_mdff
        ),
        RecordFormat::MdffLabeled => record!(
            text,
            inspect,
            from_json,
            mol::MdffLabeledRecord,
            mol::parse_mdff_labeled,
            mol::write_mdff_labeled
        ),
        RecordFormat::Pc => record!(
            text,
            inspect,
            from_json,
            mol::PubchemXmlDocument,
            mol::parse_pubchem_xml,
            mol::write_pubchem_xml
        ),
        RecordFormat::Cmlr => record!(
            text,
            inspect,
            from_json,
            mol::CmlReactionDocument,
            mol::parse_cml_reaction_geometry,
            mol::write_cml_reaction_geometry
        ),
        RecordFormat::Crk2d | RecordFormat::Crk3d => {
            let value: mol::CrkRecord = if from_json {
                decode_record!(text, mol::CrkRecord)
            } else {
                mol::parse_crk(text)?
            };
            if value.is_3d != matches!(format, RecordFormat::Crk3d) {
                return Err("CRK dimension does not match --format".into());
            }
            if inspect {
                Ok(format!(
                    "{}\n",
                    serde_json::to_string_pretty(&value).map_err(|e| e.to_string())?
                ))
            } else {
                mol::write_crk(&value)
            }
        }
        _ => unreachable!("only additional formats are dispatched here"),
    }
}
