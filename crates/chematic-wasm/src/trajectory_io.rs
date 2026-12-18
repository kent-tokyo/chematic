//! Whole-file XTC / TRR / DCD reading and writing for JavaScript
//! (`chematic_trajectory::bytes_io`). Frames are JSON objects with
//! `positions` and `cell` (Å), `velocities` (Å/ps), `forces` (kJ/(mol Å)),
//! `time_ps` and `step`; absent data is null.
use chematic_trajectory::Frame;
use chematic_trajectory::bytes_io::{
    TrajectoryFormat, TrajectoryLimits, TrajectoryWriteSettings, TrrSourceField, read_frames,
    read_frames_with_source_losses, write_frames,
};
use chematic_trajectory::dcd::CellAngles;
use serde::{Deserialize, Serialize};
use wasm_bindgen::prelude::*;

#[derive(Serialize, Deserialize)]
struct JsonFrame {
    positions: Vec<[f64; 3]>,
    #[serde(default)]
    velocities: Option<Vec<[f64; 3]>>,
    #[serde(default)]
    forces: Option<Vec<[f64; 3]>>,
    #[serde(default)]
    cell: Option<[[f64; 3]; 3]>,
    #[serde(default)]
    time_ps: Option<f64>,
    #[serde(default)]
    step: Option<i64>,
}

impl From<Frame> for JsonFrame {
    fn from(f: Frame) -> Self {
        Self {
            positions: f.positions,
            velocities: f.velocities,
            forces: f.forces,
            cell: f.cell,
            time_ps: f.time_ps,
            step: f.step,
        }
    }
}

/// Byte limit for a trajectory file or its frame JSON (the WASM output limit).
const MAX_BYTES: usize = crate::WASM_MAX_OUTPUT_BYTES;

fn limits() -> TrajectoryLimits {
    TrajectoryLimits {
        max_bytes: MAX_BYTES as u64,
        max_atoms: crate::WASM_MAX_ATOMS,
        ..TrajectoryLimits::default()
    }
}

fn format(name: &str) -> Result<TrajectoryFormat, JsValue> {
    TrajectoryFormat::parse(name)
        .ok_or_else(|| JsValue::from_str("format must be 'xtc', 'trr' or 'dcd'"))
}

/// Read every frame of an XTC, TRR or DCD file; returns a JSON array of
/// frames. `dcd_cell_angles`: `"cosines"` (CHARMM/NAMD, chematic) or
/// `"degrees"`.
#[wasm_bindgen]
pub fn read_trajectory_json(
    data: &[u8],
    format: &str,
    dcd_cell_angles: &str,
) -> Result<String, JsValue> {
    let angles = match dcd_cell_angles {
        "cosines" => CellAngles::Cosines,
        "degrees" => CellAngles::Degrees,
        _ => {
            return Err(JsValue::from_str(
                "dcd_cell_angles must be 'cosines' or 'degrees'",
            ));
        }
    };
    let frames = read_frames(data, self::format(format)?, &limits(), angles)
        .map_err(|e| JsValue::from_str(&e))?;
    let json: Vec<JsonFrame> = frames.into_iter().map(JsonFrame::from).collect();
    let out = serde_json::to_string(&json).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if out.len() > MAX_BYTES {
        return Err(JsValue::from_str("output exceeds the WASM output limit"));
    }
    Ok(out)
}

/// Read frames and report TRR fields omitted by the common representation.
/// The report does not audit XTC/DCD headers or numeric precision.
#[wasm_bindgen]
pub fn read_trajectory_with_source_losses_json(
    data: &[u8],
    format: &str,
    dcd_cell_angles: &str,
) -> Result<String, JsValue> {
    let angles = match dcd_cell_angles {
        "cosines" => CellAngles::Cosines,
        "degrees" => CellAngles::Degrees,
        _ => {
            return Err(JsValue::from_str(
                "dcd_cell_angles must be 'cosines' or 'degrees'",
            ));
        }
    };
    let fmt = if format.eq_ignore_ascii_case("auto") {
        TrajectoryFormat::detect(data)
            .ok_or_else(|| JsValue::from_str("unrecognized trajectory header"))?
    } else {
        self::format(format)?
    };
    let (frames, losses) = read_frames_with_source_losses(data, fmt, &limits(), angles)
        .map_err(|e| JsValue::from_str(&e))?;
    let frames: Vec<JsonFrame> = frames.into_iter().map(JsonFrame::from).collect();
    let losses: Vec<_> = losses
        .into_iter()
        .map(|loss| {
            let field = match loss.field {
                TrrSourceField::Lambda => "lambda",
                TrrSourceField::Virial => "virial",
                TrrSourceField::Pressure => "pressure",
            };
            (loss.frame_index, field)
        })
        .collect();
    #[derive(Serialize)]
    struct Report {
        frames: Vec<JsonFrame>,
        losses: Vec<(usize, &'static str)>,
    }
    let out = serde_json::to_string(&Report { frames, losses })
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    if out.len() > MAX_BYTES {
        return Err(JsValue::from_str("output exceeds the WASM output limit"));
    }
    Ok(out)
}

/// Write a JSON array of frames as XTC, TRR or DCD bytes. Velocities or
/// forces in XTC/DCD are refused; TRR needs `step` and `time_ps`. Other
/// settings (XTC precision 1000/nm, single-precision TRR, lambda 0, DCD
/// first step 0, stride 1, 1 fs) are the library defaults.
#[wasm_bindgen]
pub fn write_trajectory(frames_json: &str, format: &str) -> Result<Vec<u8>, JsValue> {
    if frames_json.len() > MAX_BYTES {
        return Err(JsValue::from_str("frame JSON exceeds byte limit"));
    }
    let json: Vec<JsonFrame> = serde_json::from_str(frames_json)
        .map_err(|e| JsValue::from_str(&format!("invalid frames: {e}")))?;
    let frames: Vec<Frame> = json
        .into_iter()
        .map(|f| Frame {
            positions: f.positions,
            velocities: f.velocities,
            forces: f.forces,
            cell: f.cell,
            time_ps: f.time_ps,
            step: f.step,
        })
        .collect();
    write_frames(
        &frames,
        self::format(format)?,
        &TrajectoryWriteSettings::default(),
        &limits(),
    )
    .map_err(|e| JsValue::from_str(&e))
}
