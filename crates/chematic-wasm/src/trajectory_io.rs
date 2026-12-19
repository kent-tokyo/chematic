//! Whole-file XTC / TRR / DCD reading and writing for JavaScript
//! (`chematic_trajectory::bytes_io`). Frames are JSON objects with
//! `positions` and `cell` (Å), `velocities` (Å/ps), `forces` (kJ/(mol Å)),
//! `time_ps` and `step`; absent data is null.
use chematic_trajectory::Frame;
use chematic_trajectory::bytes_io::{
    TrajectoryFormat, TrajectoryLimits, TrajectoryWriteSettings, TrrSourceField,
    read_frames_with_convention, read_frames_with_source_losses, write_frames,
};
use chematic_trajectory::dcd::{CellAngles, DcdCellConvention, DcdFourDimensionalReader};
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

/// Read a four-dimensional DCD without dropping its fourth component. The
/// returned JSON frames contain `positions`, `cell` and `fourth`. The source
/// program defines the meaning and units of the fourth component. Files with
/// both fixed atoms and fourth coordinates are not supported.
#[wasm_bindgen]
pub fn read_dcd_four_dimensional_json(
    data: &[u8],
    dcd_cell_angles: &str,
) -> Result<String, JsValue> {
    if data.len() > MAX_BYTES {
        return Err(JsValue::from_str("input exceeds the WASM byte limit"));
    }
    let angles = DcdCellConvention::parse(dcd_cell_angles).ok_or_else(|| {
        JsValue::from_str("dcd_cell_angles must be 'cosines', 'degrees', 'charmm-matrix' or 'auto'")
    })?;
    let limits = limits();
    let reader =
        DcdFourDimensionalReader::new(data, limits.max_bytes, limits.max_atoms, limits.max_frames)
            .map_err(|e| JsValue::from_str(&format!("DCD: {e:?}")))?;
    let mut output = String::from("[");
    for frame in reader {
        let frame = frame.map_err(|e| JsValue::from_str(&format!("DCD: {e:?}")))?;
        let cell = frame
            .spatial
            .cell_matrix_with(angles)
            .map_err(|e| JsValue::from_str(&format!("DCD: {e:?}")))?;
        let json = serde_json::json!({"positions": frame.spatial.positions, "cell": cell, "fourth": frame.fourth}).to_string();
        let extra = json
            .len()
            .saturating_add(usize::from(output.len() > 1))
            .saturating_add(1);
        if output.len().saturating_add(extra) > MAX_BYTES {
            return Err(JsValue::from_str("output exceeds the WASM output limit"));
        }
        if output.len() > 1 {
            output.push(',');
        }
        output.push_str(&json);
    }
    output.push(']');
    Ok(output)
}

/// Read every frame of an XTC, TRR or DCD file; returns a JSON array of
/// frames. `dcd_cell_angles`: `"cosines"` (CHARMM/NAMD, chematic) or
/// `"degrees"`, `"charmm-matrix"`, or heuristic `"auto"`. The heuristic can
/// misclassify an ambiguous positive shape matrix. `"unambiguous"` rejects
/// conflicting numerically valid interpretations. Pass `"auto"` as the
/// format to detect XTC, TRR or DCD from the header.
#[wasm_bindgen]
pub fn read_trajectory_json(
    data: &[u8],
    format: &str,
    dcd_cell_angles: &str,
) -> Result<String, JsValue> {
    let angles = DcdCellConvention::parse(dcd_cell_angles).ok_or_else(|| {
        JsValue::from_str("dcd_cell_angles must be 'cosines', 'degrees', 'charmm-matrix', 'auto' or 'unambiguous'")
    })?;
    let detected = if format.eq_ignore_ascii_case("auto") {
        TrajectoryFormat::detect(data)
            .ok_or_else(|| JsValue::from_str("unrecognized trajectory header"))?
    } else {
        self::format(format)?
    };
    let frames = read_frames_with_convention(data, detected, &limits(), angles)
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
