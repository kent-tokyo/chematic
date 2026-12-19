//! Bounded GRO trajectory records for JavaScript.
use chematic_mol::{GroParseLimits, parse_gro_with_limits};
use chematic_trajectory::Frame;
use chematic_trajectory::gro::GroTrajectoryReader;
use chematic_trajectory::gro_write::GroTrajectoryWriter;
use serde::{Deserialize, Serialize};
use std::io::Cursor;
use wasm_bindgen::prelude::*;

const MAX_FRAMES: usize = 100_000;

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct GroCommonFrame {
    positions: Vec<[f64; 3]>,
    velocities: Option<Vec<[f64; 3]>>,
    forces: Option<Vec<[f64; 3]>>,
    cell: Option<[[f64; 3]; 3]>,
    time_ps: Option<f64>,
    step: Option<i64>,
}

impl From<Frame> for GroCommonFrame {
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
impl From<GroCommonFrame> for Frame {
    fn from(f: GroCommonFrame) -> Self {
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

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct GroRecord {
    frame: GroCommonFrame,
    source_text: String,
}

fn limits() -> GroParseLimits {
    GroParseLimits {
        max_input_bytes: crate::WASM_MAX_OUTPUT_BYTES,
        max_atoms: crate::WASM_MAX_ATOMS,
        ..GroParseLimits::default()
    }
}

/// Read concatenated GRO text as JSON records with common frames and source text.
#[wasm_bindgen]
pub fn read_gro_trajectory_json(text: &str) -> Result<String, JsValue> {
    if text.len() > crate::WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("GRO: input exceeds byte limit"));
    }
    let reader = GroTrajectoryReader::new(
        Cursor::new(text.as_bytes()),
        limits(),
        crate::WASM_MAX_OUTPUT_BYTES as u64,
        MAX_FRAMES,
    );
    let mut records = Vec::new();
    for item in reader {
        let item = item.map_err(|e| JsValue::from_str(&format!("GRO: {e:?}")))?;
        records.push(GroRecord {
            frame: item.frame.into(),
            source_text: item.source.source_text,
        });
    }
    let json = serde_json::to_string(&records).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if json.len() > crate::WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("GRO: output exceeds byte limit"));
    }
    Ok(json)
}

/// Write JSON GRO records, preserving source labels and titles.
#[wasm_bindgen]
pub fn write_gro_trajectory(records_json: &str, precision: usize) -> Result<String, JsValue> {
    if records_json.len() > crate::WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("GRO: JSON exceeds byte limit"));
    }
    let records: Vec<GroRecord> = serde_json::from_str(records_json)
        .map_err(|e| JsValue::from_str(&format!("GRO: invalid records: {e}")))?;
    if records.is_empty() || records.len() > MAX_FRAMES {
        return Err(JsValue::from_str("GRO: invalid frame count"));
    }
    let mut writer = GroTrajectoryWriter::new(
        Vec::new(),
        limits(),
        precision,
        crate::WASM_MAX_OUTPUT_BYTES as u64,
        MAX_FRAMES,
    )
    .map_err(|e| JsValue::from_str(&format!("GRO: {e:?}")))?;
    for record in records {
        let source = parse_gro_with_limits(&record.source_text, &limits())
            .map_err(|e| JsValue::from_str(&format!("GRO: {e}")))?;
        writer
            .write_projected(&source, &record.frame.into())
            .map_err(|e| JsValue::from_str(&format!("GRO: {e:?}")))?;
    }
    String::from_utf8(writer.into_inner())
        .map_err(|_| JsValue::from_str("GRO: output is not UTF-8"))
}
