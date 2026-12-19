//! TRR-specific whole-file API without projection to common frames.
use chematic_trajectory::bytes_io::TrajectoryLimits;
use chematic_trajectory::trr::{TrrFrame, TrrReader};
use chematic_trajectory::trr_write::{Precision, TrrWriter};
use serde::{Deserialize, Serialize};
use wasm_bindgen::prelude::*;

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct NativeFrame {
    positions: Option<Vec<[f64; 3]>>,
    velocities: Option<Vec<[f64; 3]>>,
    forces: Option<Vec<[f64; 3]>>,
    cell: Option<[[f64; 3]; 3]>,
    virial: Option<[[f64; 3]; 3]>,
    pressure: Option<[[f64; 3]; 3]>,
    step: i32,
    time_ps: f64,
    lambda: f64,
    precision: NativePrecision,
}

#[derive(Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
enum NativePrecision {
    Single,
    Double,
}

fn limits() -> TrajectoryLimits {
    TrajectoryLimits {
        max_bytes: crate::WASM_MAX_OUTPUT_BYTES as u64,
        max_atoms: crate::WASM_MAX_ATOMS,
        ..TrajectoryLimits::default()
    }
}

/// Read TRR frames as JSON, retaining lambda, virial, pressure and precision.
/// Positions/cell are in Å, velocities in Å/ps and forces in kJ/(mol nm).
#[wasm_bindgen]
pub fn read_trr_native_json(data: &[u8]) -> Result<String, JsValue> {
    let limits = limits();
    if data.len() > crate::WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("TRR: input exceeds byte limit"));
    }
    let mut reader = TrrReader::new(data, limits.max_bytes, limits.max_atoms, limits.max_frames);
    let mut output = Vec::new();
    while let Some(frame) = reader.next() {
        let frame = frame.map_err(|e| JsValue::from_str(&format!("TRR: {e:?}")))?;
        let precision = match reader.last_precision_bytes() {
            Some(4) => NativePrecision::Single,
            Some(8) => NativePrecision::Double,
            _ => return Err(JsValue::from_str("TRR: missing frame precision")),
        };
        output.push(NativeFrame {
            positions: frame.positions,
            velocities: frame.velocities,
            forces: frame.forces,
            cell: frame.cell,
            virial: frame.virial,
            pressure: frame.pressure,
            step: frame.step,
            time_ps: frame.time_ps,
            lambda: frame.lambda,
            precision,
        });
    }
    let json = serde_json::to_string(&output).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if json.len() > crate::WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("TRR: output exceeds byte limit"));
    }
    Ok(json)
}

/// Write native TRR frames from JSON, using each frame's precision.
#[wasm_bindgen]
pub fn write_trr_native(frames_json: &str) -> Result<Vec<u8>, JsValue> {
    if frames_json.len() > crate::WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("TRR: frame JSON exceeds byte limit"));
    }
    let frames: Vec<NativeFrame> = serde_json::from_str(frames_json)
        .map_err(|e| JsValue::from_str(&format!("TRR: invalid frames: {e}")))?;
    if frames.is_empty() {
        return Err(JsValue::from_str("TRR: no frames"));
    }
    let limits = limits();
    let mut writer = TrrWriter::new(
        Vec::new(),
        Precision::Single,
        limits.max_atoms,
        limits.max_frames,
        limits.max_bytes as usize,
        limits.max_bytes,
    );
    for frame in frames {
        writer.set_precision(match frame.precision {
            NativePrecision::Single => Precision::Single,
            NativePrecision::Double => Precision::Double,
        });
        writer
            .write_frame(&TrrFrame {
                positions: frame.positions,
                velocities: frame.velocities,
                forces: frame.forces,
                cell: frame.cell,
                virial: frame.virial,
                pressure: frame.pressure,
                step: frame.step,
                time_ps: frame.time_ps,
                lambda: frame.lambda,
            })
            .map_err(|e| JsValue::from_str(&format!("TRR: {e:?}")))?;
    }
    Ok(writer.into_inner())
}
