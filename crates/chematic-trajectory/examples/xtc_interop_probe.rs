//! Test-only XTC adapter used by the MDTraj interoperability diagnostic.
use chematic_trajectory::{
    Frame,
    xtc::XtcReader,
    xtc_write::{XtcWriteOptions, XtcWriter},
};
use serde_json::{Value, json};
use std::{env, fs, io::Cursor};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = env::args().collect();
    if args.len() != 4 {
        return Err("usage: xtc_interop_probe read|write input output".into());
    }
    match args[1].as_str() {
        "write" => {
            let data: Value = serde_json::from_slice(&fs::read(&args[2])?)?;
            let frames = data["frames"].as_array().ok_or("missing frames")?;
            let precision = data["precision"].as_f64().ok_or("missing precision")? as f32;
            let options = XtcWriteOptions {
                precision,
                max_atoms: 10_000,
                max_frames: 100,
                max_frame_bytes: 10_000_000,
                max_total_bytes: 100_000_000,
            };
            let mut writer = XtcWriter::new(Vec::new(), options).map_err(|e| format!("{e:?}"))?;
            for frame in frames {
                let positions: Vec<[f64; 3]> = serde_json::from_value(frame["positions"].clone())?;
                let cell: [[f64; 3]; 3] = serde_json::from_value(frame["cell"].clone())?;
                // Construct through the common conversion so this test-only
                // adapter remains compatible when optional Frame fields grow.
                let seed = chematic_3d::MDFrame {
                    step: 0,
                    coords: chematic_core::Coords3D::new_zeroed(positions.len()),
                    potential_energy: 0.,
                    kinetic_energy: 0.,
                    temperature_k: 0.,
                };
                let mut converted = Frame::try_from(&seed).map_err(|e| format!("{e:?}"))?;
                converted.positions = positions;
                converted.cell = Some(cell);
                converted.time_ps = Some(frame["time"].as_f64().ok_or("missing time")?);
                converted.step = Some(frame["step"].as_i64().ok_or("missing step")?);
                writer
                    .write_frame(&converted)
                    .map_err(|e| format!("{e:?}"))?;
            }
            fs::write(&args[3], writer.into_inner())?;
        }
        "read" => {
            let data = fs::read(&args[2])?;
            let reader = XtcReader::new(Cursor::new(&data), data.len() as u64, 10_000, 100);
            let mut frames = Vec::new();
            for item in reader {
                let frame = item.map_err(|e| format!("{e:?}"))?;
                frames.push(json!({"positions":frame.positions,"cell":frame.cell,
                    "time":frame.time_ps,"step":frame.step}));
            }
            fs::write(&args[3], serde_json::to_vec(&frames)?)?;
        }
        _ => return Err("invalid mode".into()),
    }
    Ok(())
}
