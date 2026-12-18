//! `chematic trajectory-convert`: XTC / TRR / DCD to and from frame JSON
//! (the representation Python `read_trajectory` and WASM
//! `read_trajectory_json` return).
use chematic_trajectory::Frame;
use chematic_trajectory::bytes_io::{
    LostFrameMetadata, TrajectoryFormat, TrajectoryLimits, TrajectoryWriteSettings,
    metadata_losses, read_frames, write_frames,
};
use chematic_trajectory::dcd::CellAngles;
use clap::Args;
use serde_json::{Value, json};
use std::path::PathBuf;

#[derive(Args, Debug)]
pub(super) struct Options {
    /// auto (binary formats), xtc, trr, dcd or json.
    #[arg(long)]
    input_format: String,
    /// xtc, trr, dcd or json.
    #[arg(long)]
    output_format: String,
    #[arg(short, long)]
    input: PathBuf,
    /// Written only if the conversion succeeds; stdout when omitted.
    #[arg(short, long)]
    output: Option<PathBuf>,
    /// How DCD cell angles are stored: cosines (CHARMM/NAMD, chematic) or degrees.
    #[arg(long, default_value = "cosines")]
    dcd_cell_angles: String,
    /// Allow loss of per-frame step or time metadata, reporting each loss on stderr.
    #[arg(long)]
    allow_metadata_loss: bool,
}

fn rows(value: &Value) -> Result<Vec<[f64; 3]>, String> {
    serde_json::from_value(value.clone()).map_err(|e| format!("invalid frame array: {e}"))
}

fn frame_from_json(value: &Value) -> Result<Frame, String> {
    let opt = |key: &str| value.get(key).filter(|v| !v.is_null());
    Ok(Frame {
        positions: rows(opt("positions").ok_or("frame needs 'positions'")?)?,
        velocities: opt("velocities").map(rows).transpose()?,
        forces: opt("forces").map(rows).transpose()?,
        cell: opt("cell")
            .map(|v| serde_json::from_value(v.clone()).map_err(|e| format!("invalid cell: {e}")))
            .transpose()?,
        time_ps: opt("time_ps")
            .map(|v| serde_json::from_value(v.clone()).map_err(|e| format!("invalid time_ps: {e}")))
            .transpose()?,
        step: opt("step")
            .map(|v| serde_json::from_value(v.clone()).map_err(|e| format!("invalid step: {e}")))
            .transpose()?,
    })
}

fn frame_to_json(f: &Frame) -> Value {
    json!({
        "positions": f.positions, "velocities": f.velocities, "forces": f.forces,
        "cell": f.cell, "time_ps": f.time_ps, "step": f.step,
    })
}

pub(super) fn convert(o: Options) -> Result<(), String> {
    // The CLI's whole-file input cap (64 MiB).
    let limits = TrajectoryLimits {
        max_bytes: 64 * 1024 * 1024,
        ..TrajectoryLimits::default()
    };
    let bytes = super::hub_cli::read_limited_bytes(Some(&o.input), limits.max_bytes as usize)?;
    let angles = match o.dcd_cell_angles.as_str() {
        "cosines" => CellAngles::Cosines,
        "degrees" => CellAngles::Degrees,
        _ => return Err("--dcd-cell-angles must be cosines or degrees".into()),
    };
    let format = |name: &str| {
        TrajectoryFormat::parse(name).ok_or_else(|| format!("unknown trajectory format {name:?}"))
    };
    let frames = if o.input_format == "json" {
        let value: Value =
            serde_json::from_slice(&bytes).map_err(|e| format!("invalid JSON: {e}"))?;
        value
            .as_array()
            .ok_or("JSON input must be an array of frames")?
            .iter()
            .map(frame_from_json)
            .collect::<Result<Vec<_>, _>>()?
    } else {
        let input_format = if o.input_format == "auto" {
            TrajectoryFormat::detect(&bytes).ok_or("unrecognized trajectory header")?
        } else {
            format(&o.input_format)?
        };
        read_frames(&bytes, input_format, &limits, angles)?
    };
    let out = if o.output_format == "json" {
        let array: Vec<Value> = frames.iter().map(frame_to_json).collect();
        format!("{}\n", Value::Array(array)).into_bytes()
    } else {
        let output_format = format(&o.output_format)?;
        let out = write_frames(
            &frames,
            output_format,
            &TrajectoryWriteSettings::default(),
            &limits,
        )?;
        let losses = metadata_losses(&frames, output_format);
        if !losses.is_empty() && !o.allow_metadata_loss {
            return Err(format!(
                "conversion would omit {} per-frame metadata fields; use --allow-metadata-loss to acknowledge and report them",
                losses.len()
            ));
        }
        for loss in losses {
            let field = match loss.field {
                LostFrameMetadata::Step => "step",
                LostFrameMetadata::Time => "time_ps",
            };
            eprintln!("metadata loss: frame {} {field}", loss.frame_index);
        }
        out
    };
    super::hub_cli::write_output_bytes(o.output.as_ref(), &out)
}
