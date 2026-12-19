//! `chematic trajectory-convert`: XTC / TRR / DCD to and from frame JSON
//! (the representation Python `read_trajectory` and WASM
//! `read_trajectory_json` return).
use chematic_mol::{GroParseLimits, parse_gro_with_limits};
use chematic_trajectory::Frame;
use chematic_trajectory::bytes_io::{
    LostFrameMetadata, TrajectoryFormat, TrajectoryLimits, TrajectoryWriteSettings,
    metadata_losses, read_frames, write_frames,
};
use chematic_trajectory::dcd::CellAngles;
use chematic_trajectory::gro::GroTrajectoryReader;
use chematic_trajectory::gro_write::GroTrajectoryWriter;
use chematic_trajectory::trr::TrrReader;
use clap::Args;
use serde_json::{Value, json};
use std::io::Cursor;
use std::path::PathBuf;

#[derive(Args, Debug)]
pub(super) struct Options {
    /// auto (binary formats), xtc, trr, dcd, gro or json.
    #[arg(long)]
    input_format: String,
    /// xtc, trr, dcd, gro or json.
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
    /// Allow reported loss of per-frame metadata or TRR-specific fields.
    #[arg(long)]
    allow_metadata_loss: bool,
    /// Decimal places for GRO coordinates in nm (1 through 9).
    #[arg(long, default_value_t = 3)]
    gro_precision: usize,
}

const GRO_MAX_BYTES: usize = 64 * 1024 * 1024;
const GRO_MAX_FRAMES: usize = 100_000;

fn gro_convert(bytes: &[u8], from: &str, to: &str, precision: usize) -> Result<Vec<u8>, String> {
    let limits = GroParseLimits::default();
    let records: Vec<Value> = if from == "gro" {
        let reader = GroTrajectoryReader::new(
            Cursor::new(bytes),
            limits,
            GRO_MAX_BYTES as u64,
            GRO_MAX_FRAMES,
        );
        reader.map(|item| {
            let item = item.map_err(|e| format!("GRO: {e:?}"))?;
            Ok(json!({"frame": frame_to_json(&item.frame), "source_text": item.source.source_text}))
        }).collect::<Result<_, String>>()?
    } else if from == "json" {
        serde_json::from_slice::<Vec<Value>>(bytes)
            .map_err(|e| format!("invalid GRO records JSON: {e}"))?
    } else {
        return Err("GRO conversion requires GRO records JSON; binary trajectory metadata and GRO labels cannot be silently discarded".into());
    };
    if records.is_empty() || records.len() > GRO_MAX_FRAMES {
        return Err("GRO: invalid frame count".into());
    }
    if to == "json" {
        let mut output = serde_json::to_vec(&records).map_err(|e| format!("GRO JSON: {e}"))?;
        output.push(b'\n');
        if output.len() > GRO_MAX_BYTES {
            return Err("GRO JSON: output exceeds byte limit".into());
        }
        return Ok(output);
    }
    if to != "gro" {
        return Err("GRO conversion requires GRO records JSON; binary trajectory metadata and GRO labels cannot be silently discarded".into());
    }
    gro_write_records(records, precision, limits)
}

fn gro_write_records(
    records: Vec<Value>,
    precision: usize,
    limits: GroParseLimits,
) -> Result<Vec<u8>, String> {
    let mut writer = GroTrajectoryWriter::new(
        Vec::new(),
        limits,
        precision,
        GRO_MAX_BYTES as u64,
        GRO_MAX_FRAMES,
    )
    .map_err(|e| format!("GRO: {e:?}"))?;
    let mut source_bytes = 0usize;
    for record in records {
        let obj = record.as_object().ok_or("GRO record must be an object")?;
        if obj.keys().any(|k| k != "frame" && k != "source_text") {
            return Err("GRO: unknown record field".into());
        }
        let source = obj
            .get("source_text")
            .and_then(Value::as_str)
            .ok_or("GRO: missing source_text")?;
        source_bytes = source_bytes
            .checked_add(source.len())
            .ok_or("GRO: source byte limit")?;
        if source_bytes > GRO_MAX_BYTES {
            return Err("GRO: source byte limit".into());
        }
        let template = parse_gro_with_limits(source, &limits).map_err(|e| format!("GRO: {e}"))?;
        let frame_value = obj.get("frame").ok_or("GRO: missing frame")?;
        let frame_obj = frame_value
            .as_object()
            .ok_or("GRO: frame must be an object")?;
        if frame_obj.keys().any(|k| {
            ![
                "positions",
                "velocities",
                "forces",
                "cell",
                "time_ps",
                "step",
            ]
            .contains(&k.as_str())
        }) {
            return Err("GRO: unknown frame field".into());
        }
        if frame_obj
            .get("time_ps")
            .is_some_and(|v| !v.is_null() && v.as_f64().is_none())
            || frame_obj
                .get("step")
                .is_some_and(|v| !v.is_null() && v.as_i64().is_none())
        {
            return Err("GRO: invalid time or step".into());
        }
        writer
            .write_projected(&template, &frame_from_json(frame_value)?)
            .map_err(|e| format!("GRO: {e:?}"))?;
    }
    Ok(writer.into_inner())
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

/// The common frame has no TRR lambda, virial, or pressure fields. Record
/// their presence while reading, before projecting the source into that frame.
type SourceLosses = Vec<(usize, &'static str)>;

fn read_trr(bytes: &[u8], limits: &TrajectoryLimits) -> Result<(Vec<Frame>, SourceLosses), String> {
    let mut frames = Vec::new();
    let mut losses = Vec::new();
    for result in TrrReader::new(bytes, limits.max_bytes, limits.max_atoms, limits.max_frames) {
        let trr = result.map_err(|e| format!("TRR: {e:?}"))?;
        let index = frames.len();
        losses.push((index, "lambda"));
        if trr.virial.is_some() {
            losses.push((index, "virial"));
        }
        if trr.pressure.is_some() {
            losses.push((index, "pressure"));
        }
        frames.push(trr.to_frame().ok_or("TRR: frame without positions")?);
    }
    Ok((frames, losses))
}

fn read_json_frames(bytes: &[u8]) -> Result<Vec<Frame>, String> {
    let value: Value = serde_json::from_slice(bytes).map_err(|e| format!("invalid JSON: {e}"))?;
    value
        .as_array()
        .ok_or("JSON input must be an array of frames")?
        .iter()
        .map(frame_from_json)
        .collect()
}

pub(super) fn convert(o: Options) -> Result<(), String> {
    // The CLI's whole-file input cap (64 MiB).
    let limits = TrajectoryLimits {
        max_bytes: 64 * 1024 * 1024,
        ..TrajectoryLimits::default()
    };
    let bytes = super::hub_cli::read_limited_bytes(Some(&o.input), limits.max_bytes as usize)?;
    if o.input_format == "gro" || o.output_format == "gro" {
        let output = gro_convert(&bytes, &o.input_format, &o.output_format, o.gro_precision)?;
        return super::hub_cli::write_output_bytes(o.output.as_ref(), &output);
    }
    let angles = match o.dcd_cell_angles.as_str() {
        "cosines" => CellAngles::Cosines,
        "degrees" => CellAngles::Degrees,
        _ => return Err("--dcd-cell-angles must be cosines or degrees".into()),
    };
    let format = |name: &str| {
        TrajectoryFormat::parse(name).ok_or_else(|| format!("unknown trajectory format {name:?}"))
    };
    let (frames, source_losses) = if o.input_format == "json" {
        (read_json_frames(&bytes)?, Vec::new())
    } else {
        let input_format = if o.input_format == "auto" {
            TrajectoryFormat::detect(&bytes).ok_or("unrecognized trajectory header")?
        } else {
            format(&o.input_format)?
        };
        if input_format == TrajectoryFormat::Trr {
            read_trr(&bytes, &limits)?
        } else {
            (
                read_frames(&bytes, input_format, &limits, angles)?,
                Vec::new(),
            )
        }
    };
    if !source_losses.is_empty() && !o.allow_metadata_loss {
        return Err(format!(
            "conversion would omit {} TRR source fields; use --allow-metadata-loss to acknowledge and report them",
            source_losses.len()
        ));
    }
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
    for (frame, field) in source_losses {
        eprintln!("source field loss: frame {frame} {field}");
    }
    super::hub_cli::write_output_bytes(o.output.as_ref(), &out)
}
