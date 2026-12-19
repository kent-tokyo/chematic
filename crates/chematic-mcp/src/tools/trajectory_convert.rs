//! In-memory trajectory conversion with explicit metadata-loss reporting.
use super::ToolCallError;
use base64::{Engine as _, engine::general_purpose::STANDARD};
use chematic_trajectory::Frame;
use chematic_trajectory::bytes_io::{
    LostFrameMetadata, MetadataLoss, TrajectoryFormat, TrajectoryLimits, TrajectoryWriteSettings,
    metadata_losses, read_frames, write_frames,
};
use chematic_trajectory::dcd::CellAngles;
use chematic_trajectory::trr::TrrReader;
use serde_json::{Value, json};

pub(super) fn run(args: &Value) -> Result<Value, ToolCallError> {
    let input = args
        .get("data_base64")
        .and_then(Value::as_str)
        .ok_or_else(|| ToolCallError::invalid_args("data_base64 must be a string"))?;
    if input.is_empty() || input.len() > 266_668 {
        return Err(ToolCallError::invalid_args(
            "data_base64 size outside allowed range",
        ));
    }
    let bytes = STANDARD
        .decode(input)
        .map_err(|e| ToolCallError::domain("INVALID_BASE64", format!("invalid base64: {e}")))?;
    let limits = TrajectoryLimits {
        max_bytes: 200_000,
        max_atoms: 2_048,
        max_frames: 128,
    };
    if bytes.len() > limits.max_bytes as usize {
        return Err(ToolCallError::domain(
            "INPUT_LIMIT",
            "decoded input exceeds 200,000 bytes",
        ));
    }
    let name = |format| match format {
        TrajectoryFormat::Xtc => "xtc",
        TrajectoryFormat::Trr => "trr",
        TrajectoryFormat::Dcd => "dcd",
    };
    let input_format = input_format(args.get("input_format"), &bytes)?;
    let output_format = args
        .get("output_format")
        .and_then(Value::as_str)
        .and_then(TrajectoryFormat::parse)
        .ok_or_else(|| ToolCallError::invalid_args("invalid output_format"))?;
    let angles = match args.get("dcd_cell_angles") {
        None => CellAngles::Cosines,
        Some(v) => match v.as_str() {
            Some("cosines") => CellAngles::Cosines,
            Some("degrees") => CellAngles::Degrees,
            _ => return Err(ToolCallError::invalid_args("invalid dcd_cell_angles")),
        },
    };
    let boolean = |key: &str| -> Result<bool, ToolCallError> {
        match args.get(key) {
            None => Ok(false),
            Some(v) => v
                .as_bool()
                .ok_or_else(|| ToolCallError::invalid_args(format!("{key} must be boolean"))),
        }
    };
    let allow_loss = boolean("allow_metadata_loss")?;
    let double = boolean("trr_double")?;
    let (frames, source_losses) = read_source(&bytes, input_format, &limits, angles)
        .map_err(|e| ToolCallError::domain("TRAJECTORY_READ", e))?;
    if frames.is_empty() {
        return Err(ToolCallError::domain(
            "EMPTY_TRAJECTORY",
            "trajectory contains no frames",
        ));
    }
    if frames[0].positions.is_empty() {
        return Err(ToolCallError::domain(
            "EMPTY_TRAJECTORY",
            "trajectory contains no atoms",
        ));
    }
    let losses = metadata_losses(&frames, output_format);
    if (!losses.is_empty() || !source_losses.is_empty()) && !allow_loss {
        return Err(ToolCallError::Domain {
            code: "METADATA_LOSS",
            message: "conversion would omit source fields or per-frame metadata; set allow_metadata_loss to acknowledge it".into(),
            details: json!({"metadata_losses": loss_details(&losses), "source_losses": source_losses}),
        });
    }
    let settings = TrajectoryWriteSettings {
        trr_double: double,
        ..TrajectoryWriteSettings::default()
    };
    let out = write_frames(&frames, output_format, &settings, &limits)
        .map_err(|e| ToolCallError::domain("TRAJECTORY_WRITE", e))?;
    let precision = match output_format {
        TrajectoryFormat::Xtc => "XTC float32 or 1000 units per nm quantization",
        TrajectoryFormat::Trr if double => "TRR float64",
        TrajectoryFormat::Trr => "TRR float32",
        TrajectoryFormat::Dcd => "DCD float32; cell encoded as lengths and angles",
    };
    Ok(json!({
        "input_format": name(input_format),
        "output_format": name(output_format),
        "data_base64": STANDARD.encode(out),
        "frames": frames.len(),
        "atoms": frames[0].positions.len(),
        "metadata_losses": loss_details(&losses),
        "source_losses": source_losses,
        "precision": precision,
    }))
}

type SourceRead = (Vec<Frame>, Vec<Value>);

/// Inspect TRR-specific fields before converting to the common frame, which
/// cannot represent them. Other formats keep their existing reading path.
fn read_source(
    bytes: &[u8],
    format: TrajectoryFormat,
    limits: &TrajectoryLimits,
    angles: CellAngles,
) -> Result<SourceRead, String> {
    if format != TrajectoryFormat::Trr {
        return Ok((read_frames(bytes, format, limits, angles)?, Vec::new()));
    }
    let mut frames = Vec::new();
    let mut losses = Vec::new();
    for result in TrrReader::new(bytes, limits.max_bytes, limits.max_atoms, limits.max_frames) {
        let frame = result.map_err(|e| format!("TRR: {e:?}"))?;
        let i = frames.len();
        losses.push(json!({"frame_index":i,"field":"lambda"}));
        if frame.virial.is_some() {
            losses.push(json!({"frame_index":i,"field":"virial"}));
        }
        if frame.pressure.is_some() {
            losses.push(json!({"frame_index":i,"field":"pressure"}));
        }
        frames.push(frame.to_frame().ok_or("TRR: frame without positions")?);
    }
    Ok((frames, losses))
}

fn input_format(value: Option<&Value>, bytes: &[u8]) -> Result<TrajectoryFormat, ToolCallError> {
    let name = match value {
        None => "auto",
        Some(value) => value
            .as_str()
            .ok_or_else(|| ToolCallError::invalid_args("input_format must be a string"))?,
    };
    if name == "auto" {
        return TrajectoryFormat::detect(bytes).ok_or_else(|| {
            ToolCallError::domain("UNKNOWN_FORMAT", "could not detect input format")
        });
    }
    TrajectoryFormat::parse(name).ok_or_else(|| ToolCallError::invalid_args("unknown input_format"))
}

fn loss_details(losses: &[MetadataLoss]) -> Vec<Value> {
    losses
        .iter()
        .map(|loss| {
            let field = match loss.field {
                LostFrameMetadata::Step => "step",
                LostFrameMetadata::Time => "time",
            };
            json!({"frame_index": loss.frame_index, "field": field})
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn enforces_decoded_limit_and_roundtrips_xtc() {
        let oversized = STANDARD.encode(vec![0u8; 200_001]);
        assert!(matches!(
            run(&json!({"data_base64": oversized})),
            Err(ToolCallError::Domain {
                code: "INPUT_LIMIT",
                ..
            })
        ));
        let invalid = STANDARD.encode(b"not a trajectory");
        assert!(matches!(
            run(&json!({"data_base64": invalid, "input_format": "dcd", "output_format": "xtc"})),
            Err(ToolCallError::Domain {
                code: "TRAJECTORY_READ",
                ..
            })
        ));
        let frames = vec![Frame {
            positions: vec![[1.0, 2.0, 3.0]],
            velocities: None,
            forces: None,
            cell: Some([[20.0, 0.0, 0.0], [0.0, 21.0, 0.0], [0.0, 0.0, 22.0]]),
            time_ps: Some(0.0),
            step: Some(0),
        }];
        let bytes = write_frames(
            &frames,
            TrajectoryFormat::Xtc,
            &TrajectoryWriteSettings::default(),
            &TrajectoryLimits::default(),
        )
        .unwrap();
        for angles in ["cosines", "degrees"] {
            let result = run(&json!({"data_base64": STANDARD.encode(&bytes),
                "input_format": "xtc", "output_format": "xtc", "dcd_cell_angles": angles,
                "allow_metadata_loss": true}))
            .unwrap();
            assert_eq!(result["input_format"], "xtc");
            assert_eq!(result["output_format"], "xtc");
            assert_eq!(result["atoms"], 1);
            assert!(result["precision"].as_str().unwrap().contains("XTC"));
        }
    }

    #[test]
    fn header_only_dcd_is_reported_as_empty_trajectory() {
        let frame = Frame {
            positions: vec![[1.0, 2.0, 3.0]],
            velocities: None,
            forces: None,
            cell: None,
            time_ps: None,
            step: None,
        };
        let mut data = write_frames(
            &[frame],
            TrajectoryFormat::Dcd,
            &TrajectoryWriteSettings::default(),
            &TrajectoryLimits::default(),
        )
        .unwrap();
        data.truncate(196);
        assert!(matches!(
            run(&json!({"data_base64": STANDARD.encode(data),
            "input_format": "dcd", "output_format": "trr"})),
            Err(ToolCallError::Domain {
                code: "EMPTY_TRAJECTORY",
                ..
            })
        ));
    }

    #[test]
    fn converts_frames_and_reports_metadata_loss() {
        let frames = vec![Frame {
            positions: vec![[1.0, 2.0, 3.0], [2.0, 3.0, 4.0]],
            velocities: None,
            forces: None,
            cell: None,
            time_ps: Some(1.5),
            step: Some(3),
        }];
        let input = write_frames(
            &frames,
            TrajectoryFormat::Trr,
            &TrajectoryWriteSettings::default(),
            &TrajectoryLimits::default(),
        )
        .unwrap();
        let data = STANDARD.encode(input);
        let args = json!({"data_base64": data, "output_format": "dcd"});
        let err = run(&args).unwrap_err();
        assert!(matches!(
            err,
            ToolCallError::Domain {
                code: "METADATA_LOSS",
                ..
            }
        ));
        let converted = run(&json!({
            "data_base64": data, "output_format": "dcd", "allow_metadata_loss": true
        }))
        .unwrap();
        assert_eq!(converted["frames"], 1);
        assert_eq!(converted["atoms"], 2);
        assert_eq!(converted["input_format"], "trr");
        assert_eq!(converted["output_format"], "dcd");
        assert!(
            converted["source_losses"]
                .as_array()
                .unwrap()
                .iter()
                .any(|v| v["field"] == "lambda")
        );
        assert!(
            !STANDARD
                .decode(converted["data_base64"].as_str().unwrap())
                .unwrap()
                .is_empty()
        );
    }

    #[test]
    fn refuses_invalid_inputs_and_options() {
        for args in [
            json!({}),
            json!({"data_base64": ""}),
            json!({"data_base64": "!"}),
            json!({"data_base64": "AAAA", "output_format": "xtc"}),
            json!({"data_base64": "AAAA", "input_format": "bad", "output_format": "xtc"}),
            json!({"data_base64": "AAAA", "input_format": "xtc", "output_format": "bad"}),
            json!({"data_base64": "AAAA", "input_format": "xtc", "output_format": "dcd", "dcd_cell_angles": "bad"}),
            json!({"data_base64": "AAAA", "input_format": "xtc", "output_format": "dcd", "trr_double": 1}),
        ] {
            assert!(run(&args).is_err(), "{args}");
        }
    }
}
