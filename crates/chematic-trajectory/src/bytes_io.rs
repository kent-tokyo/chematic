//! Whole-file XTC, TRR and DCD reading and writing on byte buffers, for
//! bindings (Python, WASM) that hand over a complete file.
//!
//! Frames use the common [`Frame`] units: positions and cell vectors in Å,
//! velocities in Å/ps, forces in kJ/(mol Å), time in ps. What each format
//! stores:
//!
//! | | positions | cell | velocities | forces | step, time |
//! |---|---|---|---|---|---|
//! | XTC | quantized (`xtc_precision` per nm) or f32 | yes | no | no | yes |
//! | TRR | f32 or f64 | yes | yes | yes | yes |
//! | DCD | f32 | lengths and angles only | no | no | header only |
//!
//! The writer refuses velocities and forces when the format cannot store them.
//! DCD discards per-frame step and time. Use [`write_frames_lossless_metadata`]
//! to reject this loss or [`metadata_losses`] to report it. DCD keeps the cell as lengths and angle cosines and readers rebuild
//! it in the standard orientation (a along +x, b in the xy plane), so a DCD
//! write refuses a cell in any other orientation ([`DCD_CELL_ORIENTATION`]);
//! XTC and TRR store the full cell matrix.

use crate::Frame;
use crate::dcd::{CellAngles, DcdCellConvention, DcdFrame, DcdReader};
use crate::dcd_write::{DcdWriteOptions, DcdWriter};
use crate::trr::{TrrFrame, TrrReader};
use crate::trr_write::{Precision, TrrWriter};
use crate::xtc::XtcReader;
use crate::xtc_write::{XtcWriteOptions, XtcWriter};

/// A binary trajectory format handled by [`read_frames`] and [`write_frames`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TrajectoryFormat {
    Xtc,
    Trr,
    Dcd,
}

impl TrajectoryFormat {
    /// Detect XTC, TRR or DCD from the file header. This identifies a format,
    /// but full validation remains the reader's responsibility.
    /// DCD detection accepts 32- or 64-bit CORD markers in either byte order.
    /// The 64-bit form requires at least 12 prefix bytes.
    pub fn detect(prefix: &[u8]) -> Option<Self> {
        if let Some(first) = prefix.get(..8).and_then(|v| <[u8; 8]>::try_from(v).ok())
            && (i64::from_le_bytes(first) == 84 || i64::from_be_bytes(first) == 84)
            && prefix.get(8..12) == Some(b"CORD".as_slice())
        {
            return Some(Self::Dcd);
        }
        let first: [u8; 4] = prefix.get(..4)?.try_into().ok()?;
        match i32::from_be_bytes(first) {
            1995 => Some(Self::Xtc),
            1993 => Some(Self::Trr),
            _ if (i32::from_le_bytes(first) == 84 || i32::from_be_bytes(first) == 84)
                && prefix.get(4..8) == Some(b"CORD".as_slice()) =>
            {
                Some(Self::Dcd)
            }
            _ => None,
        }
    }

    /// `"xtc"`, `"trr"` or `"dcd"` (case-insensitive).
    pub fn parse(name: &str) -> Option<Self> {
        match name.to_ascii_lowercase().as_str() {
            "xtc" => Some(Self::Xtc),
            "trr" => Some(Self::Trr),
            "dcd" => Some(Self::Dcd),
            _ => None,
        }
    }
}

/// Resource limits for whole-buffer reading and writing.
#[derive(Debug, Clone, Copy)]
pub struct TrajectoryLimits {
    pub max_bytes: u64,
    pub max_atoms: usize,
    pub max_frames: usize,
}

impl Default for TrajectoryLimits {
    fn default() -> Self {
        Self {
            max_bytes: 256 * 1024 * 1024,
            max_atoms: 1_000_000,
            max_frames: 100_000,
        }
    }
}

/// Format-specific settings for [`write_frames`].
#[derive(Debug, Clone, Copy)]
pub struct TrajectoryWriteSettings {
    /// XTC quantization units per nm (frames of 10 or more atoms).
    pub xtc_precision: f32,
    /// TRR in double precision.
    pub trr_double: bool,
    /// TRR `lambda` written with every frame.
    pub trr_lambda: f64,
    /// DCD header: first step, step stride and time step (AKMA units).
    pub dcd_first_step: i32,
    pub dcd_stride: i32,
    pub dcd_delta_akma: f32,
}

impl Default for TrajectoryWriteSettings {
    fn default() -> Self {
        Self {
            xtc_precision: 1000.0,
            trr_double: false,
            trr_lambda: 0.0,
            dcd_first_step: 0,
            dcd_stride: 1,
            // 1 fs in AKMA time units (48.88821 fs).
            dcd_delta_akma: 0.020_454_83,
        }
    }
}

/// Read every frame of `bytes`. DCD cell angles are read with `dcd_angles`
/// (writers differ; chematic writes cosines).
pub fn read_frames(
    bytes: &[u8],
    format: TrajectoryFormat,
    limits: &TrajectoryLimits,
    dcd_angles: CellAngles,
) -> Result<Vec<Frame>, String> {
    read_frames_with_convention(bytes, format, limits, dcd_angles.into())
}

/// Read frames with any supported DCD cell convention. `Auto` is a heuristic
/// and can misclassify ambiguous positive shape matrices; choose an explicit
/// convention when the producer is known.
pub fn read_frames_with_convention(
    bytes: &[u8],
    format: TrajectoryFormat,
    limits: &TrajectoryLimits,
    dcd_convention: DcdCellConvention,
) -> Result<Vec<Frame>, String> {
    if bytes.len() as u64 > limits.max_bytes {
        return Err("input exceeds the byte limit".into());
    }
    let (max_bytes, max_atoms, max_frames) =
        (limits.max_bytes, limits.max_atoms, limits.max_frames);
    match format {
        TrajectoryFormat::Xtc => XtcReader::new(bytes, max_bytes, max_atoms, max_frames)
            .map(|f| f.map_err(|e| format!("XTC: {e:?}")))
            .collect(),
        TrajectoryFormat::Trr => TrrReader::new(bytes, max_bytes, max_atoms, max_frames)
            .map(|f| {
                f.map_err(|e| format!("TRR: {e:?}"))?
                    .to_frame()
                    .ok_or_else(|| "TRR: frame without positions".to_string())
            })
            .collect(),
        TrajectoryFormat::Dcd => DcdReader::new(bytes, max_bytes, max_atoms, max_frames)
            .map_err(|e| format!("DCD: {e:?}"))?
            .map(|f| {
                f.map_err(|e| format!("DCD: {e:?}"))?
                    .to_frame_with(dcd_convention)
                    .map_err(|e| format!("DCD: {e:?}"))
            })
            .collect(),
    }
}

/// TRR-specific data omitted when a TRR frame is projected into [`Frame`].
/// A TRR lambda is stored on every frame, including when its value is zero.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TrrSourceField {
    Lambda,
    Virial,
    Pressure,
}

/// A source field omitted by projection to the common frame representation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SourceFieldLoss {
    pub frame_index: usize,
    pub field: TrrSourceField,
}

/// Read frames and report TRR lambda, virial and pressure fields omitted by
/// conversion to [`Frame`]. The report is not a complete audit of DCD or XTC
/// headers, raw encodings, or numeric precision. No partial result is returned
/// on malformed input or resource-limit failure.
pub fn read_frames_with_source_losses(
    bytes: &[u8],
    format: TrajectoryFormat,
    limits: &TrajectoryLimits,
    dcd_angles: CellAngles,
) -> Result<(Vec<Frame>, Vec<SourceFieldLoss>), String> {
    if format != TrajectoryFormat::Trr {
        return Ok((read_frames(bytes, format, limits, dcd_angles)?, Vec::new()));
    }
    if bytes.len() as u64 > limits.max_bytes {
        return Err("input exceeds the byte limit".into());
    }
    let mut frames = Vec::new();
    let mut losses = Vec::new();
    for result in TrrReader::new(bytes, limits.max_bytes, limits.max_atoms, limits.max_frames) {
        let trr = result.map_err(|e| format!("TRR: {e:?}"))?;
        let frame_index = frames.len();
        let frame = trr
            .to_frame()
            .ok_or_else(|| "TRR: frame without positions".to_owned())?;
        losses.push(SourceFieldLoss {
            frame_index,
            field: TrrSourceField::Lambda,
        });
        if trr.virial.is_some() {
            losses.push(SourceFieldLoss {
                frame_index,
                field: TrrSourceField::Virial,
            });
        }
        if trr.pressure.is_some() {
            losses.push(SourceFieldLoss {
                frame_index,
                field: TrrSourceField::Pressure,
            });
        }
        frames.push(frame);
    }
    Ok((frames, losses))
}

/// DCD unit-cell record `[A, cos gamma, B, cos beta, cos alpha, C]` of `cell`.
///
/// DCD stores only lengths and angles, so a reader rebuilds the cell in the
/// standard orientation (a along +x, b in the xy plane with positive y, c with
/// positive z). A cell in any other orientation is refused rather than
/// rotated relative to the unchanged positions, which would change periodic
/// distances.
fn dcd_raw_cell(cell: &[[f64; 3]; 3]) -> Result<[f64; 6], String> {
    let lattice =
        chematic_crystal::Lattice::from_matrix(*cell).map_err(|e| format!("DCD cell: {e:?}"))?;
    let [a, b, c] = lattice.lengths();
    // Standard orientation: lower-triangular matrix with a positive diagonal.
    let tolerance = 1e-6 * a.max(b).max(c);
    if [cell[0][1], cell[0][2], cell[1][2]]
        .iter()
        .any(|x| x.abs() > tolerance)
        || (0..3).any(|i| cell[i][i] <= 0.)
    {
        return Err(DCD_CELL_ORIENTATION.into());
    }
    let [alpha, beta, gamma] = lattice.angles_degrees().map(|x| x.to_radians().cos());
    Ok([a, gamma, b, beta, alpha, c])
}

/// Error returned when a DCD write would lose the cell orientation.
pub const DCD_CELL_ORIENTATION: &str = "DCD: the cell is not in the standard orientation \
(a along +x, b in the xy plane); DCD stores only cell lengths and angles, so periodic \
distances would change. Write XTC or TRR to keep this cell";

/// Metadata that cannot be represented as a per-frame field in the output.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LostFrameMetadata {
    Step,
    Time,
}

/// One per-frame metadata field that would be omitted by a conversion.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MetadataLoss {
    pub frame_index: usize,
    pub field: LostFrameMetadata,
}

/// Report per-frame step and time values that the selected output cannot retain.
/// DCD header timing settings are independent from the input frame metadata.
/// This does not validate frames or report numeric precision changes.
pub fn metadata_losses(frames: &[Frame], format: TrajectoryFormat) -> Vec<MetadataLoss> {
    let mut losses = Vec::new();
    if format == TrajectoryFormat::Dcd {
        for (frame_index, frame) in frames.iter().enumerate() {
            if frame.step.is_some() {
                losses.push(MetadataLoss {
                    frame_index,
                    field: LostFrameMetadata::Step,
                });
            }
            if frame.time_ps.is_some() {
                losses.push(MetadataLoss {
                    frame_index,
                    field: LostFrameMetadata::Time,
                });
            }
        }
    }
    losses
}

/// Write frames only if all per-frame step and time fields can be retained.
/// Numeric precision changes are governed by the selected format and settings.
pub fn write_frames_lossless_metadata(
    frames: &[Frame],
    format: TrajectoryFormat,
    settings: &TrajectoryWriteSettings,
    limits: &TrajectoryLimits,
) -> Result<Vec<u8>, String> {
    let losses = metadata_losses(frames, format);
    if !losses.is_empty() {
        return Err(format!(
            "{format:?}: per-frame metadata would be lost: {losses:?}"
        ));
    }
    write_frames(frames, format, settings, limits)
}

/// Write `frames` as one file. Every frame must have the same atom count and
/// only data the format stores (see the module table).
pub fn write_frames(
    frames: &[Frame],
    format: TrajectoryFormat,
    settings: &TrajectoryWriteSettings,
    limits: &TrajectoryLimits,
) -> Result<Vec<u8>, String> {
    if frames.is_empty() {
        return Err("no frames to write".into());
    }
    if frames.len() > limits.max_frames {
        return Err("frame count exceeds the limit".into());
    }
    let frame_bytes = usize::try_from(limits.max_bytes).unwrap_or(usize::MAX);
    match format {
        TrajectoryFormat::Xtc => {
            let options = XtcWriteOptions {
                precision: settings.xtc_precision,
                max_atoms: limits.max_atoms,
                max_frames: limits.max_frames,
                max_frame_bytes: frame_bytes,
                max_total_bytes: limits.max_bytes,
            };
            let mut writer =
                XtcWriter::new(Vec::new(), options).map_err(|e| format!("XTC: {e:?}"))?;
            for frame in frames {
                writer
                    .write_frame(frame)
                    .map_err(|e| format!("XTC: {e:?}"))?;
            }
            Ok(writer.into_inner())
        }
        TrajectoryFormat::Trr => {
            let precision = if settings.trr_double {
                Precision::Double
            } else {
                Precision::Single
            };
            let mut writer = TrrWriter::new(
                Vec::new(),
                precision,
                limits.max_atoms,
                limits.max_frames,
                frame_bytes,
                limits.max_bytes,
            );
            for frame in frames {
                let trr = TrrFrame::from_frame(frame, settings.trr_lambda)
                    .map_err(|e| format!("TRR: {e:?}"))?;
                writer
                    .write_frame(&trr)
                    .map_err(|e| format!("TRR: {e:?}"))?;
            }
            Ok(writer.into_inner())
        }
        TrajectoryFormat::Dcd => {
            if frames
                .iter()
                .any(|f| f.velocities.is_some() || f.forces.is_some())
            {
                return Err("DCD: velocities and forces are not stored in DCD".into());
            }
            let options = DcdWriteOptions {
                atoms: frames[0].positions.len(),
                expected_frames: frames.len(),
                has_cell: frames[0].cell.is_some(),
                first_step: settings.dcd_first_step,
                stride: settings.dcd_stride,
                delta_akma: settings.dcd_delta_akma,
                max_atoms: limits.max_atoms,
                max_frames: limits.max_frames,
                max_frame_bytes: frame_bytes,
            };
            let mut writer =
                DcdWriter::new(Vec::new(), options).map_err(|e| format!("DCD: {e:?}"))?;
            for frame in frames {
                let raw_cell = frame.cell.as_ref().map(dcd_raw_cell).transpose()?;
                let dcd = DcdFrame {
                    positions: frame.positions.clone(),
                    raw_cell,
                };
                writer
                    .write_frame(&dcd)
                    .map_err(|e| format!("DCD: {e:?}"))?;
            }
            writer.finish().map_err(|e| format!("DCD: {e:?}"))
        }
    }
}
