//! XTC / TRR / DCD frames from byte chunks (`chematic_trajectory::stream`),
//! so JavaScript can read files of any size piece by piece (for example
//! `Blob.stream()` or `Blob.slice()`), holding about one frame in memory.
//! Positions, velocities, forces and cell come back as flat `Float64Array`s
//! (x, y, z per atom; cell rows a, b, c) in Å, Å/ps and kJ/(mol Å).
use std::collections::VecDeque;

use chematic_trajectory::Frame;
use chematic_trajectory::bytes_io::TrajectoryFormat;
use chematic_trajectory::dcd::DcdCellConvention;
use chematic_trajectory::stream::{
    ChunkFrame, ChunkedReader, StreamLimits, read_single_frame,
    read_single_frame_with_dcd_reference,
};

use chematic_trajectory::selection::AtomSelection;
use wasm_bindgen::prelude::*;

/// Atoms per frame for chunked reading (a 2,000,000-atom frame is 48 MB of
/// f64 positions).
const MAX_STREAM_ATOMS: usize = 2_000_000;

fn parse(
    format: &str,
    dcd_cell_angles: &str,
) -> Result<(TrajectoryFormat, DcdCellConvention), JsValue> {
    let format = TrajectoryFormat::parse(format)
        .ok_or_else(|| JsValue::from_str("format must be 'xtc', 'trr' or 'dcd'"))?;
    let angles = DcdCellConvention::parse(dcd_cell_angles).ok_or_else(|| {
        JsValue::from_str("dcd_cell_angles must be 'cosines', 'degrees', 'charmm-matrix', 'auto' or 'unambiguous'")
    })?;
    Ok((format, angles))
}

fn flat(points: &[[f64; 3]]) -> Vec<f64> {
    points.iter().flatten().copied().collect()
}

/// One decoded frame and its byte span in the source.
#[wasm_bindgen]
pub struct TrajectoryStreamFrame {
    frame: Frame,
    offset: u64,
    length: u64,
}

#[wasm_bindgen]
impl TrajectoryStreamFrame {
    #[wasm_bindgen(getter)]
    pub fn atom_count(&self) -> usize {
        self.frame.positions.len()
    }
    /// Positions as `[x0, y0, z0, x1, ...]` (Å).
    pub fn positions(&self) -> Vec<f64> {
        flat(&self.frame.positions)
    }
    /// Velocities (Å/ps), or `undefined` when the format has none.
    pub fn velocities(&self) -> Option<Vec<f64>> {
        self.frame.velocities.as_deref().map(flat)
    }
    /// Forces (kJ/(mol Å)), or `undefined`.
    pub fn forces(&self) -> Option<Vec<f64>> {
        self.frame.forces.as_deref().map(flat)
    }
    /// Cell vectors a, b, c as 9 numbers (Å), or `undefined`.
    pub fn cell(&self) -> Option<Vec<f64>> {
        self.frame.cell.map(|c| flat(&c))
    }
    #[wasm_bindgen(getter)]
    pub fn time_ps(&self) -> Option<f64> {
        self.frame.time_ps
    }
    #[wasm_bindgen(getter)]
    pub fn step(&self) -> Option<f64> {
        self.frame.step.map(|s| s as f64)
    }
    /// Byte offset of the frame in the source.
    #[wasm_bindgen(getter)]
    pub fn offset(&self) -> f64 {
        self.offset as f64
    }
    /// Bytes the frame occupies; `offset` and `byte_length` locate it for
    /// [`read_trajectory_frame`].
    #[wasm_bindgen(getter)]
    pub fn byte_length(&self) -> f64 {
        self.length as f64
    }
}

impl From<ChunkFrame> for TrajectoryStreamFrame {
    fn from(c: ChunkFrame) -> Self {
        Self {
            frame: c.frame,
            offset: c.offset,
            length: c.length,
        }
    }
}

/// Ordered zero-based indices for extracting atoms from streamed frames.
/// The caller must verify atom correspondence and unwrap periodic motion if
/// needed. Input frames must all have `atom_count` atoms in the same order.
#[wasm_bindgen]
pub struct TrajectoryAtomSelection {
    inner: AtomSelection,
}

#[wasm_bindgen]
impl TrajectoryAtomSelection {
    #[wasm_bindgen(constructor)]
    pub fn new(atom_count: usize, indices: &[u32]) -> Result<TrajectoryAtomSelection, JsValue> {
        if atom_count > MAX_STREAM_ATOMS || indices.len() > MAX_STREAM_ATOMS {
            return Err(JsValue::from_str(
                "trajectory selection exceeds the atom limit",
            ));
        }
        let indices = indices.iter().map(|&i| i as usize).collect();
        let inner = AtomSelection::new(atom_count, indices)
            .map_err(|e| JsValue::from_str(&format!("trajectory selection: {e:?}")))?;
        Ok(Self { inner })
    }

    /// Project coordinates, velocities and forces in the requested order.
    /// Cell, time and step are retained. The returned offset and byte length
    /// still refer to the original, unprojected frame in the source file.
    pub fn project(
        &self,
        source: &TrajectoryStreamFrame,
    ) -> Result<TrajectoryStreamFrame, JsValue> {
        let frame = self
            .inner
            .project(&source.frame)
            .map_err(|e| JsValue::from_str(&format!("trajectory projection: {e:?}")))?;
        Ok(TrajectoryStreamFrame {
            frame,
            offset: source.offset,
            length: source.length,
        })
    }
}

/// Decode XTC, TRR or DCD frames from chunks pushed in file order. Call
/// `push` per chunk, take frames with `next_frame` until it returns
/// `undefined`, and call `finish` after the last chunk (it refuses a file
/// that ends inside a frame). The file size is not limited.
/// `dcd_cell_angles`: `"cosines"`, `"degrees"`, `"charmm-matrix"`, `"auto"`,
/// or `"unambiguous"` to reject conflicting valid interpretations.
#[wasm_bindgen]
pub struct TrajectoryChunkReader {
    inner: ChunkedReader,
    queue: VecDeque<ChunkFrame>,
}

#[wasm_bindgen]
impl TrajectoryChunkReader {
    #[wasm_bindgen(constructor)]
    pub fn new(format: &str, dcd_cell_angles: &str) -> Result<TrajectoryChunkReader, JsValue> {
        let (format, angles) = parse(format, dcd_cell_angles)?;
        let limits = StreamLimits {
            max_atoms: MAX_STREAM_ATOMS,
            ..StreamLimits::default()
        };
        Ok(Self {
            inner: ChunkedReader::new(format, limits, angles),
            queue: VecDeque::new(),
        })
    }

    /// Add the next chunk; returns the number of frames waiting.
    pub fn push(&mut self, chunk: &[u8]) -> Result<usize, JsValue> {
        let frames = self.inner.push(chunk).map_err(|e| JsValue::from_str(&e))?;
        self.queue.extend(frames);
        Ok(self.queue.len())
    }

    /// End of input; returns the number of frames waiting.
    pub fn finish(&mut self) -> Result<usize, JsValue> {
        let frames = self.inner.finish().map_err(|e| JsValue::from_str(&e))?;
        self.queue.extend(frames);
        Ok(self.queue.len())
    }

    /// The oldest waiting frame, or `undefined`.
    pub fn next_frame(&mut self) -> Option<TrajectoryStreamFrame> {
        self.queue.pop_front().map(Into::into)
    }

    /// Frames decoded so far (including those still waiting).
    #[wasm_bindgen(getter)]
    pub fn frames_read(&self) -> usize {
        self.inner.frames_read()
    }

    /// DCD header bytes once read (pass to [`read_trajectory_frame`]).
    pub fn dcd_header(&self) -> Option<Vec<u8>> {
        self.inner.dcd_header().map(<[u8]>::to_vec)
    }
}

/// Decode exactly one frame from its bytes (for random access: record
/// `offset` / `byte_length` while streaming once, then read
/// `blob.slice(offset, offset + byte_length)`). DCD needs the file's header
/// bytes from `TrajectoryChunkReader.dcd_header()`.
#[wasm_bindgen]
pub fn read_trajectory_frame(
    bytes: &[u8],
    format: &str,
    dcd_header: Option<Vec<u8>>,
    dcd_cell_angles: &str,
) -> Result<TrajectoryStreamFrame, JsValue> {
    let (format, angles) = parse(format, dcd_cell_angles)?;
    let frame = read_single_frame(
        bytes,
        format,
        dcd_header.as_deref(),
        MAX_STREAM_ATOMS,
        angles,
    )
    .map_err(|e| JsValue::from_str(&e))?;
    Ok(TrajectoryStreamFrame {
        frame,
        offset: 0,
        length: bytes.len() as u64,
    })
}

/// Decode a later frame from a fixed-atom DCD trajectory using positions from
/// its first frame. `reference_positions` is a flat Float64Array in Å, from
/// the same unchanged trajectory. The caller is responsible for matching it
/// to the source; incorrect reference coordinates cannot be detected here.
#[wasm_bindgen]
pub fn read_fixed_dcd_frame(
    bytes: &[u8],
    dcd_header: &[u8],
    reference_positions: &[f64],
    dcd_cell_angles: &str,
) -> Result<TrajectoryStreamFrame, JsValue> {
    let (_, angles) = parse("dcd", dcd_cell_angles)?;
    let (reference, remainder) = reference_positions.as_chunks::<3>();
    if !remainder.is_empty() || reference.len() > MAX_STREAM_ATOMS {
        return Err(JsValue::from_str(
            "reference positions must contain three numbers per atom within the atom limit",
        ));
    }
    let reference = reference.to_vec();
    let frame = read_single_frame_with_dcd_reference(
        bytes,
        TrajectoryFormat::Dcd,
        Some(dcd_header),
        MAX_STREAM_ATOMS,
        angles,
        Some(&reference),
    )
    .map_err(|e| JsValue::from_str(&e))?;
    Ok(TrajectoryStreamFrame {
        frame,
        offset: 0,
        length: bytes.len() as u64,
    })
}
