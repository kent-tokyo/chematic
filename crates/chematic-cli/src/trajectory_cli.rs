//! Stream XTC into Extended XYZ with caller-provided atom elements.
use chematic_core::Element;
use chematic_mol::{XyzAtom, XyzFrame, write_extxyz};
use chematic_trajectory::xtc::XtcReader;
use clap::Args;
use std::{
    fs::{self, File, OpenOptions},
    io::{BufReader, BufWriter, Read, Write},
    path::{Path, PathBuf},
};

#[derive(Args, Debug)]
pub(super) struct Options {
    /// Input GROMACS XTC path.
    #[arg(long)]
    input: PathBuf,
    /// New output file; existing paths are never overwritten.
    #[arg(long)]
    output: PathBuf,
    /// Whitespace-separated element symbols in trajectory atom order.
    #[arg(long)]
    elements: PathBuf,
    /// Explicit periodic axes as three T/F values, e.g. "T T F".
    /// XTC does not contain these flags. If omitted, consumers may infer defaults.
    #[arg(long, value_parser = parse_pbc)]
    pbc: Option<[bool; 3]>,
    /// Maximum input bytes.
    #[arg(long, default_value_t = 1_073_741_824)]
    max_input_bytes: u64,
    /// Maximum output bytes.
    #[arg(long, default_value_t = 1_073_741_824)]
    max_output_bytes: u64,
    /// Maximum atoms per frame, capped at 1,000,000.
    #[arg(long, default_value_t = 1_000_000)]
    max_atoms: usize,
    /// Maximum frames.
    #[arg(long, default_value_t = 1_000_000)]
    max_frames: usize,
}

fn parse_pbc(text: &str) -> Result<[bool; 3], String> {
    let values: Vec<_> = text.split_whitespace().collect();
    if values.len() != 3 {
        return Err("expected three space-separated T/F values, e.g. 'T T F'".into());
    }
    let mut result = [false; 3];
    for (out, value) in result.iter_mut().zip(values) {
        *out = match value {
            "T" | "t" => true,
            "F" | "f" => false,
            _ => return Err("periodic axes must be T or F".into()),
        };
    }
    Ok(result)
}

struct Temporary(PathBuf);
impl Drop for Temporary {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.0);
    }
}
fn temporary_file(output: &Path) -> Result<(Temporary, File), String> {
    let parent = output
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    for suffix in 0..1000 {
        let path = parent.join(format!(".chematic-xtc-{}-{suffix}.tmp", std::process::id()));
        match OpenOptions::new().write(true).create_new(true).open(&path) {
            Ok(file) => return Ok((Temporary(path), file)),
            Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(error) => return Err(format!("create temporary output: {error}")),
        }
    }
    Err("could not create a unique temporary output".into())
}
fn elements(path: &Path, max_atoms: usize) -> Result<Vec<Element>, String> {
    let limit = max_atoms.checked_mul(8).ok_or("element limit overflow")?;
    let mut text = String::new();
    File::open(path)
        .map_err(|e| format!("open elements: {e}"))?
        .take((limit as u64).saturating_add(1))
        .read_to_string(&mut text)
        .map_err(|e| format!("read elements: {e}"))?;
    if text.len() > limit {
        return Err("element file exceeds byte limit".into());
    }
    let parsed: Result<Vec<_>, _> = text
        .split_whitespace()
        .map(|s| Element::from_symbol(s).ok_or_else(|| format!("invalid element symbol: {s}")))
        .collect();
    let parsed = parsed?;
    if parsed.is_empty() || parsed.len() > max_atoms {
        return Err("invalid element count".into());
    }
    Ok(parsed)
}
fn frame_text(
    source: chematic_trajectory::xtc::XtcFrame,
    elements: &[Element],
    pbc: Option<[bool; 3]>,
) -> Result<String, String> {
    let frame = source.frame;
    if frame.positions.len() != elements.len() {
        return Err("XTC atom count differs from element count".into());
    }
    let atoms = frame
        .positions
        .into_iter()
        .zip(elements)
        .map(|(p, &element)| XyzAtom {
            element,
            x: p[0],
            y: p[1],
            z: p[2],
        })
        .collect();
    let mut info = Vec::new();
    if let Some(pbc) = pbc {
        let value = pbc.map(|axis| if axis { "T" } else { "F" }).join(" ");
        info.push(("pbc".into(), value));
    }
    if let Some(precision) = source.precision_per_nm {
        info.push(("xtc_precision_per_nm".into(), precision.to_string()));
    }
    if let Some(step) = frame.step {
        info.push(("step".into(), step.to_string()));
    }
    if let Some(time) = frame.time_ps {
        info.push(("time_ps".into(), time.to_string()));
    }
    let lattice = frame.cell.map(|c| {
        [
            c[0][0], c[0][1], c[0][2], c[1][0], c[1][1], c[1][2], c[2][0], c[2][1], c[2][2],
        ]
    });
    write_extxyz(&XyzFrame {
        atoms,
        comment: String::new(),
        lattice,
        properties: vec![],
        info,
    })
    .map_err(|e| format!("write Extended XYZ: {e}"))
}
pub(super) fn convert(options: Options) -> Result<(), String> {
    if options.max_atoms == 0 || options.max_atoms > 1_000_000 || options.max_frames == 0 {
        return Err("max-atoms must be 1..=1000000 and max-frames must be nonzero".into());
    }
    let elements = elements(&options.elements, options.max_atoms)?;
    let input = File::open(&options.input).map_err(|e| format!("open XTC: {e}"))?;
    let mut reader = XtcReader::new(
        BufReader::new(input),
        options.max_input_bytes,
        options.max_atoms,
        options.max_frames,
    );
    let (temporary, file) = temporary_file(&options.output)?;
    let mut output = BufWriter::new(file);
    let mut size = 0u64;
    let mut frames = 0usize;
    while let Some(frame) = reader.next_with_metadata() {
        let text = frame_text(
            frame.map_err(|e| format!("read XTC: {e:?}"))?,
            &elements,
            options.pbc,
        )?;
        size = size
            .checked_add(text.len() as u64)
            .ok_or("output size overflow")?;
        if size > options.max_output_bytes {
            return Err("output exceeds byte limit".into());
        }
        output
            .write_all(text.as_bytes())
            .map_err(|e| format!("write output: {e}"))?;
        frames += 1;
    }
    if frames == 0 {
        return Err("XTC contains no frames".into());
    }
    output.flush().map_err(|e| format!("flush output: {e}"))?;
    drop(output);
    fs::hard_link(&temporary.0, &options.output)
        .map_err(|e| format!("publish output (must not already exist): {e}"))?;
    Ok(())
}
