//! Extract 3D datagrids from preserved XSF/AXSF blocks.
use crate::{GridUnits, VolumetricGrid, xsf::XsfRecord};

#[derive(Debug, Clone, Copy)]
pub struct XsfGridLimits {
    pub max_grids: usize,
    pub max_points_per_grid: usize,
    pub max_total_points: usize,
}
#[derive(Debug)]
#[non_exhaustive]
pub enum XsfGridError {
    Invalid(&'static str),
    Limit,
}
impl std::fmt::Display for XsfGridError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Invalid(s) => write!(f, "invalid XSF datagrid {s}"),
            Self::Limit => write!(f, "XSF datagrid exceeds a configured limit"),
        }
    }
}
impl std::error::Error for XsfGridError {}
#[derive(Debug)]
pub struct XsfGrid {
    pub block_label: String,
    pub grid_label: String,
    pub grid: VolumetricGrid,
}

fn triple(line: &str) -> Result<[f64; 3], XsfGridError> {
    let mut words = line.split_whitespace();
    let mut result = [0.; 3];
    for v in &mut result {
        let token = words.next().ok_or(XsfGridError::Invalid("vector"))?;
        *v = crate::xsf::number(token, 0).map_err(|_| XsfGridError::Invalid("number"))?;
    }
    if words.next().is_some() {
        return Err(XsfGridError::Invalid("vector"));
    }
    Ok(result)
}
fn dimensions(
    line: &str,
    limits: XsfGridLimits,
    total: usize,
) -> Result<([usize; 3], usize), XsfGridError> {
    let mut words = line.split_whitespace();
    let mut shape = [0; 3];
    for n in &mut shape {
        *n = words
            .next()
            .ok_or(XsfGridError::Invalid("dimensions"))?
            .parse()
            .map_err(|_| XsfGridError::Invalid("dimensions"))?;
        if *n < 2 {
            return Err(XsfGridError::Invalid("dimensions below two"));
        }
    }
    if words.next().is_some() {
        return Err(XsfGridError::Invalid("dimensions"));
    }
    let count = shape
        .iter()
        .try_fold(1usize, |a, &n| a.checked_mul(n))
        .ok_or(XsfGridError::Limit)?;
    if count > limits.max_points_per_grid
        || total
            .checked_add(count)
            .is_none_or(|v| v > limits.max_total_points)
    {
        return Err(XsfGridError::Limit);
    }
    Ok((shape, count))
}
fn parse_grid(
    lines: &[&str],
    label: &str,
    block: &str,
    limits: XsfGridLimits,
    total: usize,
) -> Result<XsfGrid, XsfGridError> {
    if lines.len() < 5 {
        return Err(XsfGridError::Invalid("header"));
    }
    let (shape, count) = dimensions(lines[0], limits, total)?;
    let origin = triple(lines[1])?;
    let spans = [triple(lines[2])?, triple(lines[3])?, triple(lines[4])?];
    let axes = std::array::from_fn(|i| spans[i].map(|v| v / (shape[i] - 1) as f64));
    if axes.iter().flatten().any(|v| !v.is_finite()) {
        return Err(XsfGridError::Invalid("axes"));
    }
    let mut values = vec![0.; count];
    let mut index = 0;
    for line in &lines[5..] {
        for token in line.split_whitespace() {
            if index >= count {
                return Err(XsfGridError::Invalid("too many values"));
            }
            let value = crate::xsf::number(token, 0).map_err(|_| XsfGridError::Invalid("value"))?;
            let x = index % shape[0];
            let y = (index / shape[0]) % shape[1];
            let z = index / (shape[0] * shape[1]);
            values[(x * shape[1] + y) * shape[2] + z] = value;
            index += 1;
        }
    }
    if index != count {
        return Err(XsfGridError::Invalid("too few values"));
    }
    Ok(XsfGrid {
        block_label: block.into(),
        grid_label: label.into(),
        grid: VolumetricGrid {
            origin,
            axes,
            shape,
            values,
            atoms: vec![],
            units: GridUnits::Angstrom,
        },
    })
}

/// Extract standard `BEGIN_BLOCK_DATAGRID_3D` blocks. Atoms and animation
/// metadata remain in `record`; grids do not imply a particular frame or unit
/// for the sampled scalar. Multiple grids in one block must share geometry.
pub fn extract_xsf_grids(
    record: &XsfRecord,
    limits: XsfGridLimits,
) -> Result<Vec<XsfGrid>, XsfGridError> {
    let mut output: Vec<XsfGrid> = Vec::new();
    let mut total = 0usize;
    for raw in &record.blocks {
        let lines: Vec<_> = raw
            .iter()
            .map(|s| s.trim())
            .filter(|s| !s.is_empty() && !s.starts_with('#'))
            .collect();
        if lines
            .first()
            .is_none_or(|s| !s.eq_ignore_ascii_case("BEGIN_BLOCK_DATAGRID_3D"))
        {
            continue;
        }
        if lines.len() < 3
            || !lines
                .last()
                .unwrap()
                .eq_ignore_ascii_case("END_BLOCK_DATAGRID_3D")
        {
            return Err(XsfGridError::Invalid("block"));
        }
        let block = lines[1];
        if block.split_whitespace().count() != 1 {
            return Err(XsfGridError::Invalid("block label"));
        }
        let first = output.len();
        let mut at = 2;
        while at + 1 < lines.len() {
            let header = lines[at];
            if !header.to_ascii_uppercase().starts_with("BEGIN_DATAGRID_3D") {
                return Err(XsfGridError::Invalid("grid header"));
            }
            if output.len() >= limits.max_grids {
                return Err(XsfGridError::Limit);
            }
            let label = &header["BEGIN_DATAGRID_3D".len()..];
            if label.chars().any(char::is_whitespace) {
                return Err(XsfGridError::Invalid("grid label"));
            }
            at += 1;
            let start = at;
            while at < lines.len() && !lines[at].eq_ignore_ascii_case("END_DATAGRID_3D") {
                at += 1;
            }
            if at >= lines.len() {
                return Err(XsfGridError::Invalid("grid terminator"));
            }
            let grid = parse_grid(&lines[start..at], label, block, limits, total)?;
            if output.len() > first {
                let previous = &output[first].grid;
                if grid.grid.shape != previous.shape
                    || grid.grid.origin != previous.origin
                    || grid.grid.axes != previous.axes
                {
                    return Err(XsfGridError::Invalid("inconsistent block geometry"));
                }
            }
            total = total
                .checked_add(grid.grid.values.len())
                .ok_or(XsfGridError::Limit)?;
            output.push(grid);
            at += 1;
        }
        if output.len() == first {
            return Err(XsfGridError::Invalid("empty block"));
        }
    }
    Ok(output)
}
