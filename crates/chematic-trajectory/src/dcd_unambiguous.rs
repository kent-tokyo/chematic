//! Compare possible DCD cell interpretations without guessing the producer.
use super::{DcdCellConvention, DcdError, DcdFrame};

type Cell = [[f64; 3]; 3];

fn metric(cell: Cell) -> Result<Cell, DcdError> {
    let mut result = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            result[i][j] = (0..3).map(|k| cell[i][k] * cell[j][k]).sum();
            if !result[i][j].is_finite() {
                return Err(DcdError::Invalid("non-finite cell metric"));
            }
        }
    }
    Ok(result)
}

pub(super) fn resolve(frame: &DcdFrame) -> Result<Cell, DcdError> {
    let mut selected: Option<(Cell, Cell)> = None;
    for convention in [
        DcdCellConvention::Cosines,
        DcdCellConvention::Degrees,
        DcdCellConvention::CharmmShapeMatrix,
    ] {
        let Ok(Some(cell)) = frame.cell_matrix_with(convention) else {
            continue;
        };
        let gram = metric(cell)?;
        if let Some((_, reference)) = &selected {
            for i in 0..3 {
                for j in 0..3 {
                    let old: f64 = reference[i][j];
                    let scale = 1.0_f64.max(old.abs()).max(gram[i][j].abs());
                    if (old - gram[i][j]).abs() > 1e-10 * scale {
                        return Err(DcdError::Invalid("ambiguous cell convention"));
                    }
                }
            }
        } else {
            selected = Some((cell, gram));
        }
    }
    selected
        .map(|(cell, _)| cell)
        .ok_or(DcdError::Invalid("cell geometry under all conventions"))
}
