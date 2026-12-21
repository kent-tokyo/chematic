use super::{LpmdError, error};
use crate::numeric_token::{BoundedDecimalError, parse_bounded_decimal};
pub(super) fn number(token: &str) -> Result<f64, LpmdError> {
    parse_bounded_decimal(token).map_err(|e| {
        error(
            0,
            match e {
                BoundedDecimalError::Token => "invalid decimal or token exceeds 256 bytes",
                BoundedDecimalError::Parse => "invalid decimal",
                BoundedDecimalError::Range => "nonfinite or underflowed decimal",
            },
        )
    })
}
pub(super) fn valid_cell(cell: &[[String; 3]; 3]) -> Result<(), LpmdError> {
    let mut scaled = [[0f64; 3]; 3];
    for (i, row) in cell.iter().enumerate() {
        for (j, token) in row.iter().enumerate() {
            scaled[i][j] = number(token)?;
        }
        let max = scaled[i].iter().map(|v| v.abs()).fold(0., f64::max);
        if max == 0. {
            return Err(error(0, "zero cell vector"));
        }
        for value in &mut scaled[i] {
            *value /= max;
        }
    }
    let [a, b, c] = scaled;
    let determinant = a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0]);
    if determinant == 0. {
        return Err(error(0, "singular or numerically degenerate cell"));
    }
    Ok(())
}
