//! Cartesian vector operations shared by force-field calculations.

#[inline]
pub(crate) fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    let dz = a[2] - b[2];
    (dx * dx + dy * dy + dz * dz).sqrt()
}

#[inline]
pub(crate) fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
pub(crate) fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
pub(crate) fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
pub(crate) fn scale(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn operations_keep_original_results_and_signed_zero() {
        let vectors = [[0.0, -0.0, 0.0], [1.0, -2.0, 3.0], [-4.5, 2.25, -8.0]];
        for a in vectors {
            for b in vectors {
                assert_eq!(
                    sub(a, b).map(f64::to_bits),
                    [a[0] - b[0], a[1] - b[1], a[2] - b[2]].map(f64::to_bits)
                );
                assert_eq!(
                    dot(a, b).to_bits(),
                    (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]).to_bits()
                );
                assert_eq!(
                    cross(a, b).map(f64::to_bits),
                    [
                        a[1] * b[2] - a[2] * b[1],
                        a[2] * b[0] - a[0] * b[2],
                        a[0] * b[1] - a[1] * b[0]
                    ]
                    .map(f64::to_bits)
                );
                let (dx, dy, dz) = (a[0] - b[0], a[1] - b[1], a[2] - b[2]);
                assert_eq!(
                    dist(a, b).to_bits(),
                    (dx * dx + dy * dy + dz * dz).sqrt().to_bits()
                );
                assert_eq!(
                    scale(a, b[0]).map(f64::to_bits),
                    [a[0] * b[0], a[1] * b[0], a[2] * b[0]].map(f64::to_bits)
                );
            }
        }
    }
}
