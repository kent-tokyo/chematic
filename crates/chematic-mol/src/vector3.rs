//! Internal vector operations for molecular format geometry.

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
pub(crate) fn distance(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vector_operations_preserve_values_and_signed_zero() {
        let vectors = [
            [0.0, -0.0, 0.0],
            [1.0, -2.0, 3.0],
            [-4.5, 2.25, -8.0],
            [1e200, -1e-200, 0.0],
        ];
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
                assert_eq!(
                    distance(&a, &b).to_bits(),
                    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2))
                        .sqrt()
                        .to_bits()
                );
            }
        }
    }
}
