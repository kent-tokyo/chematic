//! Internal Cartesian vector operations with their original evaluation order.

use chematic_ff::rdkit_fp::fmadd;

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

// `RDGeom::Point3D::crossProduct` with its signed-zero behavior and, on
// targets whose RDKit wheel contracts multiply-adds, its fused arithmetic.
#[inline]
pub(crate) fn cross_rdkit(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        fmadd(a[1], b[2], -(a[2] * b[1])),
        fmadd(-a[0], b[2], a[2] * b[0]),
        fmadd(a[0], b[1], -(a[1] * b[0])),
    ]
}

// `RDGeom::Point3D::dotProduct`: `x * o.x + y * o.y + z * o.z`.
#[inline]
pub(crate) fn dot_rdkit(a: [f64; 3], b: [f64; 3]) -> f64 {
    fmadd(a[2], b[2], fmadd(a[0], b[0], a[1] * b[1]))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn operations_preserve_arithmetic_and_signed_zero() {
        let vectors = [[0.0, -0.0, 0.0], [1.0, -2.0, 3.0], [-4.5, 2.25, -8.0]];
        for a in vectors {
            for b in vectors {
                assert_eq!(
                    sub(a, b).map(f64::to_bits),
                    std::array::from_fn::<_, 3, _>(|i| a[i] - b[i]).map(f64::to_bits)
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
                    cross_rdkit(a, b).map(f64::to_bits),
                    [
                        fmadd(a[1], b[2], -(a[2] * b[1])),
                        fmadd(-a[0], b[2], a[2] * b[0]),
                        fmadd(a[0], b[1], -(a[1] * b[0]))
                    ]
                    .map(f64::to_bits)
                );
                assert_eq!(
                    dot_rdkit(a, b).to_bits(),
                    fmadd(a[2], b[2], fmadd(a[0], b[0], a[1] * b[1])).to_bits()
                );
            }
        }
    }
}
