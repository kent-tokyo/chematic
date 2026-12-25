//! Quaternion and matrix helpers, and the starting-pose tables.

// ------------------------------------------------- quaternions and matrices

pub(super) fn quat_to_matrix(q: &[f64; 7]) -> [f64; 12] {
    let (q0, q1, q2, q3) = (q[0], q[1], q[2], q[3]);
    let (sqw, sqx, sqy, sqz) = (q0 * q0, q1 * q1, q2 * q2, q3 * q3);
    let qxqy = q1 * q2;
    let qwqz = q0 * q3;
    let qxqz = q1 * q3;
    let qwqy = q0 * q2;
    let qyqz = q2 * q3;
    let qwqx = q0 * q1;
    [
        sqw + sqx - sqy - sqz,
        2.0 * (qxqy - qwqz),
        2.0 * (qxqz + qwqy),
        2.0 * (qxqy + qwqz),
        sqw - sqx + sqy - sqz,
        2.0 * (qyqz - qwqx),
        2.0 * (qxqz - qwqy),
        2.0 * (qyqz + qwqx),
        sqw - sqx - sqy + sqz,
        q[4],
        q[5],
        q[6],
    ]
}

pub(super) fn combine(t1: &[f64; 12], t2: &[f64; 12]) -> [f64; 12] {
    [
        t1[0] * t2[0] + t1[1] * t2[3] + t1[2] * t2[6],
        t1[0] * t2[1] + t1[1] * t2[4] + t1[2] * t2[7],
        t1[0] * t2[2] + t1[1] * t2[5] + t1[2] * t2[8],
        t1[3] * t2[0] + t1[4] * t2[3] + t1[5] * t2[6],
        t1[3] * t2[1] + t1[4] * t2[4] + t1[5] * t2[7],
        t1[3] * t2[2] + t1[4] * t2[5] + t1[5] * t2[8],
        t1[6] * t2[0] + t1[7] * t2[3] + t1[8] * t2[6],
        t1[6] * t2[1] + t1[7] * t2[4] + t1[8] * t2[7],
        t1[6] * t2[2] + t1[7] * t2[5] + t1[8] * t2[8],
        t1[0] * t2[9] + t1[1] * t2[10] + t1[2] * t2[11] + t1[9],
        t1[3] * t2[9] + t1[4] * t2[10] + t1[5] * t2[11] + t1[10],
        t1[6] * t2[9] + t1[7] * t2[10] + t1[8] * t2[11] + t1[11],
    ]
}

pub(super) fn matrix_to_quat(m: &[f64; 12]) -> [f64; 7] {
    let trace = 1.0 + m[0] + m[4] + m[8];
    let (qw, qx, qy, qz);
    if trace > 0.00001 {
        let s = 2.0 * trace.sqrt();
        qw = 0.25 * s;
        let si = 1.0 / s;
        qx = (m[7] - m[5]) * si;
        qy = (m[2] - m[6]) * si;
        qz = (m[3] - m[1]) * si;
    } else if m[0] > m[4] && m[0] > m[8] {
        let s = 2.0 * (1.0 + m[0] - m[4] - m[8]).sqrt();
        let si = 1.0 / s;
        qw = (m[7] - m[5]) * si;
        qx = 0.25 * s;
        qy = (m[3] + m[1]) * si;
        qz = (m[2] + m[6]) * si;
    } else if m[4] > m[8] {
        let s = 2.0 * (1.0 + m[4] - m[0] - m[8]).sqrt();
        let si = 1.0 / s;
        qw = (m[2] - m[6]) * si;
        qx = (m[3] + m[1]) * si;
        qy = 0.25 * s;
        qz = (m[7] + m[5]) * si;
    } else {
        let s = 2.0 * (1.0 + m[8] - m[0] - m[4]).sqrt();
        let si = 1.0 / s;
        qw = (m[3] - m[1]) * si;
        qx = (m[2] + m[6]) * si;
        qy = (m[7] + m[5]) * si;
        qz = 0.25 * s;
    }
    let s = 1.0 / (qw * qw + qx * qx + qy * qy + qz * qz).sqrt();
    [qw * s, qx * s, qy * s, qz * s, m[9], m[10], m[11]]
}

/// Eigenvalues of the steric inertia tensor (`VStericFrameRotation`), as
/// floats.
pub(super) fn steric_eigenvalues(coord: &[f32], n: usize) -> [f32; 3] {
    let mut it = [[0.0f64; 3]; 3];
    for i in 0..n {
        let (sx, sy, sz) = (
            f64::from(coord[i * 3]),
            f64::from(coord[i * 3 + 1]),
            f64::from(coord[i * 3 + 2]),
        );
        let (xx, yy, zz) = (sx * sx, sy * sy, sz * sz);
        if i == 0 {
            it[0][0] = yy + zz;
            it[1][1] = xx + zz;
            it[2][2] = xx + yy;
            it[0][1] = sx * sy;
            it[0][2] = sx * sz;
            it[1][2] = sy * sz;
        } else {
            it[0][0] += yy + zz;
            it[1][1] += xx + zz;
            it[2][2] += xx + yy;
            it[0][1] += sx * sy;
            it[0][2] += sx * sz;
            it[1][2] += sy * sz;
        }
    }
    let mut e = [it[0][0], it[1][1], it[2][2]];
    let conv = 0.000001;
    let thresh_val = 1.0 / (5.0 * 3.0 * 3.0);
    if n > 1 {
        let mut iter = 0u32;
        while iter < 50 {
            iter += 1;
            let sum = it[0][1].abs() + it[0][2].abs() + it[1][2].abs();
            if sum < conv {
                break;
            }
            let thresh = if 4 > iter { sum * thresh_val } else { 0.0 };
            for p in 0..2 {
                for q in (p + 1)..3 {
                    let g = 100.0 * it[p][q].abs();
                    if 4 < iter && g < conv {
                        it[p][q] = 0.0;
                    } else if thresh < it[p][q].abs() {
                        let t = if g < conv {
                            it[p][q] / (e[q] - e[p])
                        } else {
                            let theta = (e[q] - e[p]) / (2.0 * it[p][q]);
                            if 0.0 > theta {
                                -1.0 / ((1.0 + theta * theta).sqrt() - theta)
                            } else {
                                1.0 / ((1.0 + theta * theta).sqrt() + theta)
                            }
                        };
                        let c = 1.0 / (1.0 + t * t).sqrt();
                        let s = t * c;
                        let tau = s / (1.0 + c);
                        let tz = t * it[p][q];
                        it[p][q] = 0.0;
                        for r in 0..p {
                            let (g, h) = (it[r][p], it[r][q]);
                            it[r][p] = g - s * (h + g * tau);
                            it[r][q] = h + s * (g - h * tau);
                        }
                        for r in (p + 1)..q {
                            let (g, h) = (it[p][r], it[r][q]);
                            it[p][r] = g - s * (h + g * tau);
                            it[r][q] = h + s * (g - h * tau);
                        }
                        for r in (q + 1)..3 {
                            let (g, h) = (it[p][r], it[q][r]);
                            it[p][r] = g - s * (h + g * tau);
                            it[q][r] = h + s * (g - h * tau);
                        }
                        e[p] -= tz;
                        e[q] += tz;
                    }
                }
            }
        }
        if e[0] - e[1] > 0.0001 {
            e.swap(0, 1);
        }
        if e[1] - e[2] > 0.0001 {
            e.swap(1, 2);
            if e[0] - e[1] > 0.0001 {
                e.swap(0, 1);
            }
        }
    }
    [e[0] as f32, e[1] as f32, e[2] as f32]
}

/// `CalculateQrat`.
pub(super) fn qrat(ev: [f32; 3], threshold: f32) -> u32 {
    let mut d = [
        ev[1] + ev[2] - ev[0],
        ev[0] + ev[2] - ev[1],
        ev[0] + ev[1] - ev[2],
    ];
    d.sort_by(|a, b| b.partial_cmp(a).unwrap_or(std::cmp::Ordering::Equal));
    if d[1] > 0.0 {
        u32::from(threshold < d[1] / d[0]) + u32::from(threshold < d[2] / d[1])
    } else {
        1000
    }
}

// PubChem's rounded value, not FRAC_1_SQRT_2: the poses depend on it.
#[allow(clippy::approx_constant)]
pub(super) const QMVAL: f64 = 0.707106781187;
pub(super) const QROT1: f64 = 0.977659114061;
pub(super) const QROT: f64 = 0.210196709523;
pub(super) const DROT1: f64 = 0.911634686611;
pub(super) const DROT2: f64 = 0.411001457621;

pub(super) const QMATRIX: [[f64; 7]; 16] = [
    [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0],
    [QMVAL, -QMVAL, 0.0, 0.0, 0.0, 0.0, 0.0],
    [QMVAL, QMVAL, 0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, -QMVAL, QMVAL, 0.0, 0.0, 0.0],
    [0.0, 0.0, QMVAL, QMVAL, 0.0, 0.0, 0.0],
    [QMVAL, 0.0, 0.0, -QMVAL, 0.0, 0.0, 0.0],
    [0.0, QMVAL, QMVAL, 0.0, 0.0, 0.0, 0.0],
    [QMVAL, 0.0, 0.0, QMVAL, 0.0, 0.0, 0.0],
    [0.0, -QMVAL, QMVAL, 0.0, 0.0, 0.0, 0.0],
    [QMVAL, 0.0, QMVAL, 0.0, 0.0, 0.0, 0.0],
    [0.0, QMVAL, 0.0, QMVAL, 0.0, 0.0, 0.0],
    [0.0, -QMVAL, 0.0, QMVAL, 0.0, 0.0, 0.0],
    [QMVAL, 0.0, -QMVAL, 0.0, 0.0, 0.0, 0.0],
];

pub(super) const MATRIX: [[f64; 12]; 16] = [
    [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
    [1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0],
    [-1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
    [-1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0],
    [1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0],
    [1.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0],
    [
        -1.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0,
    ],
    [-1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
    [0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0],
    [0.0, -1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
    [
        0.0, -1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0,
    ],
    [0.0, 0.0, 1.0, 0.0, 1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 1.0, 0.0, -1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [
        0.0, 0.0, -1.0, 0.0, -1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0,
    ],
    [0.0, 0.0, -1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
];

pub(super) const PQMATRIX: [[[f64; 7]; 7]; 4] = [
    [
        [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        [QROT1, QROT, 0.0, 0.0, 0.0, 0.0, 0.0],
        [QROT1, -QROT, 0.0, 0.0, 0.0, 0.0, 0.0],
        [QROT1, 0.0, QROT, 0.0, 0.0, 0.0, 0.0],
        [QROT1, 0.0, -QROT, 0.0, 0.0, 0.0, 0.0],
        [QROT1, 0.0, 0.0, QROT, 0.0, 0.0, 0.0],
        [QROT1, 0.0, 0.0, -QROT, 0.0, 0.0, 0.0],
    ],
    [
        [0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        [QROT, QROT1, 0.0, 0.0, 0.0, 0.0, 0.0],
        [QROT, -QROT1, 0.0, 0.0, 0.0, 0.0, 0.0],
        [0.0, QROT1, QROT, 0.0, 0.0, 0.0, 0.0],
        [0.0, QROT1, -QROT, 0.0, 0.0, 0.0, 0.0],
        [0.0, QROT1, 0.0, QROT, 0.0, 0.0, 0.0],
        [0.0, QROT1, 0.0, -QROT, 0.0, 0.0, 0.0],
    ],
    [
        [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
        [QROT, 0.0, 0.0, QROT1, 0.0, 0.0, 0.0],
        [QROT, 0.0, 0.0, -QROT1, 0.0, 0.0, 0.0],
        [0.0, QROT, 0.0, QROT1, 0.0, 0.0, 0.0],
        [0.0, -QROT, 0.0, QROT1, 0.0, 0.0, 0.0],
        [0.0, 0.0, QROT, QROT1, 0.0, 0.0, 0.0],
        [0.0, 0.0, -QROT, QROT1, 0.0, 0.0, 0.0],
    ],
    [
        [0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0],
        [QROT, 0.0, QROT1, 0.0, 0.0, 0.0, 0.0],
        [QROT, 0.0, -QROT1, 0.0, 0.0, 0.0, 0.0],
        [0.0, QROT, QROT1, 0.0, 0.0, 0.0, 0.0],
        [0.0, -QROT, QROT1, 0.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, QROT1, QROT, 0.0, 0.0, 0.0],
        [0.0, 0.0, QROT1, -QROT, 0.0, 0.0, 0.0],
    ],
];

pub(super) const PMATRIX: [[[f64; 12]; 7]; 4] = [
    [
        [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
        [
            1.0, 0.0, 0.0, 0.0, DROT1, -DROT2, 0.0, DROT2, DROT1, 0.0, 0.0, 0.0,
        ],
        [
            1.0, 0.0, 0.0, 0.0, DROT1, DROT2, 0.0, -DROT2, DROT1, 0.0, 0.0, 0.0,
        ],
        [
            DROT1, 0.0, DROT2, 0.0, 1.0, 0.0, -DROT2, 0.0, DROT1, 0.0, 0.0, 0.0,
        ],
        [
            DROT1, 0.0, -DROT2, 0.0, 1.0, 0.0, DROT2, 0.0, DROT1, 0.0, 0.0, 0.0,
        ],
        [
            DROT1, -DROT2, 0.0, DROT2, DROT1, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0,
        ],
        [
            DROT1, DROT2, 0.0, -DROT2, DROT1, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0,
        ],
    ],
    [
        [1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0],
        [
            1.0, 0.0, 0.0, 0.0, -DROT1, -DROT2, 0.0, DROT2, -DROT1, 0.0, 0.0, 0.0,
        ],
        [
            1.0, 0.0, 0.0, 0.0, -DROT1, DROT2, 0.0, -DROT2, -DROT1, 0.0, 0.0, 0.0,
        ],
        [
            DROT1, DROT2, 0.0, DROT2, -DROT1, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0,
        ],
        [
            DROT1, -DROT2, 0.0, -DROT2, -DROT1, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0,
        ],
        [
            DROT1, 0.0, DROT2, 0.0, -1.0, 0.0, DROT2, 0.0, -DROT1, 0.0, 0.0, 0.0,
        ],
        [
            DROT1, 0.0, -DROT2, 0.0, -1.0, 0.0, -DROT2, 0.0, -DROT1, 0.0, 0.0, 0.0,
        ],
    ],
    [
        [-1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
        [
            -DROT1, -DROT2, 0.0, DROT2, -DROT1, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0,
        ],
        [
            -DROT1, DROT2, 0.0, -DROT2, -DROT1, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0,
        ],
        [
            -DROT1, 0.0, DROT2, 0.0, -1.0, 0.0, DROT2, 0.0, DROT1, 0.0, 0.0, 0.0,
        ],
        [
            -DROT1, 0.0, -DROT2, 0.0, -1.0, 0.0, -DROT2, 0.0, DROT1, 0.0, 0.0, 0.0,
        ],
        [
            -1.0, 0.0, 0.0, 0.0, -DROT1, DROT2, 0.0, DROT2, DROT1, 0.0, 0.0, 0.0,
        ],
        [
            -1.0, 0.0, 0.0, 0.0, -DROT1, -DROT2, 0.0, -DROT2, DROT1, 0.0, 0.0, 0.0,
        ],
    ],
    [
        [-1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0],
        [
            -DROT1, 0.0, DROT2, 0.0, 1.0, 0.0, -DROT2, 0.0, -DROT1, 0.0, 0.0, 0.0,
        ],
        [
            -DROT1, 0.0, -DROT2, 0.0, 1.0, 0.0, DROT2, 0.0, -DROT1, 0.0, 0.0, 0.0,
        ],
        [
            -DROT1, DROT2, 0.0, DROT2, DROT1, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0,
        ],
        [
            -DROT1, -DROT2, 0.0, -DROT2, DROT1, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0,
        ],
        [
            -1.0, 0.0, 0.0, 0.0, DROT1, DROT2, 0.0, DROT2, -DROT1, 0.0, 0.0, 0.0,
        ],
        [
            -1.0, 0.0, 0.0, 0.0, DROT1, -DROT2, 0.0, -DROT2, -DROT1, 0.0, 0.0, 0.0,
        ],
    ],
];
