//! Regression fixtures from chemfiles/tests-data, CC0. See fixture provenance.
use chematic_trajectory::dcd::{DcdCellConvention, DcdReader};
use chematic_trajectory::xtc::XtcReader;

#[test]
fn xtc_large_quantized_coordinates_are_not_rounded_to_f32() {
    let bytes = include_bytes!("fixtures/chemfiles-large-diff.xtc");
    let frames: Vec<_> = XtcReader::new(&bytes[..], bytes.len() as u64, 10, 4)
        .map(Result::unwrap)
        .collect();
    assert_eq!(frames.len(), 4);
    // In frame 0 the XTC header stores precision 1000 / nm and x max
    // 1_677_721_600. The last atom is the max: x = 16_777_216 Å.
    assert_eq!(frames[0].positions[9], [16_777_216.0, 0.0, 0.0]);
    assert_eq!(frames[1].positions[9], [0.0, 16_777_216.0, 0.0]);
    assert_eq!(frames[2].positions[9], [0.0, 0.0, 16_777_216.0]);
    assert_eq!(frames[3].positions[9], [16_777_216.0; 3]);
}

#[test]
fn charmm_matrix_fixture_requires_explicit_convention() {
    let bytes = include_bytes!("fixtures/chemfiles-charmm-matrix.dcd");
    let mut reader = DcdReader::new(&bytes[..], bytes.len() as u64, 100, 10).unwrap();
    let frame = reader.next().unwrap().unwrap();
    let cell = frame
        .cell_matrix_with(DcdCellConvention::CharmmShapeMatrix)
        .unwrap()
        .unwrap();
    // Cell Gram matrix from chemfiles 0.10.4, checked against its fixture's
    // documented CHARMM matrix encoding. The matrix itself is symmetric.
    let expected = [
        [17.301321709808025, -5.149387249846094, 4.396212825366265],
        [-5.149387249846094, 22.559657800947594, -4.376162113588256],
        [4.396212825366265, -4.376162113588256, 121.0020517045252],
    ];
    for i in 0..3 {
        for j in 0..3 {
            let gram = (0..3).map(|k| cell[i][k] * cell[j][k]).sum::<f64>();
            assert!((gram - expected[i][j]).abs() < 1e-9);
        }
    }
    // The per-frame value heuristic cannot uniquely infer the format here.
    let auto = frame
        .cell_matrix_with(DcdCellConvention::Auto)
        .unwrap()
        .unwrap();
    let mut max_difference = 0.0_f64;
    for i in 0..3 {
        for j in 0..3 {
            let gram = (0..3).map(|k| auto[i][k] * auto[j][k]).sum::<f64>();
            max_difference = max_difference.max((gram - expected[i][j]).abs());
        }
    }
    assert!(max_difference > 1.0);
}
