use chematic_mol::{GroFrame, GroParseLimits, parse_gro};
use chematic_trajectory::Frame;
use chematic_trajectory::gro::GroTrajectoryReader;
use chematic_trajectory::gro_write::{GroTrajectoryWriter, GroWriteError};
use std::io::{self, Cursor, Write};

fn fixture() -> GroFrame {
    parse_gro(concat!(
        "example t= 1.0\n2\n",
        "    1SOL     OW    1   0.100   0.200   0.300  0.1000 -0.2000  0.3000\n",
        "    1SOL    HW1    2   0.400   0.500   0.600  0.4000 -0.5000  0.6000\n",
        "2.0 2.2 3.0 0.1 0.0 0.0 0.2 0.0 0.0\n"
    ))
    .unwrap()
}

fn writer() -> GroTrajectoryWriter<Vec<u8>> {
    GroTrajectoryWriter::new(Vec::new(), GroParseLimits::default(), 3, 10_000, 2).unwrap()
}

#[test]
fn gro_writer_roundtrips_multiple_frames_labels_velocity_and_triclinic_cell() {
    let first = fixture();
    let mut second = first.clone();
    second.title = "next".into();
    second.atoms[0].position_nm[0] = -0.125;
    second.atoms[0].velocity_nm_per_ps.as_mut().unwrap()[1] = 0.1234;
    let mut output = writer();
    output.write_frame(&first).unwrap();
    output.write_frame(&second).unwrap();
    assert!(matches!(
        output.write_frame(&second),
        Err(GroWriteError::Limit)
    ));
    let bytes = output.into_inner();
    let mut input = GroTrajectoryReader::new(
        Cursor::new(&bytes),
        GroParseLimits::default(),
        bytes.len() as u64,
        2,
    );
    let a = input.next().unwrap().unwrap();
    let b = input.next().unwrap().unwrap();
    assert_eq!(a.source.atoms, first.atoms);
    assert_eq!(b.source.atoms, second.atoms);
    assert_eq!(a.source.box_vectors_nm, first.box_vectors_nm);
    assert_eq!(b.frame.positions[0], [-1.25, 2.0, 3.0]);
    assert_eq!(b.frame.velocities.unwrap()[0][1], 1.234);
    assert_eq!(b.source.title, "next");
    assert!(input.next().is_none());
}

#[test]
fn gro_writer_rejects_invalid_metadata_without_writing_a_partial_frame() {
    let frame = fixture();
    let mut output = writer();
    output.write_frame(&frame).unwrap();
    let mut invalid = frame.clone();
    invalid.atoms[1].velocity_nm_per_ps = None;
    assert!(matches!(
        output.write_frame(&invalid),
        Err(GroWriteError::Invalid("partial velocities"))
    ));
    invalid = frame.clone();
    invalid.box_vectors_nm[0][0] = 5.0;
    assert!(matches!(
        output.write_frame(&invalid),
        Err(GroWriteError::Invalid("inconsistent box"))
    ));
    invalid = frame.clone();
    invalid.atoms[0].atom_name = "N".into();
    assert!(matches!(
        output.write_frame(&invalid),
        Err(GroWriteError::IdentityChanged)
    ));
    invalid = frame.clone();
    invalid.atoms[0].position_nm[0] = f64::NAN;
    assert!(matches!(
        output.write_frame(&invalid),
        Err(GroWriteError::Invalid("nonfinite number"))
    ));
    invalid = frame.clone();
    invalid.atoms[0].position_nm[0] = 10_000.0;
    assert!(matches!(
        output.write_frame(&invalid),
        Err(GroWriteError::Invalid("number exceeds field width"))
    ));
    invalid = frame.clone();
    invalid.atoms[0].element = Some(chematic_core::Element::O);
    assert!(matches!(
        output.write_frame(&invalid),
        Err(GroWriteError::Invalid("atom labels or element"))
    ));
    invalid = frame.clone();
    invalid.title.push('\n');
    assert!(matches!(
        output.write_frame(&invalid),
        Err(GroWriteError::Invalid("title"))
    ));
    output.write_frame(&frame).unwrap();
    let bytes = output.into_inner();
    let mut input = GroTrajectoryReader::new(
        Cursor::new(&bytes),
        GroParseLimits::default(),
        bytes.len() as u64,
        2,
    );
    assert!(input.next().unwrap().is_ok());
    assert!(input.next().unwrap().is_ok());
    assert!(input.next().is_none());
}

struct BrokenWriter {
    written: usize,
}
impl Write for BrokenWriter {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        if self.written > 0 {
            return Err(io::Error::other("injected"));
        }
        let n = bytes.len().min(10);
        self.written += n;
        Ok(n)
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

#[test]
fn gro_writer_disables_itself_after_io_failure() {
    let mut writer = GroTrajectoryWriter::new(
        BrokenWriter { written: 0 },
        GroParseLimits::default(),
        3,
        10_000,
        2,
    )
    .unwrap();
    assert!(matches!(
        writer.write_frame(&fixture()),
        Err(GroWriteError::Io(_))
    ));
    assert!(matches!(
        writer.write_frame(&fixture()),
        Err(GroWriteError::Failed)
    ));
}

#[test]
fn gro_writer_respects_exact_byte_limits_and_precision() {
    let frame = fixture();
    let mut standard = writer();
    standard.write_frame(&frame).unwrap();
    let expected = standard.into_inner();
    let limits = GroParseLimits {
        max_input_bytes: expected.len(),
        ..GroParseLimits::default()
    };
    let mut exact =
        GroTrajectoryWriter::new(Vec::new(), limits, 3, expected.len() as u64, 1).unwrap();
    exact.write_frame(&frame).unwrap();
    assert_eq!(exact.into_inner(), expected);
    let mut limited =
        GroTrajectoryWriter::new(Vec::new(), limits, 3, expected.len() as u64 - 1, 1).unwrap();
    assert!(matches!(
        limited.write_frame(&frame),
        Err(GroWriteError::Limit)
    ));
    assert!(limited.into_inner().is_empty());
    let too_small = GroParseLimits {
        max_input_bytes: expected.len() - 1,
        ..limits
    };
    let mut limited = GroTrajectoryWriter::new(Vec::new(), too_small, 3, 10_000, 1).unwrap();
    assert!(matches!(
        limited.write_frame(&frame),
        Err(GroWriteError::Limit)
    ));
    assert!(GroTrajectoryWriter::new(Vec::new(), limits, 0, 1000, 1).is_err());
    assert!(GroTrajectoryWriter::new(Vec::new(), limits, 10, 1000, 1).is_err());
}

#[test]
fn gro_writer_rounds_at_requested_precision_and_preserves_absent_box() {
    let mut frame = fixture();
    for atom in &mut frame.atoms {
        atom.velocity_nm_per_ps = None;
    }
    frame.atoms[0].position_nm[0] = 0.123_456_78;
    frame.box_values_nm = vec![0.0; 3];
    frame.box_vectors_nm = [[0.0; 3]; 3];
    let mut output =
        GroTrajectoryWriter::new(Vec::new(), GroParseLimits::default(), 6, 10_000, 1).unwrap();
    output.write_frame(&frame).unwrap();
    let bytes = output.into_inner();
    let actual = GroTrajectoryReader::new(
        Cursor::new(&bytes),
        GroParseLimits::default(),
        bytes.len() as u64,
        1,
    )
    .next()
    .unwrap()
    .unwrap();
    assert!((actual.source.atoms[0].position_nm[0] - 0.123457).abs() < 1e-12);
    assert_eq!(actual.frame.cell, None);
    assert_eq!(actual.frame.velocities, None);
}

#[test]
fn gro_projected_writer_converts_units_and_refuses_unrepresentable_fields() {
    let template = fixture();
    let geometry = Frame {
        positions: vec![[1.25, 2.0, 3.0], [4.0, 5.0, 6.0]],
        velocities: Some(vec![[1.0, -2.0, 3.0], [4.0, -5.0, 6.0]]),
        forces: None,
        cell: Some([[20.0, 1.0, 0.0], [0.0, 22.0, 2.0], [0.0, 0.0, 30.0]]),
        time_ps: None,
        step: None,
    };
    let mut output = writer();
    let mut invalid = geometry.clone();
    invalid.forces = Some(vec![[0.0; 3]; 2]);
    assert!(matches!(
        output.write_projected(&template, &invalid),
        Err(GroWriteError::Invalid(
            "forces, time or step are not encoded"
        ))
    ));
    invalid = geometry.clone();
    invalid.time_ps = Some(1.0);
    assert!(output.write_projected(&template, &invalid).is_err());
    invalid = geometry.clone();
    invalid.positions.pop();
    assert!(matches!(
        output.write_projected(&template, &invalid),
        Err(GroWriteError::Invalid("atom count mismatch"))
    ));
    output.write_projected(&template, &geometry).unwrap();
    let bytes = output.into_inner();
    let result = GroTrajectoryReader::new(
        Cursor::new(&bytes),
        GroParseLimits::default(),
        bytes.len() as u64,
        1,
    )
    .next()
    .unwrap()
    .unwrap();
    assert_eq!(result.source.title, template.title);
    assert_eq!(result.frame.positions, geometry.positions);
    assert_eq!(result.frame.velocities, geometry.velocities);
    assert_eq!(result.frame.cell, geometry.cell);
}
