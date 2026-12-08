use chematic_mol::GroParseLimits;
use chematic_trajectory::gro::{GroTrajectoryError, GroTrajectoryReader};
use std::io::Cursor;

fn atom(name: &str, id: u32, x: f64, velocity: bool) -> String {
    let mut row = format!(
        "{:5}{:<5}{:>5}{:5}{:8.3}{:8.3}{:8.3}",
        1, "SOL", name, id, x, 0., 0.
    );
    if velocity {
        row.push_str(&format!("{:8.4}{:8.4}{:8.4}", 0.2, 0., 0.));
    }
    row
}
fn frame(name: &str, velocity: bool) -> String {
    format!(
        "frame\n2\n{}\n{}\n1.0 2.0 3.0\n",
        atom(name, 1, 0.1, velocity),
        atom("H", 2, 0.2, velocity)
    )
}
fn reader(text: &str, frames: usize, bytes: u64) -> GroTrajectoryReader<Cursor<&[u8]>> {
    GroTrajectoryReader::new(
        Cursor::new(text.as_bytes()),
        GroParseLimits::default(),
        bytes,
        frames,
    )
}

#[test]
fn streams_multiframe_units_velocities_and_source() {
    let text = frame("O", true) + &frame("O", true);
    let mut frames = reader(&text, 2, text.len() as u64);
    let first = frames.next().unwrap().unwrap();
    assert_eq!(first.frame.positions, [[1., 0., 0.], [2., 0., 0.]]);
    assert_eq!(
        first.frame.velocities.unwrap(),
        [[2., 0., 0.], [2., 0., 0.]]
    );
    assert_eq!(
        first.frame.cell.unwrap(),
        [[10., 0., 0.], [0., 20., 0.], [0., 0., 30.]]
    );
    assert!(first.frame.time_ps.is_none());
    assert_eq!(first.source.atoms[0].atom_name, "O");
    assert!(frames.next().unwrap().is_ok());
    assert!(frames.next().is_none());
}

#[test]
fn rejects_corruption_changed_identity_and_budgets() {
    let first = frame("O", false);
    let text = first.clone() + &frame("N", false);
    let mut frames = reader(&text, 3, text.len() as u64);
    assert!(frames.next().unwrap().is_ok());
    assert!(matches!(
        frames.next().unwrap(),
        Err(GroTrajectoryError::IdentityChanged)
    ));
    assert!(frames.next().is_none());
    let mut limited = reader(&text, 1, text.len() as u64);
    assert!(limited.next().unwrap().is_ok());
    assert!(matches!(
        limited.next().unwrap(),
        Err(GroTrajectoryError::Limit)
    ));
    assert!(reader(&first, 2, 3).next().unwrap().is_err());
    assert!(
        reader(&first[..first.len() - 10], 2, 1000)
            .next()
            .unwrap()
            .is_err()
    );
    let partial = format!(
        "frame\n2\n{}\n{}\n1 1 1\n",
        atom("O", 1, 0.1, true),
        atom("H", 2, 0.2, false)
    );
    assert!(matches!(
        reader(&partial, 2, 1000).next().unwrap(),
        Err(GroTrajectoryError::PartialVelocities)
    ));
}

#[test]
fn zero_box_and_line_endings_are_explicit() {
    let text = format!("frame\r\n1\r\n{}\r\n0 0 0", atom("O", 1, 0.1, false));
    let mut frames = reader(&text, 1, text.len() as u64);
    assert!(frames.next().unwrap().unwrap().frame.cell.is_none());
    assert!(frames.next().is_none());
}

fn limited(text: &str, limits: GroParseLimits, bytes: u64) -> GroTrajectoryReader<Cursor<&[u8]>> {
    GroTrajectoryReader::new(Cursor::new(text.as_bytes()), limits, bytes, 10)
}

#[test]
fn byte_line_and_count_budgets_are_refused() {
    let text = frame("O", false);
    // Budget ends exactly after the title line: the next read has none left.
    let title = "frame\n".len() as u64;
    let mut r = reader(&text, 10, title);
    assert!(matches!(r.next().unwrap(), Err(GroTrajectoryError::Limit)));
    // Budget ends inside a line.
    let mut r = reader(&text, 10, title + 1);
    assert!(matches!(r.next().unwrap(), Err(GroTrajectoryError::Limit)));
    // A line longer than the parser limit, with more input after it.
    let short = GroParseLimits {
        max_line_len: 8,
        ..GroParseLimits::default()
    };
    let mut r = limited("frame\n2\n0123456789abcdef\n", short, 4096);
    assert!(matches!(r.next().unwrap(), Err(GroTrajectoryError::Limit)));
    let mut r = reader("frame\n0\n", 10, 4096);
    assert!(matches!(r.next().unwrap(), Err(GroTrajectoryError::Limit)));
    let tiny = GroParseLimits {
        max_input_bytes: 6,
        ..GroParseLimits::default()
    };
    let mut r = limited(&text, tiny, 4096);
    assert!(matches!(r.next().unwrap(), Err(GroTrajectoryError::Limit)));
    let small = GroParseLimits {
        max_input_bytes: 12,
        ..GroParseLimits::default()
    };
    let mut r = limited(&text, small, 4096);
    assert!(matches!(r.next().unwrap(), Err(GroTrajectoryError::Limit)));
}

#[test]
fn singular_and_overflowing_boxes_are_refused() {
    let base = |box_line: &str| {
        format!(
            "frame\n2\n{}\n{}\n{box_line}\n",
            atom("O", 1, 0.1, false),
            atom("H", 2, 0.2, false)
        )
    };
    let singular = base("1.0 0.0 0.0");
    let mut r = reader(&singular, 10, 4096);
    assert!(matches!(
        r.next().unwrap(),
        Err(GroTrajectoryError::InvalidCell)
    ));
    let huge = base("1e308 1e308 1e308");
    let mut r = reader(&huge, 10, 4096);
    assert!(r.next().unwrap().is_err());
    let mut r = reader("frame\n", 10, 4096);
    assert!(matches!(
        r.next().unwrap(),
        Err(GroTrajectoryError::Truncated)
    ));
}
