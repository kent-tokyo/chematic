//! XTC header refusals and single-byte corruption of compressed frames.
use chematic_trajectory::{
    Frame,
    xtc::{XtcError, XtcReader},
    xtc_write::{XtcWriteOptions, XtcWriter},
};

fn frame(n: usize) -> Frame {
    Frame {
        positions: (0..n)
            .map(|i| {
                [
                    i as f64 * 0.37,
                    (i % 3) as f64 * 0.21,
                    (i % 5) as f64 * 0.11,
                ]
            })
            .collect(),
        velocities: None,
        forces: None,
        cell: Some([[20., 0., 0.], [0., 21., 0.], [0., 0., 22.]]),
        time_ps: Some(1.0),
        step: Some(3),
    }
}

fn bytes(frames: &[Frame]) -> Vec<u8> {
    let options = XtcWriteOptions {
        precision: 1000.,
        max_atoms: 100,
        max_frames: 10,
        max_frame_bytes: 10000,
        max_total_bytes: 100000,
    };
    let mut w = XtcWriter::new(Vec::new(), options).unwrap();
    for f in frames {
        w.write_frame(f).unwrap();
    }
    w.into_inner()
}

fn first(data: &[u8]) -> Result<Frame, XtcError> {
    XtcReader::new(data, 1 << 20, 100, 10).next().unwrap()
}

fn put(data: &mut [u8], at: usize, v: i32) {
    data[at..at + 4].copy_from_slice(&v.to_be_bytes());
}

#[test]
fn header_refusals() {
    let raw = bytes(&[frame(2)]);
    let mut bad = raw.clone();
    put(&mut bad, 0, 1996);
    assert!(matches!(first(&bad), Err(XtcError::Invalid("magic"))));
    let mut bad = raw.clone();
    put(&mut bad, 4, 0);
    assert!(matches!(first(&bad), Err(XtcError::Limit)));
    let mut bad = raw.clone();
    bad[12..16].copy_from_slice(&f32::NAN.to_be_bytes());
    assert!(matches!(first(&bad), Err(XtcError::Invalid("time"))));
    let mut bad = raw.clone();
    bad[16..20].copy_from_slice(&f32::INFINITY.to_be_bytes());
    assert!(matches!(first(&bad), Err(XtcError::Invalid("cell"))));
    let mut bad = raw.clone();
    put(&mut bad, 52, 3);
    assert!(matches!(
        first(&bad),
        Err(XtcError::Invalid("coordinate count"))
    ));
    let mut bad = raw.clone();
    bad[56..60].copy_from_slice(&f32::NAN.to_be_bytes());
    assert!(matches!(first(&bad), Err(XtcError::Invalid("coordinate"))));
    let mut two = bytes(&[frame(2)]);
    two.extend(bytes(&[frame(3)]));
    let mut r = XtcReader::new(two.as_slice(), 1 << 20, 100, 10);
    assert!(r.next().unwrap().is_ok());
    assert!(matches!(r.next().unwrap(), Err(XtcError::AtomCountChanged)));
}

#[test]
fn every_single_byte_corruption_is_handled_without_panic() {
    let data = bytes(&[frame(40)]);
    let mut errors = 0;
    for at in 56..data.len() {
        for mask in [0x01u8, 0x80, 0xff] {
            let mut bad = data.clone();
            bad[at] ^= mask;
            let mut reader = XtcReader::new(bad.as_slice(), 1 << 20, 100, 10);
            if reader.next().is_some_and(|r| r.is_err()) {
                errors += 1;
            }
        }
    }
    assert!(errors > 0);
    // Truncation anywhere in the frame is an error, never a short frame.
    for len in 1..data.len() {
        let mut reader = XtcReader::new(&data[..len], 1 << 20, 100, 10);
        assert!(reader.next().is_none_or(|r| r.is_err()), "length {len}");
    }
}
