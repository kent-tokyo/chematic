//! Fixed-host streaming read measurement: `write|read trr|dcd PATH FRAMES ATOMS`.
use chematic_trajectory::{
    dcd::{DcdFrame, DcdReader},
    dcd_write::{DcdWriteOptions, DcdWriter},
    trr::{TrrFrame, TrrReader},
    trr_write::{Precision, TrrWriter},
};
use std::{
    env,
    fs::File,
    io::{BufReader, BufWriter, Write},
};

fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 6, "write|read trr|dcd PATH FRAMES ATOMS");
    let frames: usize = args[4].parse().unwrap();
    let atoms: usize = args[5].parse().unwrap();
    assert!((1..=100_000).contains(&frames) && (1..=100_000).contains(&atoms));
    match (args[1].as_str(), args[2].as_str()) {
        ("write", "trr") => {
            let output = BufWriter::new(File::create(&args[3]).unwrap());
            let mut writer = TrrWriter::new(
                output,
                Precision::Single,
                atoms,
                frames,
                16_000_000,
                u64::MAX,
            );
            let positions = (0..atoms)
                .map(|i| [i as f64 * 0.013, i as f64 * 0.021, i as f64 * 0.037])
                .collect();
            let mut frame = TrrFrame {
                positions: Some(positions),
                velocities: None,
                forces: None,
                cell: None,
                virial: None,
                pressure: None,
                step: 0,
                time_ps: 0.,
                lambda: 0.,
            };
            for step in 0..frames {
                frame.step = step as i32;
                frame.time_ps = step as f64;
                writer.write_frame(&frame).unwrap();
            }
            writer.into_inner().flush().unwrap();
        }
        ("write", "dcd") => {
            let output = BufWriter::new(File::create(&args[3]).unwrap());
            let options = DcdWriteOptions {
                atoms,
                expected_frames: frames,
                has_cell: false,
                first_step: 0,
                stride: 1,
                delta_akma: 1.,
                max_atoms: atoms,
                max_frames: frames,
                max_frame_bytes: 16_000_000,
            };
            let mut writer = DcdWriter::new(output, options).unwrap();
            let positions = (0..atoms)
                .map(|i| [i as f64 * 0.013, i as f64 * 0.021, i as f64 * 0.037])
                .collect();
            let frame = DcdFrame {
                positions,
                raw_cell: None,
            };
            for _ in 0..frames {
                writer.write_frame(&frame).unwrap();
            }
            writer.finish().unwrap().flush().unwrap();
        }
        ("read", format @ ("trr" | "dcd")) => {
            let file = File::open(&args[3]).unwrap();
            let size = file.metadata().unwrap().len();
            let mut count = 0usize;
            let mut checksum = 0.;
            if format == "trr" {
                for frame in TrrReader::new(BufReader::new(file), size, atoms, frames) {
                    let frame = frame.unwrap();
                    let positions = frame.positions.unwrap();
                    assert_eq!(positions.len(), atoms);
                    checksum += positions[atoms - 1][0];
                    count += 1;
                }
            } else {
                for frame in DcdReader::new(BufReader::new(file), size, atoms, frames).unwrap() {
                    let frame = frame.unwrap();
                    assert_eq!(frame.positions.len(), atoms);
                    checksum += frame.positions[atoms - 1][0];
                    count += 1;
                }
            }
            assert_eq!(count, frames);
            println!(
                "format={format} frames={count} atoms={atoms} bytes={size} checksum={checksum:.3}"
            );
        }
        _ => panic!("expected write|read trr|dcd"),
    }
}
