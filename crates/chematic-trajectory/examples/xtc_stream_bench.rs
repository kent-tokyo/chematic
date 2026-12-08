//! Generate or scan a deterministic XTC stream without retaining the trajectory.
//! Arguments: `write|read FILE FRAMES ATOMS`. For fixed-host measurements only.
use chematic_trajectory::{
    Frame,
    xtc::XtcReader,
    xtc_write::{XtcWriteOptions, XtcWriter},
};
use std::{
    env,
    fs::File,
    io::{BufReader, BufWriter, Write},
};

fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 5, "write|read FILE FRAMES ATOMS");
    let frames: usize = args[3].parse().unwrap();
    let atoms: usize = args[4].parse().unwrap();
    assert!(frames > 0 && frames <= i32::MAX as usize && (10..=100_000).contains(&atoms));
    match args[1].as_str() {
        "write" => {
            let output = BufWriter::new(File::create(&args[2]).unwrap());
            let options = XtcWriteOptions {
                precision: 1000.,
                max_atoms: atoms,
                max_frames: frames,
                max_frame_bytes: 16_000_000,
                max_total_bytes: u64::MAX,
            };
            let mut writer = XtcWriter::new(output, options).unwrap();
            let positions = (0..atoms)
                .map(|i| [i as f64 * 0.013, i as f64 * 0.021, i as f64 * 0.037])
                .collect();
            let mut frame = Frame {
                positions,
                velocities: None,
                forces: None,
                cell: Some([[100., 0., 0.], [0., 100., 0.], [0., 0., 100.]]),
                time_ps: Some(0.),
                step: Some(0),
            };
            for step in 0..frames {
                frame.time_ps = Some(step as f64);
                frame.step = Some(step as i64);
                writer.write_frame(&frame).unwrap();
            }
            writer.into_inner().flush().unwrap();
        }
        "read" => {
            let file = File::open(&args[2]).unwrap();
            let size = file.metadata().unwrap().len();
            let reader = XtcReader::new(BufReader::new(file), size, atoms, frames);
            let mut count = 0usize;
            let mut checksum = 0.0;
            for frame in reader {
                let frame = frame.unwrap();
                assert_eq!(frame.positions.len(), atoms);
                checksum += frame.positions[atoms - 1][0];
                count += 1;
            }
            assert_eq!(count, frames);
            println!("frames={count} atoms={atoms} bytes={size} checksum={checksum:.3}");
        }
        _ => panic!("expected write or read"),
    }
}
