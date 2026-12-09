//! Large-file trajectory measurement with moving coordinates.
//!
//! `write xtc|trr|dcd PATH FRAMES ATOMS` writes a deterministic random walk of
//! atoms on a 3 Å lattice in an orthogonal box (0.05 Å RMS step per axis), so
//! that XTC compression sees changing, non-repeating coordinates.
//! `read xtc|trr|dcd PATH FRAMES ATOMS` scans all frames sequentially.
//! `seek xtc|trr|dcd PATH FRAMES ATOMS READS` builds a frame index and then
//! reads `READS` pseudo-random frames, printing both phase times.
//! For fixed-host measurements only.
use chematic_trajectory::{
    Frame,
    dcd::{DcdFrame, DcdReader},
    dcd_index::DcdIndex,
    dcd_write::{DcdWriteOptions, DcdWriter},
    trr::{TrrFrame, TrrReader},
    trr_index::TrrIndex,
    trr_write::{Precision, TrrWriter},
    xtc::XtcReader,
    xtc_index::XtcIndex,
    xtc_write::{XtcWriteOptions, XtcWriter},
};
use std::{
    env,
    fs::File,
    io::{BufReader, BufWriter, Write},
    time::Instant,
};

struct Walk {
    state: u64,
    positions: Vec<[f64; 3]>,
    side: f64,
}

impl Walk {
    fn new(atoms: usize) -> Self {
        let per_side = (atoms as f64).cbrt().ceil() as usize;
        let positions = (0..atoms)
            .map(|i| {
                let (x, y, z) = (
                    i % per_side,
                    (i / per_side) % per_side,
                    i / per_side / per_side,
                );
                [x as f64 * 3., y as f64 * 3., z as f64 * 3.]
            })
            .collect();
        Self {
            state: 0x9e37_79b9_7f4a_7c15,
            positions,
            side: per_side as f64 * 3.,
        }
    }
    fn uniform(&mut self) -> f64 {
        self.state ^= self.state << 13;
        self.state ^= self.state >> 7;
        self.state ^= self.state << 17;
        (self.state >> 11) as f64 / (1u64 << 53) as f64
    }
    fn step(&mut self) {
        // Triangular step on [-0.1225, 0.1225] Å with 0.05 Å standard deviation.
        for i in 0..self.positions.len() {
            for axis in 0..3 {
                let delta = (self.uniform() + self.uniform() - 1.) * 0.1225;
                let value = self.positions[i][axis] + delta;
                self.positions[i][axis] = value.rem_euclid(self.side);
            }
        }
    }
    fn cell(&self) -> [[f64; 3]; 3] {
        [
            [self.side, 0., 0.],
            [0., self.side, 0.],
            [0., 0., self.side],
        ]
    }
}

fn write(format: &str, path: &str, frames: usize, atoms: usize) {
    let output = BufWriter::new(File::create(path).unwrap());
    let mut walk = Walk::new(atoms);
    match format {
        "xtc" => {
            let options = XtcWriteOptions {
                precision: 1000.,
                max_atoms: atoms,
                max_frames: frames,
                max_frame_bytes: 64_000_000,
                max_total_bytes: u64::MAX,
            };
            let mut writer = XtcWriter::new(output, options).unwrap();
            for step in 0..frames {
                walk.step();
                let frame = Frame {
                    positions: walk.positions.clone(),
                    velocities: None,
                    forces: None,
                    cell: Some(walk.cell()),
                    time_ps: Some(step as f64),
                    step: Some(step as i64),
                };
                writer.write_frame(&frame).unwrap();
            }
            writer.into_inner().flush().unwrap();
        }
        "trr" => {
            let mut writer = TrrWriter::new(
                output,
                Precision::Single,
                atoms,
                frames,
                64_000_000,
                u64::MAX,
            );
            for step in 0..frames {
                walk.step();
                let frame = TrrFrame {
                    positions: Some(walk.positions.clone()),
                    velocities: None,
                    forces: None,
                    cell: Some(walk.cell()),
                    virial: None,
                    pressure: None,
                    step: step as i32,
                    time_ps: step as f64,
                    lambda: 0.,
                };
                writer.write_frame(&frame).unwrap();
            }
            writer.into_inner().flush().unwrap();
        }
        "dcd" => {
            let options = DcdWriteOptions {
                atoms,
                expected_frames: frames,
                has_cell: false,
                first_step: 0,
                stride: 1,
                delta_akma: 1.,
                max_atoms: atoms,
                max_frames: frames,
                max_frame_bytes: 64_000_000,
            };
            let mut writer = DcdWriter::new(output, options).unwrap();
            for _ in 0..frames {
                walk.step();
                let frame = DcdFrame {
                    positions: walk.positions.clone(),
                    raw_cell: None,
                };
                writer.write_frame(&frame).unwrap();
            }
            writer.finish().unwrap().flush().unwrap();
        }
        _ => panic!("expected xtc, trr or dcd"),
    }
}

fn read(format: &str, path: &str, frames: usize, atoms: usize) -> (usize, f64) {
    let file = File::open(path).unwrap();
    let size = file.metadata().unwrap().len();
    let input = BufReader::with_capacity(1 << 20, file);
    let last = |p: &[[f64; 3]]| p[p.len() - 1][0];
    let mut count = 0;
    let mut checksum = 0.;
    match format {
        "xtc" => {
            for frame in XtcReader::new(input, size, atoms, frames) {
                checksum += last(&frame.unwrap().positions);
                count += 1;
            }
        }
        "trr" => {
            for frame in TrrReader::new(input, size, atoms, frames) {
                checksum += last(&frame.unwrap().positions.unwrap());
                count += 1;
            }
        }
        "dcd" => {
            for frame in DcdReader::new(input, size, atoms, frames).unwrap() {
                checksum += last(&frame.unwrap().positions);
                count += 1;
            }
        }
        _ => panic!("expected xtc, trr or dcd"),
    }
    (count, checksum)
}

fn seek(format: &str, path: &str, frames: usize, atoms: usize, reads: usize) {
    let mut input = BufReader::with_capacity(1 << 20, File::open(path).unwrap());
    let size = input.get_ref().metadata().unwrap().len();
    let mut state = 12_345u64;
    let mut next = |n: usize| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1);
        (state >> 33) as usize % n
    };
    let started = Instant::now();
    let mut checksum = 0.;
    let build_seconds;
    match format {
        "xtc" => {
            let index = if env::var_os("XTC_FULL_INDEX").is_some() {
                XtcIndex::build(&mut input, size, atoms, frames).unwrap()
            } else {
                XtcIndex::scan(&mut input, size, atoms, frames).unwrap()
            };
            build_seconds = started.elapsed().as_secs_f64();
            for _ in 0..reads {
                let frame = index.read_frame(&mut input, next(index.len())).unwrap();
                checksum += frame.positions[0][0];
            }
        }
        "trr" => {
            let index = TrrIndex::build(&mut input, size, atoms, frames).unwrap();
            build_seconds = started.elapsed().as_secs_f64();
            for _ in 0..reads {
                let frame = index.read_frame(&mut input, next(index.len())).unwrap();
                checksum += frame.positions.unwrap()[0][0];
            }
        }
        "dcd" => {
            let index = DcdIndex::build(&mut input, size, atoms, frames, 1 << 20).unwrap();
            build_seconds = started.elapsed().as_secs_f64();
            for _ in 0..reads {
                let frame = index.read_frame(&mut input, next(index.len())).unwrap();
                checksum += frame.positions[0][0];
            }
        }
        _ => panic!("expected xtc, trr or dcd"),
    }
    let total = started.elapsed().as_secs_f64();
    println!(
        "{{\"index_seconds\":{build_seconds:.6},\"random_read_seconds\":{:.6},\"reads\":{reads},\"checksum\":{checksum:.3}}}",
        total - build_seconds
    );
}

fn main() {
    let args: Vec<_> = env::args().collect();
    assert!(
        args.len() >= 6,
        "write|read|seek xtc|trr|dcd PATH FRAMES ATOMS [READS]"
    );
    let frames: usize = args[4].parse().unwrap();
    let atoms: usize = args[5].parse().unwrap();
    assert!((1..=1_000_000).contains(&frames) && (10..=1_000_000).contains(&atoms));
    match args[1].as_str() {
        "write" => write(&args[2], &args[3], frames, atoms),
        "read" => {
            let (count, checksum) = read(&args[2], &args[3], frames, atoms);
            assert_eq!(count, frames);
            println!("{{\"frames\":{count},\"checksum\":{checksum:.3}}}");
        }
        "seek" => seek(&args[2], &args[3], frames, atoms, args[6].parse().unwrap()),
        _ => panic!("expected write, read or seek"),
    }
}
