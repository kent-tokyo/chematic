//! Read labeled GRO frames from a file and write them to stdout.
use chematic_mol::GroParseLimits;
use chematic_trajectory::gro::GroTrajectoryReader;
use chematic_trajectory::gro_write::GroTrajectoryWriter;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Write};

fn main() {
    let path = std::env::args().nth(1).expect("expected input GRO path");
    let input = BufReader::new(File::open(path).expect("open input"));
    let limits = GroParseLimits::default();
    let reader = GroTrajectoryReader::new(input, limits, u64::MAX, 100_000);
    let output = BufWriter::new(io::stdout().lock());
    let mut writer = GroTrajectoryWriter::new(output, limits, 3, u64::MAX, 100_000).unwrap();
    for frame in reader {
        writer
            .write_frame(&frame.expect("read GRO frame").source)
            .expect("write GRO frame");
    }
    writer.into_inner().flush().expect("flush output");
}
