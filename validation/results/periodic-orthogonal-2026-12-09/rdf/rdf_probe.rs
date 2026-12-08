use chematic_trajectory::{Frame, rdf::RdfAccumulator};
use std::hint::black_box;
use std::time::Instant;
fn main() {
    let n = 600;
    let positions: Vec<[f64; 3]> = (0..n)
        .map(|i| {
            [
                ((i * 193 % 3989) as f64) / 100.0,
                ((i * 307 % 3977) as f64) / 100.0,
                ((i * 439 % 3967) as f64) / 100.0,
            ]
        })
        .collect();
    let indices: Vec<usize> = (0..n).collect();
    let cells = [
        ("orthogonal", [[40., 0., 0.], [0., 40., 0.], [0., 0., 40.]]),
        ("triclinic", [[40., 0., 0.], [8., 40., 0.], [2., 4., 40.]]),
    ];
    for (name, cell) in cells {
        let frame = Frame {
            positions: positions.clone(),
            velocities: None,
            forces: None,
            cell: Some(cell),
            time_ps: None,
            step: None,
        };
        for rep in 0..5 {
            let mut rdf = RdfAccumulator::new(n, &indices, &indices, 15., 50, n * n).unwrap();
            let t = Instant::now();
            rdf.push(black_box(&frame)).unwrap();
            let elapsed = t.elapsed().as_nanos();
            let output = rdf.result().unwrap();
            let mut hash = 0xcbf29ce484222325u64;
            for count in &output.counts {
                hash = (hash ^ count).wrapping_mul(0x100000001b3);
            }
            for value in output.rdf.iter().chain(&output.coordination) {
                hash = (hash ^ value.to_bits()).wrapping_mul(0x100000001b3);
            }
            println!(
                "{name} {rep} {elapsed} {} {hash:016x}",
                output.counts.iter().sum::<u64>()
            );
        }
    }
}
