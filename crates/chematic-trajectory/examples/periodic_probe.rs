use chematic_trajectory::periodic::minimum_image;
use std::hint::black_box;
use std::time::Instant;
fn main() {
    let cells = [
        (
            "orthogonal",
            [[21.0, 0.0, 0.0], [0.0, 23.0, 0.0], [0.0, 0.0, 25.0]],
        ),
        (
            "triclinic",
            [[21.0, 0.0, 0.0], [8.0, 23.0, 0.0], [3.0, 4.0, 25.0]],
        ),
    ];
    let n = 200_000;
    for (name, cell) in cells {
        for rep in 0..5 {
            let mut sum = 0.0f64;
            let mut hash = 0xcbf29ce484222325u64;
            let start = Instant::now();
            for i in 0..n {
                let from = [
                    ((i * 13 % 2009) as f64) / 100.0,
                    ((i * 29 % 2017) as f64) / 100.0,
                    ((i * 31 % 2027) as f64) / 100.0,
                ];
                let to = [
                    ((i * 37 % 2039) as f64) / 100.0,
                    ((i * 41 % 2053) as f64) / 100.0,
                    ((i * 43 % 2063) as f64) / 100.0,
                ];
                let d = minimum_image(black_box(cell), black_box(from), black_box(to)).unwrap();
                sum += d[0] * 0.7 + d[1] * 0.2 + d[2] * 0.1;
                for value in d {
                    hash = (hash ^ value.to_bits()).wrapping_mul(0x100000001b3);
                }
            }
            println!(
                "{name} {rep} {} {:.12} {hash:016x}",
                start.elapsed().as_nanos(),
                black_box(sum)
            );
        }
    }
}
