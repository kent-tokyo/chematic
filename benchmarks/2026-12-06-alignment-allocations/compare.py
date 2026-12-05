#!/usr/bin/env python3
"""Compare independently compiled parent and worktree alignment implementations."""
import argparse
import hashlib
import json
import platform
import statistics
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ALIGN = 'crates/chematic-3d/src/align.rs'
HARNESS = r'''
fn points(n: usize, k: usize) -> (Vec<[f64; 3]>, Vec<[f64; 3]>) {
    let mut a = Vec::new(); let mut b = Vec::new();
    for i in 0..n {
        let x = ((i * 37 + k * 11) % 103) as f64 * 0.037 - 1.8;
        let y = ((i * 59 + k * 29) % 107) as f64 * 0.029 - 1.5;
        let z = ((i * 71 + k * 31) % 109) as f64 * 0.019 - 1.0;
        let scale = match k % 5 {0 => 0.0, 1 => 0.0001, _ => 1.0};
        let p = [x, y, z * scale];
        a.push(p);
        b.push([0.36*p[0]-0.48*p[1]+0.8*p[2]+1.0,
                0.8*p[0]+0.6*p[1]-2.0,
                -0.48*p[0]+0.64*p[1]+0.6*p[2]+3.0]);
    }
    (a,b)
}
fn verify() {
    for k in 0..10000 {
        let (a, mut b) = points(k % 129, k);
        if k % 7 == 0 { b.pop(); }
        if k % 4 == 0 {
            for point in &mut b { point[0] = -point[0]; }
        } else if k % 4 == 1 {
            for (i, point) in b.iter_mut().enumerate() {
                point[1] += (i % 11) as f64 * 0.013;
            }
        }
        let x = baseline::align_coords(&a,&b); let y = candidate::align_coords(&a,&b);
        assert_eq!(x.rmsd.to_bits(), y.rmsd.to_bits(), "rmsd case {k}");
        for i in 0..3 {
            assert_eq!(x.translation[i].to_bits(), y.translation[i].to_bits(), "translation case {k}");
            for j in 0..3 { assert_eq!(x.rotation[i][j].to_bits(), y.rotation[i][j].to_bits(), "rotation case {k}"); }
        }
    }
    println!("10000");
}
fn bench(which: &str, n: usize) {
    let (a,b) = points(n, 13);
    let iterations = if n <= 32 {100000} else if n <= 128 {50000} else {15000};
    let start=std::time::Instant::now();
    for _ in 0..iterations {
        let a=std::hint::black_box(&a); let b=std::hint::black_box(&b);
        if which == "baseline" {std::hint::black_box(baseline::align_coords(a,b));}
        else {std::hint::black_box(candidate::align_coords(a,b));}
    }
    println!("{:.3}",start.elapsed().as_nanos() as f64 / iterations as f64);
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    if args[1] == "verify" {verify()} else {bench(&args[1], args[2].parse().unwrap())}
}
'''


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline', required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    baseline = subprocess.check_output(['git', 'show', f'{args.baseline}:{ALIGN}'], cwd=ROOT, text=True)
    candidate = (ROOT / ALIGN).read_text()
    source = 'mod baseline {\n' + baseline + '\n}\nmod candidate {\n' + candidate + '\n}\n' + HARNESS
    timings = {str(n): {'baseline': [], 'candidate': []} for n in (8, 32, 128, 512)}
    with tempfile.TemporaryDirectory(prefix='align-allocations-') as directory:
        work = Path(directory)
        (work / 'compare.rs').write_text(source)
        subprocess.run(['rustc', '-Awarnings', '-O', str(work / 'compare.rs'), '-o', str(work / 'compare')], check=True)
        count = int(subprocess.check_output([str(work / 'compare'), 'verify'], text=True))
        for n, result in timings.items():
            for i in range(5):
                for arm in (('baseline', 'candidate') if i % 2 == 0 else ('candidate', 'baseline')):
                    result[arm].append(float(subprocess.check_output([str(work / 'compare'), arm, n], text=True)))
    result = {'baseline': args.baseline, 'platform': platform.platform(),
              'rustc': subprocess.check_output(['rustc', '--version'], text=True).strip(),
              'source_sha256': {name: hashlib.sha256(source.encode()).hexdigest()
                                for name, source in [('baseline', baseline), ('candidate', candidate)]},
              'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'bitwise_equal_cases': count, 'ns_per_fit': timings,
              'median_ns_per_fit': {n: {a: statistics.median(v) for a, v in pair.items()}
                                    for n, pair in timings.items()}}
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'bitwise_equal_cases': count, 'median_ns_per_fit': result['median_ns_per_fit']}, sort_keys=True))


if __name__ == '__main__':
    main()
