#!/usr/bin/env python3
"""Time the old and working-tree aligners in equivalent standalone Rust builds."""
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
SHAPE = 'crates/chematic-3d/src/shape_descriptors.rs'
RUNNER = '''
fn main() {
    let a = [[0.45979846,1.02008958,0.00002236],[0.17310956,0.42287296,0.00006925],[0.69505604,0.69847562,0.00017026],[0.79898985,-1.30632016,-0.00008983],[0.74232738,-1.10710053,-0.00016713],[0.84900111,0.6190999,-0.00003136],[-0.39321969,0.01798271,-0.0000848],[-0.68848391,-1.08000507,-0.00014384]];
    let b = a.map(|p| [0.36*p[0]-0.48*p[1]+0.8*p[2]+1.,0.8*p[0]+0.6*p[1]-2.,-0.48*p[0]+0.64*p[1]+0.6*p[2]+3.]);
    let t = std::time::Instant::now();
    for _ in 0..200000 {std::hint::black_box(align::align_coords(std::hint::black_box(&a),std::hint::black_box(&b)));}
    println!("{:.3}",t.elapsed().as_nanos() as f64/200000.);
}
'''


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline', required=True, help='Git commit before the change')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    baseline = subprocess.check_output(['git', 'show', f'{args.baseline}:{ALIGN}'], cwd=ROOT, text=True)
    old_shape = subprocess.check_output(['git', 'show', f'{args.baseline}:{SHAPE}'], cwd=ROOT, text=True)
    shape = (ROOT / SHAPE).read_text()
    if shape != old_shape:
        parser.error('shared Jacobi helper differs from baseline')
    start = shape.index('pub(crate) fn jacobi3(')
    end = shape.index('// ---------------------------------------------------------------------------', start)
    support = 'mod shape_descriptors {\n' + shape[start:end] + '\n}\n'
    sources = {'baseline': baseline, 'candidate': (ROOT / ALIGN).read_text()}
    timings = {name: [] for name in sources}
    with tempfile.TemporaryDirectory(prefix='align-speed-') as directory:
        work = Path(directory)
        for name, source in sources.items():
            file = work / (name + '.rs')
            file.write_text(support + 'mod align {\n' + source + '\n}\n' + RUNNER)
            subprocess.run(['rustc', '-Awarnings', '-O', str(file), '-o', str(work / name)], check=True)
        for _ in range(5):
            for name in sources:
                timings[name].append(float(subprocess.check_output([str(work / name)], text=True)))
    result = {'baseline': args.baseline, 'platform': platform.platform(),
              'rustc': subprocess.check_output(['rustc', '--version'], text=True).strip(),
              'source_sha256': {name: hashlib.sha256(source.encode()).hexdigest() for name, source in sources.items()},
              'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'ns_per_fit': timings, 'median_ns_per_fit': {name: statistics.median(v) for name, v in timings.items()}}
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(result['median_ns_per_fit'], sort_keys=True))


if __name__ == '__main__':
    main()
