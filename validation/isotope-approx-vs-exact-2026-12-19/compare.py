"""Compare bounded approximate and exact neutral isotope envelopes.

Run with a wheel built from the intended candidate, saving stdout as JSON.
Each failed calculation is retained in the report and makes the run fail.
"""
import argparse
import hashlib
import json
import math
import platform
import subprocess
import sys
import types
from pathlib import Path

HERE = Path(__file__).resolve().parent
OPTIONS = dict(bin_width_da=0.0001, max_discarded_probability=1e-6,
               max_peaks=10000, max_intermediate_peaks=100000,
               max_interactions=5000000)
EXACT_MAX_PEAKS = 1000000


def nominal_envelope(peaks):
    """Group (mass, relative weight) pairs; return normalized probabilities and centroids."""
    bins = {}
    for mass, weight in peaks:
        if not math.isfinite(mass) or not math.isfinite(weight) or weight < 0:
            raise ValueError('non-finite mass or invalid weight')
        if weight == 0:
            continue
        nominal = round(mass)
        total, weighted_mass = bins.get(nominal, (0.0, 0.0))
        bins[nominal] = total + weight, weighted_mass + mass * weight
    total = sum(weight for weight, _ in bins.values())
    if total <= 0:
        raise ValueError('empty or zero-weight envelope')
    return {key: (weight / total, weighted_mass / weight)
            for key, (weight, weighted_mass) in bins.items() if weight > 0}


def compare(molecule):
    exact = molecule.isotope_distribution(resolution=0.0, max_peaks=EXACT_MAX_PEAKS)
    approximate = molecule.isotope_distribution_approximate(**OPTIONS)
    a = nominal_envelope(exact)
    b = nominal_envelope((p['mass_da'], p['probability']) for p in approximate['peaks'])
    keys = a.keys() | b.keys()
    common = a.keys() & b.keys()
    prominent = [k for k in common if a[k][0] >= 0.0001]
    return dict(exact_peaks=len(exact), approximate_peaks=len(approximate['peaks']),
                discarded_probability=approximate['discarded_probability'],
                retained_probability=approximate['retained_probability'],
                mass_error_bound_da=approximate['mass_error_bound_da'],
                interactions=approximate['interactions'],
                nominal_probability_l1=sum(abs(a.get(k, (0, 0))[0] - b.get(k, (0, 0))[0]) for k in keys),
                max_common_centroid_error_da=max((abs(a[k][1] - b[k][1]) for k in common), default=None),
                max_prominent_centroid_error_da=max((abs(a[k][1] - b[k][1]) for k in prominent), default=None),
                missing_nominal_bins=sorted(a.keys() - b.keys()),
                extra_nominal_bins=sorted(b.keys() - a.keys()))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--candidate-revision', required=True,
                        help='Git revision from which the installed candidate was built')
    parser.add_argument('--wheel-sha256',
                        help='SHA-256 of the installed candidate wheel')
    parser.add_argument('--runner', type=Path,
                        help='Rust runner binary built from runner.rs')
    args = parser.parse_args()
    if bool(args.runner) == bool(args.wheel_sha256):
        parser.error('specify exactly one of --runner or --wheel-sha256')
    if not args.runner:
        import chematic
    raw = (HERE / 'cases.json').read_bytes()
    rows = []
    for case in json.loads(raw):
        row = dict(case)
        try:
            if args.runner:
                process = subprocess.run([str(args.runner), case['smiles']],
                                         capture_output=True, text=True, check=True)
                data = json.loads(process.stdout)
                molecule = types.SimpleNamespace(
                    isotope_distribution=lambda **kwargs: data['exact'],
                    isotope_distribution_approximate=lambda **kwargs: data['approximate'])
            else:
                molecule = chematic.from_smiles(case['smiles'])
            row.update(compare(molecule), status='ok')
        except subprocess.CalledProcessError as exc:
            row.update(status='error', error=f'runner exit {exc.returncode}: {exc.stderr.strip()}')
        except Exception as exc:
            row.update(status='error', error=f'{type(exc).__name__}: {exc}')
        rows.append(row)
    errors = sum(row['status'] != 'ok' for row in rows)
    print(json.dumps({'environment': {'python': sys.version, 'platform': platform.platform(),
          'candidate_revision': args.candidate_revision,
          'candidate_artifact_sha256': hashlib.sha256(args.runner.read_bytes()).hexdigest() if args.runner else args.wheel_sha256,
          'candidate_kind': 'rust_runner' if args.runner else 'python_wheel',
          'input_sha256': hashlib.sha256(raw).hexdigest(),
          'options': OPTIONS, 'exact_max_peaks': EXACT_MAX_PEAKS},
          'summary': {'cases': len(rows), 'completed': len(rows) - errors, 'errors': errors},
          'rows': rows}, indent=2, allow_nan=False))
    return int(errors != 0)


if __name__ == '__main__':
    sys.exit(main())
