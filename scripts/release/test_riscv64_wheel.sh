#!/usr/bin/env bash
# Install the riscv64 wheel in dist/ and test it. Runs inside a riscv64 Python
# container (emulated with QEMU in the Release workflow) from the repository root.
set -euo pipefail

test "$(uname -m)" = riscv64
tag="cp$(python -c 'import sys; print(f"{sys.version_info[0]}{sys.version_info[1]}")')"
version="$(sed -n 's/^version = "\(.*\)"/\1/p' Cargo.toml | head -1)"

# PyPI has no riscv64 NumPy wheels; the hash-pinned ones come from RISE.
python -m pip install --disable-pip-version-check --root-user-action=ignore \
  --only-binary=:all: --require-hashes \
  --extra-index-url https://pypi.riseproject.dev/simple/ \
  -r scripts/release/riscv64-test-requirements.txt
python -m pip install --disable-pip-version-check --root-user-action=ignore \
  --no-index --no-deps dist/chematic-"$version"-"$tag"-"$tag"-manylinux_*_riscv64.whl

python scripts/release/release_package_smoke.py --version "$version" --output /tmp/smoke.json
python -m pytest crates/chematic-py/tests/ -q -p no:cacheprovider --durations=15
