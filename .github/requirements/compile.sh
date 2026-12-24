#!/usr/bin/env bash
# Regenerate the hash-pinned CI requirement sets from their *.in files.
#
# Workflows install these with `pip install --require-hashes -r ...` so every
# Python package a CI job pulls from PyPI (including transitive ones) is
# pinned by hash (OpenSSF Scorecard Pinned-Dependencies). To change a pin,
# edit the matching *.in file and run this script with uv installed.
set -euo pipefail
cd "$(dirname "$0")"
for in_file in *.in; do
  name="${in_file%.in}"
  case "$name" in
    maturin-fpsim2|toolkit-landscape|isomer-truth) python_floor=3.11 ;;   # FPSim2 0.7.5 needs >= 3.11
    docs) python_floor=3.10 ;;             # mkdocstrings 1.0.6 needs >= 3.10
    # Only used on Python >= 3.11; a lower floor keeps old, vulnerable Pillow.
    *rdkit*|maturin-cosmolkit|cffconvert) python_floor=3.11 ;;
    *) python_floor=3.9 ;;
  esac
  uv pip compile --quiet --universal --generate-hashes \
    --python-version "$python_floor" \
    --custom-compile-command ".github/requirements/compile.sh" \
    "$in_file" -o "$name.txt"
done
