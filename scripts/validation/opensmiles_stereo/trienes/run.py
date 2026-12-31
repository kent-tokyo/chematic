"""Run both stages in isolated processes and retain all raw observations."""

import argparse
import hashlib
import subprocess
import sys
from pathlib import Path

from corpus import NAMES, ROOT, inputs, load, save

if not __debug__:
    raise SystemExit("Run without -O.")
p = argparse.ArgumentParser()
p.add_argument("jar", type=Path)
p.add_argument("--output", required=True, type=Path)
args = p.parse_args()
jar = args.jar.resolve()
assert (
    hashlib.sha256(jar.read_bytes()).hexdigest()
    == "9b7b9b6b64b7cb0aeb9475ac3584a7ce4226fd922a9ebe8ba3da7b7653af2985"
)
dest = args.output.resolve()
dest.mkdir(parents=True, exist_ok=False)
assert load(ROOT / "cases.tsv") == inputs()
for mode, filename in [("write", "writers"), ("read", "transfers")]:
    combined = []
    for engine in NAMES:
        print(mode, engine, flush=True)
        subprocess.run(
            [
                sys.executable,
                "-B",
                str(Path(__file__).with_name("engines.py")),
                engine,
                str(jar),
                str(dest),
                mode,
            ],
            check=True,
        )
        tmp = dest / f"{mode}-{engine}.tsv"
        combined += load(tmp)
        tmp.unlink()
    save(dest / (filename + ".tsv"), combined)
