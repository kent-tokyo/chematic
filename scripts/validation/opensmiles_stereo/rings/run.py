"""Execute all adapters independently. Existing baseline is never overwritten."""

import argparse
import csv
import hashlib
import re
import subprocess
import sys
from pathlib import Path

from reader import ENGINES

if not __debug__:
    raise SystemExit("Run without -O.")
parser = argparse.ArgumentParser()
parser.add_argument("cdk_jar", type=Path)
parser.add_argument("--output", required=True, type=Path)
args = parser.parse_args()
jar = args.cdk_jar.resolve()
if (
    hashlib.sha256(jar.read_bytes()).hexdigest()
    != "9b7b9b6b64b7cb0aeb9475ac3584a7ce4226fd922a9ebe8ba3da7b7653af2985"
):
    parser.error("Expected the official cdk-2.14.1.jar. Check the release and digest.")
dest = args.output.resolve()
dest.mkdir(parents=True, exist_ok=False)
all_rows = []
for tool in ENGINES:
    print(tool, flush=True)
    with (dest / (tool + ".log")).open("wb") as log:
        p = subprocess.run(
            [
                sys.executable,
                "-B",
                str(Path(__file__).with_name("reader.py")),
                tool,
                str(jar),
            ],
            stdout=subprocess.PIPE,
            stderr=log,
            check=True,
        )
    log_path = dest / (tool + ".log")
    text = re.sub(r"(?m)^\[\d\d:\d\d:\d\d\] ", "", log_path.read_text(encoding="utf8"))
    log_path.write_text(
        "\n".join(line.rstrip() for line in text.rstrip().splitlines()) + "\n",
        encoding="utf8",
    )
    rows = list(csv.DictReader(p.stdout.decode("utf8").splitlines(), delimiter="\t"))
    assert len(rows) == 96
    all_rows.extend(rows)
with (dest / "results.tsv").open("w", encoding="utf8", newline="") as f:
    w = csv.DictWriter(
        f,
        ["id", "engine", "version", "detail", "observed"],
        delimiter="\t",
        lineterminator="\n",
    )
    w.writeheader()
    w.writerows(all_rows)
