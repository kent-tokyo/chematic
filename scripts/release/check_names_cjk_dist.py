#!/usr/bin/env python3
"""Build, check and smoke-test the optional ``chematic-names-cjk`` package.

``pip install "chematic[names]"`` pulls ``chematic-names-cjk`` from PyPI, so a
release that publishes ``chematic`` but not the dictionary leaves that extra
uninstallable (1.3.8 shipped that way). This script is used in three places:

  build      build the pure-Python wheel into a directory
  check-dist the directory holds exactly the wheel for the expected version
  smoke      the given interpreter (with chematic + the dictionary installed)
             resolves Japanese/Chinese/Korean names offline to the expected
             InChIKeys
  published  in fresh virtual environments, ``pip install "chematic[names]==V"``
             works from PyPI and passes ``smoke``, and plain ``chematic==V``
             does not pull the dictionary

Usage:
    python scripts/release/check_names_cjk_dist.py build --out dist/names-cjk
    python scripts/release/check_names_cjk_dist.py check-dist --dist dist/names-cjk --version 1.3.8
    python scripts/release/check_names_cjk_dist.py smoke --python .venv/bin/python
    python scripts/release/check_names_cjk_dist.py published --version 1.3.8
"""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
import tempfile
import time
import tomllib
import venv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PACKAGE_DIR = ROOT / "crates" / "chematic-names-cjk" / "python"

ASPIRIN = "BSYNRYMUTXBXSQ-UHFFFAOYSA-N"
CAFFEINE = "RYYVLZVUVIJVGH-UHFFFAOYSA-N"
ACETIC_ACID = "QTBSBXVTEAMEQO-UHFFFAOYSA-N"
ETHANOL = "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"

# Twelve names (ja / zh / ko for four compounds) and the InChIKey each must
# resolve to with provider="local".
EXPECTED = {
    "アスピリン": ASPIRIN,
    "阿司匹林": ASPIRIN,
    "아스피린": ASPIRIN,
    "カフェイン": CAFFEINE,
    "咖啡因": CAFFEINE,
    "카페인": CAFFEINE,
    "酢酸": ACETIC_ACID,
    "乙酸": ACETIC_ACID,
    "아세트산": ACETIC_ACID,
    "エタノール": ETHANOL,
    "乙醇": ETHANOL,
    "에탄올": ETHANOL,
}

SMOKE_CODE = """
import json, sys
import chematic, chematic_names_cjk
expected = json.loads(sys.argv[1])
names, compounds = chematic_names_cjk.tables()
assert names.count("\\n") > 10000 and compounds.count("\\n") > 10000, "dictionary tables look truncated"
assert chematic.name_dictionary() is not None, "chematic does not see the installed dictionary"
bad = []
for name, key in expected.items():
    r = chematic.resolve_all(name, provider="local")
    got = r.compound.inchikey if r.compound is not None else None
    if r.status != "unique" or got != key:
        bad.append(f"{name}: status={r.status} inchikey={got} expected={key}")
    elif not chematic.resolve(name, provider="local").smiles:
        bad.append(f"{name}: resolved compound has no SMILES")
print(f"chematic {chematic.__version__}, chematic-names-cjk tables ok, {len(expected) - len(bad)}/{len(expected)} names resolved")
if bad:
    print("\\n".join(bad))
    sys.exit(1)
"""

ABSENT_CODE = """
import importlib.util, chematic
assert importlib.util.find_spec("chematic_names_cjk") is None, "plain chematic pulled chematic-names-cjk"
assert chematic.name_dictionary() is None
print(f"chematic {chematic.__version__} without the dictionary: ok")
"""


def package_version() -> str:
    with open(PACKAGE_DIR / "pyproject.toml", "rb") as f:
        return tomllib.load(f)["project"]["version"]


def wheel_name(version: str) -> str:
    return f"chematic_names_cjk-{version}-py3-none-any.whl"


def check_dist(dist: Path, version: str) -> list[str]:
    errors = []
    if package_version() != version:
        errors.append(f"pyproject.toml version {package_version()} != release {version}")
    files = sorted(p.name for p in dist.iterdir() if p.is_file()) if dist.is_dir() else []
    if files != [wheel_name(version)]:
        errors.append(f"{dist} must hold exactly {wheel_name(version)}, found {files}")
    return errors


def build(out: Path) -> Path:
    out.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        [sys.executable, "-m", "pip", "wheel", "--no-deps", "--wheel-dir", str(out), str(PACKAGE_DIR)],
        check=True,
    )
    return out / wheel_name(package_version())


def smoke(python: str) -> int:
    import json

    return subprocess.run([python, "-c", SMOKE_CODE, json.dumps(EXPECTED, ensure_ascii=False)]).returncode


def _venv_python(root: Path) -> str:
    venv.create(root, with_pip=True)
    sub = "Scripts" if sys.platform == "win32" else "bin"
    return str(root / sub / ("python.exe" if sys.platform == "win32" else "python"))


def _pip_install(python: str, requirement: str, attempts: int, delay: float) -> None:
    for attempt in range(1, attempts + 1):
        result = subprocess.run(
            [python, "-m", "pip", "install", "--no-cache-dir", "--index-url", "https://pypi.org/simple", requirement]
        )
        if result.returncode == 0:
            return
        if attempt < attempts:
            print(f"pip install {requirement!r} failed (attempt {attempt}/{attempts}); PyPI index may lag, retrying in {delay:.0f}s")
            time.sleep(delay)
    raise SystemExit(f"pip install {requirement!r} failed after {attempts} attempts")


def published(version: str, attempts: int, delay: float) -> int:
    with tempfile.TemporaryDirectory() as tmp:
        with_names = _venv_python(Path(tmp) / "names")
        _pip_install(with_names, f"chematic[names]=={version}", attempts, delay)
        rc = smoke(with_names)
        if rc:
            return rc
        plain = _venv_python(Path(tmp) / "plain")
        _pip_install(plain, f"chematic=={version}", attempts, delay)
        return subprocess.run([plain, "-c", ABSENT_CODE]).returncode


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--out", type=Path, required=True)
    c = sub.add_parser("check-dist")
    c.add_argument("--dist", type=Path, required=True)
    c.add_argument("--version", required=True)
    s = sub.add_parser("smoke")
    s.add_argument("--python", default=sys.executable)
    p = sub.add_parser("published")
    p.add_argument("--version", required=True)
    p.add_argument("--attempts", type=int, default=10)
    p.add_argument("--delay", type=float, default=60.0)
    args = parser.parse_args(argv)

    if args.cmd == "build":
        print(build(args.out))
        return 0
    if args.cmd == "check-dist":
        if not re.fullmatch(r"\d+\.\d+\.\d+", args.version):
            parser.error(f"not a release version: {args.version}")
        errors = check_dist(args.dist, args.version)
        for e in errors:
            print(f"error: {e}", file=sys.stderr)
        if not errors:
            print(f"{args.dist}: {wheel_name(args.version)} ok")
        return 1 if errors else 0
    if args.cmd == "smoke":
        return smoke(args.python)
    return published(args.version, args.attempts, args.delay)


if __name__ == "__main__":
    sys.exit(main())
