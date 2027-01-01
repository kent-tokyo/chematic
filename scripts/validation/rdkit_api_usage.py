#!/usr/bin/env python3
"""Which RDKit APIs public packages use, and how many ``rdkit_compat`` has.

    python scripts/validation/rdkit_api_usage.py download --dir DIR
    python scripts/validation/rdkit_api_usage.py report --dir DIR [--json out.json]

``download`` fetches the wheels of :data:`PACKAGES` from PyPI without their
dependencies. ``report`` reads the ``.py`` files inside the wheels with ``ast``;
nothing from them is installed, imported or run. An API is a name reached
through an ``rdkit`` import (``Chem.MolFromSmiles``, ``AllChem.EmbedMolecule``);
methods called on objects are not counted, because their type is not known.
Needs RDKit and chematic for ``report``.
"""

from __future__ import annotations

import argparse
import ast
import collections
import importlib
import json
import subprocess
import sys
import types
import zipfile
from pathlib import Path

PACKAGES = """
aizynthfinder chembl-structure-pipeline chemdraw chemprop datamol deepchem
deeppurpose descriptastorus exmol fragmenstein guacamol medchem mmpdb molbloom
molfeat molpipeline mols2grid molscore molvs mordredcommunity openff-toolkit
openmmforcefields pdbeccdutils posebusters prolif pytdc rdchiral
reinvent-chemistry rxn-chem-utils rxnmapper scikit-fingerprints scikit-mol
selfies spyrmsd syba synspace tmap-silicon useful-rdkit-utils unimol-tools
""".split()


def download(directory: Path) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    for name in PACKAGES:
        done = subprocess.run(
            [sys.executable, "-m", "pip", "download", "-q", "--no-deps",
             "--only-binary=:all:", "--ignore-requires-python",
             "-d", str(directory), name],
            capture_output=True, text=True, timeout=300,
        )
        if done.returncode:
            print(f"{name}: no wheel", file=sys.stderr)


def used_names(source: str) -> set[str]:
    """Dotted ``rdkit...`` names that one file reaches through its imports."""
    try:
        tree = ast.parse(source)
    except (SyntaxError, ValueError):
        return set()
    bound: dict[str, str] = {}
    found: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.level == 0:
            module = node.module or ""
            if module == "rdkit" or module.startswith("rdkit."):
                for alias in node.names:
                    if alias.name != "*":
                        bound[alias.asname or alias.name] = f"{module}.{alias.name}"
                        found.add(f"{module}.{alias.name}")
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name == "rdkit" or alias.name.startswith("rdkit."):
                    if alias.asname:
                        bound[alias.asname] = alias.name
                    else:
                        bound["rdkit"] = "rdkit"
    for node in ast.walk(tree):
        if not isinstance(node, ast.Attribute):
            continue
        parts = []
        while isinstance(node, ast.Attribute):
            parts.append(node.attr)
            node = node.value
        if isinstance(node, ast.Name) and node.id in bound:
            found.add(".".join([bound[node.id], *reversed(parts)]))
    return found


def api_of(dotted: str) -> str | None:
    """The module path plus the first name that is not a module, if RDKit has it."""
    value = importlib.import_module("rdkit")
    path = ["rdkit"]
    for part in dotted.split(".")[1:]:
        child = getattr(value, part, None)
        if child is None:
            try:
                child = importlib.import_module(".".join([*path, part]))
            except Exception:  # some RDKit modules fail without pandas etc.
                return None
        path.append(part)
        if not isinstance(child, types.ModuleType):
            return ".".join(path)
        value = child
    return None  # a module by itself is not an API


def compat_has(api: str) -> bool:
    from chematic import rdkit_compat

    parts = api.split(".")[1:]
    if parts[0] == "Chem":
        parts = parts[1:]
    value = rdkit_compat
    for part in parts:
        if not hasattr(value, part):
            return False
        value = getattr(value, part)
    return True


def report(directory: Path) -> dict:
    from rdkit import RDLogger

    RDLogger.DisableLog("rdApp.*")
    users: dict[str, set[str]] = collections.defaultdict(set)
    wheels = []
    known: dict[str, str | None] = {}
    for wheel in sorted(directory.glob("*.whl")):
        package = wheel.name.split("-")[0].lower()
        with zipfile.ZipFile(wheel) as archive:
            names: set[str] = set()
            for member in archive.namelist():
                if member.endswith(".py") and not member.startswith("rdkit/"):
                    names |= used_names(archive.read(member).decode("utf-8", "replace"))
        apis = set()
        for name in names:
            if name not in known:
                known[name] = api_of(name)
            if known[name]:
                apis.add(known[name])
        if apis:
            wheels.append(wheel.name)
        for api in apis:
            users[api].add(package)
    common = sorted((a for a in users if len(users[a]) >= 2), key=lambda a: (-len(users[a]), a))
    missing = [a for a in common if not compat_has(a)]
    return {
        "wheels_using_rdkit": wheels,
        "apis_used": len(users),
        "apis_used_by_two_or_more": len(common),
        "covered_of_those": len(common) - len(missing),
        "coverage_percent": round(100 * (len(common) - len(missing)) / max(len(common), 1), 1),
        "missing": {a: len(users[a]) for a in missing},
        "covered": {a: len(users[a]) for a in common if a not in missing},
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("command", choices=["download", "report"])
    parser.add_argument("--dir", type=Path, required=True)
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    if args.command == "download":
        download(args.dir)
        return 0
    result = report(args.dir)
    if args.json:
        args.json.write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps({k: v for k, v in result.items() if k not in ("covered", "wheels_using_rdkit")}, indent=1))
    print("wheels using rdkit:", len(result["wheels_using_rdkit"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
