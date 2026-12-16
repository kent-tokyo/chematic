#!/usr/bin/env python3
"""Check formal/catalog.json against the Lean sources it describes.

Fails when a catalogued theorem is missing from its file, when a theorem a
formal README cites is not catalogued, when a referenced Rust or evidence path
does not exist, or when the Lean version disagrees with a project toolchain or
workflow pin. Standard library only; runs in well under a second.
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CATALOG = ROOT / "formal" / "catalog.json"
REQUIRED = {
    "id",
    "declaration",
    "project",
    "file",
    "role",
    "area",
    "claim",
    "level",
    "model_only",
    "rust",
    "evidence",
}
ROLES = {"main", "supporting"}
DECL = re.compile(r"^(?:private\s+|protected\s+)?(theorem|lemma)\s+([A-Za-z_][\w.']*)", re.M)
BLOCK = re.compile(r"^(namespace|end|section)\b\s*([\w.']*)", re.M)


def lean_theorems(path: Path) -> set[str]:
    """Fully qualified theorem names declared in one Lean file."""
    text = path.read_text(encoding="utf-8")
    events = [(m.start(), "block", m.group(1), m.group(2)) for m in BLOCK.finditer(text)]
    events += [(m.start(), "decl", m.group(1), m.group(2)) for m in DECL.finditer(text)]
    stack: list[tuple[str, str]] = []
    names: set[str] = set()
    for _, kind, word, name in sorted(events):
        if kind == "block":
            if word in ("namespace", "section"):
                stack.append((word, name))
            elif stack:
                stack.pop()
            continue
        prefix = ".".join(n for w, n in stack if w == "namespace" and n)
        names.add(f"{prefix}.{name}" if prefix else name)
    return names


def check_comparator(label: str, entry: dict, project: dict) -> list[str]:
    """A main theorem needs a frozen statement and a check that uses it."""
    stmt = entry.get("comparator")
    if entry["role"] != "main":
        return [f"{label}: only main theorems have a comparator"] if stmt else []
    if not stmt:
        return [f"{label}: main theorem has no comparator statement"]
    root = ROOT / project["root"]
    short = stmt.rsplit(".", 1)[-1]
    namespace = stmt.rsplit(".", 1)[0]
    errors = []
    statements = (root / project["statements"]).read_text(encoding="utf-8")
    if not re.search(rf"^namespace {re.escape(namespace)}$", statements, re.M):
        errors.append(f"{label}: {project['statements']} has no namespace {namespace}")
    if not re.search(rf"^def {re.escape(short)} : Prop :=", statements, re.M):
        errors.append(f"{label}: {project['statements']} has no `def {short} : Prop`")
    check = (root / project["statement_check"]).read_text(encoding="utf-8")
    proof = re.search(
        rf"^theorem {re.escape(short)} : {re.escape(stmt)} :=\s*@?_root_\.([\w.']+)\s*$",
        check,
        re.M,
    )
    if not proof:
        errors.append(f"{label}: {project['statement_check']} does not check {stmt}")
    elif proof.group(1) != entry["declaration"]:
        errors.append(
            f"{label}: {stmt} is checked against {proof.group(1)}, not {entry['declaration']}"
        )
    return errors


def main() -> int:
    errors: list[str] = []
    catalog = json.loads(CATALOG.read_text(encoding="utf-8"))
    version = catalog["lean_version"]
    projects = catalog["projects"]
    known: dict[str, set[str]] = {}
    for name, project in projects.items():
        root = ROOT / project["root"]
        toolchain = (root / "lean-toolchain").read_text(encoding="utf-8").strip()
        if toolchain != f"leanprover/lean4:v{version}":
            errors.append(f"{name}: lean-toolchain says {toolchain}, catalog says {version}")
        workflow = (ROOT / project["workflow"]).read_text(encoding="utf-8")
        if f'LEAN_VERSION: "{version}"' not in workflow:
            errors.append(f"{name}: {project['workflow']} does not pin Lean {version}")
        known[name] = set()
        for lean in sorted(root.rglob("*.lean")):
            # Challenges/ restates theorems; it is checked separately.
            if ".lake" in lean.parts or "Challenges" in lean.parts:
                continue
            known[name] |= lean_theorems(lean)

    ids: set[str] = set()
    declarations: set[str] = set()
    for entry in catalog["theorems"]:
        label = entry.get("id", "?")
        missing = REQUIRED - entry.keys()
        if missing:
            errors.append(f"{label}: missing keys {sorted(missing)}")
            continue
        if label in ids:
            errors.append(f"{label}: duplicate id")
        ids.add(label)
        decl = entry["declaration"]
        if decl in declarations:
            errors.append(f"{label}: duplicate declaration {decl}")
        declarations.add(decl)
        if entry["role"] not in ROLES:
            errors.append(f"{label}: role must be one of {sorted(ROLES)}")
        if entry["level"] not in catalog["levels"]:
            errors.append(f"{label}: unknown level {entry['level']}")
        if entry["area"] not in catalog["areas"]:
            errors.append(f"{label}: unknown area {entry['area']}")
        if entry["model_only"] is not True:
            errors.append(f"{label}: model_only must be true (no Rust code is proved)")
        project = projects.get(entry["project"])
        if project is None:
            errors.append(f"{label}: unknown project {entry['project']}")
            continue
        path = ROOT / project["root"] / entry["file"]
        if not path.is_file():
            errors.append(f"{label}: no file {path.relative_to(ROOT)}")
        elif decl not in lean_theorems(path):
            errors.append(f"{label}: theorem {decl} not declared in {path.relative_to(ROOT)}")
        for rel in entry["rust"] + entry["evidence"]:
            if not (ROOT / rel).exists():
                errors.append(f"{label}: path {rel} does not exist")
        errors.extend(check_comparator(label, entry, project))

    # Every theorem a formal README names must be catalogued.
    for name, project in projects.items():
        readme = (ROOT / project["readme"]).read_text(encoding="utf-8")
        cited = set(re.findall(r"`([A-Za-z_][\w']*)`", readme))
        for full in sorted(known[name]):
            if full.rsplit(".", 1)[-1] in cited and full not in declarations:
                errors.append(f"{project['readme']} cites {full}, which is not in the catalog")

    for error in errors:
        print(f"error: {error}", file=sys.stderr)
    if errors:
        return 1
    main_count = sum(e["role"] == "main" for e in catalog["theorems"])
    print(f"formal catalog: {len(catalog['theorems'])} theorems ({main_count} main), all found")
    return 0


if __name__ == "__main__":
    sys.exit(main())
