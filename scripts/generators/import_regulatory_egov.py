#!/usr/bin/env python3
"""Import archived e-Gov API v2 legal text, without fetching or guessing CAS.

Supported: 化審法施行令 articles 1/2 and 毒劇法 act schedules 1/2/3 plus
指定令 articles 1/2/3. All conditions and subitem exclusions survive in notes.
Effective start denotes the verified source edition, not original designation.
"""
import argparse
import json
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.generators.regulatory_source_common import period, scope, snapshot, source, tomorrow, write_snapshot

SUPPORTED = {
    "349CO0000000202": ("jp_cscl", "Article", {"1": "class_i_specified", "2": "class_ii_specified"}),
    "340CO0000000002": ("jp_pdscl", "Article", {"1": "poison", "2": "deleterious", "3": "specified_poison"}),
    "325AC0000000303": ("jp_pdscl", "AppdxTable", {"1": "poison", "2": "deleterious", "3": "specified_poison"}),
}


def text(node) -> str:
    if isinstance(node, str):
        return node
    if node.get("tag") == "Rt":
        return ""  # furigana is not part of the legal substance name
    return "".join(text(c) for c in node.get("children", []))


def walk(node):
    if isinstance(node, dict):
        yield node
        for child in node.get("children", []):
            yield from walk(child)


def children(node, tag):
    return [c for c in node.get("children", []) if isinstance(c, dict) and c.get("tag") == tag]


def names_from_sentence(value: str) -> list[str]:
    names = [value]
    # Only an explicitly written formulation suffix is separated, not salts,
    # compound groups or a guessed chemical synonym.
    core = value.split("及びこれを含有する製剤", 1)[0].rstrip("。")
    if core != value:
        names.append(core)
    return list(dict.fromkeys(names))


def transform(path: Path, retrieved: str, superseded_on: str | None = None) -> dict:
    data = json.loads(path.read_text(encoding="utf-8"))
    law_id = data["law_info"]["law_id"]
    law, container, categories = SUPPORTED[law_id]
    revision = data["revision_info"]
    start = revision["amendment_enforcement_date"]
    if not start:
        raise ValueError("source edition has no effective date; review explicitly")
    root = data["law_full_text"]
    # Search only the main law body for articles: supplementary transition
    # provisions may contain identically numbered Article nodes.
    bodies = [n for n in walk(root) if n.get("tag") == "MainProvision"]
    nodes = list(walk(bodies[0])) if container == "Article" else list(walk(root))
    entries = []
    found = set()
    definition_context = ""
    if law_id == "325AC0000000303":
        definition_context = "\n".join(text(n) for n in walk(bodies[0])
                                       if n.get("tag") == "Article" and n.get("attr", {}).get("Num") == "2")
    for node in nodes:
        number = node.get("attr", {}).get("Num")
        if node.get("tag") != container or number not in categories:
            continue
        found.add(number)
        parents = children(node, "Paragraph") if container == "Article" else [node]
        context = "\n".join(text(c) for p in parents for c in children(p, "ParagraphSentence"))
        for paragraph in parents:
            for item in children(paragraph, "Item"):
                sentences = children(item, "ItemSentence")
                if len(sentences) != 1:
                    raise ValueError("unexpected legal item sentence layout")
                main = children(sentences[0], "Sentence")[0]
                legal_name = text(main)
                # Delegations to Cabinet Order are not chemical entries.
                if legal_name.startswith("前各号に掲げる"):
                    continue
                parent_path = f"Paragraph/{paragraph['attr']['Num']}/" if container == "Article" else ""
                location = f"{container}/{number}/{parent_path}Item/{item['attr']['Num']}"
                notes = "\n".join(part for part in [text(item), context, definition_context] if part)
                entries.append(dict(
                    id=f"{law_id}:{location}", names=names_from_sentence(legal_name), cas_numbers=[],
                    legal_name=legal_name, designation=categories[number],
                    codes={"law_id": law_id, "source_revision_id": revision["law_revision_id"],
                           "effective_date_basis": "verified legal-text edition; not original substance designation date"},
                    notes=notes, scope=scope(legal_name, notes), effective=period(start),
                    announced_on=None, source_locator=location,
                ))
    if found != set(categories) or not entries:
        raise ValueError("required statutory list containers missing")
    provenance = source(path, "e-Gov / Digital Agency", revision["law_title"],
                        f"https://laws.e-gov.go.jp/api/2/law_data/{revision['law_revision_id']}",
                        "https://laws.e-gov.go.jp/terms", retrieved,
                        "Selected statutory substance lists only; all item/subitem/paragraph conditions retained; furigana removed from names; no CAS mappings inferred. Source edition dates retained.")
    return snapshot(law, provenance, entries, start, superseded_on or tomorrow(retrieved))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--retrieved-on", required=True)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--superseded-on", help="exclusive end, from the next official amendment's effective date")
    args = parser.parse_args()
    result = transform(args.input, args.retrieved_on, args.superseded_on)
    write_snapshot(args.output, result)
    print(f"{result['law']}: {len(result['entries'])} source entries")


if __name__ == "__main__":
    main()
