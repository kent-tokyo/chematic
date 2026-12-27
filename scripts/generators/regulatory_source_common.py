"""Offline source/provenance helpers for the regulatory importers."""
from datetime import date, timedelta
import hashlib
import json
from pathlib import Path
import re


def source(path: Path, publisher: str, title: str, url: str, terms: str, retrieved: str, edits: str) -> dict:
    date.fromisoformat(retrieved)
    return dict(publisher=publisher, title=title, url=url, download_url=url,
                terms_url=terms, retrieved_on=retrieved, sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                attribution=f"Source: {publisher}; {title}",
                transformation=f"Edited by chematic, not endorsed by the source publisher. {edits}")


def snapshot(law: str, provenance: dict, entries: list, start: str, end: str | None) -> dict:
    result = dict(schema_version=2, id="",
                law=law, coverage=period(start, end), coverage_basis="verified_edition", source=provenance, entries=entries)
    stamp_snapshot(result)
    return result


def stamp_snapshot(data: dict) -> None:
    payload = json.dumps({k: v for k, v in data.items() if k != "id"}, ensure_ascii=False,
                         sort_keys=True, separators=(",", ":")).encode("utf-8")
    # Bind both the source artifact and the transformed content/coverage to
    # the edition ID. Reprocessing the same source must not reuse an old ID.
    digest = hashlib.sha256(payload).hexdigest()
    data["id"] = f"{data['law']}-{data['source']['retrieved_on']}-{data['source']['sha256'][:12]}-{digest[:12]}"


def period(start: str, end: str | None = None) -> dict:
    return {"from": start, "until": end}


def tomorrow(day: str) -> str:
    return (date.fromisoformat(day) + timedelta(days=1)).isoformat()


def write_snapshot(path: Path, data: dict) -> None:
    stamp_snapshot(data)
    # Metadata followed by one source entry per line for reviewable updates.
    metadata = json.dumps({k: v for k, v in data.items() if k != "entries"}, ensure_ascii=False, indent=2)[:-1].rstrip()
    rows = ",\n".join("    " + json.dumps(e, ensure_ascii=False, separators=(",", ":")) for e in data["entries"])
    path.write_text(metadata + ',\n  "entries": [\n' + rows + "\n  ]\n}\n", encoding="utf-8")


def cas_values(raw: str) -> list[str]:
    from scripts.generators.import_jp_regulatory import valid_cas
    result = list(dict.fromkeys(re.findall(r"(?<![0-9])[1-9][0-9]{1,6}-[0-9]{2}-[0-9](?![0-9])", raw)))
    if not all(valid_cas(c) for c in result):
        raise ValueError(f"source contains an invalid CAS number: {raw!r}")
    return result


def scope(name: str, notes: str = "") -> str:
    if any(s in name + notes for s in ["除く", "限る", "含有", "ただし"]):
        return "conditional"
    if any(s in name for s in ["及び", "塩類", "化合物", "異性体"]):
        return "group"
    return "named_substance"
