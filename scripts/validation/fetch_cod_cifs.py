"""Download a pre-registered list of COD CIFs.

Usage: python fetch_cod_cifs.py OUT_DIR START:STOP:STEP [START:STOP:STEP ...]

Writes OUT_DIR/<id>.cif for every entry COD serves and OUT_DIR/manifest.json
with the id, HTTP outcome and SHA-256 of each file. Missing ids (COD numbers
have gaps) are recorded, not retried forever.
"""

from __future__ import annotations

import hashlib
import http.client
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

URL = "https://www.crystallography.net/cod/{}.cif"


def fetch(cod_id: int) -> tuple[str, bytes | None]:
    for attempt in range(4):
        try:
            req = urllib.request.Request(URL.format(cod_id), headers={"User-Agent": "chematic-validation"})
            with urllib.request.urlopen(req, timeout=60) as r:
                return "ok", r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return "missing", None
            status = f"http {e.code}"
        except (urllib.error.URLError, http.client.HTTPException, OSError) as e:
            status = f"error {e}"
        time.sleep(2**attempt)
    return status, None


def main() -> None:
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    ids = []
    for spec in sys.argv[2:]:
        start, stop, step = (int(x) for x in spec.split(":"))
        ids.extend(range(start, stop, step))
    manifest = []
    for cod_id in ids:
        status, data = fetch(cod_id)
        entry = {"id": cod_id, "status": status}
        if data is not None:
            (out / f"{cod_id}.cif").write_bytes(data)
            entry["sha256"] = hashlib.sha256(data).hexdigest()
        manifest.append(entry)
        time.sleep(0.5)
        if len(manifest) % 50 == 0:
            ok = sum(e["status"] == "ok" for e in manifest)
            print(f"{len(manifest)} requested, {ok} downloaded, last: {status}", flush=True)
    (out / "manifest.json").write_text(json.dumps(manifest, indent=1))
    ok = sum(e["status"] == "ok" for e in manifest)
    print(f"requested {len(ids)}, downloaded {ok}")


if __name__ == "__main__":
    main()
