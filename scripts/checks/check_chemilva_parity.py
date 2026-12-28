#!/usr/bin/env python3
"""Record or check the pre-migration CLI results of sds/ghs/regulatory/mixture.

    check_chemilva_parity.py record <binary>   # writes tests/chemilva/baseline.json (old build only)
    check_chemilva_parity.py check <binary>     # exits 1 on any difference from that file
    check_chemilva_parity.py accept <binary>    # writes the current differences to
                                                # intended.json (review them first)

intended.json holds the deliberate result changes made after the port; the
baseline stays frozen.

Comparison ignores JSON object key order only. Array order, nulls, missing keys
and the spelling of numbers (1 vs 1.0) are all significant.
"""
import copy
import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
INPUTS = ROOT / "tests/chemilva/inputs"
BASELINE = ROOT / "tests/chemilva/baseline.json"
INTENDED = ROOT / "tests/chemilva/intended.json"
DATA = sorted(ROOT.glob("crates/che*-regulatory/data/**/*"))
INLINE_LIMIT = 16_000
DAY = "2026-12-27"


def load(name):
    return json.loads((INPUTS / name).read_text())


def cases():
    """(name, argv, stdin). Relative file arguments resolve inside INPUTS."""
    out = []

    def add(name, argv, stdin=None):
        if stdin is not None and not isinstance(stdin, str):
            stdin = json.dumps(stdin, ensure_ascii=False)
        out.append((name, argv, stdin))

    sds = load("synthetic-sds.json")

    def sds_case(name, edit):
        d = copy.deepcopy(sds)
        edit(d)
        add(f"sds/{name}", ["sds", "-"], d)

    add("sds/ok", ["sds", "synthetic-sds.json"])
    add("sds/roundtrip", ["sds", "synthetic-sds.json", "--roundtrip"])
    add("sds/not-json", ["sds", "-"], "{")
    comp = lambda d: d["composition"]["components"][0]
    sds_case("schema-99", lambda d: d.update(schema_version=99))
    sds_case("empty-text", lambda d: d["sections"][0].update(text=""))
    sds_case("missing-section", lambda d: d["sections"].pop(3))
    sds_case("duplicate-section", lambda d: d["sections"][1].update(number=1))
    sds_case("swapped-sections", lambda d: d["sections"].reverse())
    sds_case("broken-ref", lambda d: d["sections"][0]["references"][0].update(source_id="none"))
    sds_case("bad-cas", lambda d: comp(d).update(cas="71-43-3"))
    sds_case("withheld-identity", lambda d: comp(d).update(cas=None, identity_note=""))
    sds_case("complete-empty", lambda d: d["composition"].update(components=[]))
    sds_case("incomplete-empty", lambda d: d["composition"].update(components=[], complete=False))
    sds_case("under-100", lambda d: comp(d)["concentration"].update(min=10, max=99.999999999))
    sds_case("over-100", lambda d: d["composition"]["components"].append(
        dict(comp(d), id="b", concentration={"min": 0.000000001, "max": 1, "basis": "mass_percent"})))
    sds_case("mixed-basis", lambda d: d["composition"]["components"].append(
        dict(comp(d), id="b", concentration={"min": 1, "max": 1, "basis": "mole_percent"})))
    sds_case("zero", lambda d: comp(d)["concentration"].update(min=0, max=100))
    text = json.dumps(sds, ensure_ascii=False)
    for name, value in [("exponent", "1e2"), ("ninth-decimal", "99.999999999"), ("tenth-decimal", "99.9999999999")]:
        add(f"sds/{name}", ["sds", "-"], text.replace('"min": 100,', f'"min": {value},'))
        add(f"sds/{name}-roundtrip", ["sds", "-", "--roundtrip"], text.replace('"min": 100,', f'"min": {value},'))
    sds_case("ghs-only-component", lambda d: d["ghs"][0].update(subject={"kind": "component", "id": "a"}))
    claim = {"law": "jp_prtr", "subject": {"kind": "product"}, "as_of": DAY, "status": "applicable",
             "conditions_verified": False, "rationale": "synthetic", "references": [{"source_id": "qa", "locator": "x"}]}
    sds_case("unverified-claim", lambda d: d.update(regulations=[claim]))
    sds_case("claim-date", lambda d: d.update(regulations=[dict(claim, as_of="2026-01-01", status="needs_review")]))

    ghs = ["ghs", "--catalog", "synthetic-catalog.json"]
    where = ["--jurisdiction", "TEST", "--as-of", DAY]
    add("ghs/name", ghs + where + ["--name", "Synthetic QA material"])
    add("ghs/cas", ghs + where + ["--cas", "9999999-99-5"])
    add("ghs/absent", ghs + where + ["--cas", "71-43-2"])
    add("ghs/bad-cas", ghs + where + ["--cas", "71-43-3"])
    add("ghs/outside-period", ghs + ["--jurisdiction", "TEST", "--as-of", "2026-12-28", "--cas", "9999999-99-5"])
    add("ghs/jurisdiction", ghs + ["--as-of", DAY, "--cas", "9999999-99-5"])
    lines = '{"cas":"9999999-99-5"}\n\n{"name":"absent"}\n{"cas":"bad"}\n'
    add("ghs/jsonl", ghs + where + ["--input", "-"], lines)
    add("ghs/no-catalog", ["ghs", "--as-of", DAY, "--cas", "71-43-2"])

    reg = ["regulatory"]
    for name, extra in [
        ("cas", ["--cas", "71-43-2"]),
        ("name", ["--name", "ベンゼン"]),
        ("absent", ["--cas", "64-17-5"]),
        ("bad-cas", ["--cas", "71-43-3"]),
        ("jurisdiction", ["--cas", "71-43-2", "--jurisdiction", "US"]),
    ]:
        add(f"regulatory/{name}", reg + extra + ["--as-of", DAY])
    add("regulatory/before", reg + ["--cas", "71-43-2", "--as-of", "2023-03-31"])
    add("regulatory/first-day", reg + ["--cas", "71-43-2", "--as-of", "2023-04-01"])
    add("regulatory/after", reg + ["--cas", "71-43-2", "--as-of", "2026-12-28"])
    add("regulatory/bad-date", reg + ["--cas", "71-43-2", "--as-of", "2026-02-30"])
    add("regulatory/jsonl", reg + ["--input", "-", "--as-of", DAY], '{"cas":"71-43-2"}\nx\n')
    for law in ["jp_prtr", "jp_ishl", "jp_pdscl", "jp_cscl"]:
        for cas in ["71-43-2", "108-10-1", "67-56-1"]:
            add(f"regulatory/{law}/{cas}", reg + ["--law", law, "--cas", cas, "--as-of", DAY])
    add("regulatory/law-conflict", reg + ["--law", "jp_prtr", "--jurisdiction", "US", "--cas", "71-43-2", "--as-of", DAY])
    add("regulatory/unknown-law", reg + ["--law", "nope", "--cas", "71-43-2", "--as-of", DAY])
    intl = reg + ["--registry", "synthetic-international.json"]
    for law, ns, code in [("eu_reach", "entry_number", "QA-ANNEX"), ("eu_clp", "index_number", "QA-INDEX"),
                          ("us_tsca", "accession_number", "QA-ACCESSION"), ("cn_iecsc", "serial_number", "QA-SERIAL"),
                          ("kr_kreach", "ke_number", "QA-KE")]:
        for label, day in [("in", DAY), ("out", "2026-12-28")]:
            add(f"regulatory/{law}/code-{label}", intl + ["--law", law, "--namespace", ns, "--code", code, "--as-of", day])

    mix = load("synthetic-mixture.json")
    rules = ["--rules", "synthetic-rules.json"]

    def mix_case(name, edit, day=DAY, extra=rules):
        m = copy.deepcopy(mix)
        edit(m)
        add(f"mixture/{name}", ["mixture", "-", "--as-of", day] + extra, m)

    mix_case("ok", lambda m: None)
    mix_case("default-rules", lambda m: None, extra=[])
    mix_case("no-facts", lambda m: m.update(facts=[]))
    mix_case("incomplete", lambda m: m.update(composition_complete=False))
    mix_case("mixed-basis", lambda m: m["components"][1].update(basis="volume_percent"))
    mix_case("tenth-decimal", lambda m: m["components"][0]["concentration"].update(min="0.2999999999"))
    mix_case("outside", lambda m: None, day="2027-06-01")
    return out


def canonical(text):
    """Sorted-key form with number spelling kept; None when not JSON."""
    try:
        value = json.loads(text, parse_float=lambda s: "#num:" + s, parse_int=lambda s: "#num:" + s)
    except ValueError:
        return None
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def normal_output(text):
    whole = canonical(text)
    if whole is not None:
        return whole
    return "\n".join(canonical(line) or line for line in text.split("\n"))


def sha(data):
    return hashlib.sha256(data).hexdigest()


def run(binary, argv, stdin):
    p = subprocess.run([binary, *argv], input=(stdin or "").encode(), capture_output=True, cwd=INPUTS)
    return p.returncode, p.stdout.decode(), p.stderr.decode()


def snapshot(binary):
    results = {}
    for name, argv, stdin in cases():
        code, out, err = run(binary, argv, stdin)
        out = normal_output(out)
        # The two binaries differ only in the program name they print.
        err = err.replace("chemilva", "chematic")
        files = {a: sha((INPUTS / a).read_bytes()) for a in argv if a.endswith(".json")}
        entry = {"argv": argv, "exit": code, "stderr": err, "input_sha256": files}
        if stdin is not None:
            entry["stdin_sha256"] = sha(stdin.encode())
        if len(out) > INLINE_LIMIT:
            entry["stdout_sha256"], entry["stdout_bytes"] = sha(out.encode()), len(out.encode())
        else:
            entry["stdout"] = out
        results[name] = entry
    return results


def main():
    mode, binary = sys.argv[1], str(Path(sys.argv[2]).resolve())
    results = snapshot(binary)
    data = {p.name: sha(p.read_bytes()) for p in DATA if p.is_file()}
    if mode == "record":
        commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
        doc = {"recorded_at_commit": commit, "data_sha256": data, "cases": results}
        BASELINE.write_text(json.dumps(doc, ensure_ascii=False, indent=1, sort_keys=True) + "\n")
        print(f"recorded {len(results)} cases")
        return 0
    old = json.loads(BASELINE.read_text())
    if mode == "accept":
        doc = {
            "cases": {n: e for n, e in results.items() if old["cases"].get(n) != e},
            "data_sha256": {n: data[n] for n, h in old["data_sha256"].items() if data.get(n) != h},
        }
        INTENDED.write_text(json.dumps(doc, ensure_ascii=False, indent=1, sort_keys=True) + "\n")
        print(f"accepted {len(doc['cases'])} cases, {len(doc['data_sha256'])} data files")
        return 0
    if INTENDED.exists():
        for key, value in json.loads(INTENDED.read_text()).items():
            old[key].update(value)
    bad = sorted(n for n in set(old["cases"]) | set(results) if old["cases"].get(n) != results.get(n))
    moved = sorted(n for n, h in old["data_sha256"].items() if data.get(n) != h)
    print(f"cases {len(old['cases'])}: match {len(old['cases']) - len(bad)}, differ {len(bad)}; "
          f"data files {len(old['data_sha256'])}: differ {len(moved)}")
    for n in bad + moved:
        print("  DIFF", n)
    return 1 if bad or moved else 0


if __name__ == "__main__":
    sys.exit(main())
