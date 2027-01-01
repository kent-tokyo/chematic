import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import run
import toolkits
from compare_toolkits import TOOLS, compare, read, status
from toolkits import convert

PAIR = ["InChI=1S/CH4/h1H4", "VNWKTOKETHGBQD-UHFFFAOYSA-N"]


def write(path, rows):
    path.write_text("".join(json.dumps(row) + "\n" for row in rows), encoding="utf8")


def build(folder):
    """Write a complete synthetic run through both conversion boundaries."""
    cases = [dict(dataset=name, record=n, id=str(n), mol=f"{name} {n} \u00e9\n")
             for name, (_, count, _) in run.DATA.items() for n in range(1, count + 1)]
    write(folder / "cases.jsonl", cases)
    output = "\n".join(["\t".join(PAIR)] * 4)
    with patch("run.subprocess.run") as worker:
        worker.return_value.stdout = output
        write(folder / "results.jsonl", [run.evaluate("worker", c) for c in cases])
    rows = [toolkits.evaluate(c, str, lambda _: PAIR) for c in cases]
    for tool in TOOLS:
        write(folder / (tool + ".jsonl"), rows)
    return cases


class ToolkitTests(unittest.TestCase):
    def test_stage(self):
        self.assertEqual(convert("", lambda _: None, None)[1].split(":")[0], "parse")
        self.assertEqual(convert("", str, lambda _: ("", ""))[1].split(":")[0], "generation")

    def test_pair(self):
        ref = ["InChI=1S/C2H2Cl2/c3-1-2-4/h1-2H/b2-1+", "key"]
        self.assertEqual(status(ref, ref), "match")
        self.assertEqual(status(ref, [ref[0], "other"]), "key_only")
        self.assertEqual(status(ref, [ref[0][:-1] + "-", "other"]), "stereo_only")
        self.assertEqual(status(ref, ["InChI=1S/Ar", "other"]), "formula")
        self.assertEqual(status(ref, ["ERROR", "parse: rejected"]), "parse_error")

    def test_duplicate(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "inputs.jsonl"
            path.write_text('{"dataset":"inchi","id":"01"}\n' * 2)
            with self.assertRaises(ValueError):
                read(path)

    def test_join_binds_results_to_input(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            cases = build(folder)
            self.assertEqual(compare(folder)["primary_nonmatches"], {"all_match": 4188})

            # Same dataset, ID and ordinal, but one changed block.
            old = cases[7]["mol"]
            cases[7]["mol"] = old + "changed\n"
            write(folder / "cases.jsonl", cases)
            with self.assertRaisesRegex(ValueError, "input_sha256.*results.jsonl"):
                compare(folder)
            cases[7]["mol"] = old
            write(folder / "cases.jsonl", cases)

            # Every file is checked: one stale row, then one written before digests.
            for name in ("results", *TOOLS):
                path = folder / (name + ".jsonl")
                saved = path.read_text(encoding="utf8")
                rows = [json.loads(line) for line in saved.splitlines()]
                for digest in (run.input_sha256("other"), None):
                    rows[-1]["input_sha256"] = digest
                    if digest is None:
                        del rows[-1]["input_sha256"]
                    write(path, rows)
                    with self.subTest(name=name, digest=digest), self.assertRaisesRegex(
                        ValueError, f"input_sha256.*{name}.jsonl"
                    ):
                        compare(folder)
                path.write_text(saved, encoding="utf8")
