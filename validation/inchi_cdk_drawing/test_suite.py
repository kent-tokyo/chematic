from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from suite import BENZENE, MODES, case, inputs, save, score


class SuiteTests(unittest.TestCase):
    def test_paired_controls(self):
        a, b = inputs(None)
        self.assertEqual(a["expected"], b["expected"])
        self.assertNotEqual(a["sha256"], b["sha256"])
        self.assertEqual(a["mol"].splitlines()[:10], b["mol"].splitlines()[:10])
        for x, y in zip(a["mol"].splitlines()[10:16], b["mol"].splitlines()[10:16]):
            self.assertEqual(x[:6] + x[9:], y[:6] + y[9:])
            self.assertEqual(y[6:9], "  4")

    def test_no_partial_or_duplicate_results(self):
        cases = inputs(None)[:1]
        lines = ["\t".join(["0", mode, *BENZENE]) for mode in MODES]
        self.assertEqual([r["status"] for r in score(cases, lines)], ["match"] * 5)
        for bad in (lines[:-1], lines + lines[:1], ["-1\tdirect\tx\ty"]):
            with self.assertRaises(ValueError):
                list(score(cases, bad))

    def test_key_and_error(self):
        lines = ["\t".join(["0", m, *BENZENE]) for m in MODES]
        lines[1] = "0\tone_true\tERROR\tgeneration: unsupported bond"
        lines[2] = "0\tflags_true\t" + BENZENE[0] + "\tdifferent"
        rows = list(score(inputs(None)[:1], lines))
        self.assertEqual(rows[1]["status"], "generation_error")
        self.assertEqual(rows[2]["status"], "difference")

    def test_no_nonstandard_reference(self):
        with self.assertRaises(ValueError):
            case("a", "b", inputs(None)[0]["mol"], ["InChI=1BB/C", BENZENE[1]])

    def test_reference_must_match_the_input_text(self):
        drawing, _ = inputs(None)
        keys = [dict(dataset=name, id=str(i), record=i)
                for name, size in (("inchi", 2188), ("mcule", 2000)) for i in range(size)]
        cases = [dict(key, mol=drawing["mol"]) for key in keys]
        refs = [dict(key, reference=BENZENE, input_sha256=drawing["sha256"]) for key in keys]
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            save(folder / "cases.jsonl", cases)
            save(folder / "results.jsonl", refs)
            self.assertEqual(len(inputs(folder)), len(keys))

            # Keep the dataset, ID and ordinal intact while changing one atom.
            cases[0]["mol"] = drawing["mol"].replace(" C ", " N ", 1)
            save(folder / "cases.jsonl", cases)
            with self.assertRaisesRegex(ValueError, "input_sha256.*inchi"):
                inputs(folder)

            cases[0]["mol"] = drawing["mol"]
            save(folder / "cases.jsonl", cases)
            del refs[0]["input_sha256"]
            save(folder / "results.jsonl", refs)
            with self.assertRaisesRegex(ValueError, "input_sha256.*inchi"):
                inputs(folder)
