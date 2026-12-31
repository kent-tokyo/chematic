import unittest
from suite import BENZENE, MODES, case, inputs, score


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
