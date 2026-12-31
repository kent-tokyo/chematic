import unittest

from run import compare, records


class Validation(unittest.TestCase):
    def test_records(self):
        mol = "\nprogram\n\n  0  0 V2000\nM  END\n"
        block = mol + ">  <ID>\n 001 \n\n> <other>\nx\n\n$$$$\n"
        self.assertEqual(list(records(block.replace("\n", "\r\n"), "ID")), [("001", mol)])
        for bad in (block * 2, block[:-5], block.replace("<ID>", "<other>"),
                    block.replace("001", ""), block.replace("V2000", "V3000")):
            with self.assertRaises(ValueError):
                list(records(bad, "ID"))

    def test_status(self):
        ref = ["InChI=1S/Ar", "key"]
        self.assertEqual(compare(ref, ref), "match")
        self.assertEqual(compare(ref, [ref[0], "different"]), "key_difference")
        self.assertEqual(compare(ref, ["other", "key"]), "inchi_difference")
        self.assertEqual(compare(ref, ["ERROR", "parse: detail"]), "parse_error")
        self.assertEqual(compare(["ERROR", "bad"], ref), "reference_error")
