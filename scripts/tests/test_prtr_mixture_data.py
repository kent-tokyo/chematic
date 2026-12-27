import copy
import json
import unittest
from scripts.checks.check_prtr_mixture_data import DATA, verify
class PrtrMixtureTests(unittest.TestCase):
    def test_source_and_negative_controls(self):
        data=json.loads((DATA/"jp-prtr-rules.json").read_text())
        self.assertEqual(verify(data),649)
        for field,value in [("threshold",{"value":"1","inclusive":False}),("exemptions",[]),("conversion_basis","invented"),("notes","")]:
            broken=copy.deepcopy(data);broken["rules"][0][field]=value
            with self.assertRaises(AssertionError):verify(broken)
if __name__=="__main__":unittest.main()
