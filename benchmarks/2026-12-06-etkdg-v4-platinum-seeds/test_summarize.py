"""Exercise denominator, stereo rejection and oracle-vs-selected accounting."""
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).with_name('summarize.py')

def entry(rmsd, energy, inverted=False):
    return {'outcome':'converged','rmsd_A':rmsd,'energy':energy,
            'external_energy':energy,'stereo':{'inverted':['a:1'] if inverted else [],'unassigned':[]},
            'geometry':{'bond_violations':0,'angle_violations':0,'heavy_atom_clashes':0}}

class SummaryTests(unittest.TestCase):
    def test_failed_selected_stereo_is_not_silently_counted_as_success(self):
        rows=[
            {'index':1,'candidate':[entry(.2,0,True),entry(.5,1)],'rdkit':[entry(.8,0)],'candidate_best_index':0,'rdkit_best_index':0,'expected_stereo':{'a:1':'R'}},
            {'index':2,'candidate':[entry(1.1,0)],'rdkit':[],'candidate_best_index':0,'rdkit_best_index':None,'expected_stereo':{}},
            {'index':3,'candidate':[entry(.9,0)],'rdkit':[entry(1.1,0)],'candidate_best_index':0,'rdkit_best_index':0,'expected_stereo':{}},
            {'index':4,'error':'bad input'},
        ]
        with tempfile.TemporaryDirectory() as tmp:
            source=Path(tmp)/'comparison.jsonl';output=Path(tmp)/'summary.json'
            source.write_text('\n'.join(json.dumps(x) for x in [{'selected':4},*rows])+'\n')
            subprocess.run([sys.executable,str(SCRIPT),'--comparison',str(source),'--output',str(output)],check=True,capture_output=True,text=True)
            s=json.loads(output.read_text())['summary']
        self.assertEqual(s['selected'],4)
        self.assertEqual(s['input_or_evaluation_errors'],1)
        self.assertEqual(s['candidate']['energy_selected_clean'],2)
        self.assertEqual(s['candidate']['best_stereo_mismatches'],1)
        self.assertEqual(s['candidate']['within_1_A'],1)
        self.assertEqual(s['candidate']['oracle_within_1_A'],2)
        self.assertEqual((s['paired']['both_clean'],s['paired']['candidate_only'],s['paired']['rdkit_only']), (1,1,1))

    def test_no_candidates_and_duplicate_ids(self):
        row={'index':7,'candidate':[],'rdkit':[],'candidate_best_index':None,'rdkit_best_index':None,'expected_stereo':{}}
        with tempfile.TemporaryDirectory() as tmp:
            source=Path(tmp)/'comparison.jsonl';output=Path(tmp)/'summary.json'
            source.write_text('\n'.join(json.dumps(x) for x in [{'selected':1},row])+'\n')
            subprocess.run([sys.executable,str(SCRIPT),'--comparison',str(source),'--output',str(output)],check=True,capture_output=True,text=True)
            s=json.loads(output.read_text())['summary']
            self.assertEqual(s['paired']['neither'],1)
            self.assertIsNone(s['paired']['bootstrap_mean_delta_95_A'])
            source.write_text('\n'.join(json.dumps(x) for x in [{'selected':2},row,row])+'\n')
            result=subprocess.run([sys.executable,str(SCRIPT),'--comparison',str(source),'--output',str(output)],capture_output=True,text=True)
            self.assertNotEqual(result.returncode,0)
            self.assertIn('duplicate indices',result.stderr)

if __name__=='__main__':unittest.main()
