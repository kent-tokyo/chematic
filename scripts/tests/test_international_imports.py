import csv
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import zipfile
from scripts.generators.international_sources import pdf,tabular
from scripts.generators import acquire_international_regulatory as acquire
from scripts.generators import import_international_regulatory as importer
from scripts.checks.check_international_sources import verify_tsca

class InternationalImportTests(unittest.TestCase):
    def archive(self,root,extra=False):
        path=root/'qa.zip'
        with zipfile.ZipFile(path,'w') as z:
            for table,columns in tabular.TSCA_COLUMNS.items():
                fields=sorted(columns)+(['UNREVIEWED'] if extra else [])
                row={k:'' for k in fields};row.update(ID='QA-1',ACTIVITY='INACTIVE',FLAG='QA FLAG')
                if table=='TSCAINV':row.update(CASRN='9999999-99-5',ChemName='Synthetic QA only',DEF='QA definition',UVCB='UVCB')
                else:row.update(GenericName='Synthetic confidential QA family',ACCNO='QA-ACCESSION',PMNNO='QA-PMN')
                stream=io.StringIO();w=csv.DictWriter(stream,fieldnames=fields);w.writeheader();w.writerow(row);z.writestr(table+'_QA.csv',stream.getvalue())
        return path

    def test_all_epa_fields_generic_identity_and_inactive_flags_are_preserved(self):
        with tempfile.TemporaryDirectory() as tmp:
            data=importer.transform('us-tsca-zip',self.archive(Path(tmp)),'2026-12-27')
            self.assertEqual(len(data['entries']),2)
            verify_tsca(data,Path(tmp)/'qa.zip')
            generic=next(e for e in data['entries'] if e['codes'].get('confidential_identity'))
            self.assertEqual(generic['cas_numbers'],[])
            self.assertEqual(generic['codes']['accession_number'],'QA-ACCESSION')
            self.assertEqual(generic['codes']['ACTIVITY'],'INACTIVE')
            for e in data['entries']:
                raw=json.loads(e['codes']['source_row_json'])
                for k,v in raw.items():self.assertEqual(e['codes'][k],v)
            data['entries'][0]['codes']['FLAG']='lost flag'
            with self.assertRaisesRegex(AssertionError,'flag/column'):verify_tsca(data,Path(tmp)/'qa.zip')
            with self.assertRaisesRegex(ValueError,'headers'):importer.transform('us-tsca-zip',self.archive(Path(tmp),extra=True),'2026-12-27')

    def test_merged_reach_entries_and_cross_page_restrictions_are_not_lost(self):
        class Page:
            def get_text(self):return '02006R1907 — EN — 11.05.2026 — 068.001'
        class Table:
            col_count=2
            def extract(self):return [['28. Synthetic QA carcinogen\n29. Synthetic QA mutagen\n30. Synthetic QA reproductive toxicant','Common QA limitation'],['','Continued QA exemption'],['18a. QA lettered entry','Lettered QA restriction']]
        with patch.object(pdf,'tables',return_value=iter([(1,Page(),[Table()])])):
            entries,_=pdf.reach(Path('unused'),'2026-12-27',17)
        self.assertEqual([e['codes']['entry_number'] for e in entries],['28','29','30','18a'])
        for e in entries[:3]:self.assertIn('Continued QA exemption',e['codes']['restriction_conditions_raw'])

    def test_error_page_download_is_recorded_as_incomplete_not_importable_data(self):
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/'new-archive'
            def download(args,**kwargs):
                Path(args[args.index('--output')+1]).write_text('upstream error page')
            with patch('sys.argv',['acquire','eu-clp-annex6-pdf','--download','--rights-reviewed','--output',str(out)]),patch('subprocess.run',side_effect=download):
                with self.assertRaisesRegex(ValueError,'format'):acquire.main()
            self.assertFalse(json.loads((out/'acquisition.json').read_text())['complete'])

    def test_carbon_ranges_and_clp_index_numbers_are_not_cas_tokens(self):
        import re
        self.assertEqual(re.findall(pdf.CAS,'C16-18-2 and 601-014-00-0'),[])
        self.assertEqual(re.findall(pdf.CAS,'CAS No 71-43-2'),['71-43-2'])

    def test_explicit_network_and_rights_flags_are_required_before_any_download(self):
        for args in [['us-tsca-zip','--output','/unused'],['us-tsca-zip','--download','--output','/unused']]:
            with patch('sys.argv',['acquire']+args),patch('subprocess.run') as network:
                with self.assertRaises(SystemExit):acquire.main()
                network.assert_not_called()
        with patch('sys.argv',['import','us-tsca-zip','/unused','--retrieved-on','2026-12-27','--output','/unused']),patch.object(importer,'transform') as run:
            with self.assertRaises(SystemExit):importer.main()
            run.assert_not_called()

if __name__=='__main__':unittest.main()
