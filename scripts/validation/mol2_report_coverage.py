#!/usr/bin/env python3
"""Check selected report flags against the exposed 400-row MOL2 triage.

Supply the report.json produced by benchmarks/2026-12-06-mol2-400/classify.py
from PR #1654. This comparison measures warning coverage, not round-trip
correctness or general sensitivity and specificity.
"""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('classification')
    parser.add_argument('corpus')
    args = parser.parse_args()
    reference = json.loads(Path(args.classification).read_text())
    RDLogger.DisableLog('rdApp.*')
    if reference['rows'] != 400:
        raise ValueError('expected the 400-row classification')
    flags = {row['i']: set(row['flags']) for row in reference['differences']}
    outputs = {row['i']: row['output'] for row in reference['differences']}
    corpus = Path(args.corpus).read_bytes()
    expected_hash = 'f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f'
    if hashlib.sha256(corpus).hexdigest() != expected_hash:
        raise ValueError('unexpected corpus hash')
    smiles = [line.split()[0] for line in corpus.decode('utf-8').splitlines() if line.strip()][:400]
    if len(smiles) != 400:
        raise ValueError('corpus has fewer than 400 records')
    counts = Counter()
    risk_rows = []
    for i, text in enumerate(smiles):
        result = chematic.convert_to_mol2_with_report(text, 'smi')
        report, = result['structures']
        molecule = Chem.MolFromMol2Block(result['text'])
        source = Chem.MolFromSmiles(text)
        if molecule is None or source is None:
            raise ValueError(f'RDKit parse failure in row {i}')
        expected = outputs.get(i, Chem.MolToSmiles(source))
        counts['rdkit_readback_matches_reference'] += Chem.MolToSmiles(molecule) == expected
        added = 'atom_stereo_added' in flags.get(i, ())
        lost = 'atom_stereo_lost' in flags.get(i, ())
        risk = bool(report['flat_unconfigured_four_neighbor_s_or_p'])
        configured = bool(report['configured_stereo_atoms'])
        counts['rows'] += 1
        counts['added_tag_rows'] += added
        counts['added_tag_rows_with_risk'] += added and risk
        counts['lost_tag_rows'] += lost
        counts['lost_tag_rows_with_configured_atom'] += lost and configured
        if risk:
            risk_rows.append(i)
    print(json.dumps({'counts': dict(counts), 'risk_rows': risk_rows}, indent=2))


if __name__ == '__main__':
    main()
