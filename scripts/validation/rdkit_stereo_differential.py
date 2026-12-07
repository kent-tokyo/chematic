#!/usr/bin/env python3
"""Stereochemistry differential: chematic vs RDKit on pinned corpora.

Lanes, compared molecule by molecule on ``Chem.MolFromSmiles(s)`` and
``chematic.from_smiles(s).rdkit_parsed()``:

- ``cip`` / ``cip_legacy``: ``cip_stereo()`` (default engine) and
  ``cip_stereo(mode="legacy")`` against ``rdCIPLabeler.AssignCIPLabels``
  (atom R/S/r/s and double-bond E/Z; ``seqCis``/``seqTrans`` read as Z/E).
  Molecules where both sides report nothing are not counted.
- ``chiral_centers``: ``rdkit_chiral_centers(include_unassigned=True)`` against
  ``FindMolChiralCenters(includeUnassigned=True)``.
- ``smiles``: ``rdkit_smiles`` against ``MolToSmiles`` (stereo-bearing only).
- ``isomer_count``: ``rdkit_stereoisomer_count()`` against
  ``GetStereoisomerCount``.
- ``isomers``: ``rdkit_stereoisomer_smiles()`` against ``EnumerateStereoisomers``
  (at most 64 isomers); RDKit strings are also compared after a reparse,
  because RDKit's enumerator can emit a non-canonical spelling.

Corpora: the rdkit-js 10k browser corpus, the COSMolKit stress corpus, and a
derived set of fully specified stereoisomers (up to three per molecule,
``StereoEnumerationOptions(maxIsomers=3, rand=random.Random(line_index))``).

Enhanced stereo (``enhanced-v1``): each stereoisomer with a legacy chiral
centre gets random ``a:``/``o<n>:``/``&<n>:`` groups
(``random.Random(line_index)``); ``chematic.from_cxsmiles`` is compared with
``Chem.MolFromSmiles`` on ``rdkit_cx_smiles`` vs ``MolToCXSmiles``,
``rdkit_stereoisomer_count`` and ``rdkit_stereoisomer_smiles``.

Every mismatch is classified; ``--output`` gets counts plus examples.
"""
import argparse
import hashlib
import json
import random
import warnings
from collections import Counter
from pathlib import Path

warnings.filterwarnings('ignore', category=DeprecationWarning)

import chematic  # noqa: E402
import rdkit  # noqa: E402
from rdkit import Chem, RDLogger  # noqa: E402
from rdkit.Chem import rdCIPLabeler  # noqa: E402
from rdkit.Chem.EnumerateStereoisomers import (  # noqa: E402
    EnumerateStereoisomers, GetStereoisomerCount, StereoEnumerationOptions)

RDLogger.DisableLog('rdApp.*')
ROOT = Path(__file__).resolve().parents[2]
CORPORA = {
    'rdkit-js-10k': ROOT / 'validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi',
    'stress-v1': ROOT / 'validation/cosmolkit_comparison/corpora/stress-v1.smi',
}
LANES = ('cip', 'cip_legacy', 'chiral_centers', 'smiles', 'isomer_count', 'isomers')
EXAMPLES = 8


def read_smiles(path):
    return [line.split()[0] for line in path.read_text().splitlines() if line.strip()]


def stereoisomer_corpus(sources):
    out = []
    for rows in sources:
        for i, smi in enumerate(rows):
            m = Chem.MolFromSmiles(smi)
            if m is None or GetStereoisomerCount(m) < 2:
                continue
            opts = StereoEnumerationOptions(maxIsomers=3, rand=random.Random(i), unique=True)
            try:
                for iso in EnumerateStereoisomers(m, options=opts):
                    again = Chem.MolFromSmiles(Chem.MolToSmiles(iso))
                    if again is not None:
                        out.append(Chem.MolToSmiles(again))
            except Exception:  # noqa: BLE001 - RDKit enumeration failures are skipped
                continue
    return out


def rdkit_cip(m):
    m = Chem.Mol(m)
    rdCIPLabeler.AssignCIPLabels(m)
    out = [('a', a.GetIdx(), a.GetProp('_CIPCode')) for a in m.GetAtoms() if a.HasProp('_CIPCode')]
    for b in m.GetBonds():
        if b.HasProp('_CIPCode'):
            ends = sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
            out.append(('b', *ends, b.GetProp('_CIPCode')))
    return sorted(out)


def chematic_cip(m, mode):
    out = []
    rows = m.cip_stereo(mode=mode) if mode else m.cip_stereo()
    for r in rows:
        if 'cumulene_atoms' in r:
            continue
        d = r['descriptor']
        if 'bond_idx' in r:
            out.append(('b', *sorted(r['bond_atoms']), {'seqCis': 'Z', 'seqTrans': 'E'}.get(d, d)))
        else:
            out.append(('a', r['atom_idx'], d))
    return sorted(out)


def classify_cip(smi, rd, ch, unresolved):
    """Mismatch classes for one molecule's CIP labels."""
    r = {k[:-1]: k[-1] for k in rd}
    c = {k[:-1]: k[-1] for k in ch}
    reasons = {u['atom_idx']: u['reason'] for u in unresolved}
    dative = '->' in smi or '<-' in smi
    classes = []
    for key in sorted(set(r) | set(c)):
        if r.get(key) == c.get(key):
            continue
        if key in r and key not in c:
            if key[0] == 'a' and key[1] in reasons:
                kind = f'abstain_{reasons[key[1]]}'
            else:
                kind = 'missing_' + ('atom' if key[0] == 'a' else 'bond')
        elif key in c and key not in r:
            kind = 'extra_' + ('atom' if key[0] == 'a' else 'bond')
        else:
            kind = 'wrong_' + ('atom' if key[0] == 'a' else 'bond')
        if dative and not kind.startswith('abstain'):
            kind += '_dative'
        classes.append(kind)
    return classes


def run_lane(lane, smi, rm, cm):
    """(rdkit value, chematic value, mismatch classes) or None when not compared."""
    if lane in ('cip', 'cip_legacy'):
        try:
            rd = rdkit_cip(rm)
        except RuntimeError:
            return None  # RDKit's own digraph limit
        ch = chematic_cip(cm, 'legacy' if lane == 'cip_legacy' else None)
        if not rd and not ch:
            return None
        if rd == ch:
            return rd, ch, []
        unresolved = cm.cip_stereo_unresolved() if lane == 'cip' else []
        return rd, ch, classify_cip(smi, rd, ch, unresolved)
    if lane == 'chiral_centers':
        rd = sorted(Chem.FindMolChiralCenters(rm, includeUnassigned=True))
        ch = sorted(cm.rdkit_chiral_centers(include_unassigned=True))
        return rd, ch, [] if rd == ch else ['mismatch']
    if lane == 'smiles':
        rd = Chem.MolToSmiles(rm)
        if not any(ch in rd for ch in '@/\\'):
            return None
        ch = cm.rdkit_smiles
        return rd, ch, [] if rd == ch else ['mismatch']
    if lane == 'isomer_count':
        rd = GetStereoisomerCount(rm)
        ch = cm.rdkit_stereoisomer_count()
        return rd, ch, [] if rd == ch else ['mismatch']
    if lane == 'isomers':
        if GetStereoisomerCount(rm) > 64:
            return None
        rd = sorted(Chem.MolToSmiles(i) for i in EnumerateStereoisomers(rm))
        ch = sorted(cm.rdkit_stereoisomer_smiles())
        if rd == ch:
            return rd, ch, []
        reparsed = sorted(Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in rd)
        return rd, ch, ['rdkit_noncanonical_spelling' if reparsed == ch else 'mismatch']
    raise ValueError(lane)


def run_corpus(rows):
    counts = {lane: Counter() for lane in LANES}
    examples = {lane: {} for lane in LANES}
    molecules = 0
    for smi in rows:
        rm = Chem.MolFromSmiles(smi)
        if rm is None:
            continue
        try:
            cm = chematic.from_smiles(smi).rdkit_parsed()
        except Exception:  # noqa: BLE001 - counted, not compared
            counts['cip']['chematic_parse_error'] += 1
            continue
        molecules += 1
        for lane in LANES:
            try:
                got = run_lane(lane, smi, rm, cm)
            except Exception as error:  # noqa: BLE001
                got = (None, f'{type(error).__name__}: {error}'[:160], ['chematic_error'])
            if got is None:
                continue
            counts[lane]['compared'] += 1
            rd, ch, classes = got
            if classes:
                counts[lane]['molecules_differing'] += 1
            for kind in classes:
                counts[lane][kind] += 1
                bucket = examples[lane].setdefault(kind, [])
                if len(bucket) < EXAMPLES:
                    bucket.append({'smiles': smi, 'rdkit': rd, 'chematic': ch})
    return {
        'molecules': molecules,
        'lanes': {lane: dict(sorted(c.items())) for lane, c in counts.items()},
        'examples': examples,
    }


def enhanced_corpus(isomers):
    out = []
    for i, smi in enumerate(isomers):
        m = Chem.MolFromSmiles(smi)
        if m is None:
            continue
        centres = [a for a, _ in Chem.FindMolChiralCenters(m)]
        if not centres:
            continue
        rnd = random.Random(i)
        rnd.shuffle(centres)
        parts, k, ids = [], 0, {'o': 0, '&': 0}
        while k < len(centres):
            size = rnd.randint(1, max(1, len(centres) - k))
            kind = rnd.choice(['a', 'o', 'o', '&', '&'])
            atoms = ','.join(map(str, centres[k:k + size]))
            k += size
            if kind == 'a':
                parts.append(f'a:{atoms}')
            else:
                ids[kind] += 1
                parts.append(f'{kind}{ids[kind]}:{atoms}')
            if rnd.random() < 0.3:
                break  # leave some centres outside every group
        out.append(f"{smi} |{','.join(parts)}|")
    return out


def run_enhanced(rows):
    lanes = ('cx_smiles', 'isomer_count', 'isomers')
    counts = {lane: Counter() for lane in lanes}
    examples = {lane: {} for lane in lanes}
    molecules = 0
    for smi in rows:
        rm = Chem.MolFromSmiles(smi)
        if rm is None:
            continue
        cm = chematic.from_cxsmiles(smi)[0]
        molecules += 1
        for lane in lanes:
            try:
                if lane == 'cx_smiles':
                    rd, ch = Chem.MolToCXSmiles(rm), cm.rdkit_cx_smiles()
                elif lane == 'isomer_count':
                    rd, ch = GetStereoisomerCount(rm), cm.rdkit_stereoisomer_count()
                else:
                    if GetStereoisomerCount(rm) > 64:
                        continue
                    rd = sorted(Chem.MolToSmiles(i) for i in EnumerateStereoisomers(rm))
                    ch = sorted(cm.rdkit_stereoisomer_smiles())
                kind = None if rd == ch else 'mismatch'
                if kind and lane == 'isomers' and sorted(
                        Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in rd) == ch:
                    kind = 'rdkit_noncanonical_spelling'
            except Exception as error:  # noqa: BLE001
                rd, ch, kind = None, f'{type(error).__name__}: {error}'[:160], 'chematic_error'
            counts[lane]['compared'] += 1
            if kind:
                counts[lane]['molecules_differing'] += 1
                counts[lane][kind] += 1
                bucket = examples[lane].setdefault(kind, [])
                if len(bucket) < EXAMPLES:
                    bucket.append({'smiles': smi, 'rdkit': rd, 'chematic': ch})
    return {
        'molecules': molecules,
        'lanes': {lane: dict(sorted(c.items())) for lane, c in counts.items()},
        'examples': examples,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--only-manifest', type=Path,
                   help='run only on the SMILES of this PDB-ligand manifest (rows[].smiles), '
                        'as corpus "manifest" with its stereoisomers; skips the default corpora')
    args = p.parse_args()
    if args.only_manifest:
        smiles = [row['smiles'] for row in json.loads(args.only_manifest.read_text())['rows']]
        sources = {'manifest': smiles}
    else:
        sources = {name: read_smiles(path) for name, path in CORPORA.items()}
    corpora = dict(sources)
    corpora['stereoisomers-v1'] = stereoisomer_corpus(sources.values())
    result = {
        'schema': 'chematic.stereo-rdkit-differential.v1',
        'chematic': chematic.__version__,
        'rdkit': rdkit.__version__,
        'corpora': {},
    }
    for name, rows in corpora.items():
        digest = hashlib.sha256('\n'.join(rows).encode()).hexdigest()
        summary = run_corpus(rows)
        summary['rows'] = len(rows)
        summary['rows_sha256'] = digest
        result['corpora'][name] = summary
        lanes = summary['lanes']
        print(name, {lane: (c.get('compared', 0), c.get('molecules_differing', 0)) for lane, c in lanes.items()})
    rows = enhanced_corpus(corpora['stereoisomers-v1'])
    summary = run_enhanced(rows)
    summary['rows'] = len(rows)
    summary['rows_sha256'] = hashlib.sha256('\n'.join(rows).encode()).hexdigest()
    result['corpora']['enhanced-v1'] = summary
    print('enhanced-v1', {lane: (c.get('compared', 0), c.get('molecules_differing', 0))
                          for lane, c in summary['lanes'].items()})
    args.output.write_text(json.dumps(result, indent=1, sort_keys=True) + '\n')


if __name__ == '__main__':
    main()
