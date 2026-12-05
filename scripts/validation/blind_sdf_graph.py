"""Coordinate-blind V2000 graph extraction for pre-evaluation overlap checks.

This is a building block, not an attestation that a candidate source is unused
or a complete overlap auditor. Reference coordinates and SD properties must not
be sent to RDKit or written to audit output. Unsupported records fail closed.
"""
import hashlib
import re

from rdkit import Chem
from rdkit.Chem import rdMolHash
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold

MAX_BLOCK_BYTES = 2_000_000
MAX_ATOMS = 256


class BlindGraphError(ValueError):
    """A data-independent reason a record cannot be screened safely."""


def coordinate_blind_molblock(record):
    """Replace headers/coordinates and drop SD properties before RDKit parsing.

    Only strict V2000 is accepted. Atom and bond records and CTAB property
    lines through M END are retained; text fields after M END are discarded.
    """
    if not isinstance(record, bytes) or len(record) > MAX_BLOCK_BYTES:
        raise BlindGraphError('invalid_or_oversize_record')
    # Work on bytes so reference coordinates, headers and SD-property values
    # are neither decoded nor passed to the molecular parser.
    lines = record.splitlines()
    if len(lines) < 5:
        raise BlindGraphError('unsupported_ctab_format')
    try:
        counts = lines[3].decode('ascii')
    except UnicodeDecodeError as error:
        raise BlindGraphError('invalid_counts') from error
    if len(counts) < 39 or counts[33:39] != ' V2000' or counts[39:].strip():
        raise BlindGraphError('unsupported_ctab_format')
    if not all(part.lstrip('+-').isdigit() for part in counts[:33].split()):
        raise BlindGraphError('invalid_counts')
    try:
        n_atoms, n_bonds = int(counts[:3]), int(counts[3:6])
    except ValueError as error:
        raise BlindGraphError('invalid_counts') from error
    if not 1 <= n_atoms <= MAX_ATOMS or n_bonds < 0:
        raise BlindGraphError('unsupported_size')
    after_bonds = 4 + n_atoms + n_bonds
    if len(lines) <= after_bonds:
        raise BlindGraphError('truncated_ctab')
    try:
        end = next(i for i in range(after_bonds, len(lines)) if lines[i].strip() == b'M  END')
    except StopIteration as error:
        raise BlindGraphError('missing_ctab_end') from error
    raw_atoms = lines[4:4+n_atoms]
    if any(len(line) < 34 for line in raw_atoms):
        raise BlindGraphError('truncated_atom_line')
    try:
        # Drop the first 30 bytes before decoding any atom line.
        atom_tails = [line[30:].decode('ascii') for line in raw_atoms]
        bonds = [line.decode('ascii') for line in lines[4+n_atoms:after_bonds]]
        properties = [line.decode('ascii') for line in lines[after_bonds:end]]
    except UnicodeDecodeError as error:
        raise BlindGraphError('non_ascii_graph_field') from error
    for tail in atom_tails:
        if tail[39:].strip():
            raise BlindGraphError('unsupported_atom_extension')
        if not re.fullmatch(r'(?:[A-Za-z]{1,2}|\*)', tail[:4].strip()):
            raise BlindGraphError('unsupported_atom_symbol')
        if not all(part.lstrip('+-').isdigit() for part in tail[4:39].split()):
            raise BlindGraphError('invalid_atom_properties')
    for line in bonds:
        if len(line) < 9 or len(line) > 21 or not all(
                part.lstrip('+-').isdigit() for part in line.split()):
            raise BlindGraphError('invalid_bond_line')
    # Only fixed-schema graph properties are passed through. S-group data,
    # aliases and other text-bearing extensions must not reach the parser.
    for line in properties:
        if not any(line.startswith(prefix) for prefix in ('M  CHG', 'M  ISO', 'M  RAD')):
            raise BlindGraphError('unsupported_ctab_property')
        if not all(part.lstrip('+-').isdigit() for part in line[6:].split()):
            raise BlindGraphError('invalid_ctab_property')
    clean = ['blind', '  chematic          2D', '', counts]
    clean.extend('    0.0000' * 3 + tail for tail in atom_tails)
    clean.extend(bonds)
    clean.extend(properties)
    clean.append('M  END')
    return '\n'.join(clean) + '\n'


def mol_from_blind_record(record):
    block = coordinate_blind_molblock(record)
    try:
        mol = Chem.MolFromMolBlock(block, sanitize=True, removeHs=False, strictParsing=True)
    except Exception as error:
        raise BlindGraphError('graph_parse_failed') from error
    if mol is None:
        raise BlindGraphError('graph_parse_failed')
    return mol


def _digest(kind, value):
    return hashlib.sha256((kind + '\0' + value).encode('utf-8')).hexdigest()


def graph_keys(mol):
    """Return opaque exact, normalized-tautomer and non-chiral scaffold keys.

    Multi-component, wildcard, isotopic, query, radical, unsupported-element
    and incompletely enumerated structures are refused. Empty or unavailable Murcko scaffolds have a null key and a
    distinct status; neither proves non-overlap. These keys do not prove source
    novelty or complete the eligibility decision.
    """
    if mol is None or mol.GetNumAtoms() > MAX_ATOMS or mol.GetNumAtoms() == 0:
        raise BlindGraphError('unsupported_size')
    if len(Chem.GetMolFrags(mol)) != 1:
        raise BlindGraphError('multiple_components')
    if any(a.GetAtomicNum() == 0 or a.GetIsotope() for a in mol.GetAtoms()):
        raise BlindGraphError('wildcard_or_isotope')
    if any(a.HasQuery() for a in mol.GetAtoms()) or any(b.HasQuery() for b in mol.GetBonds()):
        raise BlindGraphError('query_graph')
    if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        raise BlindGraphError('radical_graph')
    supported = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 34, 35, 53}
    if any(a.GetAtomicNum() not in supported for a in mol.GetAtoms()):
        raise BlindGraphError('unsupported_element')
    try:
        plain = Chem.RemoveHs(Chem.Mol(mol))
        exact = Chem.MolToSmiles(plain, canonical=True, isomericSmiles=False)
        cleaned = rdMolStandardize.Cleanup(plain)
        uncharged = rdMolStandardize.Uncharger().uncharge(cleaned)
        enumerator = rdMolStandardize.TautomerEnumerator()
        tautomers = enumerator.Enumerate(uncharged)
        if tautomers.status != rdMolStandardize.TautomerEnumeratorStatus.Completed:
            raise BlindGraphError('tautomer_enumeration_incomplete')
        normalized = enumerator.PickCanonical(tautomers)
        normalized_smiles = Chem.MolToSmiles(normalized, canonical=True, isomericSmiles=False)
        # Reparse to avoid transient tautomer-enumerator property types being
        # interpreted by scaffold decomposition as incompatible properties.
        normalized_graph = Chem.MolFromSmiles(normalized_smiles)
        if normalized_graph is None:
            raise BlindGraphError('normalization_failed')
    except BlindGraphError:
        raise
    except Exception as error:
        raise BlindGraphError('normalization_failed') from error
    if not exact or not normalized_smiles:
        raise BlindGraphError('empty_graph')
    # A scaffold error is not an empty scaffold or evidence of non-overlap.
    # Preserve the separately useful identity keys while making screening
    # completeness explicit to the caller.
    if normalized_graph.GetRingInfo().NumRings() == 0:
        scaffold, scaffold_status = None, 'empty'
    else:
        try:
            scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=normalized_graph, includeChirality=False)
            scaffold_status = 'ok' if scaffold else 'unexpected_empty'
        except Exception:
            scaffold, scaffold_status = None, 'unavailable'
    # MolHash's Murcko hash is a different, coarser representation (e.g.
    # exocyclic double bonds); use it only to flag possible overlap, never to
    # compensate for missing standard scaffold evidence.
    try:
        coarse = rdMolHash.MolHash(Chem.Mol(normalized_graph), rdMolHash.HashFunction.MurckoScaffold)
        coarse_status = 'ok' if coarse else 'empty'
    except Exception:
        coarse, coarse_status = None, 'unavailable'
    return {'exact_sha256': _digest('exact_nonisomeric', exact),
            'normalized_sha256': _digest('normalized_nonisomeric', normalized_smiles),
            'scaffold_sha256': _digest('normalized_murcko', scaffold) if scaffold_status == 'ok' else None,
            'scaffold_status': scaffold_status,
            'coarse_sha256': _digest('rdkit_murcko_molhash', coarse) if coarse_status == 'ok' else None,
            'coarse_status': coarse_status}


def classify_overlap(candidate, exposure, *, exposure_complete):
    """Classify against supplied graph keys; never certify independent data.

    `exposure_complete` must be false if any known input could not be screened.
    A match is still useful with incomplete coverage, but a non-match is
    unverified whenever candidate or exposure scaffold processing is incomplete.
    Identifier-level and source-use audits remain separate requirements.
    """
    required = {'exact_sha256', 'normalized_sha256', 'scaffold_sha256', 'scaffold_status', 'coarse_sha256', 'coarse_status'}
    def valid(row):
        if not isinstance(row, dict) or not required.issubset(row):
            return False
        digest = lambda value: isinstance(value, str) and re.fullmatch(r'[0-9a-f]{64}', value) is not None
        if not digest(row['exact_sha256']) or not digest(row['normalized_sha256']):
            return False
        status = row['scaffold_status']
        scaffold_valid = ((status == 'ok' and digest(row['scaffold_sha256'])) or
                (status in ('empty', 'unavailable', 'unexpected_empty') and row['scaffold_sha256'] is None))
        coarse = row['coarse_status']
        coarse_valid = ((coarse == 'ok' and digest(row['coarse_sha256'])) or
                        (coarse in ('empty', 'unavailable') and row['coarse_sha256'] is None))
        return scaffold_valid and coarse_valid
    if not valid(candidate):
        raise ValueError('invalid candidate keys')
    rows = list(exposure)
    if not isinstance(exposure_complete, bool) or any(not valid(row) for row in rows):
        raise ValueError('invalid exposure keys or coverage flag')
    for field, reason in (('exact_sha256', 'exact_graph'),
                          ('normalized_sha256', 'normalized_graph'),
                          ('scaffold_sha256', 'normalized_scaffold'),
                          ('coarse_sha256', 'coarse_scaffold')):
        value = candidate[field]
        if value is not None and any(row[field] == value for row in rows):
            return {'status': 'excluded_overlap', 'reason': reason}
    incomplete_scaffold = any(row['scaffold_status'] not in ('ok', 'empty') for row in rows)
    if not rows or not exposure_complete or incomplete_scaffold:
        return {'status': 'unverified', 'reason': 'incomplete_exposure_screen'}
    if candidate['scaffold_status'] != 'ok':
        return {'status': 'unverified', 'reason': 'candidate_scaffold_not_available'}
    return {'status': 'no_overlap_in_supplied_sources', 'reason': None}
