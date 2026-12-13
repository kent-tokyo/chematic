"""Previously early-stopped pairs with an explicit, bounded search budget."""
import json
from pathlib import Path

import pytest

chematic = pytest.importorskip('chematic')
Chem = pytest.importorskip('rdkit.Chem')
FIXTURE = Path(__file__).resolve().parents[1] / 'fixtures' / 'mcs_chembl36_early_stops.json'


@pytest.mark.parametrize('case', json.loads(FIXTURE.read_text())['pairs'], ids=lambda case: str(case['pair_index']))
def test_larger_explicit_budget_returns_valid_reference_sized_mcs(case):
    smiles = [entry[1] for entry in case['molecules']]
    molecules = [chematic.from_smiles(smi) for smi in smiles]
    smarts, timed_out = chematic.find_mcs_smarts_checked(
        molecules, timeout_ms=10000, bond_compare='order', bond_count_first=True,
        max_search_nodes=5_000_000,
    )
    assert not timed_out and smarts is not None
    query = Chem.MolFromSmarts(smarts)
    assert query is not None
    assert (query.GetNumAtoms(), query.GetNumBonds()) == (case['reference_atoms'], case['reference_bonds'])
    assert all(Chem.MolFromSmiles(smi).HasSubstructMatch(query) for smi in smiles)
