import pytest
import chematic
import shutil
import subprocess

Chem = pytest.importorskip('rdkit.Chem')
from rdkit import rdBase

# The checked MOL2 writer targets the RDKit 2026.09 reader, which guesses formal
# charges when UNITY_ATOM_ATTR has no numeric AtomExpr charge (#1658). RDKit
# 2026.03 does not fall back, so it reads the pyridinium N as neutral and
# rejects it as 4-valent (seen on the Windows CI job, which pins 2026.3.6).
_RDKIT_2609 = tuple(int(x) for x in rdBase.rdkitVersion.split('.')[:2]) >= (2026, 9)


@pytest.mark.parametrize('smiles', [
    'C[C@H](O)F',
    'C[C@@H](O)F',
    'C/C=C/C',
    pytest.param('C[n+]1ccccc1', marks=pytest.mark.skipif(
        not _RDKIT_2609, reason='RDKit < 2026.09 cannot read charged N.ar MOL2 atoms')),
])
def test_checked_3d_mol2_read_by_rdkit(smiles):
    text = chematic.smiles_to_mol2_3d_checked(smiles)
    result = Chem.MolFromMol2Block(text)
    assert result is not None
    assert Chem.MolToSmiles(result) == Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


def test_checked_3d_refuses_isotope_and_disconnected():
    with pytest.raises(ValueError):
        chematic.smiles_to_mol2_3d_checked('[13CH4]')
    with pytest.raises(ValueError):
        chematic.smiles_to_mol2_3d_checked('CC.CC')
    with pytest.raises(ValueError, match='read-back identity differs'):
        chematic.smiles_to_mol2_3d_checked('C[C@H](O)C(F)Cl')
    with pytest.raises(ValueError, match='plain SMILES'):
        chematic.smiles_to_mol2_3d_checked('C[C@H](F)Cl |&1:1|')


@pytest.mark.parametrize(('smiles', 'format_id'), [
    ('C[C@H](O)F', 'mol2'),
    ('C[C@H](O)C(F)Cl', 'mol'),
    ('NC(N)=NCCCC(N)P(=O)(O)O', 'mol'),
    ('[13CH4]', 'mol'),
    ('[CH3:1]CO', 'mol'),
    ('C/C=C/C=CC', 'mol'),
])
def test_checked_mol_fallback_matches_rdkit(smiles, format_id):
    text, actual_format, reason = chematic.smiles_to_mol2_or_mol_checked(smiles)
    assert actual_format == format_id
    assert (reason is None) == (format_id == 'mol2')
    parsed = Chem.MolFromMol2Block(text) if format_id == 'mol2' else Chem.MolFromMolBlock(text)
    assert parsed is not None
    assert Chem.MolToSmiles(parsed) == Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


def test_checked_mol_fallback_matches_openbabel_when_available():
    obabel = shutil.which('obabel')
    if obabel is None:
        pytest.skip('Open Babel is not installed')
    smiles = 'C[C@H](O)C(F)Cl'
    text, format_id, reason = chematic.smiles_to_mol2_or_mol_checked(smiles)
    assert format_id == 'mol'
    assert 'identity differs' in reason
    proc = subprocess.run([obabel, '-imol', '-ocan'], input=text, capture_output=True,
                          text=True, timeout=20, check=True)
    parsed = Chem.MolFromSmiles(proc.stdout.split()[0])
    assert parsed is not None
    assert Chem.MolToSmiles(parsed) == Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


def test_checked_mol_fallback_rejects_invalid_inputs():
    for smiles in ('CC.CC', 'C[C@H](F)Cl |&1:1|'):
        with pytest.raises(ValueError):
            chematic.smiles_to_mol2_or_mol_checked(smiles)
    with pytest.raises(ValueError):
        chematic.smiles_to_mol2_or_mol_checked('CC', max_seeds=0)
