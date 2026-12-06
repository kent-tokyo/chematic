"""Investigate explicit doubly bonded H during RDKit SMILES parsing."""
from rdkit import Chem, RDLogger, rdBase
RDLogger.DisableLog('rdApp.*')
samples = ('[H]=C(O)C', '[H]=C(C)C', '[H]C(O)C', '[2H]=C(O)C')
print('RDKit', rdBase.rdkitVersion)
for smiles in samples:
    print(smiles)
    for remove_hs in (True, False):
        options = Chem.SmilesParserParams()
        options.removeHs = remove_hs
        mol = Chem.MolFromSmiles(smiles, options)
        print('  removeHs', remove_hs, 'parsed', mol is not None,
              'canonical', Chem.MolToSmiles(mol) if mol else None,
              'inchi', Chem.MolToInchi(mol) if mol else None)
