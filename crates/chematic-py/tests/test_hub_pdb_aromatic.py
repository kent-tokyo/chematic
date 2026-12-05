import chematic

# V2000 aromatic bond type 4, with coordinates and no explicit hydrogens.
BENZENE = '''benzene
  test              2D

  6  6  0  0  0  0  0  0  0  0999 V2000
    1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.7500    1.2990    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.7500    1.2990    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.7500   -1.2990    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.7500   -1.2990    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  4  0
  2  3  4  0
  3  4  4  0
  4  5  4  0
  5  6  4  0
  6  1  4  0
M  END
$$$$
'''


def test_pdb_conect_keeps_benzene_bond_orders():
    pdb = chematic.convert(BENZENE, 'sdf', 'pdb')
    lines = [line for line in pdb.splitlines() if line.startswith('CONECT')]
    partners = [[int(line[i:i + 5]) for i in range(11, len(line), 5)] for line in lines]
    assert len(lines) == 6
    assert sum(p.count(p[0]) > 1 or p.count(p[-1]) > 1 for p in partners) == 6
