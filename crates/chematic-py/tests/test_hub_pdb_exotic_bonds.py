import pytest
import chematic


def v3000(order):
    return f'''test
  test              2D

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 2 1 0 0 0
M  V30 BEGIN ATOM
M  V30 1 N 0.000000 0.000000 0.000000 0
M  V30 2 Cu 1.299038 0.750000 0.000000 0 CHG=2
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 {order} 1 2
M  V30 END BOND
M  V30 END CTAB
M  END
$$$$
'''


@pytest.mark.parametrize('order', [0, 8, 9])
def test_pdb_refuses_zero_query_and_dative_bonds(order):
    with pytest.raises(ValueError, match='PDB CONECT cannot represent'):
        chematic.convert(v3000(order), 'sdf', 'pdb')
