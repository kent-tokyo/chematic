import chematic


def test_mol2_report_matches_conversion_and_names_source_atoms():
    text = '[13CH3:7][C@H](F)C/C=C/C.S(=O)(=O)(C)N'
    result = chematic.convert_to_mol2_with_report(text, 'smi')
    assert result['text'] == chematic.convert(text, 'smi', 'mol2')
    report, = result['structures']
    assert report['isotope_atoms'] == [0]
    assert report['atom_map_atoms'] == [0]
    assert report['configured_stereo_atoms'] == [1]
    assert len(report['directional_bonds']) == 2
    assert len(report['flat_unconfigured_four_neighbor_s_or_p']) == 1
    assert report['flat_coordinates'] is True


def test_phosphorus_with_hydrogen_is_flagged():
    result = chematic.convert_to_mol2_with_report('NC(N)=NCCCC(N)[PH](=O)O', 'smi')
    assert len(result['structures'][0]['flat_unconfigured_four_neighbor_s_or_p']) == 1


def test_unconfigured_atom_and_double_bond_risks():
    for smiles, atoms, ez_count in [
        ('CC(F)Cl', [1], 0), ('CS(=O)CC', [1], 0),
        ('CC=CC', [], 1), ('C/C=C/C', [], 0),
    ]:
        report, = chematic.convert_to_mol2_with_report(smiles, 'smi')['structures']
        assert report['unconfigured_potential_stereo_atoms'] == atoms
        assert report['unconfigured_potential_ez_count'] == ez_count


def test_ring_coupled_stereo_ambiguity():
    for smiles, expected in [
        ('CC1CCC(C(C)(C)[N+](C)(C)C)CC1', True),
        ('CCCCCCCC[N+]12CN3CN(CN(C3)C1)C2', True),
        ('C[C@H](F)Cl', False),
    ]:
        report, = chematic.convert_to_mol2_with_report(smiles, 'smi')['structures']
        assert report['rdkit_style_multiple_stereo_assignments'] is expected


def test_stereo_ambiguity_is_unknown_when_model_sanitization_fails():
    result = chematic.convert_to_mol2_with_report('[C]#[C]#[C]', 'smi')
    assert result['structures'][0]['rdkit_style_multiple_stereo_assignments'] is None
    assert result['text'] == chematic.convert('[C]#[C]#[C]', 'smi', 'mol2')


def test_mol2_report_warns_for_projected_bond_types():
    dative = chematic.convert_to_mol2_with_report('[NH3]->[Cu+2]', 'smi')['structures'][0]
    assert dative['projected_dative_bonds'] == [0]
    assert dative['generic_mol2_bond_type_bonds'] == []
    quadruple = chematic.convert_to_mol2_with_report('[C]$[C]', 'smi')['structures'][0]
    assert quadruple['projected_dative_bonds'] == []
    assert quadruple['generic_mol2_bond_type_bonds'] == [0]
