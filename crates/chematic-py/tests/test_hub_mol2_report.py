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
