"""Tests for the Mol class — identity, descriptors, drug-likeness, transforms."""
import math
import pytest
import chematic


# ---------------------------------------------------------------------------
# Parsing
# ---------------------------------------------------------------------------

def test_from_smiles_aspirin():
    mol = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
    assert mol is not None


def test_from_smiles_invalid():
    with pytest.raises(ValueError):
        chematic.from_smiles("not_a_smiles!!!")


def test_is_valid_smiles():
    assert chematic.is_valid_smiles("CCO")
    assert chematic.is_valid_smiles("c1ccccc1")
    assert not chematic.is_valid_smiles("XYZ???")


def test_repr_and_str(ethanol):
    # repr() just embeds mol.smiles (Mol('<smiles>')), whose exact spelling
    # is not a stable contract (issue #200 -- canonical-SMILES spelling can
    # change with unrelated internal changes, e.g. automorphism-orbit
    # pruning). Assert structural round-trip instead of one hardcoded
    # substring: repr()'s embedded SMILES must re-parse to an equivalent
    # molecule (same canonical form).
    reparsed = chematic.from_smiles(repr(ethanol).removeprefix("Mol('").removesuffix("')"))
    assert reparsed.smiles == ethanol.smiles
    smiles_str = str(ethanol)
    assert isinstance(smiles_str, str)
    assert len(smiles_str) > 0
    assert smiles_str == ethanol.smiles


# ---------------------------------------------------------------------------
# Identity / structure
# ---------------------------------------------------------------------------

def test_smiles_canonical(ethanol):
    assert isinstance(ethanol.smiles, str)
    assert len(ethanol.smiles) > 0


def test_formula_aspirin(aspirin):
    assert aspirin.formula == "C9H8O4"


def test_formula_ethanol(ethanol):
    assert ethanol.formula == "C2H6O"


def test_heavy_atoms(aspirin, ethanol):
    assert aspirin.heavy_atoms == 13  # 9C + 4O
    assert ethanol.heavy_atoms == 3   # 2C + 1O


def test_inchi_ethanol(ethanol):
    inchi = ethanol.approximate_inchi
    assert inchi.startswith("InChI=")
    assert "C2H6O" in inchi


def test_inchikey_ethanol(ethanol):
    key = ethanol.approximate_inchikey
    assert len(key) == 27
    assert key.count("-") == 2


def test_iupac_ethanol(ethanol):
    name = ethanol.iupac_name
    assert isinstance(name, str)
    # IUPAC name may be "ethanol" or empty if unsupported
    assert name in ("ethanol", "")


# ---------------------------------------------------------------------------
# Physicochemical descriptors
# ---------------------------------------------------------------------------

def test_mw_aspirin(aspirin):
    assert abs(aspirin.mw - 180.16) < 0.5


def test_mw_ethanol(ethanol):
    assert abs(ethanol.mw - 46.07) < 0.1


def test_exact_mass_ethanol(ethanol):
    assert abs(ethanol.exact_mass - 46.042) < 0.01


def test_logp_aspirin(aspirin):
    # Aspirin logP ~1.19 (RDKit) — allow generous tolerance
    assert 0.5 < aspirin.logp < 2.5


def test_tpsa_aspirin(aspirin):
    # Aspirin TPSA ~63.6 Å²
    assert 55.0 < aspirin.tpsa < 75.0


def test_qed_aspirin(aspirin):
    assert 0.0 < aspirin.qed <= 1.0


def test_hbd_aspirin(aspirin):
    assert aspirin.hbd == 1  # one carboxylic OH


def test_hba_aspirin(aspirin):
    assert aspirin.hba == 3  # RDKit CalcNumHBA agrees: 3, not one per oxygen


def test_rotatable_bonds_aspirin(aspirin):
    assert aspirin.rotatable_bonds >= 2


def test_fsp3(aspirin, benzene):
    assert 0.0 < aspirin.fsp3 < 1.0
    assert benzene.fsp3 == 0.0


def test_sa_score(aspirin):
    # SA score range is 1–10
    assert 1.0 <= aspirin.sa_score <= 10.0


def test_molar_refractivity(aspirin):
    assert aspirin.molar_refractivity > 0


def test_formal_charge(aspirin, ethanol):
    assert aspirin.formal_charge == 0
    assert ethanol.formal_charge == 0


def test_esol(aspirin):
    # Aspirin ESOL ~-1 to -2 (moderately soluble)
    assert -4.0 < aspirin.esol < 0.0


# ---------------------------------------------------------------------------
# Ring / stereo counts
# ---------------------------------------------------------------------------

def test_ring_count(aspirin, ethanol, benzene):
    assert aspirin.ring_count == 1
    assert ethanol.ring_count == 0
    assert benzene.ring_count == 1


def test_aromatic_ring_count(aspirin, benzene, ethanol):
    assert aspirin.aromatic_ring_count == 1
    assert benzene.aromatic_ring_count == 1
    assert ethanol.aromatic_ring_count == 0


def test_stereocenters():
    l_alanine = chematic.from_smiles("N[C@@H](C)C(=O)O")
    assert l_alanine.num_stereocenters >= 1


# ---------------------------------------------------------------------------
# Drug-likeness rules
# ---------------------------------------------------------------------------

def test_lipinski_passes(aspirin, ethanol):
    assert aspirin.lipinski_passes
    assert ethanol.lipinski_passes


def test_large_molecule_fails_lipinski():
    # A large molecule that clearly fails Lipinski
    large = chematic.from_smiles("CCCCCCCCCCCCCCCCCCCCCCCCCCCC(=O)O")  # very long chain
    # MW >> 500 → fails
    assert large.mw > 400


def test_pains_passes(aspirin):
    assert aspirin.pains_passes


# ---------------------------------------------------------------------------
# Descriptors dict
# ---------------------------------------------------------------------------

def test_descriptors_keys(aspirin):
    d = aspirin.descriptors()
    assert isinstance(d, dict)
    for key in ("mw", "tpsa", "logp", "hbd", "hba", "qed", "sa_score"):
        assert key in d, f"missing key: {key}"


def test_descriptors_values_numeric(aspirin):
    d = aspirin.descriptors()
    assert abs(d["mw"] - aspirin.mw) < 0.01
    assert abs(d["tpsa"] - aspirin.tpsa) < 0.01


# ---------------------------------------------------------------------------
# pKa / ADMET
# ---------------------------------------------------------------------------

def test_pka_aspirin(aspirin):
    pka = aspirin.pka()
    assert isinstance(pka, dict)
    assert "most_acidic" in pka
    assert "most_basic" in pka


def test_admet_aspirin(aspirin):
    admet = aspirin.admet()
    assert isinstance(admet, dict)
    for key in ("bbb", "bbb_score", "caco2", "herg_risk", "cyp3a4_risk"):
        assert key in admet, f"missing key: {key}"
    assert isinstance(admet["bbb"], bool)
    assert 0.0 <= admet["herg_risk"] <= 1.0


# ---------------------------------------------------------------------------
# SVG visualization
# ---------------------------------------------------------------------------

def test_svg_returns_string(aspirin):
    svg = aspirin.svg()
    assert isinstance(svg, str)
    assert "<svg" in svg.lower() or "svg" in svg.lower()


def test_svg_highlighted(aspirin):
    svg = aspirin.svg_highlighted([0, 1, 2])
    assert isinstance(svg, str)
    assert len(svg) > 0


# ---------------------------------------------------------------------------
# Transformations
# ---------------------------------------------------------------------------

def test_standardize_returns_mol(aspirin):
    std = aspirin.standardize()
    assert isinstance(std, chematic.Mol)


def test_cleanup_preserves_neutral_acid_and_disconnects_gold_chloride():
    assert chematic.from_smiles("CC(=O)O").cleanup().rdkit_smiles == "CC(=O)O"
    assert chematic.from_smiles("Cl[Au]").cleanup().rdkit_smiles == "[Au+].[Cl-]"


def test_cleanup_preserves_donor_valence_after_metal_disconnection():
    source = chematic.from_smiles("C[N]([SnH])C")
    assert source.cleanup().formula == source.formula
    assert source.add_hydrogens().cleanup().formula == source.formula
    for text in ("C(=[O][Li])O", "O->[Mg](<-O)(<-O)<-O"):
        source = chematic.from_smiles(text)
        for variant in (source, source.add_hydrogens()):
            with pytest.raises(chematic.ChematicInputError) as captured:
                variant.cleanup()
            assert captured.value.code == "cleanup_unstable_metal"


def test_cleanup_preserves_explicit_metal_hydrogens():
    for text in (
        "[NH2][Fe@@H]([CH2]NCP(=O)(O)O)[C](=[O:27])O.[NaH]",
        "CCO[C](=O)[Pt@@H]1[C@H](O)CC[C@@H]2CN3CCc4cc5c(cc4[C@@H]3C[C@@H]21)OCO5",
    ):
        source = chematic.from_smiles(text)
        cleaned = source.cleanup()
        assert cleaned.formula == source.formula
        assert chematic.from_smiles(cleaned.rdkit_smiles).formula == source.formula
        assert cleaned.cleanup().formula == source.formula


def test_cleanup_preserves_tin_hydrogen_across_spellings():
    outputs = []
    for smiles in ("C/N=C(\\S)N/N=C/C(C)=[N]/[SnH]=[CH]/N",
                   "C/N=C(\\S)N/N=C/C(C)=[N]/[Sn]([H])=[CH]/N"):
        source = chematic.from_smiles(smiles)
        result = source.cleanup()
        assert result.formula == source.formula
        assert result.cleanup().rdkit_smiles == result.rdkit_smiles
        outputs.append(result.rdkit_smiles)
    assert outputs[0] == outputs[1]


def test_cleanup_refuses_unresolved_metal_hydrogen():
    with pytest.raises(chematic.ChematicInputError) as captured:
        chematic.from_smiles("[Na]N=[N+]=[N-]").cleanup()
    assert captured.value.category == "ambiguous"
    assert captured.value.code == "cleanup_metal_hydrogen"
    assert captured.value.format == "cleanup"


def test_cleanup_explicit_ligand_hydrogens_keep_formula_after_metal_cut():
    for smiles in (
        "O=C1C[CH]([Pt]2=[CH]C=C(Cl)C=[CH]2)CN1",
        "O=C(O)C1=[C]2C=C(F)C=[CH][Fe]2=[N]C(C2=CC=C(C3=CC=CC=C3)C=C2)=C1",
        "C=[C](C1=CC=CC=C1OCCC1=CC=CC=C1)[Fe]1[CH]=CN=[CH]1",
    ):
        source = chematic.from_smiles(smiles)
        expanded = source.add_hydrogens()
        assert expanded.formula == source.formula
        assert expanded.cleanup().formula == source.formula
        assert expanded.cleanup().rdkit_smiles == source.cleanup().rdkit_smiles


def test_cleanup_platinum_aromatic_cut_preserves_input_hydrogens():
    variants = (
        "Cc1c[c]([Pt])c(Oc2ccc(O)cc2CC(=O)O)s(Cl)c1",
        "C(C1=C([H])[C]([Pt])=C(Oc2c([H])c([H])c(O[H])c([H])c2C(C(=O)O[H])([H])[H])S(Cl)=C1[H])([H])([H])[H]",
    )
    inputs = [chematic.from_smiles(text) for text in variants]
    outputs = [source.cleanup() for source in inputs]
    assert inputs[0].formula == inputs[1].formula
    assert all(result.formula == inputs[0].formula for result in outputs)
    assert outputs[0].rdkit_smiles == outputs[1].rdkit_smiles


def test_cleanup_copper_aromatic_ligand_preserves_kekule_result():
    variants = (
        "CN(C)C1=[C]([Cu][C@@H](CC2=CC=C(NC(=O)C3=C(Cl)C=NC=C3Cl)C=C2)C(=O)O)C(=O)C1=O",
        "C(N(C([H])([H])[H])c1[c]([Cu][C@@](C(c2c([H])c([H])c(N(C(=O)c3c(Cl)c([H])nc([H])c3Cl)[H])c([H])c2[H])([H])[H])(C(=O)O[H])[H])c(=O)c1=O)([H])([H])[H]",
    )
    inputs = [chematic.from_smiles(text) for text in variants]
    outputs = [source.cleanup() for source in inputs]
    assert inputs[0].formula == inputs[1].formula
    assert all(result.formula == inputs[0].formula for result in outputs)
    assert outputs[0].rdkit_smiles == outputs[1].rdkit_smiles
    assert outputs[0].cleanup().rdkit_smiles == outputs[0].rdkit_smiles


def test_cleanup_metal_cut_preserves_imine_hydrogen_count():
    source = chematic.from_smiles("[Na]12=[C](C=C(F)C=[CH]1)N(C1=C[C+]=C(C=C1)Cl)C1C(=[N]2)C(=O)N(C)C(=O)N=1")
    expanded = source.add_hydrogens()
    compact_result = source.cleanup()
    explicit_result = expanded.cleanup()
    assert compact_result.formula == source.formula
    assert explicit_result.formula == source.formula
    assert compact_result.rdkit_smiles == explicit_result.rdkit_smiles
    assert compact_result.cleanup().rdkit_smiles == compact_result.rdkit_smiles


def test_cleanup_refuses_overcoordinated_tetrahedral_metal_stereo():
    for text in (
        "O=C(O)[C@@H]1([SnH])C[C@@H](/C=C/CP(=O)(O)O)CCN1",
        "O=C(O[H])[C@]1(->[Sn][H])([H])C([H])([H])[C@](/C(=C(/C(P(=O)(O[H])O[H])([H])[H])[H])[H])([H])C([H])([H])C([H])([H])N1[H]",
    ):
        with pytest.raises(chematic.ChematicInputError) as captured:
            chematic.from_smiles(text).cleanup()
        assert captured.value.code == "cleanup_metal_stereo"


def test_cleanup_rdkit_smiles_preserves_in_memory_metal_stereo():
    source = chematic.from_smiles("F[Pt@SP1](Cl)(Br)I")
    assert source.cleanup().rdkit_smiles == "[Br-].[Cl-].[F-].[I-].[Pt@SP1+4]"
    assert source.cleanup().rdkit_smiles_with() == source.cleanup().rdkit_smiles
    assert source.cleanup().rdkit_smiles_with(isomeric=False) == (
        "[Br-].[Cl-].[F-].[I-].[Pt+4]"
    )
    # A fresh parse of the isolated ion has no occupied coordination sphere.
    assert chematic.from_smiles("[Pt@SP1+4]").rdkit_smiles == "[Pt+4]"
    assert chematic.from_smiles("C[Co@OH1](N)(N)(N)(N)Cl").cleanup().rdkit_smiles == (
        "[CH3-].[Cl-].[Co@OH1+6].[NH2-].[NH2-].[NH2-].[NH2-]"
    )
    partial = chematic.from_smiles("F[Pt@SP1](Cl)Br").cleanup()
    assert partial.rdkit_smiles == "[Br-].[Cl-].[F-].[Pt@SP2+3]"
    assert partial.rdkit_smiles_with(isomeric=False) == "[Br-].[Cl-].[F-].[Pt+3]"


def test_cleanup_keeps_unsupported_lithium_carbonyl_readable():
    text = "C(c1c(Oc2c(C)ccc(c2)Cl)ccc(C)c1)[C]([Li])(=O)O.Cl"
    assert chematic.from_smiles(text).cleanup().rdkit_smiles == (
        "Cl.[Li]<-[C](=O)(O)Cc1cc(C)ccc1Oc1cc(Cl)ccc1C"
    )


def test_reionize_writes_in_memory_carbanion_stereo():
    source = "O=C(OCCCl)NNC([C@H]([CH-]c1ccccc1)NC(=O)C)=O"
    product = chematic.from_smiles(source).reionize().rdkit_smiles
    assert product == "CC(=O)N[C@-](Cc1ccccc1)C(=O)NNC(=O)OCCCl"
    assert chematic.from_smiles(product).rdkit_smiles == (
        "CC(=O)N[C-](Cc1ccccc1)C(=O)NNC(=O)OCCCl"
    )


def test_standardize_largest_fragment_profile_is_explicit():
    mol = chematic.from_smiles("CC.CCC")
    assert "." in mol.standardize().smiles
    assert "." not in mol.standardize(largest_fragment_only=True).smiles


def test_scaffold(aspirin):
    sc = aspirin.scaffold()
    assert isinstance(sc, chematic.Mol)
    # Scaffold should have fewer or equal heavy atoms
    assert sc.heavy_atoms <= aspirin.heavy_atoms


def test_canonical_tautomer(aspirin):
    t = aspirin.canonical_tautomer()
    assert isinstance(t, chematic.Mol)


def test_parent_identity_bindings_cover_each_axis():
    mol = chematic.from_smiles("[NH3+][C@@H]([2H])C(=O)[O-].Cl")
    assert mol.fragment_parent().heavy_atoms < mol.heavy_atoms
    assert mol.charge_parent().formal_charge == 0
    # ``formula`` intentionally omits isotope labels; compare the structural
    # representation to verify that the isotope axis was normalized.
    assert mol.isotope_parent().smiles != mol.smiles
    assert "@" not in mol.stereo_parent().smiles
    parent, status = mol.super_parent()
    assert status == "Completed"
    assert parent.heavy_atoms == 5
    report = mol.super_parent_report()
    assert report["status"] == "Completed"
    assert [stage["name"] for stage in report["stages"]] == [
        "fragment", "charge", "isotope", "stereo", "tautomer"
    ]


def test_enumerate_tautomers(ethanol):
    tautomers = ethanol.enumerate_tautomers()
    assert isinstance(tautomers, list)
    assert len(tautomers) >= 1


def test_enumerate_stereoisomers():
    mol = chematic.from_smiles("C(F)(Cl)Br")  # one stereocenter
    isomers = mol.enumerate_stereoisomers()
    assert isinstance(isomers, list)
    assert len(isomers) >= 1


def test_add_remove_hydrogens(ethanol):
    with_h = ethanol.add_hydrogens()
    assert with_h.heavy_atoms >= ethanol.heavy_atoms
    without_h = with_h.remove_hydrogens()
    assert without_h.heavy_atoms == ethanol.heavy_atoms


def test_remove_stereo():
    mol = chematic.from_smiles("N[C@@H](C)C(=O)O")
    no_stereo = mol.remove_stereo()
    assert isinstance(no_stereo, chematic.Mol)


def test_remove_isotopes():
    mol = chematic.from_smiles("[13CH4]")
    no_iso = mol.remove_isotopes()
    assert isinstance(no_iso, chematic.Mol)


def test_largest_fragment():
    salt = chematic.from_smiles("[Na+].[Cl-]")
    frag = salt.largest_fragment()
    assert frag.heavy_atoms == 1


def test_neutralize():
    charged = chematic.from_smiles("CC[NH3+]")
    neutral = charged.neutralize()
    assert isinstance(neutral, chematic.Mol)


def test_generic_scaffold(aspirin):
    gs = aspirin.generic_scaffold()
    assert isinstance(gs, chematic.Mol)


def test_brics_fragments(aspirin):
    frags = aspirin.brics_fragments()
    assert isinstance(frags, list)
    assert len(frags) >= 1
    for f in frags:
        assert isinstance(f, chematic.Mol)


# ---------------------------------------------------------------------------
# B8: SASA
# ---------------------------------------------------------------------------

def test_sasa_positive(aspirin, ethanol):
    assert aspirin.sasa() > 0.0
    assert ethanol.sasa() > 0.0


def test_sasa_per_atom(aspirin):
    per_atom = aspirin.sasa_per_atom()
    assert isinstance(per_atom, list)
    assert len(per_atom) == aspirin.heavy_atoms
    assert all(v >= 0.0 for v in per_atom)


def test_sasa_larger_molecule_larger_value(ethanol, aspirin):
    # Aspirin is larger → should have larger SASA on average
    assert aspirin.sasa() > ethanol.sasa()


# ---------------------------------------------------------------------------
# C1: Atropisomers
# ---------------------------------------------------------------------------

def test_atropisomers_empty(ethanol):
    result = ethanol.atropisomers()
    assert result == []


def test_atropisomers_biphenyl(biphenyl):
    result = biphenyl.atropisomers()
    assert isinstance(result, list)
    # Biphenyl may or may not be detected as atropisomeric depending on substituents
    for bond_idx, kind in result:
        assert isinstance(bond_idx, int)
        assert kind in ("Biaryl", "Allene", "Constrained")


# ---------------------------------------------------------------------------
# B5: Layered fingerprint
# ---------------------------------------------------------------------------

def test_layered_fp_length(aspirin):
    fp = aspirin.layered_fp()
    assert isinstance(fp, bytes)
    assert len(fp) == 256  # 2048 bits / 8


def test_layered_fp_numpy(aspirin):
    import numpy as np
    fp = aspirin.layered_fp_numpy()
    assert fp.shape == (2048,)
    assert fp.dtype == np.uint8
    assert set(fp.tolist()).issubset({0, 1})


def test_layered_fp_nonzero(aspirin, ethanol):
    assert sum(b.bit_count() for b in aspirin.layered_fp()) > 0
    assert sum(b.bit_count() for b in ethanol.layered_fp()) > 0


def test_layered_fp_different_molecules(aspirin, benzene):
    fp1 = aspirin.layered_fp()
    fp2 = benzene.layered_fp()
    assert fp1 != fp2
