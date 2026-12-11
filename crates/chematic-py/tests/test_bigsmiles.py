"""BigSMILES homopolymers <-> AnnotatedMol with one SRU S-group."""

import pytest

import chematic


def test_round_trip_and_sru():
    doc = chematic.AnnotatedMol.from_bigsmiles("CC{[>][<]CC(C)[>][<]}CC(C)=C")
    text = doc.to_bigsmiles()
    assert text == "C(C){[>][<]CC(C)[>][<]}CC(C)=C"
    back = chematic.AnnotatedMol.from_bigsmiles(text)
    assert back.to_bigsmiles() == text
    molblock, omitted = doc.to_molblock(v3000=True)
    assert " SRU " in molblock and "CONNECT=HT" in molblock
    assert omitted == []


def test_star_ends_and_refusals():
    pe = chematic.AnnotatedMol.from_bigsmiles("{[$]CC[$]}")
    assert pe.to_bigsmiles() == "{[$]CC[$]}"
    for bad in ["{[$]CC[$],[$]CC(C)[$];[$]O}", "CCO", "{[$]C[$]C[$]}"]:
        with pytest.raises(ValueError):
            chematic.AnnotatedMol.from_bigsmiles(bad)


def test_copolymer_round_trip_through_cop_and_molblock():
    doc = chematic.AnnotatedMol.from_bigsmiles("CC{[$]CC[$],[$]CC(C)[$]}CO")
    kinds = [(g[0], len(g[1]), g[3]) for g in doc.sgroups]
    assert kinds == [("COP", 5, None), ("SRU", 2, 0), ("SRU", 3, 0)]
    assert ("SUBTYPE", "RAN") in doc.sgroups[0][4]
    block, omitted = doc.to_molblock(v3000=True)
    assert omitted == []
    assert "SUBTYPE=RAN" in block
    back = chematic.AnnotatedMol.from_molblock(block)
    assert back.to_bigsmiles() == "C(C){[$]CC[$],[$]CC(C)[$]}CO"
