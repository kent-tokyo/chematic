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
    for bad in ["{[$]CC[$],[$]CC(C)[$]}", "CCO", "{[$]C[$]C[$]}"]:
        with pytest.raises(ValueError):
            chematic.AnnotatedMol.from_bigsmiles(bad)
