"""chematic.resolve: PubChem name resolution with an injected transport (no network)."""

import json
import os

import pytest

import chematic as chem

ASPIRIN = {
    "CID": 2244,
    "SMILES": "CC(=O)OC1=CC=CC=C1C(=O)O",
    "ConnectivitySMILES": "CC(=O)OC1=CC=CC=C1C(=O)O",
    "InChIKey": "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
    "IUPACName": "2-acetyloxybenzoic acid",
    "MolecularFormula": "C9H8O4",
}


class Canned:
    def __init__(self, *replies):
        self.replies = list(replies)
        self.seen = []

    def __call__(self, url, form):
        self.seen.append((url, form))
        status, body = self.replies.pop(0)
        return status, body if isinstance(body, str) else json.dumps(body)


@pytest.fixture(autouse=True)
def no_installed_dictionary(monkeypatch):
    """Tests choose their dictionary explicitly, whatever is installed."""
    monkeypatch.setattr(chem._resolver, "_dict_cache", [None])


NAMES = "アスピリン\tja\tQ18216\n阿司匹林\tzh\tQ18216\n아스피린\tko\tQ18216\n共通名\tja\tQ1\n共通名\tja\tQ2\n"
COMPOUNDS = (
    "Q18216\tBSYNRYMUTXBXSQ-UHFFFAOYSA-N\tCC(=O)OC1=CC=CC=C1C(=O)O\t50-78-2\t2244\n"
    "Q1\tAAAAAAAAAAAAAA-BBBBBBBBBB-N\tC\t\t\n"
    "Q2\tAAAAAAAAAAAAAA-CCCCCCCCCC-N\tC\t\t\n"
)


def small_dictionary():
    return chem._resolver._ext._NameDictionary(NAMES, COMPOUNDS)


def props(*rows):
    return 200, {"PropertyTable": {"Properties": list(rows)}}


def test_resolve_japanese_name_and_synonyms_by_language():
    send = Canned(
        props(ASPIRIN),
        (200, {"InformationList": {"Information": [{"CID": 2244, "Synonym": ["aspirin", "アスピリン", "阿司匹林", "아스피린"]}]}}),
    )
    c = chem.resolve("アセチルサリチル酸", provider="pubchem", send=send)
    assert c.cid == 2244
    assert c.iupac_name == "2-acetyloxybenzoic acid"
    assert c.inchikey == "BSYNRYMUTXBXSQ-UHFFFAOYSA-N"
    assert c.molecule().atom_count == 13
    url, form = send.seen[0]
    assert url.endswith("/compound/name/property/IUPACName,SMILES,ConnectivitySMILES,InChI,InChIKey,MolecularFormula/JSON")
    assert form.startswith("name=%E3%82%A2")
    assert c.synonyms(lang="ko") == ["아스피린"]
    # synonyms are fetched again per call; second call reuses the same transport
    send.replies.append((200, {"InformationList": {"Information": [{"CID": 2244, "Synonym": ["阿司匹林", "aspirin"]}]}}))
    assert c.synonyms(lang="zh") == ["阿司匹林"]
    with pytest.raises(ValueError):
        chem._resolver._ext._filter_synonyms(["x"], "fr")


def test_ambiguous_names_are_not_resolved_to_the_first_hit():
    rows = [dict(ASPIRIN, CID=1, InChIKey="AAAAAAAAAAAAAA-BBBBBBBBBB-N"), dict(ASPIRIN, CID=2, InChIKey="CCCCCCCCCCCCCC-BBBBBBBBBB-N")]
    with pytest.raises(chem.AmbiguousNameError) as e:
        chem.resolve("x", provider="pubchem", send=Canned(props(*rows)))
    assert e.value.resolution.status == "ambiguous"
    assert [c.cid for c in e.value.resolution.candidates] == [1, 2]
    r = chem.resolve_all("x", provider="pubchem", send=Canned(props(*rows)))
    assert r.compound is None and r.total_candidates == 2


def test_not_found_bad_query_errors_and_opt_in():
    with pytest.raises(LookupError):
        chem.resolve("nope", provider="pubchem", send=Canned((404, "{}")))
    with pytest.raises(ValueError):
        chem.resolve("C1CC", provider="pubchem", kind="smiles", send=Canned((400, {"Fault": {"Message": "bad"}})))
    with pytest.raises(ConnectionError):
        chem.resolve("x", provider="pubchem", send=Canned((503, "busy")))
    with pytest.raises(ValueError):
        chem.resolve("50-78-1", provider="pubchem", kind="cas", send=Canned())
    with pytest.raises(ValueError):
        chem.resolve("x", provider="chemspider", send=Canned())
    with pytest.raises(TypeError):
        chem.resolve("aspirin")  # provider is required: no silent network access

    def boom(url, form):
        raise TimeoutError("offline")

    with pytest.raises(TimeoutError):
        chem.resolve("x", provider="pubchem", send=boom)


def test_cas_and_cid_kinds_build_expected_requests():
    send = Canned(props(ASPIRIN), props(ASPIRIN))
    assert chem.resolve("50-78-2", provider="pubchem", send=send).cid == 2244
    assert send.seen[0][1] == "name=50-78-2"
    r = chem.resolve_all("CID 2244", provider="pubchem", send=send, base_url="http://mirror/rest/pug")
    assert r.kind == "cid" and send.seen[1] == ("http://mirror/rest/pug/compound/cid/2244/property/IUPACName,SMILES,ConnectivitySMILES,InChI,InChIKey,MolecularFormula/JSON", None)


def test_local_provider_is_offline_and_reports_ambiguity():
    d = small_dictionary()
    assert len(d) == 3

    def no_network(url, form):
        raise AssertionError("local provider must not send anything")

    c = chem.resolve("　アスピリン", provider="local", dictionary=d, send=no_network)
    assert (c.cid, c.inchikey) == (2244, "BSYNRYMUTXBXSQ-UHFFFAOYSA-N")
    assert c.molecule().atom_count == 13
    assert c.synonyms(lang="ko") == ["아스피린"]
    assert sorted(c.synonyms()) == ["アスピリン", "阿司匹林", "아스피린"]
    with pytest.raises(ValueError):
        c.synonyms(lang="fr")
    r = chem.resolve_all("共通名", provider="local", dictionary=d)
    assert r.status == "ambiguous_stereo" and r.provider == "local"
    with pytest.raises(chem.AmbiguousNameError):
        chem.resolve("共通名", provider="local", dictionary=d)
    with pytest.raises(LookupError):
        chem.resolve("未登録", provider="local", dictionary=d)
    with pytest.raises(ValueError):
        chem.resolve("50-78-2", provider="local", kind="cas", dictionary=d)
    with pytest.raises(ImportError):
        chem.resolve("アスピリン", provider="local")  # no CJK dictionary installed
    with pytest.raises(ValueError):
        chem._resolver._ext._NameDictionary("x\tfr\tQ1\n", COMPOUNDS)
    assert chem.name_dictionary() is None


def test_local_provider_has_built_in_english_names():
    def no_network(url, form):
        raise AssertionError("local provider must not send anything")

    aspirin = chem.resolve("Aspirin", provider="local", send=no_network)
    assert aspirin.inchikey == "BSYNRYMUTXBXSQ-UHFFFAOYSA-N"
    assert aspirin.molecule().atom_count == 13
    assert "aspirin" in aspirin.synonyms(lang="en")
    paracetamol = chem.resolve("acetaminophen", provider="local")
    assert paracetamol.inchikey == "RZVAJINKPMORJF-UHFFFAOYSA-N"
    with pytest.raises(LookupError):
        chem.resolve("no such compound at all", provider="local")


def test_from_iupac_name_points_at_the_dictionary_for_trivial_names():
    with pytest.raises(chem.ChematicInputError, match="provider=.local."):
        chem.from_iupac_name("aspirin")


def test_pubchem_with_dictionary_sends_only_the_inchikey():
    d = small_dictionary()
    send = Canned(props(ASPIRIN), (200, {"InformationList": {"Information": [{"CID": 2244, "Synonym": ["aspirin", "아스피린", "Aspirina"]}]}}))
    c = chem.resolve("阿司匹林", provider="pubchem", send=send, dictionary=d)
    assert c.cid == 2244 and c.iupac_name == "2-acetyloxybenzoic acid"
    url, form = send.seen[0]
    assert "/inchikey/BSYNRYMUTXBXSQ-UHFFFAOYSA-N/" in url and form is None
    # dictionary names first, then PubChem's (deduplicated)
    assert c.synonyms(lang="ko") == ["아스피린"]


@pytest.mark.skipif(not hasattr(os, "register_at_fork"), reason="fork is not available")
def test_a_forked_child_gets_its_own_request_lock():
    from chematic import _resolver

    with _resolver._lock:
        child = os.fork()
        if child == 0:
            os._exit(0 if _resolver._lock.acquire(timeout=5) else 1)
        assert os.waitpid(child, 0)[1] == 0
