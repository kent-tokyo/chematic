//! `name_to_smiles` and `resolve_compound`: the two tools that send their
//! input to PubChem, both through `chematic-resolver`.
//!
//! A name that matches several PubChem compounds is never answered with the
//! first hit: `name_to_smiles` fails with `PUBCHEM_AMBIGUOUS` (the candidates
//! are in the error details) and `resolve_compound` returns every candidate
//! with `status` `ambiguous` / `ambiguous_stereo`.

#![forbid(unsafe_code)]

use std::sync::OnceLock;

use chematic_resolver::{
    Candidate, Identifier, Lang, PubChem, Resolution, ResolveError, Status, Transport,
    filter_by_lang, http::HttpTransport,
};
use serde_json::{Value, json};

use super::{ToolCallError, get_str};

/// Longest query accepted.
pub(super) const MAX_QUERY_CHARS: usize = 500;

/// One rate-limited transport shared by every call in this process, so the
/// PubChem request-rate limit holds across tool calls.
fn transport() -> &'static HttpTransport {
    static T: OnceLock<HttpTransport> = OnceLock::new();
    T.get_or_init(HttpTransport::default)
}

pub(super) fn tool_name_to_smiles(args: &Value) -> Result<Value, ToolCallError> {
    name_to_smiles_with(args, transport())
}

pub(super) fn tool_resolve_compound(args: &Value) -> Result<Value, ToolCallError> {
    resolve_compound_with(args, transport())
}

fn query_arg<'a>(args: &'a Value, key: &str) -> Result<&'a str, ToolCallError> {
    let q = get_str(args, key)?;
    if q.chars().count() > MAX_QUERY_CHARS {
        return Err(ToolCallError::invalid_args(format!(
            "{key} too long (max {MAX_QUERY_CHARS} characters)"
        )));
    }
    if q.trim().is_empty() {
        return Err(ToolCallError::invalid_args(format!("{key} is empty")));
    }
    Ok(q)
}

/// Resolve through PubChem; with the `cjk-names` feature, Japanese/Chinese/
/// Korean names found in the offline dictionary are sent as InChIKeys only.
fn pubchem_resolve<T: Transport>(
    pubchem: &PubChem<T>,
    id: &Identifier,
) -> Result<Resolution, ResolveError> {
    #[cfg(feature = "cjk-names")]
    {
        pubchem.resolve_with_dictionary(chematic_resolver::Dictionary::cjk(), id)
    }
    #[cfg(not(feature = "cjk-names"))]
    {
        pubchem.resolve(id)
    }
}

fn lookup_error(e: ResolveError) -> ToolCallError {
    let code = match e {
        ResolveError::BadQuery(_) => "PUBCHEM_QUERY_REJECTED",
        _ => "PUBCHEM_LOOKUP_FAILED",
    };
    ToolCallError::domain(code, format!("PubChem request failed: {e}"))
}

fn candidate_json(c: &Candidate) -> Value {
    json!({
        "cid": c.cid,
        "iupac_name": c.iupac_name,
        "smiles": c.smiles,
        "connectivity_smiles": c.connectivity_smiles,
        "inchi": c.inchi,
        "inchikey": c.inchikey,
        "molecular_formula": c.molecular_formula,
    })
}

fn name_to_smiles_with<T: Transport>(args: &Value, t: T) -> Result<Value, ToolCallError> {
    let name = query_arg(args, "name")?;
    let r = pubchem_resolve(
        &PubChem::new(t),
        &Identifier::Name(chematic_resolver::normalize_name(name)),
    )
    .map_err(lookup_error)?;
    match r.status {
        Status::NotFound => Err(ToolCallError::domain(
            "PUBCHEM_LOOKUP_FAILED",
            format!("Name not found in PubChem: {name}"),
        )),
        Status::Unique => {
            let c = &r.candidates[0];
            let smiles = c.smiles.as_deref().ok_or_else(|| {
                ToolCallError::domain(
                    "PUBCHEM_LOOKUP_FAILED",
                    format!("PubChem returned no SMILES for {name}"),
                )
            })?;
            Ok(json!({ "name": name, "smiles": smiles, "source": "PubChem", "cid": c.cid }))
        }
        Status::Ambiguous | Status::AmbiguousStereo => Err(ambiguous_error(name, &r)),
    }
}

fn ambiguous_error(name: &str, r: &Resolution) -> ToolCallError {
    let cids: Vec<String> = r.candidates.iter().map(|c| c.cid.to_string()).collect();
    ToolCallError::Domain {
        code: "PUBCHEM_AMBIGUOUS",
        message: format!(
            "'{name}' matches {} PubChem compounds (CID {}); use resolve_compound to see them and pick one by CID",
            r.total_candidates,
            cids.join(", ")
        ),
        details: json!({
            "status": r.status.as_str(),
            "candidates": r.candidates.iter().map(candidate_json).collect::<Vec<_>>(),
        }),
    }
}

fn resolve_compound_with<T: Transport>(args: &Value, t: T) -> Result<Value, ToolCallError> {
    let query = query_arg(args, "query")?;
    let kind = match args.get("kind") {
        None => "auto",
        Some(v) => v
            .as_str()
            .ok_or_else(|| ToolCallError::invalid_args("kind must be a string"))?,
    };
    let id = Identifier::with_kind(kind, query).ok_or_else(|| {
        ToolCallError::invalid_args(format!("'{query}' is not a valid {kind} identifier"))
    })?;
    let langs: Vec<Lang> = match args.get("synonym_langs") {
        None => Vec::new(),
        Some(Value::Array(a)) => a
            .iter()
            .map(|v| {
                v.as_str().and_then(Lang::parse).ok_or_else(|| {
                    ToolCallError::invalid_args("synonym_langs entries must be en, ja, zh or ko")
                })
            })
            .collect::<Result<_, _>>()?,
        Some(_) => {
            return Err(ToolCallError::invalid_args(
                "synonym_langs must be an array",
            ));
        }
    };
    let pubchem = PubChem::new(t);
    let r = pubchem_resolve(&pubchem, &id).map_err(lookup_error)?;
    let mut out = json!({
        "query": id.value(),
        "kind": id.kind(),
        "provider": r.provider,
        "status": r.status.as_str(),
        "total_candidates": r.total_candidates,
        "candidates": r.candidates.iter().map(candidate_json).collect::<Vec<_>>(),
    });
    if let (Some(c), false) = (r.unique(), langs.is_empty()) {
        let names = pubchem.synonyms(c.cid).map_err(lookup_error)?;
        let mut by_lang = serde_json::Map::new();
        for lang in langs {
            let code = match lang {
                Lang::En => "en",
                Lang::Ja => "ja",
                Lang::Zh => "zh",
                Lang::Ko => "ko",
            };
            let list: Vec<&str> = filter_by_lang(&names, lang).into_iter().take(50).collect();
            by_lang.insert(code.into(), json!(list));
        }
        out["synonyms"] = Value::Object(by_lang);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_resolver::{Request, Response, TransportError};
    use std::cell::RefCell;

    struct Fixture(
        RefCell<Vec<Result<Response, TransportError>>>,
        RefCell<Vec<Request>>,
    );

    impl Fixture {
        fn new(replies: Vec<Result<Response, TransportError>>) -> Fixture {
            Fixture(RefCell::new(replies), RefCell::new(Vec::new()))
        }
    }

    impl Transport for Fixture {
        fn send(&self, request: &Request) -> Result<Response, TransportError> {
            self.1.borrow_mut().push(request.clone());
            self.0.borrow_mut().remove(0)
        }
    }

    fn ok(v: Value) -> Result<Response, TransportError> {
        Ok(Response {
            status: 200,
            body: v.to_string(),
        })
    }

    fn props(rows: Value) -> Result<Response, TransportError> {
        ok(json!({ "PropertyTable": { "Properties": rows } }))
    }

    fn code(e: &ToolCallError) -> String {
        e.to_structured_error()["code"]
            .as_str()
            .unwrap()
            .to_string()
    }

    #[test]
    fn name_to_smiles_unique_ambiguous_and_missing() {
        let t = Fixture::new(vec![
            props(json!([{"CID":702,"SMILES":"CCO","InChIKey":"LFQSCWFLJHTTHZ-UHFFFAOYSA-N"}])),
            props(json!([
                {"CID":1,"SMILES":"C","InChIKey":"AAAAAAAAAAAAAA-BBBBBBBBBB-N"},
                {"CID":2,"SMILES":"N","InChIKey":"CCCCCCCCCCCCCC-BBBBBBBBBB-N"}])),
            Ok(Response {
                status: 404,
                body: String::new(),
            }),
            props(json!([{"CID":5}])),
            Ok(Response {
                status: 503,
                body: "busy".into(),
            }),
        ]);
        let v = name_to_smiles_with(&json!({"name":"ｅｔｈａｎｏｌ"}), &t).unwrap();
        assert_eq!(
            v,
            json!({"name":"ｅｔｈａｎｏｌ","smiles":"CCO","source":"PubChem","cid":702})
        );
        assert_eq!(t.1.borrow()[0].form.as_deref(), Some("name=ethanol"));
        let e = name_to_smiles_with(&json!({"name":"x"}), &t).unwrap_err();
        assert_eq!(code(&e), "PUBCHEM_AMBIGUOUS");
        assert!(e.legacy_message().contains("CID 1, 2"));
        assert_eq!(e.to_structured_error()["details"]["status"], "ambiguous");
        let e = name_to_smiles_with(&json!({"name":"x"}), &t).unwrap_err();
        assert_eq!(code(&e), "PUBCHEM_LOOKUP_FAILED");
        assert!(e.legacy_message().contains("not found"));
        let e = name_to_smiles_with(&json!({"name":"x"}), &t).unwrap_err();
        assert!(e.legacy_message().contains("no SMILES"));
        let e = name_to_smiles_with(&json!({"name":"x"}), &t).unwrap_err();
        assert_eq!(code(&e), "PUBCHEM_LOOKUP_FAILED");
        for args in [
            json!({}),
            json!({"name":3}),
            json!({"name":"x".repeat(501)}),
            json!({"name":" "}),
        ] {
            let e = name_to_smiles_with(&args, Fixture::new(vec![])).unwrap_err();
            assert!(e.is_invalid_args(), "{args}");
        }
        // 500 multi-byte characters are allowed (limit is in characters)
        let t = Fixture::new(vec![props(json!([{"CID":9,"SMILES":"C"}]))]);
        assert!(name_to_smiles_with(&json!({"name":"酸".repeat(500)}), &t).is_ok());
    }

    #[test]
    fn public_resolver_rejects_missing_query_before_network_access() {
        assert!(
            tool_resolve_compound(&json!({}))
                .unwrap_err()
                .is_invalid_args()
        );
    }

    #[test]
    fn resolve_compound_reports_candidates_and_synonyms() {
        let t = Fixture::new(vec![
            props(json!([{"CID":2244,"SMILES":"CC(=O)OC1=CC=CC=C1C(=O)O",
                "InChIKey":"BSYNRYMUTXBXSQ-UHFFFAOYSA-N","IUPACName":"2-acetyloxybenzoic acid"}])),
            ok(json!({"InformationList":{"Information":[{"CID":2244,
                "Synonym":["aspirin","アスピリン","阿司匹林","아스피린"]}]}})),
        ]);
        let v = resolve_compound_with(
            &json!({"query":"アセチルサリチル酸","synonym_langs":["en","ko","zh-Hans","ja"]}),
            &t,
        )
        .unwrap();
        assert_eq!(v["status"], "unique");
        assert_eq!(v["kind"], "name");
        assert_eq!(v["candidates"][0]["cid"], 2244);
        assert_eq!(v["synonyms"]["en"], json!(["aspirin"]));
        assert_eq!(v["synonyms"]["ko"], json!(["아스피린"]));
        assert_eq!(v["synonyms"]["zh"], json!(["阿司匹林"]));
        assert_eq!(v["synonyms"]["ja"], json!(["アスピリン", "阿司匹林"]));

        // CAS auto-detected; ambiguous answers skip the synonym request
        let t = Fixture::new(vec![props(json!([
            {"CID":1,"InChIKey":"AAAAAAAAAAAAAA-BBBBBBBBBB-N"},
            {"CID":2,"InChIKey":"AAAAAAAAAAAAAA-CCCCCCCCCC-N"}]))]);
        let v =
            resolve_compound_with(&json!({"query":"50-78-2","synonym_langs":["en"]}), &t).unwrap();
        assert_eq!(v["kind"], "cas");
        assert_eq!(v["status"], "ambiguous_stereo");
        assert!(v.get("synonyms").is_none());
        assert_eq!(t.1.borrow().len(), 1);

        let t = Fixture::new(vec![Ok(Response {
            status: 400,
            body: r#"{"Fault":{"Message":"bad smiles"}}"#.into(),
        })]);
        let e = resolve_compound_with(&json!({"query":"C1CC","kind":"smiles"}), &t).unwrap_err();
        assert_eq!(code(&e), "PUBCHEM_QUERY_REJECTED");

        for args in [
            json!({"query":"50-78-1","kind":"cas"}),
            json!({"query":"x","kind":"bogus"}),
            json!({"query":"x","kind":3}),
            json!({"query":"x","synonym_langs":["fr"]}),
            json!({"query":"x","synonym_langs":"ja"}),
        ] {
            let e = resolve_compound_with(&args, Fixture::new(vec![])).unwrap_err();
            assert!(e.is_invalid_args(), "{args}");
        }
    }
}
