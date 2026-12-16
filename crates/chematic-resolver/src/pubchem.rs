//! PubChem PUG REST provider.
//!
//! Usage policy (PubChem): at most 5 requests per second and 400 per minute
//! per client. This module only builds requests and parses responses; the
//! [`Transport`] decides when to send them ([`crate::http::HttpTransport`]
//! enforces the limit).

use serde_json::Value;

use crate::{
    Candidate, Identifier, Request, Resolution, ResolveError, Response, Transport, percent_encode,
};

/// Base URL of PubChem PUG REST.
pub const PUBCHEM_BASE: &str = "https://pubchem.ncbi.nlm.nih.gov/rest/pug";

/// At most this many candidates are kept per lookup.
pub const MAX_CANDIDATES: usize = 20;

/// At most this many dictionary InChIKeys are looked up for one name.
pub const MAX_DICTIONARY_KEYS: usize = 5;

const PROPERTIES: &str = "IUPACName,SMILES,ConnectivitySMILES,InChI,InChIKey,MolecularFormula";

/// The PubChem provider. Construct it with a [`Transport`]; nothing is sent
/// until [`PubChem::resolve`] or [`PubChem::synonyms`] is called.
#[derive(Debug, Clone)]
pub struct PubChem<T> {
    transport: T,
    base: String,
}

impl<T: Transport> PubChem<T> {
    /// A provider talking to the public PubChem service.
    pub fn new(transport: T) -> PubChem<T> {
        PubChem {
            transport,
            base: PUBCHEM_BASE.to_string(),
        }
    }

    /// A provider talking to another PUG REST endpoint (a mirror or a test
    /// server). `base` is the URL up to and including `/rest/pug`.
    pub fn with_base_url(transport: T, base: &str) -> PubChem<T> {
        PubChem {
            transport,
            base: base.trim_end_matches('/').to_string(),
        }
    }

    /// The request [`PubChem::resolve`] sends for `id`.
    pub fn resolve_request(&self, id: &Identifier) -> Request {
        let props = format!("property/{PROPERTIES}/JSON");
        match id {
            // Names (any language) and CAS numbers are both PubChem synonyms.
            // POST avoids path-encoding problems with '/', '#', '%' in names.
            Identifier::Name(n) | Identifier::Cas(n) => Request {
                url: format!("{}/compound/name/{props}", self.base),
                form: Some(format!("name={}", percent_encode(n))),
            },
            Identifier::Smiles(s) => Request {
                url: format!("{}/compound/smiles/{props}", self.base),
                form: Some(format!("smiles={}", percent_encode(s))),
            },
            Identifier::InChI(s) => Request {
                url: format!("{}/compound/inchi/{props}", self.base),
                form: Some(format!("inchi={}", percent_encode(s))),
            },
            Identifier::InChIKey(k) => Request {
                url: format!(
                    "{}/compound/inchikey/{}/{props}",
                    self.base,
                    percent_encode(k)
                ),
                form: None,
            },
            Identifier::Cid(c) => Request {
                url: format!("{}/compound/cid/{c}/{props}", self.base),
                form: None,
            },
        }
    }

    /// Look `id` up. Finding nothing is `Ok` with [`crate::Status::NotFound`].
    pub fn resolve(&self, id: &Identifier) -> Result<Resolution, ResolveError> {
        let req = self.resolve_request(id);
        let candidates = match check_status(self.transport.send(&req))? {
            None => Vec::new(),
            Some(body) => parse_properties(&body)?,
        };
        // PubChem answers a SMILES/InChI it cannot match with CID 0.
        let candidates = candidates.into_iter().filter(|c| c.cid != 0).collect();
        Ok(Resolution::from_candidates(
            id.clone(),
            "pubchem",
            candidates,
        ))
    }

    /// Resolve `id`, looking names up in `dict` first. When the name is in
    /// the dictionary, only its InChIKeys (at most
    /// [`MAX_DICTIONARY_KEYS`]) are sent to PubChem, never the name itself;
    /// otherwise this is [`PubChem::resolve`]. The returned query is `id`.
    pub fn resolve_with_dictionary(
        &self,
        dict: &crate::Dictionary,
        id: &Identifier,
    ) -> Result<Resolution, ResolveError> {
        let Identifier::Name(name) = id else {
            return self.resolve(id);
        };
        let mut keys: Vec<&str> = Vec::new();
        for e in dict.lookup(name) {
            for k in &e.inchikeys {
                if !keys.contains(&k.as_str()) {
                    keys.push(k);
                }
            }
        }
        if keys.is_empty() {
            return self.resolve(id);
        }
        let mut candidates: Vec<Candidate> = Vec::new();
        for k in keys.into_iter().take(MAX_DICTIONARY_KEYS) {
            let r = self.resolve(&Identifier::InChIKey(k.to_string()))?;
            for c in r.candidates {
                if !candidates.iter().any(|x| x.cid == c.cid) {
                    candidates.push(c);
                }
            }
        }
        Ok(Resolution::from_candidates(
            id.clone(),
            "pubchem",
            candidates,
        ))
    }

    /// The request [`PubChem::synonyms`] sends for `cid`.
    pub fn synonyms_request(&self, cid: u64) -> Request {
        Request {
            url: format!("{}/compound/cid/{cid}/synonyms/JSON", self.base),
            form: None,
        }
    }

    /// All synonyms PubChem lists for `cid`, in PubChem order (no language
    /// tags; filter with [`crate::filter_by_lang`]).
    pub fn synonyms(&self, cid: u64) -> Result<Vec<String>, ResolveError> {
        match check_status(self.transport.send(&self.synonyms_request(cid)))? {
            None => Ok(Vec::new()),
            Some(body) => parse_synonyms(&body),
        }
    }
}

/// Map a transport result to `Some(body)` (2xx), `None` (404) or an error.
fn check_status(
    resp: Result<Response, crate::TransportError>,
) -> Result<Option<String>, ResolveError> {
    let resp = resp.map_err(|e| ResolveError::Transport(e.0))?;
    match resp.status {
        200..=299 => Ok(Some(resp.body)),
        404 => Ok(None),
        400 => Err(ResolveError::BadQuery(fault_message(&resp.body))),
        429 | 500..=599 => Err(ResolveError::Unavailable(format!(
            "HTTP {}: {}",
            resp.status,
            fault_message(&resp.body)
        ))),
        s => Err(ResolveError::Protocol(format!(
            "HTTP {s}: {}",
            fault_message(&resp.body)
        ))),
    }
}

fn fault_message(body: &str) -> String {
    let parsed: Option<Value> = serde_json::from_str(body).ok();
    let msg = parsed.as_ref().and_then(|v| {
        let f = v.get("Fault")?;
        let mut s = f.get("Message")?.as_str()?.to_string();
        if let Some(d) = f.get("Details").and_then(Value::as_array) {
            for x in d.iter().filter_map(Value::as_str) {
                s.push_str("; ");
                s.push_str(x);
            }
        }
        Some(s)
    });
    msg.unwrap_or_else(|| body.chars().take(200).collect())
}

fn str_field(p: &Value, keys: &[&str]) -> Option<String> {
    keys.iter()
        .find_map(|k| p.get(*k).and_then(Value::as_str))
        .map(str::to_string)
}

/// Parse a PUG REST `PropertyTable` response. Accepts both the 2025+
/// property names (`SMILES`, `ConnectivitySMILES`) and the older ones
/// (`IsomericSMILES`, `CanonicalSMILES`).
pub fn parse_properties(body: &str) -> Result<Vec<Candidate>, ResolveError> {
    let v: Value = serde_json::from_str(body)
        .map_err(|e| ResolveError::Protocol(format!("invalid JSON: {e}")))?;
    let props = v
        .pointer("/PropertyTable/Properties")
        .and_then(Value::as_array)
        .ok_or_else(|| ResolveError::Protocol("missing PropertyTable.Properties".into()))?;
    props
        .iter()
        .map(|p| {
            let cid = p
                .get("CID")
                .and_then(Value::as_u64)
                .ok_or_else(|| ResolveError::Protocol("property row without CID".into()))?;
            Ok(Candidate {
                cid,
                iupac_name: str_field(p, &["IUPACName"]),
                smiles: str_field(p, &["SMILES", "IsomericSMILES"]),
                connectivity_smiles: str_field(p, &["ConnectivitySMILES", "CanonicalSMILES"]),
                inchi: str_field(p, &["InChI"]),
                inchikey: str_field(p, &["InChIKey"]),
                molecular_formula: str_field(p, &["MolecularFormula"]),
            })
        })
        .collect()
}

/// Parse a PUG REST `InformationList` synonyms response.
pub fn parse_synonyms(body: &str) -> Result<Vec<String>, ResolveError> {
    let v: Value = serde_json::from_str(body)
        .map_err(|e| ResolveError::Protocol(format!("invalid JSON: {e}")))?;
    let syn = v
        .pointer("/InformationList/Information/0/Synonym")
        .and_then(Value::as_array)
        .ok_or_else(|| ResolveError::Protocol("missing InformationList synonyms".into()))?;
    Ok(syn
        .iter()
        .filter_map(Value::as_str)
        .map(str::to_string)
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Status, TransportError};
    use std::cell::RefCell;

    struct Fixture {
        replies: RefCell<Vec<Result<Response, TransportError>>>,
        seen: RefCell<Vec<Request>>,
    }

    impl Fixture {
        fn new(replies: Vec<Result<Response, TransportError>>) -> Fixture {
            Fixture {
                replies: RefCell::new(replies),
                seen: RefCell::new(Vec::new()),
            }
        }
    }

    impl Transport for Fixture {
        fn send(&self, request: &Request) -> Result<Response, TransportError> {
            self.seen.borrow_mut().push(request.clone());
            self.replies.borrow_mut().remove(0)
        }
    }

    fn ok(body: &str) -> Result<Response, TransportError> {
        Ok(Response {
            status: 200,
            body: body.into(),
        })
    }

    const ASPIRIN: &str = r#"{"PropertyTable":{"Properties":[{"CID":2244,
        "MolecularFormula":"C9H8O4","SMILES":"CC(=O)OC1=CC=CC=C1C(=O)O",
        "ConnectivitySMILES":"CC(=O)OC1=CC=CC=C1C(=O)O",
        "InChI":"InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12)",
        "InChIKey":"BSYNRYMUTXBXSQ-UHFFFAOYSA-N","IUPACName":"2-acetyloxybenzoic acid"}]}}"#;

    #[test]
    fn resolves_a_japanese_name_by_post() {
        let t = Fixture::new(vec![ok(ASPIRIN)]);
        let pc = PubChem::new(&t);
        let r = pc.resolve(&Identifier::detect("アスピリン")).unwrap();
        assert_eq!(r.status, Status::Unique);
        let c = r.unique().unwrap();
        assert_eq!(c.cid, 2244);
        assert_eq!(c.iupac_name.as_deref(), Some("2-acetyloxybenzoic acid"));
        assert_eq!(c.molecular_formula.as_deref(), Some("C9H8O4"));
        let req = &t.seen.borrow()[0];
        assert_eq!(
            req.url,
            "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/property/IUPACName,SMILES,ConnectivitySMILES,InChI,InChIKey,MolecularFormula/JSON"
        );
        assert_eq!(
            req.form.as_deref(),
            Some("name=%E3%82%A2%E3%82%B9%E3%83%94%E3%83%AA%E3%83%B3")
        );
    }

    #[test]
    fn request_shapes_per_identifier() {
        let t = Fixture::new(vec![]);
        let pc = PubChem::with_base_url(&t, "http://mirror/rest/pug/");
        let r = pc.resolve_request(&Identifier::Cid(2244));
        assert!(
            r.url
                .starts_with("http://mirror/rest/pug/compound/cid/2244/property/")
        );
        assert!(r.form.is_none());
        let r = pc.resolve_request(&Identifier::detect("BSYNRYMUTXBXSQ-UHFFFAOYSA-N"));
        assert!(
            r.url
                .contains("/compound/inchikey/BSYNRYMUTXBXSQ-UHFFFAOYSA-N/property/")
        );
        let r = pc.resolve_request(&Identifier::Smiles("C#N".into()));
        assert!(r.url.contains("/compound/smiles/property/"));
        assert_eq!(r.form.as_deref(), Some("smiles=C%23N"));
        let r = pc.resolve_request(&Identifier::detect("InChI=1S/CH4/h1H4"));
        assert!(r.url.contains("/compound/inchi/property/"));
        let r = pc.resolve_request(&Identifier::detect("50-78-2"));
        assert_eq!(r.form.as_deref(), Some("name=50-78-2"));
        assert_eq!(
            pc.synonyms_request(2244).url,
            "http://mirror/rest/pug/compound/cid/2244/synonyms/JSON"
        );
    }

    #[test]
    fn several_hits_are_ambiguous_not_first_hit() {
        let body = r#"{"PropertyTable":{"Properties":[
            {"CID":5793,"InChIKey":"WQZGKKKJIJFFOK-GASJEMHNSA-N"},
            {"CID":64689,"InChIKey":"WQZGKKKJIJFFOK-VFUOTHLCSA-N"}]}}"#;
        let t = Fixture::new(vec![ok(body)]);
        let r = PubChem::new(&t)
            .resolve(&Identifier::detect("glucose"))
            .unwrap();
        assert_eq!(r.status, Status::AmbiguousStereo);
        assert!(r.unique().is_none());
        assert_eq!(r.candidates.len(), 2);
    }

    #[test]
    fn legacy_property_names_and_cid_zero() {
        let body = r#"{"PropertyTable":{"Properties":[{"CID":702,
            "IsomericSMILES":"CCO","CanonicalSMILES":"CCO"}]}}"#;
        let t = Fixture::new(vec![
            ok(body),
            ok(r#"{"PropertyTable":{"Properties":[{"CID":0}]}}"#),
        ]);
        let pc = PubChem::new(&t);
        let c = pc.resolve(&Identifier::Name("ethanol".into())).unwrap();
        assert_eq!(c.unique().unwrap().smiles.as_deref(), Some("CCO"));
        assert_eq!(
            c.unique().unwrap().connectivity_smiles.as_deref(),
            Some("CCO")
        );
        let none = pc.resolve(&Identifier::Smiles("C1CC1[Xx]".into())).unwrap();
        assert_eq!(none.status, Status::NotFound);
    }

    #[test]
    fn http_status_mapping() {
        let fault =
            r#"{"Fault":{"Code":"PUGREST.NotFound","Message":"No CID found","Details":["x"]}}"#;
        let t = Fixture::new(vec![
            Ok(Response {
                status: 404,
                body: fault.into(),
            }),
            Ok(Response {
                status: 400,
                body: r#"{"Fault":{"Message":"Unable to parse SMILES"}}"#.into(),
            }),
            Ok(Response {
                status: 503,
                body: "busy".into(),
            }),
            Ok(Response {
                status: 302,
                body: String::new(),
            }),
            Err(TransportError("timeout".into())),
            ok("not json"),
            ok(r#"{"PropertyTable":{}}"#),
            ok(r#"{"PropertyTable":{"Properties":[{"SMILES":"C"}]}}"#),
        ]);
        let pc = PubChem::new(&t);
        let id = Identifier::Name("x".into());
        assert_eq!(pc.resolve(&id).unwrap().status, Status::NotFound);
        assert_eq!(
            pc.resolve(&id).unwrap_err(),
            ResolveError::BadQuery("Unable to parse SMILES".into())
        );
        assert!(
            matches!(pc.resolve(&id).unwrap_err(), ResolveError::Unavailable(m) if m == "HTTP 503: busy")
        );
        assert!(matches!(
            pc.resolve(&id).unwrap_err(),
            ResolveError::Protocol(_)
        ));
        assert_eq!(
            pc.resolve(&id).unwrap_err(),
            ResolveError::Transport("timeout".into())
        );
        assert!(matches!(
            pc.resolve(&id).unwrap_err(),
            ResolveError::Protocol(_)
        ));
        assert!(matches!(
            pc.resolve(&id).unwrap_err(),
            ResolveError::Protocol(_)
        ));
        assert!(matches!(
            pc.resolve(&id).unwrap_err(),
            ResolveError::Protocol(_)
        ));
        assert_eq!(
            fault_message(r#"{"Fault":{"Message":"m","Details":["a","b"]}}"#),
            "m; a; b"
        );
    }

    #[test]
    fn dictionary_names_send_only_inchikeys() {
        let dict = crate::Dictionary::from_tsv(
            "アスピリン\tja\tQ1\n二つ\tja\tQ2\n二つ\tja\tQ3\n",
            "Q1\tBSYNRYMUTXBXSQ-UHFFFAOYSA-N\t\t\t\nQ2\tAAAAAAAAAAAAAA-BBBBBBBBBB-N\t\t\t\nQ3\tCCCCCCCCCCCCCC-BBBBBBBBBB-N|AAAAAAAAAAAAAA-BBBBBBBBBB-N\t\t\t\n",
        )
        .unwrap();
        let t = Fixture::new(vec![
            ok(ASPIRIN),
            ok(
                r#"{"PropertyTable":{"Properties":[{"CID":1,"InChIKey":"AAAAAAAAAAAAAA-BBBBBBBBBB-N"}]}}"#,
            ),
            Ok(Response {
                status: 404,
                body: String::new(),
            }),
            ok(ASPIRIN),
            Ok(Response {
                status: 503,
                body: String::new(),
            }),
        ]);
        let pc = PubChem::new(&t);
        let r = pc
            .resolve_with_dictionary(&dict, &Identifier::Name("アスピリン".into()))
            .unwrap();
        assert_eq!(r.unique().unwrap().cid, 2244);
        assert_eq!(r.query, Identifier::Name("アスピリン".into()));
        assert!(
            t.seen.borrow()[0]
                .url
                .contains("/inchikey/BSYNRYMUTXBXSQ-UHFFFAOYSA-N/")
        );
        assert!(t.seen.borrow()[0].form.is_none());
        // two dictionary keys: one found, one not -> unique, two requests
        let r = pc
            .resolve_with_dictionary(&dict, &Identifier::Name("二つ".into()))
            .unwrap();
        assert_eq!(r.unique().unwrap().cid, 1);
        assert_eq!(t.seen.borrow().len(), 3);
        // not in the dictionary -> plain name search
        let r = pc
            .resolve_with_dictionary(&dict, &Identifier::Name("aspirin".into()))
            .unwrap();
        assert_eq!(r.unique().unwrap().cid, 2244);
        assert_eq!(t.seen.borrow()[3].form.as_deref(), Some("name=aspirin"));
        // non-names go straight through; errors propagate
        assert!(
            pc.resolve_with_dictionary(&dict, &Identifier::Cid(1))
                .is_err()
        );
    }

    #[test]
    fn synonyms_parse_and_filter() {
        let body = r#"{"InformationList":{"Information":[{"CID":2244,
            "Synonym":["aspirin","アスピリン","阿司匹林","아스피린"]}]}}"#;
        let t = Fixture::new(vec![
            ok(body),
            Ok(Response {
                status: 404,
                body: String::new(),
            }),
            ok("{}"),
        ]);
        let pc = PubChem::new(&t);
        let s = pc.synonyms(2244).unwrap();
        assert_eq!(crate::filter_by_lang(&s, crate::Lang::Ko), vec!["아스피린"]);
        assert_eq!(crate::filter_by_lang(&s, crate::Lang::Zh), vec!["阿司匹林"]);
        assert!(pc.synonyms(1).unwrap().is_empty());
        assert!(pc.synonyms(1).is_err());
    }
}
