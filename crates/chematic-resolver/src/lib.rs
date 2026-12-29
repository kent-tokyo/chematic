//! Resolve compound identifiers — names in any language, CAS numbers,
//! SMILES, InChI/InChIKey, PubChem CIDs — to structures through an online
//! provider (currently PubChem PUG REST).
//!
//! # Network access is opt-in
//!
//! The default build of this crate contains **no network code**. Nothing is
//! sent anywhere unless the caller constructs a provider with a [`Transport`]:
//! either their own, or [`http::HttpTransport`] behind the `http` feature.
//! Do not resolve confidential names (for example unpublished patent
//! compounds) through a public provider.
//!
//! # Ambiguity is reported, not hidden
//!
//! A name can map to several PubChem compounds. [`Resolution::status`] says
//! whether the answer is unique; the resolver never silently picks the first
//! hit. [`Resolution::unique`] returns a candidate only when exactly one was
//! found.
//!
//! ```
//! use chematic_resolver::{Identifier, PubChem, Response, Status, Transport, TransportError, Request};
//!
//! // A canned transport, standing in for the network in this example.
//! struct Canned;
//! impl Transport for Canned {
//!     fn send(&self, _req: &Request) -> Result<Response, TransportError> {
//!         Ok(Response { status: 200, body: r#"{"PropertyTable":{"Properties":[
//!             {"CID":2244,"SMILES":"CC(=O)OC1=CC=CC=C1C(=O)O",
//!              "InChIKey":"BSYNRYMUTXBXSQ-UHFFFAOYSA-N","IUPACName":"2-acetyloxybenzoic acid"}]}}"#.into() })
//!     }
//! }
//!
//! let r = PubChem::new(Canned).resolve(&Identifier::detect("アセチルサリチル酸")).unwrap();
//! assert_eq!(r.status, Status::Unique);
//! assert_eq!(r.unique().unwrap().cid, 2244);
//! ```

#![cfg_attr(docsrs, feature(doc_cfg))]

mod dictionary;
mod identifier;
mod lang;
mod pubchem;

#[cfg(feature = "http")]
#[cfg_attr(docsrs, doc(cfg(feature = "http")))]
pub mod http;

pub use dictionary::{DictEntry, DictError, Dictionary};
pub use identifier::{Identifier, is_inchikey, is_valid_cas, normalize_name};
pub use lang::{Lang, Script, filter_by_lang, script_of};
pub use pubchem::{MAX_CANDIDATES, MAX_DICTIONARY_KEYS, PubChem};

use std::fmt;

/// An HTTP request built by a provider. `form` is `Some` for a POST with an
/// `application/x-www-form-urlencoded` body, `None` for a GET.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Request {
    /// Absolute HTTPS URL.
    pub url: String,
    /// URL-encoded form body for POST requests.
    pub form: Option<String>,
}

/// The raw response a [`Transport`] hands back. Non-2xx statuses must be
/// returned here, not as errors, so the provider can tell "not found" (404)
/// from a failure.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Response {
    /// HTTP status code.
    pub status: u16,
    /// Response body (UTF-8).
    pub body: String,
}

/// A transport-level failure (DNS, TLS, timeout, oversized body...).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TransportError(pub String);

impl fmt::Display for TransportError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for TransportError {}

/// Sends requests on the provider's behalf. Implement this to route lookups
/// through your own HTTP stack, proxy, cache or test fixture.
pub trait Transport {
    /// Perform one request.
    fn send(&self, request: &Request) -> Result<Response, TransportError>;
}

impl<T: Transport + ?Sized> Transport for &T {
    fn send(&self, request: &Request) -> Result<Response, TransportError> {
        (**self).send(request)
    }
}

/// Why a lookup failed (as opposed to finding nothing, which is
/// [`Status::NotFound`]).
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum ResolveError {
    /// The transport could not complete the request.
    Transport(String),
    /// The provider rejected the query (HTTP 400, e.g. an invalid SMILES).
    BadQuery(String),
    /// The provider is throttling or unavailable (HTTP 503/429/5xx).
    Unavailable(String),
    /// The provider answered with something this crate cannot parse.
    Protocol(String),
}

impl fmt::Display for ResolveError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ResolveError::Transport(m) => write!(f, "transport error: {m}"),
            ResolveError::BadQuery(m) => write!(f, "query rejected: {m}"),
            ResolveError::Unavailable(m) => write!(f, "provider unavailable: {m}"),
            ResolveError::Protocol(m) => write!(f, "unexpected provider response: {m}"),
        }
    }
}

impl std::error::Error for ResolveError {}

/// One compound record returned by a provider.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Candidate {
    /// PubChem compound id.
    pub cid: u64,
    /// Preferred IUPAC name (English), when the provider has one.
    pub iupac_name: Option<String>,
    /// Isomeric SMILES (stereo and isotopes included).
    pub smiles: Option<String>,
    /// SMILES without stereo/isotope information.
    pub connectivity_smiles: Option<String>,
    /// Standard InChI.
    pub inchi: Option<String>,
    /// Standard InChIKey.
    pub inchikey: Option<String>,
    /// Molecular formula.
    pub molecular_formula: Option<String>,
}

/// Whether a lookup identified one compound.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Status {
    /// Exactly one compound matched.
    Unique,
    /// Several compounds matched, all with the same skeleton (InChIKey first
    /// block): they differ only in stereo, isotopes or charge/protonation.
    AmbiguousStereo,
    /// Several structurally different compounds matched.
    Ambiguous,
    /// Nothing matched.
    NotFound,
}

impl Status {
    /// `"unique"`, `"ambiguous_stereo"`, `"ambiguous"` or `"not_found"`.
    pub fn as_str(self) -> &'static str {
        match self {
            Status::Unique => "unique",
            Status::AmbiguousStereo => "ambiguous_stereo",
            Status::Ambiguous => "ambiguous",
            Status::NotFound => "not_found",
        }
    }
}

/// The outcome of resolving one identifier.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Resolution {
    /// The (normalised) identifier that was looked up.
    pub query: Identifier,
    /// Provider name, e.g. `"pubchem"`.
    pub provider: &'static str,
    /// Whether the answer is unique.
    pub status: Status,
    /// Matching compounds in provider order (at most [`MAX_CANDIDATES`]).
    pub candidates: Vec<Candidate>,
    /// Number of matches the provider reported before truncation.
    pub total_candidates: usize,
}

impl Resolution {
    /// The single matching compound, or `None` when nothing or more than one
    /// compound matched.
    pub fn unique(&self) -> Option<&Candidate> {
        (self.status == Status::Unique).then(|| &self.candidates[0])
    }

    pub(crate) fn from_candidates(
        query: Identifier,
        provider: &'static str,
        mut candidates: Vec<Candidate>,
    ) -> Resolution {
        let total_candidates = candidates.len();
        candidates.truncate(MAX_CANDIDATES);
        let status = match candidates.len() {
            0 => Status::NotFound,
            1 => Status::Unique,
            _ => {
                let first_block = |c: &Candidate| {
                    c.inchikey
                        .as_deref()
                        .and_then(|k| k.split('-').next())
                        .map(str::to_string)
                };
                let b0 = first_block(&candidates[0]);
                if b0.is_some() && candidates.iter().all(|c| first_block(c) == b0) {
                    Status::AmbiguousStereo
                } else {
                    Status::Ambiguous
                }
            }
        };
        Resolution {
            query,
            provider,
            status,
            candidates,
            total_candidates,
        }
    }
}

/// Percent-encode `s` for a URL path segment or form value (RFC 3986
/// unreserved characters pass through; everything else, including every
/// byte of a multi-byte UTF-8 character, becomes `%XX`).
pub fn percent_encode(s: &str) -> String {
    let mut out = String::with_capacity(s.len() * 3);
    for &b in s.as_bytes() {
        if b.is_ascii_alphanumeric() || b"-_.~".contains(&b) {
            out.push(b as char);
        } else {
            out.push('%');
            out.push(
                char::from_digit(u32::from(b >> 4), 16)
                    .unwrap_or('0')
                    .to_ascii_uppercase(),
            );
            out.push(
                char::from_digit(u32::from(b & 0xf), 16)
                    .unwrap_or('0')
                    .to_ascii_uppercase(),
            );
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn percent_encoding_is_utf8_bytewise() {
        assert_eq!(percent_encode("a b/c"), "a%20b%2Fc");
        assert_eq!(percent_encode("酸"), "%E9%85%B8");
        assert_eq!(percent_encode("C#N"), "C%23N");
    }

    fn cand(cid: u64, key: &str) -> Candidate {
        Candidate {
            cid,
            inchikey: Some(key.into()),
            ..Candidate::default()
        }
    }

    #[test]
    fn status_classification() {
        let q = Identifier::Name("x".into());
        let r = Resolution::from_candidates(q.clone(), "t", vec![]);
        assert_eq!(r.status, Status::NotFound);
        assert!(r.unique().is_none());
        let r = Resolution::from_candidates(
            q.clone(),
            "t",
            vec![
                cand(1, "AAAAAAAAAAAAAA-BBBBBBBBBB-N"),
                cand(2, "AAAAAAAAAAAAAA-CCCCCCCCCC-N"),
            ],
        );
        assert_eq!(r.status, Status::AmbiguousStereo);
        assert!(r.unique().is_none());
        let r = Resolution::from_candidates(
            q.clone(),
            "t",
            vec![
                cand(1, "AAAAAAAAAAAAAA-BBBBBBBBBB-N"),
                cand(2, "DDDDDDDDDDDDDD-BBBBBBBBBB-N"),
            ],
        );
        assert_eq!(r.status, Status::Ambiguous);
        let many = (1..=(MAX_CANDIDATES as u64 + 5))
            .map(|i| cand(i, "AAAAAAAAAAAAAA-BBBBBBBBBB-N"))
            .collect();
        let r = Resolution::from_candidates(q, "t", many);
        assert_eq!(r.candidates.len(), MAX_CANDIDATES);
        assert_eq!(r.total_candidates, MAX_CANDIDATES + 5);
        assert_eq!(Status::AmbiguousStereo.as_str(), "ambiguous_stereo");
    }
}
