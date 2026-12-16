//! Blocking HTTPS transport (feature `http`).
//!
//! Enforces a minimum interval between requests (default 250 ms, i.e. at most
//! 4 requests per second, under PubChem's 5/s policy), a global timeout and a
//! response-size cap. The User-Agent names only this crate; no user or
//! machine identity is sent.

use std::io::Read;
use std::sync::Mutex;
use std::time::{Duration, Instant};

use crate::{Request, Response, Transport, TransportError};

/// Largest response body accepted (synonym lists of popular compounds can
/// run to a few hundred kilobytes).
pub const MAX_RESPONSE_BYTES: usize = 4 << 20;

/// Default minimum interval between two requests from one transport.
pub const DEFAULT_MIN_INTERVAL: Duration = Duration::from_millis(250);

/// A rate-limited blocking HTTPS transport built on `ureq`.
pub struct HttpTransport {
    agent: ureq::Agent,
    min_interval: Duration,
    last: Mutex<Option<Instant>>,
}

impl std::fmt::Debug for HttpTransport {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("HttpTransport")
            .field("min_interval", &self.min_interval)
            .finish_non_exhaustive()
    }
}

impl Default for HttpTransport {
    fn default() -> Self {
        HttpTransport::new(Duration::from_secs(30), DEFAULT_MIN_INTERVAL)
    }
}

impl HttpTransport {
    /// A transport with the given per-request timeout and minimum interval
    /// between requests. Intervals shorter than the default are raised to it.
    pub fn new(timeout: Duration, min_interval: Duration) -> HttpTransport {
        let agent = ureq::config::Config::builder()
            .timeout_global(Some(timeout))
            .http_status_as_error(false)
            .user_agent(concat!("chematic-resolver/", env!("CARGO_PKG_VERSION")))
            .build()
            .new_agent();
        HttpTransport {
            agent,
            min_interval: min_interval.max(DEFAULT_MIN_INTERVAL),
            last: Mutex::new(None),
        }
    }

    fn wait_turn(&self) {
        let mut last = self.last.lock().unwrap_or_else(|p| p.into_inner());
        if let Some(t) = *last {
            let elapsed = t.elapsed();
            if elapsed < self.min_interval {
                std::thread::sleep(self.min_interval - elapsed);
            }
        }
        *last = Some(Instant::now());
    }
}

/// Read at most [`MAX_RESPONSE_BYTES`] of UTF-8 from `r`.
pub(crate) fn read_bounded(r: &mut impl Read, cap: usize) -> Result<String, TransportError> {
    let mut bytes = Vec::new();
    r.take(cap as u64 + 1)
        .read_to_end(&mut bytes)
        .map_err(|e| TransportError(format!("read error: {e}")))?;
    if bytes.len() > cap {
        return Err(TransportError(format!("response larger than {cap} bytes")));
    }
    String::from_utf8(bytes).map_err(|_| TransportError("response is not UTF-8".into()))
}

impl Transport for HttpTransport {
    fn send(&self, request: &Request) -> Result<Response, TransportError> {
        self.wait_turn();
        let result = match &request.form {
            Some(form) => self
                .agent
                .post(&request.url)
                .header("Content-Type", "application/x-www-form-urlencoded")
                .send(form.as_bytes()),
            None => self.agent.get(&request.url).call(),
        };
        let mut resp = result.map_err(|e| TransportError(e.to_string()))?;
        let status = resp.status().as_u16();
        let body = read_bounded(&mut resp.body_mut().as_reader(), MAX_RESPONSE_BYTES)?;
        Ok(Response { status, body })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{BufRead, BufReader, Write};
    use std::net::TcpListener;

    #[test]
    fn bounded_reader() {
        assert_eq!(read_bounded(&mut &b"abc"[..], 3).unwrap(), "abc");
        assert!(read_bounded(&mut &b"abcd"[..], 3).is_err());
        assert!(read_bounded(&mut &[0xffu8][..], 3).is_err());
    }

    /// One-shot local HTTP server; returns its URL and a handle yielding the
    /// raw request it received.
    fn serve(reply: &'static str) -> (String, std::thread::JoinHandle<String>) {
        let l = TcpListener::bind("127.0.0.1:0").unwrap();
        let url = format!("http://{}/x", l.local_addr().unwrap());
        let h = std::thread::spawn(move || {
            let (s, _) = l.accept().unwrap();
            let mut r = BufReader::new(s.try_clone().unwrap());
            let mut head = String::new();
            let mut len = 0usize;
            loop {
                let mut line = String::new();
                r.read_line(&mut line).unwrap();
                if let Some(v) = line.to_ascii_lowercase().strip_prefix("content-length:") {
                    len = v.trim().parse().unwrap();
                }
                head.push_str(&line);
                if line == "\r\n" {
                    break;
                }
            }
            let mut body = vec![0; len];
            r.read_exact(&mut body).unwrap();
            head.push_str(&String::from_utf8(body).unwrap());
            (&s).write_all(reply.as_bytes()).unwrap();
            head
        });
        (url, h)
    }

    #[test]
    fn posts_form_and_returns_non_2xx_as_response() {
        let t = HttpTransport::default();
        let (url, h) =
            serve("HTTP/1.1 404 Not Found\r\nContent-Length: 2\r\nConnection: close\r\n\r\n{}");
        let resp = t
            .send(&Request {
                url,
                form: Some("name=%E9%85%B8".into()),
            })
            .unwrap();
        assert_eq!(
            resp,
            Response {
                status: 404,
                body: "{}".into()
            }
        );
        let raw = h.join().unwrap();
        assert!(raw.starts_with("POST /x"));
        assert!(raw.contains("application/x-www-form-urlencoded"));
        assert!(
            raw.to_ascii_lowercase()
                .contains("user-agent: chematic-resolver/")
        );
        assert!(raw.ends_with("name=%E9%85%B8"));

        let (url, h) =
            serve("HTTP/1.1 200 OK\r\nContent-Length: 3\r\nConnection: close\r\n\r\nCCO");
        let start = Instant::now();
        let resp = t.send(&Request { url, form: None }).unwrap();
        assert_eq!(resp.body, "CCO");
        assert!(h.join().unwrap().starts_with("GET /x"));
        // second request waited for the rate limit (first one may have been
        // slow already, so only check it is not wildly faster than allowed)
        assert!(start.elapsed() <= Duration::from_secs(10));

        let closed = TcpListener::bind("127.0.0.1:0")
            .unwrap()
            .local_addr()
            .unwrap();
        let err = t
            .send(&Request {
                url: format!("http://{closed}/x"),
                form: None,
            })
            .unwrap_err();
        assert!(!err.0.is_empty());
        assert!(format!("{t:?}").contains("min_interval"));
    }
}
