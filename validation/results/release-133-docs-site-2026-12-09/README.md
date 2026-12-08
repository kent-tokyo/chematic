# Published v1.3.3 documentation and site check

On 2026-12-09 JST, HTTPS GET requests returned the following:

- `https://docs.rs/chematic/1.3.3/chematic/`: the delivered HTML has a
  `crate-metadata` JSON element naming `chematic`, version `1.3.3`, and the
  corresponding versioned permalink. Response body SHA-256:
  `5e5a85ad45739abba1da2b207a641cc8a773b758a3a89caf2f22acb7f7439dca`.
- `https://kent-tokyo.github.io/chematic/`: the delivered homepage HTML
  displays `Current release: v1.3.3`. Response body SHA-256:
  `e20ab717173a6295f1021081589cd5d38fd646ad7d7443af801b8acf37cf974c`.

Both bodies were retrieved with `curl -fsSL --max-time 20`. The hashes identify
these observed responses; pages can change. This is an HTTP content check, not
browser rendering, a check of all documentation pages, deployment identity,
or proof of package functionality. Other channel entries retain their
2026-12-08 evidence and were not remeasured for this refresh. The channel
record's `release_ready` means its six recorded channels have verified
observations, not that every platform or chemistry feature is qualified.
