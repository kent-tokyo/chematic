# chematic-regulatory

**Deprecated: use [`chemilva-regulatory`](https://crates.io/crates/chemilva-regulatory) in new code.** This crate gets no new
features and will be removed in a future release.

Compatibility facade over [`chemilva-regulatory`](https://github.com/kent-tokyo/chemilva/blob/master/crates/chemilva-regulatory/README.md), where the
implementation and documentation now live. Every item is re-exported and is the
same type, so existing code keeps working unchanged:

```rust
use chematic_regulatory::{Catalog, Identifier};
```

See [the migration guide](https://github.com/kent-tokyo/chemilva/blob/master/docs/chemilva/migration.md).
