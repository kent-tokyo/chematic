# chematic-ghs

**Deprecated: use [`chemilva-ghs`](https://crates.io/crates/chemilva-ghs) in new code.** This crate gets no new
features and will be removed in a future release.

Compatibility facade over [`chemilva-ghs`](https://github.com/kent-tokyo/chemilva/blob/master/crates/chemilva-ghs/README.md), where the
implementation and documentation now live. Every item is re-exported and is the
same type, so existing code keeps working unchanged:

```rust
use chematic_ghs::{Catalog, Identifier};
```

See [the migration guide](https://github.com/kent-tokyo/chemilva/blob/master/docs/chemilva/migration.md).
