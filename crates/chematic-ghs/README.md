# chematic-ghs

Compatibility facade over [`chemilva-ghs`](../chemilva-ghs/README.md), where the
implementation and documentation now live. Every item is re-exported and is the
same type, so existing code keeps working unchanged:

```rust
use chematic_ghs::{Catalog, Identifier};
```

See [the migration guide](../../docs/chemilva/migration.md).
