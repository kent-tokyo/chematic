#!/usr/bin/env bash
# Mutation check for `graph-check ring-atoms`: answer `[R]` with the 2-core
# (repeatedly strip atoms with fewer than two neighbours), which also keeps
# a chain that joins two rings. The fixed cases must then fail. The source
# file is restored on exit; the script refuses to run if it has local edits.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$root/target}"
src="$root/crates/chematic-smarts/src/match_vf2/primitives.rs"
git -C "$root" diff --quiet -- "$src" || { echo "refusing: $src has local edits" >&2; exit 2; }
backup="$(mktemp)"
cp "$src" "$backup"
trap 'cp "$backup" "$src"; rm -f "$backup"' EXIT

python3 - "$src" <<'PY'
import sys
path = sys.argv[1]
text = open(path).read()
arm = "AtomPrimitive::RingMembership(r) => ctx.in_any_ring(idx) == *r,"
assert text.count(arm) == 1, "ring membership arm not found"
text = text.replace(arm, "AtomPrimitive::RingMembership(r) => two_core_mutant(ctx.mol, idx) == *r,")
text += """
// MUTANT: the 2-core instead of ring membership.
fn two_core_mutant(mol: &chematic_core::Molecule, idx: AtomIdx) -> bool {
    let n = mol.atom_count();
    let mut degree: Vec<usize> = (0..n)
        .map(|i| mol.neighbor_slice(AtomIdx(i as u32)).len())
        .collect();
    let mut alive = vec![true; n];
    loop {
        let mut changed = false;
        for i in 0..n {
            if alive[i] && degree[i] < 2 {
                alive[i] = false;
                changed = true;
                for &(j, _) in mol.neighbor_slice(AtomIdx(i as u32)) {
                    degree[j.0 as usize] = degree[j.0 as usize].saturating_sub(1);
                }
            }
        }
        if !changed {
            break;
        }
    }
    alive[idx.0 as usize]
}
"""
open(path, "w").write(text)
PY

(cd "$here/harness" && cargo build --release --quiet)
out="$("$CARGO_TARGET_DIR/release/graph-diff-harness" ring-atoms 1 0 \
  | "$here/lean/.lake/build/bin/graph-check" ring-atoms || true)"
echo "$out"
# Atoms 3-5 of C1CC1CCCC1CC1 join the two rings: on no cycle, but in the 2-core.
for expect in "FALSE_RING fixed-rings-joined-by-chain atom=4" \
  "FALSE_RING fixed-ring-chain-ring-written-as-ring-closures atom=3"; do
  grep -q "^$expect" <<<"$out" || { echo "mutant survived: no '$expect'" >&2; exit 1; }
done
echo "mutant killed"
