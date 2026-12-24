# Stereo conversion on unseen PDB ligands (2015 H2): pre-registration

Written 2026-12-24, before the dataset was fetched or any tool was run on it.

## Question

Do the stereo changes after 1.3.13 (coupled 3D ring centres, ring E/Z layout
by relaxation, lone-pair wedges, meaningless allene marks) introduce any wrong
or lost stereo on molecules they were not developed on?

## Data

`fetch_pdb_recent_ligands.py --since 2015-07-01 --until 2015-12-31 --limit 600`:
RCSB ligand instances of components first released in that window, ordered by
SHA-256 of the component id, resolution 2.0 Å or better. No earlier run here
used this window.

## Method

`stereo_pdb_holdout.py run` grades every conversion path chematic supports, in
both atom orders, against the toolkit-free referee's reading of the 3D record.
Baseline is the `v1.3.13` tag, candidate the commit under test; both wheels are
built by the same job. Records the referee cannot read are excluded from both.

## Pass criteria

1. No condition of the candidate has a stereo flip or a false assignment.
2. No condition the baseline gets right is wrong in the candidate.

Stereo losses that both have are reported, not judged. A flip that the baseline
also has fails criterion 1 and is reported as pre-existing. The script
(`judge`) exits non-zero if either criterion fails. The dataset is not rerun
after a code change to turn a failure into a pass; a fix is verified on a new
window.
