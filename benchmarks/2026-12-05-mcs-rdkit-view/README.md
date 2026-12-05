# MCS aromatic input view

The optional RDKit-parity view normalizes aromatic bonds and may perform RDKit-style cleanup before MCS. For example, `C1=CC=CC=C1` against `c1ccccc1` yields a six-atom, six-bond query with `bond_compare="order"`, `bond_count_first=True` and `rdkit_view=True`; the raw search returns two atoms. The original inputs are not mutated. The query describes the prepared graphs and the view can change more than aromatic flags. Aromaticity preparation errors are returned rather than silently falling back. View construction is outside the search timeout.

## Development probe

A previously scored 64-row MCS set was used as exposed development data, not an independent holdout. This probe uses a local macOS arm64 CPython 3.13.6 debug wheel built with the implementation in `4ae746db`, and RDKit 2025.09.3. The candidate wheel SHA-256 is `894be31a2ce1fdea4a0e0c0dc0086687b582b187b9250f7b73d498006f494f86`; the loaded extension hash and input hash are in `results.json`. It is not a published wheel. Both modes use that same wheel, RDKit-style bond comparison and a bond-first objective. RDKit receives a one-second timeout, and each chematic search receives 500 ms, excluding parsing and view preparation. These settings are not a performance comparison.

RDKit rejected one input. Of the other 63, raw search completed 60 times and the view completed 54; three and nine respectively timed out. All 54 completed view results matched RDKit's atom and bond counts and their SMARTS matched both RDKit-parsed inputs. In the 54 cases where both modes completed, 19 changed from a count mismatch to matching RDKit's counts with the view. These counts do not establish general MCS parity, chemical correctness or a holdout score. Aromaticity normalization expands the search and can increase timeouts. Timed-out and refused cases remain in the result file.

Reproduce after building and installing the candidate source wheel and RDKit 2025.09.3:

```sh
python scripts/validation/mcs_aromatic_input_probe.py \
  --input validation/trust_holdouts/v2/mcs-comparison.jsonl \
  --output /tmp/mcs-view.json --timeout-ms 500 --rdkit-timeout-seconds 1
```

The script hashes the loaded extension but does not prove its source provenance; verify the wheel independently. Time-limited outcomes can vary by host and load. The source file name is historical: these rows were already inspected and are no longer a sealed evaluation set.
