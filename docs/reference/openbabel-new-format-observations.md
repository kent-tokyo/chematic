# Open Babel format observations

These observations use the locally installed Open Babel 3.2.1 build and small
small molecule or single-reaction inputs. They are compatibility probes, not a corpus
or a claim about other versions.

| Format | Observation | Remaining boundary |
|---|---|---|
| POS crystal basis | A bounded chematic reader retains primitive vectors, basis columns and raw source for a synthetic three-atom example. | Open Babel 3.2.1 XYZ and MOL conversions timed out after three seconds each; real-world POS compatibility and units remain unverified. |
| Q-Chem input | chematic parsed and rewrote Open Babel 3.2.1 water, ethanol and caffeine templates; the latter two were compared with frozen PubChem element/coordinate records. | Only three generated fixtures were checked; the parser accepts a bounded single-job profile, not every input deck. |
| ADF input | chematic parsed and rewrote Open Babel 3.2.1 water, ethanol and caffeine Cartesian output; the latter two were compared with frozen PubChem element/coordinate records. | The reader also retains flat Basis and Geometry lines as opaque text; it is not a general ADF deck parser. |
| Molpro geometry | Open Babel read the embedded XYZ for one water molecule with matching elements and coordinates. | The Molpro executable was not available; full input execution and electronic settings were not tested. |
| Jaguar input | Open Babel wrote a three-atom water input. chematic parsed its title and Cartesian coordinates, and Open Babel read the chematic rewrite with the same elements and coordinates. Open Babel's XYZ output omitted the title. | Open Babel 3.2.1 returned a wildcard for an uppercase `CL1` label; chematic treats this as chlorine. More molecules, charges, units and keywords need independent checks. |
| MDFF | chematic parsed the Cartesian water output of `obabel -ixyz -omdff`, including type counts and all positions. The `-xi` IONS.POT output was also read, retaining per-type masses and charges. Both outputs are retained as regression fixtures in `mdff_contract.rs`. | Open Babel reading its own generated MDFF from a file timed out after five seconds in this environment; no reverse-compatibility claim follows. The fixture has a zero cell and cannot establish periodic-cell behavior. |
| CML Reaction | chematic parses a bounded graph subset, including namespace prefixes, molecule references and the documented mechanism wrapper; a separate API also retains complete per-atom 2D and 3D coordinates. Open Babel CML molecule output for ethanol and caffeine was embedded in hand-built reaction wrappers and checked against PubChem elements, bonds and 3D coordinates. | An Open Babel RXN-to-CML Reaction probe emitted references with an empty molecule list. Separate CML Reaction reads timed out on standard input, and file reads produced XML errors or timed out. Open Babel interoperability remains unverified. |

All subprocess probes used finite timeouts. A zero exit status alone was not
counted as successful conversion; the converted record and its fields were
inspected. The Rust tests cover their declared fixtures, while Python and WASM
smoke tests cover their respective bindings. See the [capability matrix](format-capabilities.md)
for supported subsets and the [inventory](openbabel-format-inventory.md) for
format IDs still requiring review.
