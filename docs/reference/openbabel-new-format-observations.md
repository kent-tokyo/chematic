# Open Babel format observations

These observations use the locally installed Open Babel 3.2.1 build and small
small molecule or single-reaction inputs. They are compatibility probes, not a corpus
or a claim about other versions.

| Format | Observation | Remaining boundary |
|---|---|---|
| POS crystal basis | On a synthetic three-atom example, chematic and Open Babel 3.2.1 agree on elements and Cartesian positions; Open Babel CIF output also agrees on the cubic cell. | Conversion timed out inside the restricted sandbox but succeeded outside it; real-world POS compatibility and general units remain unverified. |
| Q-Chem input | chematic parsed and rewrote Open Babel 3.2.1 water, ethanol and caffeine templates; the latter two were compared with frozen PubChem element/coordinate records. | Only three generated fixtures were checked; the parser accepts a bounded single-job profile, not every input deck. |
| ADF input | chematic parsed and rewrote Open Babel 3.2.1 water, ethanol and caffeine Cartesian output; the latter two were compared with frozen PubChem element/coordinate records. | The reader also retains flat Basis and Geometry lines as opaque text; it is not a general ADF deck parser. |
| Molpro geometry | Open Babel read the embedded XYZ for one water molecule with matching elements and coordinates. | The Molpro executable was not available; full input execution and electronic settings were not tested. |
| Ball and Stick | Open Babel ethanol input and chematic rewrite agree with PubChem 3D elements, coordinates and neighbor connectivity; Open Babel rereads the rewrite with the same single-bond connectivity. | Ethene and benzene lose bond orders in the Open Babel BS roundtrip; this adapter retains neighbor lists without inferring bond order. |
| CRK 2D/3D | Open Babel ethanol output agrees with frozen PubChem atoms, bond endpoints/orders and coordinates; Open Babel reads chematic rewrites with the same ethanol fields. | The 2D example retains nonzero Z. Benzene SDF uses bond value 5; ammonium group charge was absent in Open Babel SDF conversion of both original and rewrite. General aromatic, charge and stereo interoperability remain unverified. |
| DALTON input | Open Babel 3.2.1 generated ethanol in global-basis Å and per-type-basis atomic units; chematic rewrites were read back with the same elements and coordinates at XYZ precision. | NoSymmetry Cartesian subset; symmetry, point charges and extended basis forms are refused. DALTON itself was not run. |
| PQS input | Open Babel 3.2.1 and chematic exchanged water and PubChem CID 702 ethanol Cartesian templates in both directions; elements and positions matched at XYZ precision. | Only inline `TEXT` and `GEOM=PQS` are supported; external geometry, other units and calculation cards are refused. Open Babel returned the input filename as XYZ title. PQS itself was not run. |
| Jaguar input | Open Babel wrote a three-atom water input. chematic parsed its title and Cartesian coordinates, and Open Babel read the chematic rewrite with the same elements and coordinates. Open Babel's XYZ output omitted the title. | Open Babel 3.2.1 returned a wildcard for an uppercase `CL1` label; chematic treats this as chlorine. More molecules, charges, units and keywords need independent checks. |
| MDFF | chematic reads Open Babel water output and its generated IONS.POT. Open Babel 3.2.1 outside the sandbox read chematic-written Cartesian and fractional water from a named POSFF file with a 10 Å cubic cell; XYZ positions matched. | Standard input returned no molecule because the plugin opens a named file. With the chematic-written IONS.POT present in this local probe, Open Babel exited with signal 10; companion-file interoperability remains unverified. One cell and water are insufficient for general MDFF compatibility. |
| CML Reaction | chematic parses a bounded graph subset, including namespace prefixes, molecule references and the documented mechanism wrapper; a separate API also retains complete per-atom 2D and 3D coordinates. Open Babel CML molecule output for ethanol and caffeine was embedded in hand-built reaction wrappers and checked against PubChem elements, bonds and 3D coordinates. | An Open Babel RXN-to-CML Reaction probe emitted references with an empty molecule list. A graph-only CML Reaction read timed out even outside the sandbox, and an unresolved-reference file was rejected; prior restricted-sandbox probes also timed out or gave XML errors. Open Babel interoperability remains unverified. Independently, Indigo 1.46.0 successfully read chematic direct-layout output for three graph-only reaction fixtures; this is not an Open Babel result. |

All subprocess probes used finite timeouts. A zero exit status alone was not
counted as successful conversion; the converted record and its fields were
inspected. The Rust tests cover their declared fixtures, while Python and WASM
smoke tests cover their respective bindings. See the [capability matrix](format-capabilities.md)
for supported subsets and the [inventory](openbabel-format-inventory.md) for
format IDs still requiring review.
