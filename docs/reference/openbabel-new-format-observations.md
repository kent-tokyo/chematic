# Open Babel format observations

These observations use the locally installed Open Babel 3.2.1 build and small
molecules or single-reaction inputs. They are compatibility probes, not a
corpus or a claim about other versions.

| Format | Observation | Remaining boundary |
|---|---|---|
| POS crystal basis | On a synthetic three-atom example, chematic and Open Babel 3.2.1 agree on elements and Cartesian positions; Open Babel CIF output also agrees on the cubic cell. | Conversion timed out inside the restricted sandbox but succeeded outside it; real-world POS compatibility and general units remain unverified. |
| Q-Chem input | chematic parsed and rewrote Open Babel 3.2.1 water, ethanol and caffeine templates; the latter two were compared with frozen PubChem element/coordinate records. | Only three generated fixtures were checked; the parser accepts a bounded single-job profile, not every input deck. |
| ADF input | chematic parsed and rewrote Open Babel 3.2.1 water, ethanol and caffeine Cartesian output; the latter two were compared with frozen PubChem element/coordinate records. | The reader also retains flat Basis and Geometry lines as opaque text; it is not a general ADF deck parser. |
| Molpro geometry | Open Babel read the embedded XYZ for one water molecule with matching elements and coordinates. | The Molpro executable was not available; full input execution and electronic settings were not tested. |
| PubChem XML | PubChem XML and frozen JSON agree on ethanol/caffeine structure; Open Babel read four XML fixtures with matching atoms, bond endpoints/orders and coordinates at SDF precision. | Open Babel SDF output omitted ammonium atom charge and heavy-water isotope labels present in the XML; chematic retains them. A coordinate-edited ethanol XML was read back with the expected changed coordinate and unchanged other structure. Stereo and other metadata remain uninterpreted and coordinate-derived properties are not recalculated. |
| Feature | Open Babel 3.2.1 water and ethanol originals and chematic rewrites produce identical XYZ with bonding disabled, including titles. Ethanol matches frozen PubChem 3D elements and coordinates. | Only single-record XYZ-style data is represented; connectivity is not inferred and other dialects were not checked. |
| PCModel | Open Babel 3.2.1 PCModel fixtures for ethanol, ethene, benzene and ammonium produce matching MOL2 atom and bond records before and after chematic rewrite, including partial charge at MOL2 precision. | Only ATOMTYPES 1 records with explicit charges are supported; Open Babel substituted filenames as MOL2 titles. Native PCModel and other dialects remain unverified. |
| MacroModel | Open Babel 3.2.1 mmd/mmod ethanol output was read and rewritten; original and rewrite produced identical MOL2 for ethanol, ethene, benzene and ammonium, including represented bond orders and charges at MOL2 precision. | Supports 19-field records and exact fixed-column output; atom types remain codes, and unsupported precision refuses rather than rounds. Other dialects and force-field semantics remain unverified. |
| Cacao Cartesian | Open Babel ethanol output matches frozen PubChem elements and coordinates; Open Babel rereads chematic output to matching XYZ. Six synthetic CELL values were reproduced in CIF cell fields. | The CIF conversion labeled unchanged coordinate numbers as fractional; general coordinate and physical-cell semantics and real periodic files remain unverified. Only the DIST 0 0 0 profile is accepted. |
| Ball and Stick | Open Babel ethanol input and chematic rewrite agree with PubChem 3D elements, coordinates and neighbor connectivity; Open Babel rereads the rewrite with the same single-bond connectivity. | Ethene and benzene lose bond orders in the Open Babel BS roundtrip; this adapter retains neighbor lists without inferring bond order. |
| CRK 2D/3D | Open Babel ethanol output agrees with frozen PubChem atoms, bond endpoints/orders and coordinates; Open Babel reads chematic rewrites with the same ethanol fields. | The 2D example retains nonzero Z. Benzene SDF uses bond value 5; ammonium group charge was absent in Open Babel SDF conversion of both original and rewrite. General aromatic, charge and stereo interoperability remain unverified. |
| DALTON input | Open Babel 3.2.1 generated ethanol in global-basis Å and per-type-basis atomic units; chematic rewrites were read back with the same elements and coordinates at XYZ precision. | NoSymmetry Cartesian subset; symmetry, point charges and extended basis forms are refused. DALTON itself was not run. |
| PQS input | Open Babel 3.2.1 and chematic exchanged water and PubChem CID 702 ethanol Cartesian templates in both directions; elements and positions matched at XYZ precision. | Only inline `TEXT` and `GEOM=PQS` are supported; external geometry, other units and calculation cards are refused. Open Babel returned the input filename as XYZ title. PQS itself was not run. |
| Jaguar input | Open Babel wrote a three-atom water input. chematic parsed its title and Cartesian coordinates, and Open Babel read the chematic rewrite with the same elements and coordinates. Open Babel's XYZ output omitted the title. A chematic oxygen-anion input roundtripped through Open Babel with the coordinates intact but without the `molchg` and `multip` keywords. | Open Babel 3.2.1 returned a wildcard for an uppercase `CL1` label; chematic treats this as chlorine. The anion probe does not establish molecular-state preservation or Jaguar execution. More molecules, units and keywords need independent checks. |
| MDFF | chematic reads Open Babel water output and its generated IONS.POT. Open Babel 3.2.1 outside the sandbox read chematic-written Cartesian and fractional water and a fractional Si/O skew cell from named POSFF files; XYZ positions and the skew-cell CIF parameters matched. | Standard input returned no molecule because the plugin opens a named file. With the chematic-written IONS.POT present in the water probe, Open Babel exited with signal 10; companion-file interoperability remains unverified. These synthetic cases are insufficient for general MDFF compatibility. |
| CML Reaction | chematic parses a bounded graph subset, including namespace prefixes, molecule references and the documented mechanism wrapper; a separate API also retains complete per-atom 2D and 3D coordinates. Open Babel CML molecule output for ethanol and caffeine was embedded in hand-built reaction wrappers and checked against PubChem elements, bonds and 3D coordinates. | An Open Babel RXN-to-CML Reaction probe emitted references with an empty molecule list. A graph-only CML Reaction read timed out even outside the sandbox, and an unresolved-reference file was rejected; prior restricted-sandbox probes also timed out or gave XML errors. Open Babel interoperability remains unverified. Independently, Indigo 1.46.0 successfully read chematic direct-layout output for three graph-only reaction fixtures; this is not an Open Babel result. |

All subprocess probes used finite timeouts. A zero exit status alone was not
counted as successful conversion; the converted record and its fields were
inspected. The Rust tests cover their declared fixtures, while Python and WASM
smoke tests cover their respective bindings. See the [capability matrix](format-capabilities.md)
for supported subsets and the [inventory](openbabel-format-inventory.md) for
format IDs still requiring review.

For the Jaguar anion probe, `obabel -ijin -ojin` read the chematic-written
input (`molchg=-1`, `multip=2`) and produced an empty `&gen` section;
`-ijin -oxyz` returned the oxygen and its Cartesian position. Jaguar's
[input API documentation](https://content.schrodinger.com/Docs/r2014-2/python_api/api/schrodinger.application.jaguar.input.JaguarInput-class.html)
identifies `molchg` and `multip` as geometry-associated molecular-state keys.
The fixed input, rewritten input and XYZ output have SHA-256 values
`be535285f2c3bf3f5b97ba0673eaebaacb016342e3ab7c64fb5d2644a12ec0ab`,
`eb282bab0e8d7f49b84e06361c94a5938895f063c2265f323dc980c260e921ba`, and
`df9395ee08881906dd2881166baccb8c0a480bbac52ad324cf3e3002df55304e`.
This is one Open Babel 3.2.1 observation, not a Jaguar execution test.
