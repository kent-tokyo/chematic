# Isotope coverage, mass and abundance across Rust libraries

This is a field-by-field comparison, not an independent accuracy ranking.
It uses the development state at commit
`e7f7e187172bff2803f705111418a17c27c93d70`, with Chematic's RDKit 2025.09.3
mass and abundance tables and its separate NUBASE2020 ground-state masses,
against Rust `elements_rs` 0.2.9 and `mendeleev` 0.8.4. Competitor crates
are pinned in `Cargo.lock`. The latter exposes isotope mass numbers and
abundances but no isotope atomic-mass field in the inspected API. NUBASE does
not provide natural abundances through this API. Source data and evaluations
can overlap; agreement therefore does not establish independent verification.

Rows in `results.json.gz` are keyed by atomic number and mass number, **not
nuclear state**. An absent library record is `null`; an abundance within a
record can also be `null`. `mendeleev` percentages are divided by 100 so all
abundances are fractions. Chematic's RDKit table is queried for mass numbers
1–400; its source table contains 3,111 entries, all within that range.
NUBASE mass excesses are converted to atomic masses using the library's
AME2020 constant; uncertainty and estimated flags are retained. Elements_rs
does not supply comparable uncertainty through the inspected trait.

The union has 3,557 mass-number pairs: NUBASE and mendeleev each expose all
3,557; elements_rs exposes 3,414 and Chematic's RDKit-derived table 3,111.
All four contain 3,051 pairs. Counts describe the pinned APIs, not all
possible physical nuclides or isomeric states.

For the 3,414 mass pairs common to NUBASE and elements_rs, the maximum
absolute difference is approximately 0.000497 u (zirconium-109, marked
estimated in NUBASE). Among those pairs 1,858 differ by more than 1e-6 u.
No assertion about correctness follows: source vintages, precision,
uncertainty and nuclear-state conventions must be checked per case.

Of the pairs where both positive abundance values are available, Chematic's
RDKit table and elements_rs share 288, with 97 absolute differences above
1e-10; Chematic and mendeleev share 287, with 145 above that threshold. Two
records have abundance present on only one of Chematic and mendeleev:
Ta-180 and Th-230. These are differences in reported fields, not conclusions
about natural occurrence. The largest abundance gap with mendeleev is 0.0274
for each of Li-6 and Li-7. Chematic reports Li-6 at 0.0759, mendeleev 0.0485;
[CIAAW](https://www.ciaaw.org/isotopic-abundances.htm) reports a range of
0.019–0.078 for Li-6, and [NIST](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ascii=ascii&ele=Li)
lists the representative 0.0759 value. Natural composition can vary, so a
single universal fraction should not be inferred.

## State mismatch: tantalum-180

The natural Ta-180 abundance refers to a long-lived nuclear isomer, not the
short-lived ground state. [PubChem](https://pubchem.ncbi.nlm.nih.gov/element/73)
labels the natural isotope Ta-180m, and [CIAAW](https://www.ciaaw.org/tantalum.htm)
also notes that it is not the ground state. This comparison's NUBASE value is
explicitly the **ground-state** value, while Chematic's RDKit-derived natural
abundance is keyed only by mass number. They must not be joined as if they
describe the same state. In particular, applying the ground-state mass lookup
to a natural Ta-180 abundance in an isotope-distribution calculation needs a
state-aware policy; this comparison does not fix that behavior.

## Reproduction

The two offline runs used Rust 1.100.0 and produced byte-identical JSON.
The uncompressed result SHA-256 is
`35d71fae5ceeccacffc7a6082a789d732b92f8f81166bdfc13d09a4ceb9c05c9`.
Check the committed compressed result with:

```sh
cargo run --quiet --locked --offline --manifest-path validation/isotope-rust-competitors-2026-12/Cargo.toml > /tmp/isotope-comparison.json
gzip -dc validation/isotope-rust-competitors-2026-12/results.json.gz | cmp - /tmp/isotope-comparison.json
```

The code does not establish half-life parity, experimental mass accuracy,
isomer coverage or provenance for each competing value. It does not validate
the results of an isotope-distribution calculation.
