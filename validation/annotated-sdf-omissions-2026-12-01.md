# Annotated MOL and SDF property omissions

On 2026-12-01, the published chematic 1.2.11 Python wheel and a wheel built
from this change were compared with RDKit 2026.9.3 on macOS arm64, CPython
3.12.13. The published chematic wheel SHA-256 is
`5bd00513add9bb4686f52a025518be8738a04e3e04b00e5c9e12f999c7ebbc08`;
the candidate wheel is
`d7eebd15972114c34a360a78e0b9d6e5bd351871b24ebd27b39d2bfbab812d1b`;
the RDKit wheel is
`05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`.
The candidate wheel was built locally in the dev profile. The installed
published extensions were checked against the extracted published wheels.

The input trees were RDKit `2b54009e0b381fa12447402412dd0701d16f8138`
(`Code/GraphMol/FileParsers/test_data` and `External/ChemDraw`) and Indigo
`ce4ff3542c4907015afacf391e28d8e7c45e805b` (`api`). The script
`scripts/validation/annotated_io_real_files.py` examined 1,988 files and
4,544 records, limiting each file to 50 records. There were 1,282 MOL,
2,541 SDF and 721 CDXML records. This is a larger corpus than the earlier
1,598-record report and includes deliberately invalid test files. All 1,053
distinct paths present in the earlier query-atoms record output appear in
this run as well.

Both versions read 4,126 records, refused 417, and returned no document for
one. RDKit read 46 of the refused records. Of the read SDF records, 1,020
had SD properties eligible for the MOL-block omission check. The published
wheel reported all such properties in 0 of 1,020 records; the candidate did
so in 1,020 of 1,020 records. This check includes property names beginning
with an underscore, except the two header properties.

For each read document, the script reverses atom order (E1) and, when
possible, removes atom zero (E2), writes V2000 and V3000, and reads the
result back. SDF inputs are written as SDF. Both versions returned the
same aggregate results below. No write was refused and no omission was
over-reported in these lanes.

| Lane | Documents | Re-read refusals | Documents with silent losses |
|---|---:|---:|---:|
| E1 V3000 | 4,126 | 0 | 8 |
| E1 V2000 | 4,126 | 3 | 6 |
| E2 V3000 | 3,930 | 0 | 8 |
| E2 V2000 | 3,930 | 3 | 3 |
| E1 CDXML | 702 | 0 | 0 |
| E2 CDXML | 604 | 0 | 0 |

The silent losses concern S-group fields and atom properties, and are also
present in the published wheel. The candidate's SDF E1 V3000 lane had no
silent molecule-property losses. They remain outside the property-omission
fix and prevent a general lossless-interchange claim.

For E1 V3000, RDKit could compare 3,370 original documents and read 3,369
outputs. Across those 3,370 comparisons, canonical SMILES agreed on 3,199,
titles on 3,369, property names on 3,367 and property values on 3,365. These
are comparisons with RDKit's original parse; they include reader differences
and a failed output read. The data do not measure independent real-world
failure rates.

The audit script has SHA-256
`159ca7a5a18da2390fae707761d791af5394a5234a06847047cb9ea97d93fe61`.
Per-record results and file hashes are in
[`published.json.gz`](results/annotated-sdf-2026-12-01-published.json.gz)
and [`candidate.json.gz`](results/annotated-sdf-2026-12-01-candidate.json.gz).
The results contain the original local input paths; the roots above identify
the corresponding checkout paths.

The focused Rust tests and Python tests exercise both CTfile versions,
multiple records, empty values and invalid names, line-ending CR, blank
lines and delimiter lines. Python also reads the written SDF using RDKit.
