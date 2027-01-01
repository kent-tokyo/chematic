# RDKit APIs used by public packages, 2027-01-01

Made with `scripts/validation/rdkit_api_usage.py` (see its docstring) from the
PyPI wheels listed in [`usage.json`](usage.json); 32 of them use RDKit. Four
names in the script's list had no wheel (deeppurpose, molvs,
openmmforcefields, pytdc). Counted are names reached through an `rdkit`
import; methods called on objects are not.

| `rdkit_compat` | APIs used by two or more packages that it has |
| --- | --- |
| 1.4.2 | 160 of 302 (53.0 %) |
| with the module paths added after it | 175 of 302 (57.9 %) |

This list and method differ from the 39-package survey behind the 67.8 %
quoted for 1.4.2, which was not kept in the repository, so the two numbers do
not compare. The most used missing names are drawing (`Chem.Draw`), force-field
objects, pharmacophore fingerprints and filter catalogs.

Reaching 80 % needs 67 more names. Most of the missing ones are features that
chematic's compatibility layer does not have yet, not other paths to existing
ones, so aliases cannot close the gap.
