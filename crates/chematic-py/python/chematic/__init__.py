from ._pharmacophore_records import PharmacophoreFingerprintRecord as PharmacophoreFingerprintRecord
from ._pharmacophore_records import PharmacophoreFingerprintIndex as PharmacophoreFingerprintIndex

from ._pdb_models import (
    PdbModelFile as PdbModelFile,
    PdbModelSplit as PdbModelSplit,
    PdbSplitLoss as PdbSplitLoss,
    split_pdb_models as split_pdb_models,
)

from ._sdf_split import (
    SdfSplitPart as SdfSplitPart,
    SdfSplitPlan as SdfSplitPlan,
    plan_sdf_split as plan_sdf_split,
)

from .chematic import *
from ._timed_conformers import generate_conformers_timed
from ._fingerprint_spec import fingerprint_spec
from ._mol2_hydrogen_order import Mol2HydrogenOrder, order_mol2_hydrogens_checked
from ._periodic_geometry import (
    PeriodicGeometryConversion, turbomole_to_poscar_checked, poscar_to_turbomole_checked,
)
from ._inchi_batch import InchiKeyRecord, InchiKeyStatus, inchi_keys_checked
from ._rdkit_smiles_checked import RdkitSmilesStabilityError, rdkit_smiles_checked
from ._xbs import XbsBondRule, XbsSpecies, write_xbs
from ._xbs_read import XbsScene, read_xbs
from ._xyz_atom_data import XyzAtomDataFrame, parse_xyz_atom_data
from ._xsf import write_xsf_checked
from ._pdb_merge import PdbMergeAtom, PdbMergeLoss, PdbMergeResult, merge_pdb_coordinate_blocks
from ._cube_datasets import CubeDatasetDocument, CubeDatasetSelection, read_cube_datasets
from ._resolver import AmbiguousNameError, Compound, Resolution, name_dictionary, resolve, resolve_all
from .chematic import (
    __version__,
    Mol,
    SimilarityIndex,
    PreparedFingerprintIndex,
    MolecularForceField,
    SdfRecord,
    SdfIter,
    bulk,
)
from .chematic import (
    conformer_ensemble_batch_v2,
    from_smiles,
    from_smiles_rdkit,
    from_smiles_lone_pair_rdkit,
    from_smiles_lone_pair_as_hydrogen,
    from_mol_block,
    from_inchi,
    gasteiger_reports,
    resonance_structures_batch,
    standard_inchi_from_mol_block,
    inchi_path_report,
    from_iupac_name,
    predict_nmr_shifts,
    predict_h1_splitting,
    is_valid_smiles,
    tanimoto,
    smarts_match,
    smarts_find,
    depict_grid,
    run_smirks,
    run_smirks_checked,
    find_mcs,
    find_mcs_smarts_checked,
    iter_sdf,
    iter_sdf_checked,
    iter_sdf_batched,
    iter_sdf_str,
    iter_xyz_batched,
    iter_extxyz_batched,
)
from .chematic import (
    Lattice,
    PeriodicStructure,
    Site,
    PeriodicNeighbor,
    CifSymmetryStatus,
)


# Task → representation mapping (arXiv 2026: CML/MolJSON outperform SMILES on structural tasks)
_TASK_REPR = {
    "structural_reasoning": "moljson",
    "shortest_path":        "moljson",
    "graph_reasoning":      "moljson",
    "identification":       "inchi",
    "exact_match":          "inchi",
    "property_prediction":  "canonical_smiles",
    "generation":           "canonical_smiles",
    "editing":              "cml",
    "default":              "canonical_smiles",
}


def best_representation(task: str = "default") -> str:
    """Return the recommended molecular text format for an LLM task.

    Based on arXiv 2026 "Rethinking Molecular Text Representations for LLMs":
    CML and MolJSON outperform SMILES on structural reasoning tasks; InChI is
    best for exact identification.

    Args:
        task: one of ``structural_reasoning``, ``shortest_path``,
              ``graph_reasoning``, ``identification``, ``exact_match``,
              ``property_prediction``, ``generation``, ``editing``,
              ``default``

    Returns:
        format string — pass directly to ``mol.to_llm_text(format)``

    Example::

        fmt = chematic.best_representation("structural_reasoning")
        # → "moljson"
        text = mol.to_llm_text(fmt)
    """
    return _TASK_REPR.get(task, "canonical_smiles")


def from_smiles_list(smiles, /, *, skip_invalid=True):
    """Parse a list of SMILES strings into Mol objects.

    Runs in parallel (Rayon). Invalid SMILES are silently dropped by default.

    Args:
        smiles: iterable of SMILES strings
        skip_invalid: if True (default), drop invalid entries; if False, keep None

    Returns:
        list of Mol objects (or list[Mol | None] when skip_invalid=False)

    Example::

        mols = chematic.from_smiles_list(["CCO", "c1ccccc1", "INVALID"])
        # → [<Mol CCO>, <Mol c1ccccc1>]
    """
    parsed = bulk.parse(_materialize_smiles_batch(smiles))
    if skip_invalid:
        return [m for m in parsed if m is not None]
    return parsed


_FORMAT_ALIASES = {
    "smi": "smiles", "smiles": "smiles", "mol": "mol", "sdf": "sdf",
    "mol_v3000": "mol_v3000", "v3000": "mol_v3000", "mol2": "mol2",
    "cml": "cml", "cjson": "cjson", "moljson": "moljson", "cdxml": "cdxml",
    "pdb": "pdb", "xyz": "xyz", "pdbqt": "pdbqt", "gjf": "gjf", "com": "gjf",
}
_CONVERT_MAX_INPUT_BYTES = 16 * 1024 * 1024
_MAX_BATCH_ITEMS = 100_000


def _materialize_smiles_batch(smiles):
    values = list(smiles)
    if len(values) > _MAX_BATCH_ITEMS:
        raise ValueError(
            f"SMILES batch exceeds maximum item count ({len(values)} > "
            f"{_MAX_BATCH_ITEMS})"
        )
    return values


def convert_with_report(text, input_format, output_format, /, *, policy="strict"):
    """Return a checked MOL2/CJSON/CML conversion report as a dict.

    Strict refusals return ``status="refused"`` and ``output=None``. Use
    ``allow_loss`` to receive a candidate with explicit losses, or
    ``preserve_source`` for exact same-format source retention. Candidate
    graph verification does not verify source chemistry or stereo rules.
    CJSON input supports exact retention and checked SMILES/MOL2 projection.
    CML supports exact XML source retention only, with opaque chemistry.
    Unsupported routes/policies, malformed input and limits raise ValueError.
    """
    import json
    return json.loads(convert_with_report_json(text, input_format, output_format, policy))


_DRAWING_SOURCES = {"mol", "mol_v3000"}
_DRAWING_TARGETS = {"mol", "sdf", "mol_v3000", "cdxml"}


def _source_wedges_as_cdxml(mol, xyz):
    """Keep source marks on their original coordinates when graph read-back agrees."""
    try:
        cdxy = [[p[0] * 9.6, -p[1] * 9.6] for p in xyz]
        output = mol.to_cdxml(cdxy, preserve_wedges=True)
        if from_cdxml(output).smiles == mol.smiles:
            return output
    except ValueError:
        pass
    return None


def _drawing_on_source_layout(text, source, target, name):
    """Rewrite a 2D molfile drawing as another drawing on its own layout.

    The source drawing records E/Z that graph perception cannot see (a double
    bond told apart only by stereo in its branches), as RDKit keeps it by
    keeping the coordinates. Returns None, so the caller lays the molecule out
    afresh, for 3D or coordinate-free input and whenever the writers cannot
    express every stereo element on the source layout.
    """
    reader = from_mol_block_with_coords_3d if source == "mol" else from_mol_v3000_with_coords_3d
    mol, _, xyz = reader(text)
    if not xyz or any(abs(p[2]) > 1e-4 for p in xyz) or all(
            abs(p[0]) < 1e-9 and abs(p[1]) < 1e-9 for p in xyz):
        return None
    xy = [[p[0], p[1]] for p in xyz]
    # Freshly assigning wedges to the parsed graph loses marks that the input
    # reader deliberately left unresolved. For a 2D source, preserve those
    # original marks and coordinates rather than infer missing configuration.
    header = text.splitlines()[1:2]
    # Limit this shortcut to zero-z layouts with no double bonds. A shared
    # carrier can otherwise need a wavy E/Z mark as well as a source wedge.
    if (target == "cdxml" and header and "3D" not in header[0].upper()
            and all(p[2] == 0.0 for p in xyz)
            and all(bond[2] != "DOUBLE" for bond in mol.bond_table)):
        diagnostics_reader = (from_mol_block_with_diagnostics if source == "mol"
                              else from_mol_v3000_with_diagnostics)
        try:
            _, _, _, diagnostics = diagnostics_reader(text)
            if diagnostics and all(d["reason"] == "degenerate_geometry" for d in diagnostics):
                preserved = _source_wedges_as_cdxml(mol, xyz)
                if preserved is not None:
                    return preserved
        except ValueError:
            pass
    try:
        block = mol.to_mol_block_2d(xy, strict=True)
        if target == "mol":
            return block
        if target == "sdf":
            return block + "$$$$\n"
        if target == "mol_v3000":
            return mol.to_mol_v3000(xy, name=name, strict=True)
        return convert(block, "sdf", "cdxml")
    except ValueError:
        if target != "cdxml":
            return None
        # The layout may carry valid source wedges even when assigning new
        # wedges fails. Keep those marks on their original coordinates, then
        # verify the graph and perceived stereo before accepting the output.
        return _source_wedges_as_cdxml(mol, xyz)



def convert_format(text, input_format, output_format, /, *, coords=None,
                   charges=None, name="LIG", comment=""):
    """Convert a molecule between common interchange formats.

    Supported inputs are SMILES, MOL/SDF (V2000), MOL V3000, MOL2, CML,
    ChemicalJSON, MolJSON, CDXML, PDB, XYZ, PDBQT, and Gaussian input.
    Supported outputs are SMILES, MOL V2000, MOL V3000, MOL2, CML,
    ChemicalJSON, MolJSON, CDXML, PDB, XYZ, PDBQT, and same-format GJF/COM
    source retention. PDB, XYZ, and PDBQT output require ``coords=[[x, y, z], ...]`` unless the input provides them.

    The bridge projects supported graph fields. Target formats can omit stereo
    declarations and format-specific metadata; use format-specific APIs or
    checked conversion reports when those fields matter. PDBQT input supplies
    coordinates and partial charges unless explicitly overridden; PDBQT output
    from that input uses checked field widths and rounds to three decimals.
    Its bonds are not inferred and source AutoDock types, identities and torsion
    trees are not retained. Other output formats do not retain partial charges;
    use from_pdbqt_with_data() when those values are needed without rounding.
    MOL2 to MOL2 and CJSON to CJSON validate and retain the exact source; coordinate,
    charge, name, and comment overrides are rejected on that path.
    CML to CML retains exact UTF-8 source for one well-formed XML 1.0 document
    with a CML-namespace molecule root. Nested molecules and DTDs are refused;
    unknown fields, references and stereo are retained opaquely, not validated
    chemically. Overrides are rejected; this route does not edit the source.
    GJF/COM to GJF/COM retains exact source for one Cartesian job, including
    opaque job sections; overrides are rejected. Other GJF output routes
    require the explicit geometry writer.
    V2000 and V3000 input supply source x/y/z for CJSON, PDB, XYZ and PDBQT output
    unless coords is explicitly provided. Each writer's precision and metadata
    limits still apply; this does not verify cross-format stereochemistry.
    V3000 to V3000 also validates and retains one exact source block, including
    3D coordinate tokens and opaque metadata; these overrides are rejected.
    SDF to SDF validates every record and retains the complete source document;
    overrides are rejected. Other MOL/SDF inputs require exactly one record
    and omit its SD fields before graph conversion. Use the SDF iterators for
    batch conversion. SDF output from other formats is one framed record.
    CML to CJSON verifies a bounded graph/Cartesian/name profile on reparse.
    Source atom order, elements, charges, isotope masses, single/double/triple
    bonds, XYZ bits and consistent title/name text are preserved. Explicit H
    counts must match local CJSON inference. 2D, stereo, aromatic/query/zero
    bonds and unrepresented attributes/elements are refused.
    Molecule/atom/bond IDs are document-local references; their spellings and
    lexical XML are omitted.
    Overrides are rejected. Use source retention for opaque CML payload.
    CJSON inputs use the checked record profile: malformed known arrays,
    duplicate keys/bonds and unsupported bond-order tokens are refused.
    Graph-projected CJSON output uses Mol.to_cjson_checked: unsupported
    in-memory properties (including stereo, explicit H counts, aromatic atom
    flags and nonstandard bonds) raise ValueError. This does not detect fields
    already discarded by a source reader. MOL2 projection and exact CJSON
    retention keep their separate contracts.
    CJSON to CML verifies the indexed graph, source 3D coordinates and name
    after reparse. Opaque fields (including stereo/unit cells), partial charges,
    conflicting names and overrides are refused. Generated CML atom IDs follow
    source order; source chemistry and coordinate stereo are not validated.
    MOL2 to CJSON checks the projected graph, source xyz, parsed name and
    complete declared partial charges on reparse. Incomplete/undeclared charge
    columns and overrides are rejected. Other MOL2 metadata and stereo are
    not retained or verified; use convert_with_report to inspect those losses.
    NO_CHARGES zero placeholders are omitted as unassigned values.
    """
    def normalize(value):
        if not isinstance(value, str):
            raise ValueError("format names must be strings")
        key = value.lower().lstrip(".").replace("-", "_")
        try:
            return _FORMAT_ALIASES[key]
        except KeyError as exc:
            supported = ", ".join(sorted(set(_FORMAT_ALIASES.values())))
            raise ValueError(
                f"unsupported molecular format {value!r}; supported formats: {supported}"
            ) from exc

    source, target = normalize(input_format), normalize(output_format)
    if not isinstance(text, str):
        raise ValueError("text must be a string")
    input_bytes = len(text.encode("utf-8"))
    if input_bytes > _CONVERT_MAX_INPUT_BYTES:
        raise ValueError(
            f"format input exceeds maximum input size ({input_bytes} > "
            f"{_CONVERT_MAX_INPUT_BYTES} bytes)"
        )
    # A same-format MOL2 pass must not erase source typing, charges, or geometry.
    if source == target == "sdf":
        if coords is not None or charges is not None or name != "LIG" or comment:
            raise ValueError("SDF source-preserving conversion does not accept overrides")
        return roundtrip_sdf_source(text)
    parsed = None
    if source in {"mol", "sdf"}:
        text, parsed = _single_sdf_record(text)
        source = "mol_v3000" if text.split("\n", 4)[3].rstrip().endswith("V3000") else "mol"
    if source == target == "cml":
        if coords is not None or charges is not None or name != "LIG" or comment:
            raise ValueError("CML source-preserving conversion does not accept overrides")
        return roundtrip_cml_source(text)
    if source == target == "mol2":
        if coords is not None or charges is not None or name != "LIG" or comment:
            raise ValueError("MOL2 source-preserving conversion does not accept overrides")
        return roundtrip_mol2_record(text)
    if source == target == "mol_v3000":
        if coords is not None or charges is not None or name != "LIG" or comment:
            raise ValueError("V3000 source-preserving conversion does not accept overrides")
        return roundtrip_mol_v3000_source(text)
    if source == "cjson" and target == "cml":
        if coords is not None or charges is not None or name != "LIG" or comment:
            raise ValueError("CJSON to CML preserving projection does not accept overrides")
        return project_cjson_to_cml(text)
    if source == "cml" and target == "cjson":
        if coords is not None or charges is not None or name != "LIG" or comment:
            raise ValueError("CML to CJSON preserving projection does not accept overrides")
        return project_cml_to_cjson(text)
    if source == "mol2" and target == "cjson":
        if coords is not None or charges is not None or name != "LIG" or comment:
            raise ValueError("MOL2 to CJSON preserving projection does not accept overrides")
        return project_mol2_to_cjson(text)
    if source == target == "cjson":
        if coords is not None or charges is not None or name != "LIG" or comment:
            raise ValueError("CJSON source-preserving conversion does not accept overrides")
        return roundtrip_cjson_record(text)
    if source == target == "gjf":
        if coords is not None or charges is not None or name != "LIG" or comment != "":
            raise ValueError("GJF source-preserving conversion does not accept overrides")
        return roundtrip_gjf_record(text)
    if target == "gjf":
        raise ValueError("GJF output supports source-preserving GJF/COM input only; use write_gjf_cartesian for explicit geometry")
    if coords is None and source in _DRAWING_SOURCES and target in _DRAWING_TARGETS:
        kept = _drawing_on_source_layout(text, source, target, name)
        if kept is not None:
            return kept
    if source == "smiles":
        mol = from_smiles(text)
    elif source == "mol":
        if target in {"cjson", "pdb", "xyz", "pdbqt"}:
            mol, _, parsed_coords = from_mol_block_with_coords_3d(text)
            if coords is None:
                coords = parsed_coords
        else:
            mol = parsed if parsed is not None else from_mol_block(text)
    elif source == "mol_v3000":
        mol, _, parsed_coords = from_mol_v3000_with_coords_3d(text)
        if coords is None:
            coords = parsed_coords
    elif source == "mol2":
        mol = from_mol2(text)
    elif source == "cml":
        mol = from_cml(text)
    elif source == "cjson":
        mol, parsed_coords = from_cjson_checked(text)
        if coords is None and parsed_coords:
            coords = parsed_coords
    elif source == "moljson":
        mol = from_moljson(text)
    elif source == "cdxml":
        mol = from_cdxml(text)
    elif source == "pdb":
        mol, parsed_coords = from_pdb(text)
        if coords is None:
            coords = parsed_coords
    elif source == "xyz":
        mol, parsed_coords = from_xyz(text)
        if coords is None:
            coords = parsed_coords
    elif source == "pdbqt":
        mol, parsed_coords, parsed_charges = from_pdbqt_with_data(text)
        if coords is None:
            coords = parsed_coords
        if charges is None:
            charges = parsed_charges
    elif source == "gjf":
        mol = from_gjf(text)
    else:  # pragma: no cover
        raise ValueError(f"unsupported input format: {source}")

    if target == "smiles":
        return mol.smiles
    if target == "mol":
        return mol.to_mol_block()
    if target == "sdf":
        return mol.to_mol_block() + "$$$$\n"
    if target == "mol_v3000":
        return mol.to_mol_v3000([], name=name)
    if target == "mol2":
        return mol.to_mol2()
    if target == "cml":
        return mol.to_cml()
    if target == "cjson":
        return mol.to_cjson_checked(coords if coords is not None else [])
    if target == "moljson":
        return mol.to_moljson()
    if target == "cdxml":
        return mol.to_cdxml()
    if target in {"pdb", "xyz", "pdbqt"}:
        if coords is None:
            raise ValueError(f"{target.upper()} output requires coords=[[x, y, z], ...]")
        if target == "pdb":
            return mol.to_pdb(coords)
        if target == "xyz":
            return mol.to_xyz(coords, comment)
        if charges is None:
            charges = [0.0] * len(coords)
        if len(charges) != len(coords):
            raise ValueError("charges must have the same length as coords")
        if source == "pdbqt":
            return write_pdbqt_checked(mol, coords, charges, name)
        return mol.to_pdbqt([tuple(point) for point in coords], charges, name)
    raise ValueError(f"unsupported output format: {target}")


class MolContextPack:
    """Assembled molecular context for LLM prompts and RAG pipelines.

    Created via ``chematic.context_pack(mol)``.

    Combines identifiers, physicochemical properties, drug-likeness flags,
    structural alerts, and molecular representations into a single object
    ready to embed in an LLM prompt.

    Example::

        mol = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
        ctx = chematic.context_pack(mol)
        print(ctx.to_markdown())         # LLM-ready markdown block
        print(ctx.to_json())             # structured JSON for RAG retrieval
        prompt_text = ctx.to_prompt()    # compact single-line summary
    """

    def __init__(self, mol):
        self._mol = mol
        d = mol.descriptors()
        self._data = {
            "identifiers": {
                "smiles": mol.smiles,
                "inchi": mol.approximate_inchi,
                "inchikey": mol.approximate_inchikey,
                "formula": mol.formula,
                "mw": round(float(d.get("mw", 0)), 2),
                "exact_mass": round(float(d.get("exact_mass", 0)), 4),
            },
            "properties": {
                "logp": round(float(d.get("logp", 0)), 2),
                "tpsa": round(float(d.get("tpsa", 0)), 2),
                "hbd": int(d.get("hbd", 0)),
                "hba": int(d.get("hba", 0)),
                "rotatable_bonds": int(d.get("rotatable_bonds", 0)),
                "aromatic_rings": int(d.get("aromatic_ring_count", 0)),
                "heavy_atoms": int(d.get("heavy_atom_count", 0)),
                "fsp3": round(float(d.get("fsp3", 0)), 3),
                "qed": round(float(d.get("qed", 0)), 3),
                "sa_score": round(float(d.get("sa_score", 0)), 2),
            },
            "drug_likeness": {
                "lipinski_passes": bool(mol.lipinski_passes),
                "pains_passes": bool(mol.pains_passes),
                "brenk_passes": bool(mol.brenk_passes),
                "egan_passes": bool(mol.egan_passes),
                "veber_passes": bool(mol.veber_passes),
                "pains_alerts": list(mol.pains_alerts()),
                "brenk_alerts": list(mol.brenk_alerts()),
            },
            "admet": {
                "bbb_score": round(float(mol.bbb_score), 3),
                "caco2": mol.caco2,
                "cyp3a4_risk": mol.cyp3a4_risk,
                "clearance_class": mol.clearance_class,
            },
            "representations": {
                "canonical_smiles": mol.smiles,
                "inchi": mol.approximate_inchi,
                "moljson": mol.to_moljson(),
            },
        }

    def to_dict(self) -> dict:
        """Return the context as a plain Python dict."""
        return self._data

    def to_json(self, indent: int = 2) -> str:
        """Return the context as a JSON string."""
        import json
        return json.dumps(self._data, indent=indent, ensure_ascii=False)

    def to_markdown(self) -> str:
        """Return the context as a Markdown block for LLM prompts."""
        d = self._data
        p = d["properties"]
        dl = d["drug_likeness"]
        ids = d["identifiers"]
        adm = d["admet"]

        alerts = []
        if dl["pains_alerts"]:
            alerts.append(f"PAINS: {', '.join(dl['pains_alerts'])}")
        if dl["brenk_alerts"]:
            alerts.append(f"Brenk: {', '.join(dl['brenk_alerts'])}")
        alerts_str = "; ".join(alerts) if alerts else "none"

        drug_flags = []
        for name, label in [
            ("lipinski_passes", "Lipinski Ro5"),
            ("egan_passes", "Egan"),
            ("veber_passes", "Veber"),
        ]:
            drug_flags.append(f"{'✓' if dl[name] else '✗'} {label}")

        return (
            f"## Molecule\n"
            f"- **SMILES**: {ids['smiles']}\n"
            f"- **Formula**: {ids['formula']}  MW: {ids['mw']} Da\n"
            f"- **InChI**: {ids['inchi']}\n\n"
            f"## Physicochemical Properties\n"
            f"- LogP: {p['logp']}, TPSA: {p['tpsa']} Å², "
            f"HBD: {p['hbd']}, HBA: {p['hba']}\n"
            f"- Rotatable bonds: {p['rotatable_bonds']}, "
            f"Aromatic rings: {p['aromatic_rings']}, "
            f"fsp3: {p['fsp3']}\n"
            f"- QED: {p['qed']} (drug-likeness), "
            f"SA score: {p['sa_score']} (synthesizability)\n\n"
            f"## Drug-Likeness\n"
            f"- {' | '.join(drug_flags)}\n"
            f"- Structural alerts: {alerts_str}\n\n"
            f"## ADMET\n"
            f"- BBB score: {adm['bbb_score']}, "
            f"Caco-2: {adm['caco2']}, "
            f"CYP3A4: {adm['cyp3a4_risk']}, "
            f"Clearance: {adm['clearance_class']}\n\n"
            f"## Structural Representation (MolJSON)\n"
            f"```json\n{d['representations']['moljson']}\n```"
        )

    def to_prompt(self) -> str:
        """Return a compact one-line molecule summary for inline LLM prompts."""
        d = self._data
        p = d["properties"]
        ids = d["identifiers"]
        dl = d["drug_likeness"]
        flags = "Lipinski✓" if dl["lipinski_passes"] else "Lipinski✗"
        return (
            f"{ids['smiles']} | MW={ids['mw']} | "
            f"LogP={p['logp']} | TPSA={p['tpsa']} | "
            f"HBD={p['hbd']} HBA={p['hba']} | "
            f"QED={p['qed']} | {flags}"
        )

    def __repr__(self) -> str:
        return f"MolContextPack({self._data['identifiers']['smiles']!r})"


def context_pack(mol) -> "MolContextPack":
    """Assemble a molecule context pack for LLM prompts and RAG pipelines.

    Combines identifiers, physicochemical properties, drug-likeness flags,
    structural alerts, ADMET profile, and molecular representations.

    Args:
        mol: a ``Mol`` object (from ``from_smiles``, ``from_moljson``, etc.)

    Returns:
        ``MolContextPack`` with ``.to_markdown()``, ``.to_json()``,
        ``.to_dict()``, ``.to_prompt()`` methods.

    Example::

        mol = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
        ctx = chematic.context_pack(mol)

        # For RAG retrieval:
        vector_store.add(ctx.to_json(), embedding=mol.hdf())

        # For LLM prompt:
        prompt = f"Analyse this molecule:\\n{ctx.to_markdown()}"
    """
    return MolContextPack(mol)


def descriptors_df(smiles, keep_invalid=False):
    """Compute 55+ descriptors for a list of SMILES and return a DataFrame.

    Requires pandas (``pip install pandas``). Runs in parallel via Rayon.

    Args:
        smiles: iterable of SMILES strings (invalid entries are skipped)
        keep_invalid: keep one row per input, with an invalid SMILES as a row
            of NaN, so rows stay aligned with a target column

    Returns:
        pd.DataFrame with one row per valid molecule and 55+ descriptor columns
        (mw, logp, tpsa, hbd, hba, qed, sa_score, pains_passes, …)

    Example::

        df = chematic.descriptors_df(["CCO", "c1ccccc1", "CC(=O)O"])
        df[["mw", "logp", "tpsa"]].head()
    """
    try:
        import pandas as pd
    except ImportError:
        raise ImportError("pandas is required: pip install pandas") from None
    rows = bulk.descriptors(_materialize_smiles_batch(smiles), keep_invalid)
    return pd.DataFrame([row or {} for row in rows])


def fragment_text(mol, method: str = "brics", fmt: str = "markdown") -> str:
    """Describe a molecule as its structural fragments for LLM prompts.

    Decomposes the molecule using BRICS retrosynthetic rules and returns a
    human-readable description of the scaffold, fragments, and connection
    points — useful for medicinal chemistry reasoning with LLMs.

    Based on: MolLingo (arXiv 2026) — block-based SMILES + fragment names.

    Args:
        mol: a ``Mol`` object
        method: fragmentation method; currently ``"brics"`` (default)
        fmt: output format — ``"markdown"`` (default) or ``"json"``

    Returns:
        str — fragment description for LLM prompts

    Example::

        mol = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
        print(chematic.fragment_text(mol))
        # ## Fragment Decomposition
        # - **Scaffold**: c1ccccc1
        # - **Fragments** (BRICS):
        #   1. C(=O)(O[*])C  — acetyl ester
        #   2. C(=O)(O)c1ccccc1[*]  — benzoic acid core
        # - **Connection points**: 1 ester linkage
    """
    frags = mol.brics_fragments()
    scaffold_smi = mol.scaffold().smiles
    n_bonds = len(mol.brics_bonds())

    if fmt == "json":
        import json
        return json.dumps({
            "smiles": mol.smiles,
            "scaffold": scaffold_smi,
            "fragments": [f.smiles for f in frags],
            "connection_points": n_bonds,
            "method": method,
        }, indent=2)

    # markdown
    frag_lines = "\n".join(
        f"  {i + 1}. `{f.smiles}`"
        for i, f in enumerate(frags)
    ) if frags else "  (no fragmentation sites)"

    conn = f"{n_bonds} bond{'s' if n_bonds != 1 else ''}" if n_bonds else "none"

    return (
        f"## Fragment Decomposition ({method.upper()})\n"
        f"- **Molecule**: `{mol.smiles}`\n"
        f"- **Scaffold**: `{scaffold_smi}`\n"
        f"- **Fragments**:\n{frag_lines}\n"
        f"- **Connection points**: {conn}\n"
        f"- **Fragment count**: {len(frags)}"
    )



class ParseReport:
    """Result of parse_smiles_report(): mol + warnings instead of raising."""

    __slots__ = ("mol", "ok", "warnings", "error")

    def __init__(self, mol, warnings, error):
        self.mol = mol
        self.ok = mol is not None
        self.warnings: list = warnings
        self.error: str | None = error

    def __repr__(self):
        return f"ParseReport(ok={self.ok}, warnings={self.warnings}, error={self.error!r})"


def parse_smiles_report(smiles: str, *, strict: bool = False) -> "ParseReport":
    """Parse SMILES and return a ParseReport instead of raising on failure.

    Returns (mol, warnings) so batch pipelines can handle errors without
    try/except at every call site. Useful for WASM, MCP, and AI agent pipelines.

    Args:
        smiles: SMILES string to parse
        strict: if True, treat any warning as an error (mol=None)

    Returns:
        ParseReport with .ok, .mol, .warnings, .error

    Example::

        report = chematic.parse_smiles_report("C/C=C/C")
        if report.ok:
            print(report.mol.mw)
        for w in report.warnings:
            print(w)

        # batch
        reports = [chematic.parse_smiles_report(s) for s in smiles_list]
        mols = [r.mol for r in reports if r.ok]
    """
    warnings = []
    try:
        mol = from_smiles(smiles)
    except Exception as exc:
        return ParseReport(None, [], f"W003_PARSE_FAILED: {exc}")

    # Empty molecule (lenient parser swallowed the input without atoms)
    if mol.heavy_atoms == 0 and smiles.strip():
        return ParseReport(None, [], f"W003_PARSE_FAILED: no atoms parsed from {smiles!r}")

    # W002_DROPPED_STEREO — stereo specified but not fully resolved
    sc = mol.stereo_completeness
    if isinstance(sc, dict):
        specified = sc.get("specified", 0)
        unspecified = sc.get("unspecified", 0)
        if specified == 0 and unspecified > 0 and ("@" in smiles or "/" in smiles):
            warnings.append(f"W002_DROPPED_STEREO: {unspecified} stereocenters unresolved")
    elif ("@" in smiles or "/" in smiles) and sc == 0.0:
        warnings.append("W002_DROPPED_STEREO: stereo notation present but none resolved")

    # W001_UNUSUAL_VALENCE — atom with valence outside normal range
    try:
        per_atom = mol.implicit_hcount_per_atom()
        if any(h < 0 for h in per_atom):
            warnings.append("W001_UNUSUAL_VALENCE: one or more atoms have unusual valence")
    except Exception:
        pass

    if strict and warnings:
        return ParseReport(None, warnings, warnings[0])

    return ParseReport(mol, warnings, None)


# ---------------------------------------------------------------------------
# Compound screening
# ---------------------------------------------------------------------------

_SCREEN_PROFILES = {
    "druglike":  ["lipinski", "veber", "pains", "brenk", "qed", "sa_score"],
    "fragment":  ["ro3", "pains", "brenk"],
    "leadlike":  ["lead_like", "pains", "brenk", "qed"],
}


def screen(smiles, profile: str = "druglike", filters=None) -> list:
    """Screen compounds against a preset or custom filter profile.

    Parameters
    ----------
    smiles : list[str] or str
        One or more SMILES strings.
    profile : str
        Preset profile: "druglike" (default), "fragment", or "leadlike".
        Ignored when *filters* is provided.
    filters : list[str] or None
        Explicit list of filters to apply (overrides *profile*).
        Supported: "lipinski", "veber", "pains", "brenk", "egan",
        "ghose", "ro3", "lead_like", "reos", "mcf", "ames",
        "pfizer_3_75", "qed" (>= 0.5), "sa_score" (<= 3.5).

    Returns
    -------
    list[dict]
        One dict per input SMILES with fields:
        - smiles, valid, mw, logp, tpsa, hbd, hba, qed, sa_score
        - one ``<name>_pass`` bool per requested filter
        - overall_pass (True only when all filter passes are True)
    """
    if isinstance(smiles, str):
        smiles = [smiles]
    else:
        smiles = _materialize_smiles_batch(smiles)

    active = filters if filters is not None else _SCREEN_PROFILES.get(profile, _SCREEN_PROFILES["druglike"])

    _FILTER_ATTR = {
        "lipinski":   "lipinski_passes",
        "veber":      "veber_passes",
        "pains":      "pains_passes",
        "brenk":      "brenk_passes",
        "egan":       "egan_passes",
        "ghose":      "ghose_passes",
        "ro3":        "ro3_passes",
        "lead_like":  "lead_like_passes",
        "reos":       "reos_passes",
        "mcf":        "mcf_passes",
        "ames":       "ames_passes",
        "pfizer_3_75": "pfizer_3_75_passes",
    }

    mols = bulk.parse(smiles)
    results = []
    for smi, mol in zip(smiles, mols):
        if mol is None:
            results.append({"smiles": smi, "valid": False, "overall_pass": False})
            continue
        d = mol.descriptors()
        row = {
            "smiles":   smi,
            "valid":    True,
            "mw":       d.get("mw"),
            "logp":     d.get("logp"),
            "tpsa":     d.get("tpsa"),
            "hbd":      d.get("hbd"),
            "hba":      d.get("hba"),
            "qed":      d.get("qed"),
            "sa_score": d.get("sa_score"),
        }
        for f in active:
            if f in _FILTER_ATTR:
                row[f + "_pass"] = bool(getattr(mol, _FILTER_ATTR[f]))
            elif f == "qed":
                row["qed_pass"] = (d.get("qed") or 0.0) >= 0.5
            elif f == "sa_score":
                row["sa_score_pass"] = (d.get("sa_score") or 999.0) <= 3.5
        row["overall_pass"] = all(v for k, v in row.items() if k.endswith("_pass"))
        results.append(row)
    return results

from ._conformer_alignment import align_conformers_checked
from ._pymatgen_json import PymatgenStructureRecord, parse_pymatgen_structures
from ._nucleic_linear_svg import nucleic_acid_linear_svg
from ._cml_collection import CmlMoleculeRecord, read_cml_collection, write_cml_collection
from ._tautomer_control import (
    TautomerEnumeration, TautomerProgress, enumerate_tautomers_checked,
)
from ._crystal_obj import ObjMeshExport, write_crystal_obj_checked
from ._crystal_stl import StlMeshExport, write_crystal_stl_checked
from ._parent_types import ParentStage, SuperParentReport
from ._bond_fragment import BondFragmentation, FragmentAttachment, FragmentCutCounts, fragment_on_bonds_checked
from ._fragmentation import RecapHierarchyNode, brics_decompose, recap_decompose
from ._qed import QEDproperties, qed_desirabilities, qed_properties, qed_score
from ._core_replacement import CoreAttachment, CoreReplacement, replace_core_checked
from ._mcs_comparators import (
    McsAtomCompare,
    McsAtomComparison,
    McsBondCompare,
    McsBondComparison,
    McsRingCompare,
    McsRingComparison,
)

from ._pdb_hydrogen_names import (
    PdbHydrogenName, PdbHydrogenNaming, name_pdb_hydrogens_checked,
)

from ._maestro import MaeExport, write_mae_checked, v2000_to_mae_checked
from ._mmcif_chains import (
    MmcifChain as MmcifChain,
    MmcifChainAtom as MmcifChainAtom,
    MmcifChainRead as MmcifChainRead,
    MmcifChainResidue as MmcifChainResidue,
    read_mmcif_chains as read_mmcif_chains,
)
from ._pdb_atom_records import (
    PdbAtomRead as PdbAtomRead,
    PdbAtomRecord as PdbAtomRecord,
    read_pdb_atom_records as read_pdb_atom_records,
)
from ._scored_tautomer import rdkit_pick_tautomer_scored as rdkit_pick_tautomer_scored

from . import elements as elements
