"""
chematic — Pure-Rust cheminformatics for Python.

Quick start::

    import chematic

    mol = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")  # aspirin
    print(mol.mw, mol.logp, mol.tpsa)
    print(mol.admet())
    fp = mol.ecfp4()
    sim = chematic.tanimoto(fp, chematic.from_smiles("c1ccccc1").ecfp4())
"""

from __future__ import annotations
from typing import Protocol, SupportsIndex, TypedDict

class EvaluatedNuclideMass(TypedDict):
    mass_number: int
    mass_excess_kev: float
    uncertainty_kev: float
    mass_estimated: bool
    uncertainty_estimated: bool
    atomic_mass_u: float
    uncertainty_u: float

def evaluated_nuclide_mass(atomic_number: int, mass_number: int) -> EvaluatedNuclideMass | None:
    """NUBASE2020 ground-state mass, or None if the isotope is absent."""
    ...

class TrajectoryRmsf:
    """Online population RMSF; align or unwrap frames before adding them."""
    def __init__(self, atom_count: int) -> None: ...
    def push(self, positions: list[tuple[float, float, float]]) -> None: ...
    @property
    def frame_count(self) -> int: ...
    def rmsf(self) -> list[float]: ...

def fingerprint_version(name: str) -> int: ...
def fingerprint_spec(
    name: str,
    *,
    radius: Optional[int] = None,
    n_bits: Optional[int] = None,
    use_chirality: Optional[bool] = None,
    use_features: Optional[bool] = None,
) -> dict[str, Any]: ...
def trajectory_aligned_rmsd(
    reference: list[tuple[float, float, float]],
    mobile: list[tuple[float, float, float]],
    selection: list[int],
) -> float: ...
def read_trr_native(data: bytes) -> list[dict[str, Any]]: ...
def write_trr_native(frames: list[dict[str, Any]]) -> bytes: ...
def read_trajectory(
    data: bytes, format: str, *, dcd_cell_angles: str = ...,
) -> list[dict[str, Any]]: ...
def read_trajectory_with_source_losses(
    data: bytes, format: str, *, dcd_cell_angles: str = ...,
) -> tuple[list[dict[str, Any]], list[tuple[int, str]]]: ...
def write_trajectory(
    frames: list[dict[str, Any]], format: str, *, xtc_precision: float = ...,
    trr_double: bool = ..., trr_lambda: float = ..., dcd_first_step: int = ...,
    dcd_stride: int = ..., dcd_delta_akma: float = ..., require_metadata: bool = ...,
) -> bytes: ...
def trajectory_metadata_losses(frames: list[dict[str, Any]], format: str) -> list[tuple[int, str]]: ...
def read_gro_trajectory(text: str) -> list[dict[str, Any]]: ...
def write_gro_trajectory(records: list[dict[str, Any]], *, precision: int = ...) -> str: ...
class TrajectoryReader:
    """XTC/TRR/DCD file of any size: ``len``, ``reader[i]``, ``reader[a:b]``
    (indexed, seeking) and ``for frame in reader`` (sequential). Frames are
    dicts of numpy arrays (positions/cell in Å, velocities Å/ps, forces
    kJ/(mol Å)) plus ``time_ps`` and ``step``."""
    def __init__(
        self, path: str | PathLike[str], format: str | None = ..., *,
        dcd_cell_angles: str = ...,
    ) -> None: ...
    def __len__(self) -> int: ...
    @overload
    def __getitem__(self, key: int) -> dict[str, Any]: ...
    @overload
    def __getitem__(self, key: slice) -> list[dict[str, Any]]: ...
    def __iter__(self) -> TrajectoryFrames: ...
    @property
    def format(self) -> str: ...
    def close(self) -> None: ...
    def __enter__(self) -> TrajectoryReader: ...
    def __exit__(self, ty: Any, value: Any, tb: Any) -> bool: ...
class TrajectoryFrames:
    """Frames of a :class:`TrajectoryReader` in file order."""
    def __iter__(self) -> TrajectoryFrames: ...
    def __next__(self) -> dict[str, Any]: ...
class DcdFourDimensionalReader:
    """Sequential DCD frames with positions, cell and source-defined fourth component."""
    def __init__(self, path: str | PathLike[str], *, dcd_cell_angles: str = ...) -> None: ...
    def __iter__(self) -> DcdFourDimensionalReader: ...
    def __next__(self) -> dict[str, Any]: ...
    def close(self) -> None: ...
    def __enter__(self) -> DcdFourDimensionalReader: ...
    def __exit__(self, ty: Any, value: Any, tb: Any) -> bool: ...
def periodic_spatial_contacts(
    positions: list[tuple[float, float, float]], references: list[int], targets: list[int],
    cell: list[list[float]], cutoff: float, *, include_self: bool = ...,
    max_pair_checks: int = ..., max_contacts: int = ...,
) -> list[tuple[int, int, float, list[float]]]: ...

def periodic_spatial_nearest(
    positions: list[tuple[float, float, float]], references: list[int], targets: list[int],
    cell: list[list[float]], *, include_self: bool = ..., max_pair_checks: int = ...,
) -> list[tuple[int, int, float, list[float]] | None]: ...
class TrajectoryRdfResult(TypedDict):
    bin_edges: list[float]
    counts: list[int]
    rdf: list[float]
    coordination: list[float]
    frame_count: int

class TrajectoryRdf:
    def __init__(self, atom_count: int, references: list[int], targets: list[int],
                 cutoff: float, bins: int, *, max_pairs_per_frame: int = ...) -> None: ...
    def push(self, positions: list[tuple[float, float, float]], cell: list[list[float]]) -> None: ...
    def result(self) -> TrajectoryRdfResult: ...
class SurfaceMeshMetrics(TypedDict):
    area: float
    vertex_normals: list[list[float]]
    signed_volume: float | None

def surface_mesh_metrics(vertices: list[tuple[float, float, float]],
                         triangles: list[tuple[int, int, int]]) -> SurfaceMeshMetrics: ...
class ScaffoldSplitResult(TypedDict):
    train: list[int]
    validation: list[int]
    test: list[int]
    sizes: list[int]
    fractions: tuple[float, float, float]
    scaffold_count: int

def scaffold_split(
    smiles: list[str], fractions: tuple[float, float, float] = ...,
    seed: int = ...,
) -> ScaffoldSplitResult: ...

from ._mol2_hydrogen_order import (
    Mol2HydrogenOrder as Mol2HydrogenOrder,
    order_mol2_hydrogens_checked as order_mol2_hydrogens_checked,
)

from ._rdkit_smiles_checked import (
    RdkitSmilesStabilityError as RdkitSmilesStabilityError,
    rdkit_smiles_checked as rdkit_smiles_checked,
)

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

from ._xbs import XbsBondRule as XbsBondRule, XbsSpecies as XbsSpecies, write_xbs as write_xbs
from ._xbs_read import XbsScene as XbsScene, read_xbs as read_xbs

from ._xyz_atom_data import XyzAtomDataFrame as XyzAtomDataFrame, parse_xyz_atom_data as parse_xyz_atom_data

from ._xsf import write_xsf_checked as write_xsf_checked
from ._fragmentation import (
    RecapHierarchyNode as RecapHierarchyNode,
    brics_decompose as brics_decompose,
    recap_decompose as recap_decompose,
)
from ._qed import (
    QEDproperties as QEDproperties,
    qed_desirabilities as qed_desirabilities,
    qed_properties as qed_properties,
    qed_score as qed_score,
)
from ._pdb_merge import (
    PdbMergeAtom as PdbMergeAtom,
    PdbMergeLoss as PdbMergeLoss,
    PdbMergeResult as PdbMergeResult,
    merge_pdb_coordinate_blocks as merge_pdb_coordinate_blocks,
)
from ._cube_datasets import (
    CubeDatasetDocument as CubeDatasetDocument,
    CubeDatasetSelection as CubeDatasetSelection,
    read_cube_datasets as read_cube_datasets,
)

from ._resolver import (
    AmbiguousNameError as AmbiguousNameError,
    Compound as Compound,
    Resolution as Resolution,
    resolve as resolve,
    resolve_all as resolve_all,
    name_dictionary as name_dictionary,
)
from typing import overload, Callable, Any, Iterable, Iterator, Literal, Optional, Sequence, TypedDict, Union

from os import PathLike

import numpy as np
from numpy import ndarray

_FileSystemPath = str | bytes | PathLike[str] | PathLike[bytes]

__version__: str
PHARMACOPHORE_FP_VERSION: int
RDKIT_DESCRIPTOR_NAMES: tuple[str, ...]
"""Default bit-layout version of :meth:`Mol.pharmacophore_fp` / :meth:`Mol.pharmacophore_fp_3d` (currently 2)."""

def rdkit_pick_tautomer(candidates: Iterable[Mol], *, max_candidates: int = 1000) -> Mol:
    """Copy the highest-scoring supplied Mol; do not enumerate or clean stereo.

    Uses the existing RDKit-port score, then smallest canonical SMILES and
    first occurrence. Preserves source metadata. Empty inputs, limits outside
    1..4096, more than max_candidates items, unsupported chemistry and inputs
    above 1024 atoms/4096 bonds raise ValueError. Non-Mol items raise TypeError;
    iterator exceptions propagate. Consumes at most max_candidates + 1 items.
    Integers outside signed 64-bit range raise OverflowError. No custom
    scorer or tautomer-family validation is provided.
    """

def write_cml_named_checked(mol: Mol, atom_ids: Iterable[str], coordinates: Optional[Iterable[Sequence[float]]] = None) -> str:
    """Export graph fields with unique caller-supplied CML atom IDs.

    IDs follow atom order, use [A-Za-z][A-Za-z0-9_-]* and at most 128 bytes.
    Optional finite 3D coordinates use Angstrom. Counts must match. Supports
    1..4096 atoms/8192 bonds; rejects stereo, maps, tags, wildcards and unsupported
    bonds. ValueError reports invalid data; wrong types raise TypeError.
    Each iterable consumes at most atom_count + 1 items; exceptions propagate.
    Source-only types, partial charges and metadata are outside this graph API.
    """

CheckedConformerOutcome = Literal[
    "converged", "not_converged", "line_search_failed", "embedded_retained", "mmff_unavailable"
]


class CheckedConformerRow(TypedDict):
    status: int
    outcome: CheckedConformerOutcome
    minimized: bool
    energy: float | None
    coordinates: list[list[float]]
    force_field_error: str | None


class CheckedEnsembleReport(TypedDict):
    conformers: list[CheckedConformerRow]
    embedded: int
    force_field_error: str | None
    stereo_violated: int | None
    stereo_unevaluable: int | None
    invalid_coordinates: int | None

class AioSeedMmffRow(TypedDict):
    seed: int
    attempts: int
    outcome: CheckedConformerOutcome | Literal["embedding_exhausted", "stereo_rejected"]
    minimized: bool
    status: int | None
    energy: float | None
    coordinates: list[list[float]] | None
    force_field_error: str | None

class AioSeedMmffReport(TypedDict):
    entries: list[AioSeedMmffRow]
    best_index: int | None

class AioMmffContinuation(TypedDict):
    initial: AioSeedMmffReport
    final: AioSeedMmffReport
    attempted_indices: list[int]
    accepted_indices: list[int]


class SmartsParityOk(TypedDict):
    status: Literal["ok"]
    reason: None
    matches: list[list[int]]

class SmartsParityRefusal(TypedDict):
    status: Literal["typed_unsupported", "typed_refusal"]
    reason: str
    matches: None

SmartsParityResult = Union[SmartsParityOk, SmartsParityRefusal]

class SmartsQuery:
    """A SMARTS query compiled once for repeated matching."""

    def __init__(self, smarts: str) -> None: ...

    @property
    def source(self) -> str: ...

    @property
    def atom_count(self) -> int: ...

    def merge_hydrogens(self) -> SmartsQuery:
        """Fold eligible H nodes; source retains original text. Reject ambiguous stereo."""
        ...

    def matches(self, mol: Mol, use_chirality: bool = True) -> bool: ...

    def matches_many(self, molecules: Iterable[Mol], use_chirality: bool = True) -> list[bool]: ...

    def matches_batch(self, batch: MoleculeBatch, use_chirality: bool = True) -> list[bool]: ...
    def match_indices_rdkit_parity_batch(
        self,
        batch: MoleculeBatch,
        profile: str = "2026.09.1",
        use_chirality: bool = True,
    ) -> tuple[list[int], list[tuple[int, str]]]:
        """Sorted hit indices and (index, reason) refusals."""
        ...

    def find_matches(self, mol: Mol, use_chirality: bool = True) -> list[list[int]]: ...

def compile_smarts(smarts: str) -> SmartsQuery:
    """Compile a SMARTS query for repeated matching."""
    ...

class MoleculeBatch:
    """Molecules retained in Rust for repeated batch operations."""

    def __init__(self, molecules: Iterable[Mol]) -> None: ...

    @staticmethod
    def from_smiles(smiles: Iterable[str]) -> MoleculeBatch: ...

    def __len__(self) -> int: ...

    def hbd_counts(self) -> list[int]: ...
    def rdkit_ecfp_config(
        self,
        radius: int = 2,
        nbits: int = 2048,
        include_chirality: bool = False,
        count_simulation: bool = False,
    ) -> list[bytes]: ...


class MolecularForceField:
    """A prepared MMFF94 or UFF force field with mutable coordinates.

    Construct with :meth:`Mol.mmff_force_field` or
    :meth:`Mol.uff_force_field`. Reusing this object avoids repeating atom
    typing and force-field term construction.
    """

    @property
    def dielectric_constant(self) -> float:
        """Constant MMFF relative dielectric, default 1.0; UFF raises ValueError."""
        ...

    def set_dielectric_constant_(self, value: float) -> MolecularForceField:
        """Update MMFF screening for energy, gradient and minimization immediately.

        Preserves prepared pairs/charges and coordinates. Requires a finite
        positive value that keeps electrostatic coefficients finite. Invalid
        updates and UFF raise ValueError without changing the field.
        """
        ...

    @property
    def kind(self) -> str: ...

    @property
    def num_atoms(self) -> int: ...

    @property
    def positions(self) -> list[list[float]]: ...

    def set_positions_(self, coords: list[list[float]]) -> MolecularForceField: ...

    def position(self, atom_index: int) -> list[float]: ...

    def set_position_(
        self, atom_index: int, position: list[float]
    ) -> MolecularForceField: ...

    def add_fixed_point(self, atom_index: int) -> None:
        """Keep an atom in place during minimization (RDKit ``AddFixedPoint``)."""
        ...

    def add_distance_constraint(
        self,
        idx1: int,
        idx2: int,
        relative: bool,
        min_len: float,
        max_len: float,
        force_constant: float,
    ) -> None:
        """Flat-bottom distance restraint, RDKit ``MMFFAddDistanceConstraint`` order."""
        ...

    def add_angle_constraint(
        self,
        idx1: int,
        idx2: int,
        idx3: int,
        relative: bool,
        min_angle_deg: float,
        max_angle_deg: float,
        force_constant: float,
    ) -> None:
        """Flat-bottom angle restraint (vertex ``idx2``), bounds within 0..180 degrees."""
        ...

    def add_torsion_constraint(
        self,
        idx1: int,
        idx2: int,
        idx3: int,
        idx4: int,
        relative: bool,
        min_dihedral_deg: float,
        max_dihedral_deg: float,
        force_constant: float,
    ) -> None:
        """Flat-bottom dihedral restraint; bounds wrap through 180 degrees."""
        ...

    def add_position_constraint(
        self, idx: int, max_displ: float, force_constant: float
    ) -> None:
        """Restrain an atom to within ``max_displ`` Å of its current position."""
        ...

    @property
    def fixed_points(self) -> list[int]: ...

    def restraint_counts(self) -> dict[str, int]: ...

    def clear_restraints(self) -> None: ...

    def energy(self) -> float: ...

    def gradient(self) -> list[list[float]]: ...

    def gradient_with_consistent_torsions(self) -> list[list[float]]:
        """Evaluate the MMFF gradient with energy-consistent torsion terms.

        Other terms retain their RDKit-compatible gradients. Raises ValueError
        for UFF fields or non-finite gradients.
        """
        ...

    def gradient_with_consistent_planes(self) -> list[list[float]]:
        """Evaluate MMFF torsion and out-of-plane gradients with unrounded normals.

        Other terms retain their RDKit-compatible gradients. Raises ValueError
        for UFF fields or non-finite gradients.
        """
        ...

    def energy_gradient(self) -> tuple[float, list[list[float]]]: ...

    def minimize_(self, max_iters: int = 200) -> tuple[int, float]: ...

    def minimize_with_consistent_planes_(
        self, max_iters: int = 200
    ) -> tuple[int, float]:
        """Minimize MMFF with consistent plane gradients and bounded recovery.

        Status 1 means unfinished, including a nonconverged stall. The
        returned energy is evaluated at the returned coordinates. Raises
        ValueError for UFF or a failed minimization.
        """
        ...

    def minimize_with_timeout_(
        self, timeout_seconds: float, *, max_iters: int = 200
    ) -> dict[str, object]: ...

# ---------------------------------------------------------------------------
# Mol
# ---------------------------------------------------------------------------

class _CorrectedEmbeddingResult(TypedDict):
    coords: list[list[float]]
    seed: int
    attempts: int

class _CheckedCorrectedEmbeddingResult(TypedDict):
    coords: list[list[float]] | None
    seed: int | None
    attempts: int
    embedding_failures: int
    geometry_rejections: int
    stereo_rejections: int
    unevaluable_stereo: int

class ApproximateIsotopePeak(TypedDict):
    mass_da: float
    relative_intensity: float
    probability: float

class ApproximateIsotopeDistribution(TypedDict):
    peaks: list[ApproximateIsotopePeak]
    discarded_probability: float
    retained_probability: float
    mass_error_bound_da: float
    interactions: int

class Mol:
    def uff_terminal_angle_rescue(self, coords: Sequence[Sequence[float]], *, max_iters: int = 200,
                                  gradient_tolerance: float = 0.01, max_trials: int = 16) -> dict[str, Any]:
        """Experimentally retry a UFF short-angle stall and report bounded screening results."""
        ...
    def rdkit_uff_optimize_report(self, coords: Sequence[Sequence[float]], max_iters: int = 200,
                                  vdw_thresh: float = 10.0, ignore_interfrag_interactions: bool = True) -> dict[str, Any]:
        """Report RDKit status, cached energy, returned-position energy, gradient and coordinates."""
        ...
    @property
    def atom_count(self) -> int:
        """Number of stored graph atoms, including explicit hydrogens."""
        ...

    def renumber_atoms(self, new_order: Sequence[int]) -> Mol:
        """Copy with new_order[new_index] = old_index, preserving stereo and properties."""
        ...

    @property
    def stereo_groups(self) -> list[tuple[Literal["abs", "and", "or"], int, list[int], list[int]]]: ...
    def with_stereo_groups(self, groups: list[tuple[Literal["abs", "and", "or"], int, list[int], list[int]]]) -> Mol: ...
    def invert_stereo_group(self, index: int) -> Mol: ...

    def remove_redundant_tetrahedral_stereo(self, atom_idx: int, *, max_visits: int = 1000000) -> dict[str, Any]:
        """Proof-backed removal of one redundant declaration; source unchanged.

        Returns molecule, removed, atom_index, search_visits and witness (original
        to one-center-inverted mapping, fixing the target). No witness means
        conservative retention. Unsupported inputs or exhausted budgets raise
        ValueError; no partial result. Bounds: 64 atoms, 128 bonds, 1..10000000 visits.
        """
        ...

    def reduce_meso_stereo_group(self, index: int, *, max_visits: int = 1000000) -> dict[str, Any]:
        """Promote to ABS only with complete stereo-preserving mapping proofs."""
        ...

    def enumerate_stereo_group_alternatives(self, max_alternatives: int = 64) -> tuple[list[int], list[Mol]]:
        """Expand full AND/OR alternatives in inversion-mask order; retain groups."""
        ...

    """A parsed molecule.

    Create with :func:`from_smiles`, :func:`from_mol_block`, or :func:`from_inchi`.
    """

    def __reduce__(self) -> tuple[Any, tuple[bytes]]:
        """Return versioned state for Python pickle round-tripping."""
        ...

    # -- SD properties ------------------------------------------------------

    def GetProp(
        self,
        key: str,
        autoConvert: bool = False,
        default: Any = ...,
    ) -> Any:
        """Return a property value, or ``default`` when the key is absent.

        Omitting ``default`` preserves the historical ``KeyError`` behavior.
        An explicitly supplied fallback, including ``None``, is returned
        unchanged. ``autoConvert=True`` preserves values set through the typed
        setters and converts integer- and float-shaped string properties,
        matching RDKit 2026.09.1.
        """
        ...

    def SetProp(self, key: str, value: str) -> None: ...
    def HasProp(self, key: str) -> bool: ...
    def ClearProp(self, key: str) -> None: ...
    def GetPropsAsDict(self) -> dict[str, str]: ...
    def GetPropNames(self) -> list[str]: ...
    def GetName(self) -> str:
        """Return the ``_Name`` molecule title, or ``""`` when unset."""
        ...
    def SetName(self, name: str) -> None:
        """Set the molecule title through the conventional ``_Name`` property."""
        ...
    def SetIntProp(self, key: str, value: int) -> None: ...
    def GetIntProp(self, key: str, default: int = ...) -> int: ...
    def SetUnsignedProp(self, key: str, value: int) -> None: ...
    def GetUnsignedProp(self, key: str, default: int = ...) -> int: ...
    def SetDoubleProp(self, key: str, value: float) -> None: ...
    def GetDoubleProp(self, key: str, default: float = ...) -> float: ...
    def SetBoolProp(self, key: str, value: bool) -> None: ...
    def GetBoolProp(self, key: str, default: bool | None = ...) -> bool: ...

    # -- Identity ------------------------------------------------------------

    @property
    def smiles(self) -> str:
        """Canonical SMILES string."""
        ...

    @property
    def rdkit_smiles(self) -> str:
        """Canonical SMILES exactly as RDKit 2026.03.1 writes it
        (``Chem.MolToSmiles(Chem.MolFromSmiles(s))`` for a molecule read with
        :func:`from_smiles`). On a Cleanup result, retains the in-memory
        non-tetrahedral tag of a fully disconnected metal. Raises
        ``ValueError`` for unsupported inputs or molecules RDKit's
        sanitization rejects; never returns a wrong string."""
        ...

    def rdkit_smiles_with(
        self,
        *,
        isomeric: bool = True,
        kekule: bool = False,
        canonical: bool = True,
        all_bonds_explicit: bool = False,
        all_hs_explicit: bool = False,
        rooted_at_atom: int | None = None,
    ) -> str:
        """``Chem.MolToSmiles`` (RDKit 2026.03.1) with ``isomericSmiles``,
        ``kekuleSmiles``, ``canonical``, ``allBondsExplicit``,
        ``allHsExplicit`` and ``rootedAtAtom``. Raises ``ValueError`` like
        :attr:`rdkit_smiles`."""
        ...

    def etkdg_v4_aio_embed(
        self,
        *,
        random_seed: int = 42,
        max_iterations: int = 0,
        use_small_ring_torsions: bool = True,
        use_macrocycle_torsions: bool = True,
        enforce_chirality: bool = True,
        corrected_gradient: bool = False,
        fused_distances: bool = False,
    ) -> list[list[float]]:
        """Experimental seeded single-fragment all-in-one ETKDGv4 embedding.

        Use an explicit-hydrogen molecule. Coordinates may vary by platform;
        This method returns one conformer; coordinate maps and internal constraints are unsupported.
        Fused distance sampling is opt-in and can alter the result substantially.
        """
        ...

    def etkdg_v4_aio_embed_seeds(
        self,
        seeds: list[int],
        *,
        max_iterations: int = 0,
        use_small_ring_torsions: bool = True,
        use_macrocycle_torsions: bool = True,
        enforce_chirality: bool = True,
        corrected_gradient: bool = False,
        fused_distances: bool = False,
    ) -> list[list[list[float]] | None]:
        """Independent seed-ordered conformers; None denotes attempt exhaustion.

        Uses one explicit-hydrogen fragment. No ranking or RMS pruning is done.
        """
        ...

    def select_energy_ranked_diverse(
        self,
        conformers: list[list[list[float]]],
        energies: list[float],
        *,
        max_conformers: int,
        rmsd_threshold: float = 0.5,
        use_symmetry: bool = True,
    ) -> list[int]:
        """Select energy-ordered input indices with aligned RMS pruning.

        The caller must supply converged, stereo-checked conformers and
        comparable finite energies. Zero threshold disables pruning.
        """
        ...

    def etkdg_v4_aio_embed_seeds_mmff_checked(
        self,
        seeds: list[int],
        *,
        max_iterations: int = 0,
        max_mmff_iters: int = 200,
        repair_mmff_iters: int = 0,
        corrected_gradient: bool = False,
        fused_distances: bool = False,
    ) -> AioSeedMmffReport:
        """Return seed-ordered checked MMFF outcomes and the best converged index."""
        ...

    def etkdg_v4_aio_embed_seeds_mmff_continued(
        self,
        seeds: list[int],
        *,
        max_iterations: int = 0,
        max_mmff_iters: int = 200,
        continuation_mmff_iters: int = 200,
        repair_mmff_iters: int = 0,
        corrected_gradient: bool = False,
        fused_distances: bool = False,
    ) -> AioMmffContinuation:
        """Embed once, continue unfinished MMFF minima, and return both reports."""
        ...

    def rdkit_embed(
        self,
        *,
        random_seed: int = 42,
        max_iterations: int = 0,
        use_exp_torsion_angle_prefs: bool = True,
        use_basic_knowledge: bool = True,
        et_version: int = 2,
        use_small_ring_torsions: bool = False,
        use_macrocycle_torsions: bool = True,
        use_macrocycle_14_config: bool = True,
        enforce_chirality: bool = True,
        ignore_smoothing_failures: bool = False,
        use_random_coords: bool = False,
        box_size_mult: float = 2.0,
        rand_neg_eig: bool = True,
        optimizer_force_tol: float = 1e-3,
        basin_thresh: float = 5.0,
        timeout: int = 0,
        enable_sequential_random_seeds: bool = False,
        track_failures: bool = False,
        bounds_matrix: Sequence[Sequence[float]] | None = None,
        bounds_mat_force_scaling: float = 1.0,
        cpci: dict[tuple[int, int], float] | None = None,
    ) -> list[list[float]] | tuple[list[list[float]] | None, dict[str, int]]:
        """RDKit-compatible seeded embedding on an explicit-hydrogen molecule.
        Coordinates may vary across builds and platforms. ``et_version=4``
        uses sequential Gaussian torsions; it is not the all-in-one ETKDGv4 preset.
        The remaining keywords are RDKit ``EmbedParameters`` fields.
        Raises ``RuntimeError`` when embedding fails and ``ValueError`` for
        unsupported inputs; with ``track_failures=True`` returns
        ``(coords or None, failure counts by EmbedFailureCauses name)``."""
        ...

    def etkdg_embed_corrected(
        self, random_seed: int = 42, max_iterations: int = 0, et_version: int = 2,
    ) -> list[list[float]]:
        """Seeded corrected-gradient embedding; version 4 is sequential."""
        ...

    def etkdg_embed_corrected_relaxed_ring_nitrogen(
        self, random_seed: int = 42, max_iterations: int = 0, et_version: int = 2,
    ) -> list[list[float]]:
        """Experimental widened fused beta-lactam nitrogen bounds; one component only.

        This heuristic can change coordinates and does not guarantee geometry or stereo.
        """
        ...

    def etkdg_embed_corrected_retry(
        self, random_seed: int = 42, max_iterations: int = 0, et_version: int = 2,
        max_seeds: int = 2,
    ) -> _CorrectedEmbeddingResult | None:
        """Try up to 16 seeds and report the actual seed and attempt count."""
        ...

    def etkdg_embed_corrected_checked(
        self, random_seed: int = 42, max_iterations: int = 0, et_version: int = 2,
        max_seeds: int = 2,
    ) -> _CheckedCorrectedEmbeddingResult:
        """Return a screened conformer or exhaustion and rejection counts."""
        ...

    def rdkit_embed_multiple_confs(
        self,
        num_confs: int,
        *,
        random_seed: int = 42,
        max_iterations: int = 0,
        use_exp_torsion_angle_prefs: bool = True,
        use_basic_knowledge: bool = True,
        et_version: int = 2,
        use_small_ring_torsions: bool = False,
        use_macrocycle_torsions: bool = True,
        use_macrocycle_14_config: bool = True,
        enforce_chirality: bool = True,
        ignore_smoothing_failures: bool = False,
        prune_rms_thresh: float = -1.0,
        use_symmetry_for_pruning: bool = True,
        use_random_coords: bool = False,
        box_size_mult: float = 2.0,
        rand_neg_eig: bool = True,
        optimizer_force_tol: float = 1e-3,
        basin_thresh: float = 5.0,
        timeout: int = 0,
        enable_sequential_random_seeds: bool = False,
        track_failures: bool = False,
        bounds_matrix: Sequence[Sequence[float]] | None = None,
        bounds_mat_force_scaling: float = 1.0,
        cpci: dict[tuple[int, int], float] | None = None,
    ) -> list[list[list[float]]] | tuple[list[list[list[float]]], dict[str, int]]:
        """RDKit 2026.09.3's ``AllChem.EmbedMultipleConfs`` with ETKDGv3
        defaults on this explicit-hydrogen molecule. Failed attempts are
        omitted; reusable setup is shared across conformers. Seed zero uses
        attempts 0, 2, 3, ... to fix RDKit #9738 while preserving the first
        single-conformer result. Positive seeds retain their existing schedule.
        Different seeds do not guarantee different shapes. A positive
        ``prune_rms_thresh`` drops conformers within that heavy-atom RMS of an
        earlier kept one, as RDKit's ``pruneRmsThresh``."""
        ...

    def rdkit_prune_conformers_by_rms(
        self,
        conformers: list[list[list[float]]],
        threshold: float,
        *,
        use_symmetry: bool = True,
    ) -> list[int]:
        """Indices kept by RDKit's ``pruneRmsThresh`` rule, in input order."""
        ...

    def rdkit_embed_with_coord_map(
        self,
        coord_map: dict[int, tuple[float, float, float]],
        *,
        random_seed: int = 42,
        max_iterations: int = 0,
        enforce_chirality: bool = True,
        ignore_smoothing_failures: bool = False,
    ) -> list[list[float]]:
        """RDKit's ``EmbedMolecule(mh, coordMap=...)``: ETKDGv3 coordinates in
        which mapped atoms keep their pairwise distances. Not superimposed on
        the map. Several fragments raise ``ValueError``."""
        ...

    def rdkit_embed_multiple_confs_with_coord_map(
        self,
        num_confs: int,
        coord_map: dict[int, tuple[float, float, float]],
        *,
        random_seed: int = 42,
        max_iterations: int = 0,
        enforce_chirality: bool = True,
        ignore_smoothing_failures: bool = False,
    ) -> list[list[list[float]]]:
        """RDKit's ``EmbedMultipleConfs(mh, num_confs, coordMap=...)``."""
        ...

    def rdkit_constrained_embed(
        self,
        coord_map: dict[int, tuple[float, float, float]],
        *,
        use_tethers: bool = True,
        random_seed: int = 2342,
        max_iterations: int = 0,
    ) -> tuple[list[list[float]], float]:
        """RDKit's ``AllChem.ConstrainedEmbed``: embed with ``coord_map``,
        superimpose on the targets, UFF clean-up, superimpose again. Returns
        ``(coords, rms)``. Raises ``ValueError`` when any atom lacks UFF
        parameters rather than minimizing a partial force field."""
        ...

    def rdkit_embed_multiple_confs_mmff(
        self,
        num_confs: int,
        *,
        random_seed: int = 42,
        max_iterations: int = 0,
        max_mmff_iters: int = 200,
        retry_mmff_iters: int = 0,
        retry_candidates: int = 0,
        use_exp_torsion_angle_prefs: bool = True,
        use_basic_knowledge: bool = True,
        et_version: int = 2,
        use_small_ring_torsions: bool = False,
        use_macrocycle_torsions: bool = True,
        use_macrocycle_14_config: bool = True,
        enforce_chirality: bool = True,
        ignore_smoothing_failures: bool = False,
    ) -> list[tuple[int, float, list[list[float]]]]:
        """Generate an ETKDG ensemble and optimize every conformer with
        RDKit-compatible MMFF94. When both retry options are positive, the
        lowest-energy non-converged candidates receive that many additional
        MMFF iterations. Returns ``(status, energy, coords)`` tuples in
        deterministic candidate order."""
        ...

    def rdkit_embed_multiple_confs_mmff_diagnostics(
        self,
        num_confs: int,
        *,
        random_seed: int = 42,
        max_iterations: int = 0,
        max_mmff_iters: int = 200,
        use_exp_torsion_angle_prefs: bool = True,
        use_basic_knowledge: bool = True,
        et_version: int = 2,
        use_small_ring_torsions: bool = False,
        use_macrocycle_torsions: bool = True,
        use_macrocycle_14_config: bool = True,
        enforce_chirality: bool = True,
        ignore_smoothing_failures: bool = False,
    ) -> list[tuple[int, float, int, float | None, list[list[float]]]]:
        """Generate and MMFF94-optimize an ETKDG ensemble, returning
        ``(status, energy, iterations, gradient_test, coords)`` without an
        extra force-field evaluation."""
        ...

    def etkdg_embed_multiple_confs_mmff_corrected(
        self,
        num_confs: int,
        *,
        random_seed: int = 42,
        max_iterations: int = 0,
        et_version: int = 2,
        max_mmff_iters: int = 200,
        repair_mmff_iters: int = 0,
        mmff_unavailable: Literal["coordinates", "error"] = "coordinates",
    ) -> list[tuple[int, float, list[list[float]]]]:
        """Generate one corrected-gradient ensemble and optimize it with MMFF94.

        Version 4 uses sequential Gaussian torsions, not all-in-one ETKDGv4.

        A status of 0 also requires a finite final gradient with every
        component at most 0.01 kcal/mol/angstrom in magnitude. Returned
        energies are evaluated at the returned coordinates using the prepared
        MMFF field, requiring an additional energy evaluation. Other
        conformers retain a nonzero minimization status. A positive
        ``repair_mmff_iters`` permits that many additional iterations to
        repair a near-linear three-coordinate nitrogen or supported aromatic
        carbon geometry.

        If MMFF94 cannot be set up (for example an untyped Co, B, Hg or Zn
        atom), the default ``mmff_unavailable="coordinates"`` returns the
        stereo-checked embedded coordinates unoptimized, with status ``-1``
        and ``nan`` energy, and emits a ``RuntimeWarning`` naming the
        force-field error. ``mmff_unavailable="error"`` raises ``ValueError``
        as before 1.2.8. Status ``-1`` alone does not say why: a minimizer
        line-search failure also returns ``-1`` (with a finite energy). Use
        :meth:`etkdg_embed_multiple_confs_mmff_corrected_report` to get a
        named outcome per conformer.
        """
        ...

    def optimize_embedded_mmff_checked_report(
        self,
        conformers: list[list[list[float]]],
        *,
        max_mmff_iters: int = 200,
        repair_mmff_iters: int = 0,
    ) -> CheckedEnsembleReport:
        """Minimize existing atom-ordered conformers with named outcomes.

        Input shape and finiteness are checked. Enhanced, allene and other
        non-tetrahedral stereo raise ValueError. A returned conformer is not
        necessarily a converged MMFF minimum; inspect each row's outcome.
        """
        ...

    def etkdg_embed_multiple_confs_mmff_corrected_report(
        self,
        num_confs: int,
        *,
        random_seed: int = 42,
        max_iterations: int = 0,
        et_version: int = 2,
        max_mmff_iters: int = 200,
        repair_mmff_iters: int = 0,
    ) -> CheckedEnsembleReport:
        """Same ensemble as :meth:`etkdg_embed_multiple_confs_mmff_corrected`,
        with a named ``outcome`` per conformer and no warning or exception
        when MMFF94 cannot be set up.

        ``outcome`` is ``"converged"`` (status 0, an MMFF94 minimum),
        ``"not_converged"`` (status 1, minimized but not confirmed),
        ``"line_search_failed"`` (status -1 with an energy),
        ``"embedded_retained"`` (status 1, minimization broke declared stereo
        so the embedded coordinates are kept; energy evaluated there) or
        ``"mmff_unavailable"`` (status -1, MMFF94 setup failed; ``energy`` is
        ``None``). ``minimized`` is true only for the first three.
        """
        ...

    def etkdg_embed_multiple_confs_mixed_checked_report(
        self,
        num_confs: int,
        *,
        random_seed: int = 42,
        max_iterations: int = 0,
        max_mmff_iters: int = 200,
        repair_mmff_iters: int = 0,
    ) -> CheckedEnsembleReport:
        """Mixed checked ensemble with a named ``outcome`` per conformer; see
        :meth:`etkdg_embed_multiple_confs_mmff_corrected_report`."""
        ...

    def etkdg_embed_multiple_confs_mmff_compatible_checked(
        self,
        num_confs: int,
        *,
        random_seed: int = 42,
        max_iterations: int = 0,
        max_mmff_iters: int = 200,
        repair_mmff_iters: int = 0,
    ) -> list[tuple[int, float, list[list[float]]]]:
        """Generate an ensemble with the compatibility gradient and stereo checks."""
        ...

    def etkdg_embed_multiple_confs_mixed_checked_diagnostics(
        self,
        num_confs: int,
        *,
        random_seed: int = 42,
        max_iterations: int = 0,
        max_mmff_iters: int = 200,
        repair_mmff_iters: int = 0,
    ) -> tuple[list[tuple[int, float | None, list[list[float]], str | None]], int,
               str | None, int | None, int | None, int | None]:
        """Deprecated: use ``etkdg_embed_multiple_confs_mixed_checked_report``.

        Return conformers and MMFF-fallback stereo rejection counts."""
        ...

    def etkdg_embed_multiple_confs_mixed_checked_with_fallback(
        self,
        num_confs: int,
        *,
        random_seed: int = 42,
        max_iterations: int = 0,
        max_mmff_iters: int = 200,
        repair_mmff_iters: int = 0,
    ) -> list[tuple[int, float | None, list[list[float]], str | None]]:
        """Deprecated: use ``etkdg_embed_multiple_confs_mixed_checked_report``.

        Return checked coordinates even when MMFF setup fails."""
        ...

    def etkdg_embed_multiple_confs_mmff_mixed_checked(
        self,
        num_confs: int,
        *,
        random_seed: int = 42,
        max_iterations: int = 0,
        max_mmff_iters: int = 200,
        repair_mmff_iters: int = 0,
    ) -> list[tuple[int, float, list[list[float]]]]:
        """Split one checked ensemble between compatibility and corrected gradients."""
        ...

    def etkdg_embed_multiple_confs_mmff_corrected_fallback(
        self,
        num_confs: int,
        *,
        random_seed: int = 42,
        max_iterations: int = 0,
        max_mmff_iters: int = 200,
        repair_mmff_iters: int = 0,
    ) -> list[tuple[int, float, list[list[float]]]]:
        """Use the stereo-checked corrected ensemble, or retry with the
        compatibility gradient if it returns no usable candidates. The retry
        may double the embedding and optimization work."""
        ...

    def compact_conformer_ensemble(
        self,
        max_conformers: int = 10,
        *,
        candidates: int = 50,
        rms_threshold: float = 1.0,
        random_seed: int = 42,
        max_iters: int = 500,
        energy_window: float | None = None,
        dielectric: Literal["constant", "distance"] = "constant",
        dielectric_constant: float | None = None,
        first: Literal["energy", "basin"] = "energy",
    ) -> dict[str, Any]:
        """Embed ``candidates`` RDKit-compatible ETKDGv3 conformers, minimize
        them with MMFF94 (UFF when MMFF94 cannot type the molecule) and return
        at most ``max_conformers`` distinct ones: converged first, by
        increasing energy, skipping any within ``rms_threshold`` Å
        (symmetry-aware heavy-atom RMSD) of one already kept.
        ``energy_window`` drops conformers more than that many kcal/mol above
        the lowest converged energy. Call on ``add_hydrogens()`` output.
        Returns ``{"conformers": [{"coordinates", "energy", "converged",
        "candidate_index"}], "embedded": int, "force_field": "MMFF94" | "UFF" | "NOT_EVALUATED"}``.
        A low energy does not promise an experimental pose.
        ``dielectric="distance"`` minimizes and ranks with MMFF94's
        distance-dependent dielectric (RDKit ``SetMMFFDielectricModel(2)``;
        ``dielectric_constant`` defaults to 4.0 there, 1.0 for ``"constant"``),
        which on recently released PDB ligands put the first conformers closer
        to crystal poses. Energies use the chosen model.
        ``first="basin"`` returns the same conformers as ``first="energy"``
        but moves to the front the one standing for the largest
        Boltzmann-weighted neighbourhood (kT 1 kcal/mol, 1 Å RMSD); the rest
        keep energy order."""
        ...

    def pose_accuracy_conformers(self, *, random_seed: int = 42) -> dict[str, Any]:
        """Preset for poses close to crystal structures: exactly
        ``compact_conformer_ensemble(10, dielectric="distance", random_seed=random_seed)``.
        Opt-in; other defaults stay RDKit-compatible. Call on ``add_hydrogens()`` output."""
        ...

    def compact_conformer_ensemble_with_fill(
        self,
        max_conformers: int = 10,
        *,
        candidates: int = 50,
        rms_threshold: float = 1.0,
        fill_rms_threshold: float = 0.5,
        random_seed: int = 42,
        max_iters: int = 500,
        energy_window: float | None = None,
        dielectric: Literal["constant", "distance"] = "constant",
        dielectric_constant: float | None = None,
    ) -> dict[str, Any]:
        """Preserve the ordinary compact output, then fill spare slots at a
        smaller RMS threshold. ``primary_count`` marks the original prefix.
        Supplemental entries meet only ``fill_rms_threshold``. This does not
        certify stereochemistry or physical conformer quality."""
        ...

    def etkdg_embed_multiple_confs_mmff_best_gradient(
        self,
        num_confs: int,
        *,
        random_seed: int = 42,
        max_iterations: int = 0,
        max_mmff_iters: int = 200,
        retry_max_iters: int = 0,
        retry_candidates: int = 0,
        diversity_rmsd: float = 0.0,
        gradient_tolerance: float | None = None,
    ) -> list[tuple[int, float, list[list[float]]]]:
        """Keep the lowest-energy candidate, then converged conformers from
        ETKDG/MMFF94 runs. The second uses the corrected gradient when
        relevant; otherwise up to three additional runs use new seeds. The
        fourth batch runs only when the third improves the best energy by
        more than 0.01 kcal/mol. Candidate energies are evaluated at their
        returned coordinates, requiring an extra energy evaluation. Uses up
        to four times the candidate work
        and up to three optional MMFF retries. An explicit retry budget
        additionally continues up to retry_candidates unfinished conformers;
        improved but unfinished results keep their status. Output order stays
        unchanged, so the lowest energy may no longer be first. New retries
        pass the declared-stereo check; unchanged initial results are not checked.
        A positive diversity_rmsd prefers separated fixed-index heavy-atom
        geometries, filling unused slots with near-duplicates. This does not
        account for atom symmetry, and retries can converge to the same basin.
        An explicit gradient_tolerance demotes status-0 conformers whose
        fresh MMFF gradient exceeds it (in kcal/mol/Å), before and after retries.
        Candidate batches are also checked before ranking; the lowest-energy
        finite candidate is retained even when unfinished.
        """
        ...

    def etkdg_embed_multiple_confs_mmff_torsion_search(
        self,
        num_confs: int,
        *,
        random_seed: int = 42,
        max_iterations: int = 0,
        max_mmff_iters: int = 200,
        candidate_confs: int | None = None,
        gradient_tolerance: float | None = None,
    ) -> list[tuple[int, float, list[list[float]]]]:
        """Extend the quality ensemble with bounded, stereo-checked
        rotatable-bond moves and MMFF94 minimizations. A larger
        ``candidate_confs`` searches more ETKDG seeds while returning at most
        ``num_confs`` optimized conformers. When it exceeds ``num_confs``,
        both the original-size and larger searches run, preserving the
        original search's lowest finite-energy candidate at additional cost.
        ``gradient_tolerance`` checks status-0 candidates before selection
        and torsion trials using a fresh MMFF gradient in kcal/mol/Å.
        Checked mode rejects molecules with enhanced stereo groups.
        """
        ...

    def rdkit_embed_multiple_confs_mmff_gradient_rescue(
        self,
        num_confs: int,
        *,
        random_seed: int = 42,
        max_iterations: int = 0,
        max_mmff_iters: int = 200,
        retry_mmff_iters: int = 100,
        retry_candidates: int = 1,
        minimum_gradient_test: float = 0.05,
        use_exp_torsion_angle_prefs: bool = True,
        use_basic_knowledge: bool = True,
        et_version: int = 2,
        use_small_ring_torsions: bool = False,
        use_macrocycle_torsions: bool = True,
        use_macrocycle_14_config: bool = True,
        enforce_chirality: bool = True,
        ignore_smoothing_failures: bool = False,
    ) -> list[tuple[int, float, list[list[float]]]]:
        """Generate and MMFF94-optimize an ETKDG ensemble, retrying only
        high-gradient candidates when no initial conformer converged."""
        ...

    def rdkit_alkene_path_stereo(self, path: Sequence[int]) -> Optional[Literal["cis", "trans"]]:
        """Return 'cis', 'trans' or None for a real four-atom alkene path.

        Reversing the path preserves the relation. Declared stereo only;
        invalid paths raise ValueError. Pass exactly four atom indices.
        """
        ...

    def rdkit_bounds_matrix(
        self,
        *,
        set15bounds: bool = True,
        do_triangle_smoothing: bool = True,
        use_macrocycle_14_config: bool = False,
    ) -> list[list[float]]:
        """``rdDistGeom.GetMoleculeBoundsMatrix`` (RDKit 2026.09.3,
        ``scaleVDW=False``) for the explicit-hydrogen molecule: upper bounds
        above the diagonal, lower bounds below. Raises ``ValueError`` for
        unsupported inputs."""
        ...

    def rdkit_cx_smiles(
        self,
        *,
        isomeric: bool = True,
        kekule: bool = False,
        canonical: bool = True,
        all_bonds_explicit: bool = False,
        all_hs_explicit: bool = False,
        rooted_at_atom: int | None = None,
    ) -> str:
        """``Chem.MolToCXSmiles(m, params)`` (RDKit 2026.03.1, all fields)
        for the molecule RDKit reads from the same SMILES."""
        ...
    def rdkit_random_smiles(
        self,
        n: int,
        random_seed: int = 0,
        *,
        isomeric: bool = True,
        kekule: bool = False,
        all_bonds_explicit: bool = False,
        all_hs_explicit: bool = False,
    ) -> list[str]:
        """``Chem.MolToRandomSmilesVect(m, n, randomSeed, ...)`` (RDKit
        2026.03.1), bit for bit."""
        ...
    def rdkit_fragment_smiles(
        self,
        atoms: list[int],
        bonds: list[int] | None = None,
        isomeric: bool = True,
        kekule: bool = False,
        canonical: bool = True,
        all_bonds_explicit: bool = False,
        all_hs_explicit: bool = False,
        rooted_at_atom: int | None = None,
    ) -> str:
        """``Chem.MolFragmentToSmiles(m, atomsToUse, bondsToUse, ...)``
        (RDKit 2026.03.1) in RDKit's atom and bond numbering."""
        ...
    def rdkit_paths_of_length(self, length: int, *, use_bonds: bool = True, use_hs: bool = False, rooted_at_atom: Optional[int] = None, only_shortest_paths: bool = False, max_visits: int = 1_000_000, max_frontier: int = 100_000, max_results: int = 100_000, max_path_indices: int = 1_000_000) -> list[list[int]]:
        """Ordered RDKit paths in sanitized atom/bond numbering; budget exhaustion raises ValueError."""
        ...
    def rdkit_subgraphs_of_length(self, length: int, *, use_hs: bool = False, rooted_at_atom: Optional[int] = None) -> list[list[int]]:
        """RDKit FindAllSubgraphsOfLengthN (bond indices of the sanitized RDKit model)."""
        ...
    def rdkit_unique_subgraphs_of_length(self, length: int, *, use_hs: bool = False, use_bo: bool = True, rooted_at_atom: Optional[int] = None) -> list[list[int]]:
        """RDKit FindUniqueSubgraphsOfLengthN."""
        ...
    def rdkit_canonical_rank_atoms(self, *, break_ties: bool = True, include_chirality: bool = True, include_isotopes: bool = True) -> list[int]:
        """RDKit CanonicalRankAtoms; ``break_ties=False`` gives symmetry classes."""
        ...

    def rdkit_atom_environment(self, radius: int, rooted_at_atom: int, *, use_hs: bool = False, enforce_size: bool = True, max_visits: int = 1_000_000, max_frontier: int = 100_000) -> dict[str, Any]:
        """RDKit ordered bond environment and minimum atom distances in sanitized numbering."""
        ...
    def rdkit_adjacency_matrix(
        self, use_bo: bool = False, *, empty_value: int = 0
    ) -> list[list[float]]:
        """RDKit GetAdjacencyMatrix with emptyVal=0; weighted dative entries are asymmetric."""
        ...
    def rdkit_shortest_path(self, start: int, end: int) -> list[int]:
        """RDKit GetShortestPath in sanitized atom order; disconnected returns []."""
        ...
    def rdkit_distance_matrix(
        self, use_bo: bool = False, use_atom_wts: bool = False
    ) -> list[list[float]]:
        """``Chem.GetDistanceMatrix(m, useBO, useAtomWts)`` (RDKit 2026.03.1)."""
        ...
    def rdkit_distance_matrix_3d(
        self, coords: list[list[float]], use_atom_wts: bool = False
    ) -> list[list[float]]:
        """``Chem.Get3DDistanceMatrix(m, useAtomWts)`` for ``coords``."""
        ...
    def rdkit_distance_matrix_3d_checked(
        self, coords: list[list[float]], use_atom_wts: bool = False
    ) -> list[list[float]]:
        """Bounded finite 3D matrix with a scaled norm fallback for extreme distances."""
        ...
    def rdkit_all_conformer_best_rms(
        self,
        conformers: list[list[list[float]]],
        max_matches: int = 1_000_000,
        symmetrize_conjugated_terminal_groups: bool = True,
        weights: list[float] | None = None,
    ) -> list[float]:
        """RDKit ``GetAllConformerBestRMS`` in ``(1,0), (2,0), (2,1), ...`` order."""
        ...
    def cluster_conformers_by_rms_symmetric(
        self,
        conformers: list[list[list[float]]],
        rmsd_threshold: float = 0.5,
    ) -> list[int]:
        """Greedy symmetry-aware RMSD clusters; returns leader input indices."""
        ...
    def rdkit_all_conformer_best_rms_to_reference(
        self,
        reference: Mol,
        probe_conformers: list[list[list[float]]],
        reference_conformers: list[list[list[float]]],
        max_matches: int = 1_000_000,
        symmetrize_conjugated_terminal_groups: bool = True,
        weights: list[float] | None = None,
    ) -> list[float]:
        """RDKit 2026.09.1 ``GetAllConformerBestRMSToRef`` in reference-major order."""
        ...
    def rdkit_morgan_sparse_counts(
        self, radius: int = 2, include_chirality: bool = False
    ) -> dict[int, int]:
        """``GetMorganGenerator(radius).GetSparseCountFingerprint(m)`` elements."""
        ...
    def rdkit_atom_pair_config_detail(
        self,
        *,
        nbits: int = 2048,
        min_distance: int = 1,
        max_distance: int = 30,
        include_chirality: bool = False,
        count_simulation: bool = True,
        count_bounds: Sequence[int] | None = None,
    ) -> tuple[bytes, dict[int, int], dict[int, int]]:
        """Return packed bits, folded counts and unhashed counts for 2D Atom Pair."""
        ...

    def rdkit_atom_pair_sparse_counts(self) -> dict[int, int]:
        """``GetAtomPairGenerator().GetSparseCountFingerprint(m)`` elements."""
        ...
    def rdkit_torsion_config_detail(
        self,
        *,
        atom_count: int = 4,
        nbits: int = 2048,
        only_shortest_paths: bool = False,
        include_chirality: bool = False,
        count_simulation: bool = True,
        count_bounds: Sequence[int] | None = None,
    ) -> tuple[bytes, dict[int, int], dict[int, int]]:
        """Return packed bits, folded counts and unhashed Topological Torsion counts."""
        ...

    def rdkit_torsion_sparse_counts(self) -> dict[int, int]:
        """``GetTopologicalTorsionGenerator().GetSparseCountFingerprint(m)`` elements."""
        ...
    def invariant_torsion_sparse_counts(self) -> dict[int, int]:
        """Sparse torsions with atom-order-independent triangle closures."""
        ...
    def rdkit_legacy_torsion_counts(self) -> dict[int, int]:
        """``rdMolDescriptors.GetTopologicalTorsionFingerprint(m)`` elements."""
        ...
    def rdkit_atom_code(self, atom_index: int, branch_subtract: int = 0) -> int:
        """Return the RDKit atom-pair atom code for one atom.

        ``branch_subtract`` is normally 0 for atom-pair diagnostics, 1 for a
        torsion endpoint, and 2 for an interior path atom.
        """
        ...
    def rdkit_topological_torsion_path_code(self, path: list[int]) -> int:
        """Pack a one-to-seven-atom path into RDKit's legacy torsion code.

        The path and its reverse return the same code. Invalid indices raise
        ``ValueError``.
        """
        ...
    def rdkit_chemistry_problems(self) -> list[tuple[str, list[int]]]:
        """``Chem.DetectChemistryProblems(Chem.MolFromSmiles(s))`` (sanitized)."""
        ...
    def rdkit_num_atoms(self) -> int:
        """``Chem.MolFromSmiles(s).GetNumAtoms()``."""
        ...
    def rdkit_canonical_tautomer(self) -> str:
        """``Chem.MolToSmiles(rdMolStandardize.TautomerEnumerator().Canonicalize(m))``
        (RDKit 2026.03.1, default parameters) for the molecule RDKit reads
        from the same SMILES. Raises ``ValueError`` for unsupported inputs."""
        ...

    def _rdkit_tautomers_controlled(
        self, max_tautomers: int, max_transforms: int,
        callback: Callable[[int, tuple[str, ...]], bool],
    ) -> tuple[list[str], list[str], str]: ...
    def rdkit_tautomers(self) -> list[str]:
        """``sorted(Chem.MolToSmiles(t) for t in
        rdMolStandardize.TautomerEnumerator().Enumerate(m))`` (RDKit
        2026.03.1, default parameters). Raises ``ValueError`` for unsupported
        inputs."""
        ...

    def rdkit_tautomer_status(self) -> str:
        """``TautomerEnumeratorResult.status`` of RDKit's enumeration:
        ``"Completed"``, ``"MaxTautomersReached"``,
        ``"MaxTransformsReached"`` or ``"Canceled"``."""
        ...

    def rdkit_tautomer_score(self) -> int:
        """``rdMolStandardize.TautomerEnumerator.ScoreTautomer(m)`` (RDKit
        2026.03.1). Raises ``ValueError`` for unsupported inputs."""
        ...

    def rdkit_mol_hash(self, function: str, use_cx_smiles: bool = False) -> str:
        """``rdMolHash.MolHash(m, function, useCXSmiles)`` (RDKit 2026.03.1)
        for the molecule RDKit reads from the same SMILES. ``function`` is a
        ``rdMolHash.HashFunction`` member name (case-insensitive), e.g.
        ``"ExtendedMurcko"``, ``"HetAtomTautomer"`` or ``"MolFormula"``.
        Raises ``ValueError`` for unknown names, unsupported inputs and
        molecules RDKit's sanitization rejects."""
        ...

    def rdkit_2d_coords(self) -> list[list[float]]:
        """RDKit 2026.03.1's default 2D depiction, bit for bit: the
        coordinates ``rdDepictor.Compute2DCoords(Chem.MolFromSmiles(s))``
        gives, one ``[x, y]`` per atom in RDKit's atom order. Raises
        ``ValueError`` like :attr:`rdkit_smiles`."""
        ...

    def rdkit_mol_block_2d(self, strict: bool = False) -> str:
        """``Chem.MolToMolBlock(m)`` after ``rdDepictor.Compute2DCoords(m)``
        for ``m = Chem.MolFromSmiles(s)`` (V2000, or V3000 where RDKit
        switches to it). Raises ``ValueError`` like :attr:`rdkit_smiles`.

        A MOL block cannot hold square-planar, trigonal-bipyramidal or
        octahedral stereo; such centres are named in a
        :class:`StereoLossWarning` (``strict=True`` raises ``ValueError``)."""
        ...

    def smiles_with_atom_order(self) -> tuple[str, list[int]]:
        """Canonical SMILES and ``order``: ``order[k]`` is the index of the
        ``k``-th atom written (its index after re-parsing the string)."""
        ...

    def smiles_rooted_checked(self, rooted_at_atom: int) -> tuple[str, list[int]]:
        """Non-canonical rooted SMILES and order[parsed_index] = original_index.

        Up to 256 atoms. Requires recorded four-ligand tetrahedral frames;
        rejects missing/invalid frames, other stereo classes, enhanced groups
        and zero/query bonds. Raises ValueError on refusal; does not mutate Mol.
        """
        ...

    @property
    def formula(self) -> str:
        """Molecular formula in Hill notation (C first, H second, then alphabetical)."""
        ...

    @property
    def formula_with_isotopes(self) -> str:
        """Total isotope-separated formula including H and net charge.

        C/H element families precede alphabetical symbols; within a family,
        unspecified atoms precede numeric isotope labels. D/T use [2H]/[3H].
        Isotope positions, atom maps, stereo and radical state are not encoded.
        """
        ...

    @property
    def heavy_atoms(self) -> int:
        """Number of heavy atoms (does not count implicit H)."""
        ...

    @property
    def approximate_inchi(self) -> str:
        """Non-standard InChI-like string (``InChI=1/``). Use ``standard_inchi`` for database lookup."""
        ...

    @property
    def approximate_inchikey(self) -> str:
        """Non-standard InChIKey-shaped identifier. Use ``standard_inchikey`` for database lookup."""
        ...

    @property
    def inchi(self) -> str:
        """Deprecated name of ``approximate_inchi``; emits ``DeprecationWarning``."""
        ...

    @property
    def inchikey(self) -> str:
        """Deprecated name of ``approximate_inchikey``; emits ``DeprecationWarning``."""
        ...

    @property
    def standard_inchi(self) -> str:
        """Standard IUPAC InChI string via the vendored InChI C library (v1.07.5).
        Requires the ``native-inchi`` Cargo feature. Raises ``RuntimeError`` on failure."""
        ...

    @property
    def standard_inchi_rdkit_hydrogen_model(self) -> str:
        """Standard InChI after RDKit-compatible SMILES hydrogen suppression.

        Intended for molecules parsed from SMILES; other sanitization parity is
        not guaranteed. Requires ``native-inchi`` and raises ``RuntimeError`` on failure.
        """
        ...

    @property
    def standard_inchi_rdkit_smiles_model(self) -> str:
        """Standard InChI from the sanitized RDKit-compatible SMILES model.

        This opt-in profile may change hydrogen and aromatic-bond treatment.
        Enhanced stereo groups, atropisomers, and allene stereo are not preserved.
        Requires ``native-inchi`` and raises ``RuntimeError`` on failure.
        """
        ...

    @property
    def standard_inchikey_rdkit_smiles_model(self) -> str:
        """Standard InChIKey from the sanitized RDKit-compatible SMILES model.

        Requires ``native-inchi`` and raises ``RuntimeError`` on failure.
        """
        ...

    @property
    def standard_inchikey_rdkit_hydrogen_model(self) -> str:
        """Standard InChIKey of the RDKit-compatible SMILES hydrogen model.

        Requires ``native-inchi`` and raises ``RuntimeError`` on failure.
        """
        ...

    @property
    def standard_inchikey(self) -> str:
        """Standard IUPAC InChIKey (27 characters) via the vendored InChI C library.
        Requires the ``native-inchi`` Cargo feature. Raises ``RuntimeError`` on failure."""
        ...

    @property
    def iupac_name(self) -> str:
        """IUPAC systematic name. Returns an empty string for unsupported structures."""
        ...

    def iupac_name_stereo(self) -> str:
        """IUPAC name with CIP stereo prefix (e.g. ``"(R)-butan-2-ol"``, ``"(E)-but-2-ene"``).

        Returns an empty string for structures outside the IUPAC naming scope.
        """
        ...

    def random_smiles(self, seed: int) -> str:
        """Generate a random (non-canonical) SMILES string.

        ``seed`` controls the atom traversal order deterministically.
        Useful for ML data augmentation (SMILES enumeration).

        Example::

            smi = mol.random_smiles(42)   # e.g. "OCC" for ethanol
        """
        ...

    def random_smiles_n(self, n: int, seed: int = 0) -> list[str]:
        """Generate up to ``n`` unique random SMILES strings.

        Example::

            variants = mol.random_smiles_n(n=5, seed=42)
        """
        ...

    def are_atoms_equivalent(self, a: int, b: int) -> bool:
        """Return ``True`` if atoms ``a`` and ``b`` are symmetry-equivalent (same Morgan rank).

        Example::

            assert mol.are_atoms_equivalent(0, 1)  # in benzene all C are equivalent
        """
        ...

    def _fragment_single_bonds_checked(
        self, bonds: list[int], labels: Optional[list[tuple[int, int]]],
    ) -> tuple[Mol, list[int], list[tuple[int, int, int, int]]]: ...

    def _replace_core_checked(
        self, core: Mol, matching: list[int],
    ) -> tuple[Mol, list[Optional[int]], list[tuple[int, int, int, int, int, int]]]: ...

    @property
    def recap_breakable_bond_count(self) -> int:
        """Number of RECAP-breakable bonds (C–N, C–O, C–S single bonds)."""
        ...

    def to_pdbqt(
        self,
        coords: list[tuple[float, float, float]],
        charges: list[float],
        name: str = "LIG",
    ) -> str:
        """Write molecule to AutoDock PDBQT format (rigid body, no torsion tree).

        Use ``write_pdbqt_checked`` for exact counts and checked fixed widths.

        Args:
            coords: list of (x, y, z) tuples in Å, one per atom of this molecule.
            charges: partial charges (float), one per atom. For docking, call
                     this on the explicit-hydrogen molecule
                     (``rdkit_add_hydrogens()``) with its :meth:`gasteiger_charges`,
                     so polar hydrogens are written as ``HD`` donors.
            name: ligand name in the REMARK header (e.g. ``"LIG"``).

        Returns:
            str: PDBQT-format string.
        """
        ...

    def minimize_uff(
        self,
        coords: list[list[float]],
        max_iter: int = 500,
    ) -> dict[str, object]:
        """Minimise geometry using the Universal Force Field (UFF, Rappé 1992).

        UFF covers all elements including metals, unlike MMFF94 which is limited
        to common organic/heteroatoms.

        Args:
            coords: list of ``[x, y, z]`` lists (Å) — initial 3D coordinates.
            max_iter: maximum steepest-descent iterations.

        Returns:
            dict with keys ``coords`` (list[list[float]]), ``energy`` (float,
            kcal/mol), ``iterations`` (int), ``converged`` (bool), ``sound``
            (bool — all-finite coordinates and no bond stretched past a sane
            covalent-bond length; independent of ``converged``, check this
            before trusting a result).
        """
        ...

    def to_cdxml(
        self, coords: list[list[float]] | None = None, *, preserve_wedges: bool = False
    ) -> str:
        """Write CDXML; preserve_wedges requires the original Y-down coordinates."""
        ...

    def to_mol_block(self, strict: bool = False) -> str:
        """Serialize to MDL MOL V2000 format with 2D coordinates.

        Equivalent to RDKit's ``Chem.MolToMolBlock(mol)``: every molecule is
        written on a 2D layout in Å (1.5 Å bonds), as in RDKit's block and
        :meth:`depict_data`. A molecule with
        stereo is written on a 2D layout with one wedge or hash per
        tetrahedral centre and E/Z set by the geometry; a centre the layout
        cannot draw unambiguously is left unwedged, and a stereo double bond
        that cannot be drawn (in a ring) or has no declared E/Z is written as
        "either". Such a block loses that stereo: it is returned with a
        :class:`StereoLossWarning` naming what is lost, ``strict=True``
        raises ``ValueError`` instead, and :meth:`to_mol_block_with_report`
        returns the block together with the lost centres and bonds (without
        warning).
        Use :meth:`to_mol2` for Tripos format or :meth:`to_pdb` for PDB with 3D.

        Example::

            block = mol.to_mol_block()
            m2 = chematic.from_mol_block(block)  # round-trip
        """
        ...

    def to_mol_block_with_report(self) -> tuple[str, dict[str, Any]]:
        """:meth:`to_mol_block` plus the stereo the block does not carry.

        Returns ``(block, report)``; ``report`` has ``centres`` (atom indices
        of tetrahedral centres written without a wedge), ``double_bonds``
        (bond indices of declared E/Z written "either"),
        ``non_tetrahedral_centres`` (square-planar, trigonal-bipyramidal and
        octahedral atoms) and
        ``stereo_groups_dropped`` (enhanced stereo groups, which V2000 cannot
        hold). Empty lists and ``False``: nothing lost.
        """
        ...

    def to_mol_block_2d(
        self,
        coords: list[list[float]],
        name: Optional[str] = None,
        strict: bool = False,
    ) -> str:
        """Serialize to MDL MOL V2000 format preserving 2D layout coordinates.

        Each element of ``coords`` is an ``[x, y]`` pair in Å.
        Designed for round-tripping with :func:`from_mol_block_with_coords`.
        A block that loses stereo warns with :class:`StereoLossWarning`;
        ``strict=True`` raises ``ValueError`` instead (see :meth:`to_mol_block`).

        Example::

            mol, name, coords_2d = chematic.from_mol_block_with_coords(block)
            new_block = mol.to_mol_block_2d(coords_2d, name=name)
        """
        ...

    def to_mol_v3000(
        self,
        coords: list[list[float]],
        name: Optional[str] = None,
        strict: bool = False,
    ) -> str:
        """Serialize to MDL MOL V3000 format with 2D layout coordinates.

        V3000 supports >999 atoms and extended atom/bond features.
        Accepts the same ``[[x, y], ...]`` coordinate format as :meth:`to_mol_block_2d`.
        Pass an empty list to have a molecule with stereo laid out with
        wedges (as :meth:`to_mol_block`); otherwise coordinates are zero.
        A block that loses stereo warns with :class:`StereoLossWarning`;
        ``strict=True`` raises ``ValueError`` instead (see :meth:`to_mol_block`).

        Equivalent to RDKit ``Chem.MolToV3KMolBlock(mol)``.

        Example::

            block = mol.to_mol_v3000(coords_2d, name="my_mol")
        """
        ...

    def to_cjson(self, coords: list[list[float]] = []) -> str:
        """Legacy lossy graph projection; prefer to_cjson_checked."""
        ...

    def to_cjson_checked(self, coords: list[list[float]] = []) -> str:
        """Refuse unsupported in-memory graph properties and malformed XYZ.

        Raises ValueError for stereo, explicit H counts, aromatic atom flags,
        wildcards, maps, tags, CIP, zero isotope mass, and unsupported bonds.
        Does not validate metadata or stereo discarded by a source reader.
        """
        ...

    def to_cml(self, coords: Optional[list[list[float]]] = None) -> str:
        """Serialize this molecule to Chemical Markup Language (CML) XML.

        ``coords``: optional list of ``[x, y]`` pairs (Å) — one per heavy atom.
        If omitted or ``None``, no coordinate attributes are written.

        Equivalent to RDKit ``Chem.MolToCMLBlock(mol)``.

        Example::

            cml = mol.to_cml()
            cml_with_layout = mol.to_cml(coords_2d)
        """
        ...

    def to_mol2(self, *, atom_bond_adjacent: bool = False) -> str:
        """Serialize to Tripos MOL2 format string (SYBYL MOL2).

        Set ``atom_bond_adjacent=True`` for ATOM → BOND → UNITY output.
        Open Babel 3.2.1 may ignore UNITY formal charges in this order.
        The default preserves the existing output order and bytes.

        The output contains the mandatory @<TRIPOS>MOLECULE, @<TRIPOS>ATOM,
        and @<TRIPOS>BOND sections.  Atom coordinates are all zero when no
        3D geometry is available; use :func:`chematic.generate_3d` first if
        you need 3D coordinates.

        Returns:
            str: A complete MOL2-format string.

        Example::

            mol = chematic.from_smiles("CCO")
            with open("ethanol.mol2", "w") as f:
                f.write(mol.to_mol2())

            # With 3D coordinates
            mol3d = chematic.generate_3d("CCO")   # returns Mol with coords
            with open("ethanol_3d.mol2", "w") as f:
                f.write(mol3d.to_mol2())
        """
        ...

    # -- Core physicochemical descriptors ------------------------------------

    @property
    def mw(self) -> float:
        """Average molecular weight (Da)."""
        ...

    @property
    def exact_mass(self) -> float:
        """Monoisotopic (exact) mass."""
        ...

    @property
    def logp(self) -> float:
        """Crippen–Wildman LogP."""
        ...

    @property
    def tpsa(self) -> float:
        """Topological polar surface area (Å²): N and O, like RDKit's ``Descriptors.TPSA(mol)``."""
        ...

    @property
    def tpsa_including_s_and_p(self) -> float:
        """TPSA (Å²) with S and P, like RDKit's ``includeSandP=True``. Up to 1.4 this was ``tpsa``."""
        ...

    @property
    def rdkit_tpsa(self) -> float:
        """The same value as ``tpsa``."""
        ...

    @property
    def qed(self) -> float:
        """Quantitative Estimate of Drug-likeness [0, 1]."""
        ...

    @property
    def hbd(self) -> int:
        """Hydrogen bond donors."""
        ...

    @property
    def hba(self) -> int:
        """Hydrogen bond acceptors."""
        ...

    @property
    def rotatable_bonds(self) -> int:
        """Number of rotatable bonds."""
        ...

    @property
    def fsp3(self) -> float:
        """Fraction of sp3 carbons (Fsp3)."""
        ...

    @property
    def sa_score(self) -> float:
        """Synthetic Accessibility Score [1–10]; lower = easier to synthesize.

        In 1.3 this equals :attr:`approximate_sa_score`. From 1.4.0 it returns
        RDKit's SA score (:meth:`rdkit_sa_score`), which differs.
        """
        ...

    @property
    def approximate_sa_score(self) -> float:
        """chematic's approximate SA score [1–10]. Not RDKit's SA score."""
        ...

    @property
    def molar_refractivity(self) -> float:
        """Wildman–Crippen molar refractivity."""
        ...

    @property
    def formal_charge(self) -> int:
        """Sum of formal charges."""
        ...

    @property
    def esol(self) -> float:
        """ESOL estimated aqueous solubility (log mol/L). Negative = less soluble."""
        ...

    # -- Ring / stereo counts ------------------------------------------------

    @property
    def ring_count(self) -> int:
        """Total number of rings (SSSR count)."""
        ...

    @property
    def ring_system_count(self) -> int:
        """Number of distinct connected ring systems.

        Two SSSR rings form the same system when they share at least one atom
        (fused, bridged, or spiro).  Differs from :attr:`ring_count` which
        counts SSSR rings individually.

        Example::

            naphthalene = chematic.from_smiles("c1ccc2ccccc2c1")
            naphthalene.ring_system_count  # 1 (two fused rings = one system)
            biphenyl = chematic.from_smiles("c1ccc(-c2ccccc2)cc1")
            biphenyl.ring_system_count     # 2 (two independent benzene rings)
        """
        ...

    @property
    def hba_count_lipinski(self) -> int:
        """Lipinski (1997) HBA count — total number of N and O heavy atoms.

        The original Rule-of-Five HBA definition: count all N and O atoms
        regardless of hybridisation or substitution.  For the chemically more
        accurate Ertl (2000) definition use :attr:`hba`.

        Example::

            caffeine = chematic.from_smiles("Cn1cnc2c1c(=O)n(c(=O)n2C)C")
            caffeine.hba_count_lipinski  # 5 (2 O + 3 N)
        """
        ...

    @property
    def fraction_rotatable_bonds(self) -> float:
        """Fraction of heavy atoms that are rotatable bonds (0.0–1.0).

        ``fraction_rotatable_bonds = rotatable_bond_count / heavy_atom_count``.
        Returns 0.0 for rigid or acyclic molecules with no rotatable bonds.

        Example::

            benzene = chematic.from_smiles("c1ccccc1")
            benzene.fraction_rotatable_bonds  # 0.0
        """
        ...

    @property
    def aromatic_ring_count(self) -> int:
        """Number of aromatic rings."""
        ...

    @property
    def num_stereocenters(self) -> int:
        """Number of potential tetrahedral stereocenters (specified or unspecified)."""
        ...

    @property
    def potential_stereocenter_indices(self) -> list[int]:
        """Atom indices of potential tetrahedral stereocenters."""
        ...

    # -- Drug-likeness rules -------------------------------------------------

    @property
    def lipinski_passes(self) -> bool:
        """True if Lipinski's Rule of Five passes (MW ≤ 500, LogP ≤ 5, HBD ≤ 5, HBA ≤ 10)."""
        ...

    @property
    def veber_passes(self) -> bool:
        """True if Veber's oral bioavailability criteria pass (TPSA ≤ 140, RotBonds ≤ 10)."""
        ...

    @property
    def pains_passes(self) -> bool:
        """True if no PAINS structural alerts are present."""
        ...

    @property
    def ghose_passes(self) -> bool:
        """True if Ghose drug-likeness criteria pass (MW 160–480, LogP −0.4–5.6, MR 40–130, atoms 20–70)."""
        ...

    @property
    def egan_passes(self) -> bool:
        """True if Egan absorption criteria pass (TPSA ≤ 131.6, LogP ≤ 5.88)."""
        ...

    @property
    def reos_passes(self) -> bool:
        """True if REOS drug-likeness filter passes."""
        ...

    @property
    def brenk_passes(self) -> bool:
        """True if no Brenk structural alerts are present."""
        ...

    def mcf_passes(self) -> bool:
        """Med-Chem Friendly (MCF) composite filter.

        Returns ``True`` when all of the following hold:
        no PAINS alerts, no Brenk alerts, Lipinski Ro5, and Veber oral bioavailability.
        Mirrors the "MCF" concept in the medchemfilters Python library.

        Example::

            caffeine = chematic.from_smiles("Cn1cnc2c1c(=O)n(c(=O)n2C)C")
            caffeine.mcf_passes  # True
        """
        ...

    def ro3_passes(self) -> bool:
        """True if Rule of Three criteria pass (Congreve 2003).

        MW ≤ 300, LogP ≤ 3, HBD ≤ 3, HBA ≤ 3, RotBonds ≤ 3.
        Used for fragment-based drug discovery (FBDD) library screening.
        """
        ...

    def lead_like_passes(self) -> bool:
        """True if lead-like criteria pass (Oprea 2001).

        MW ≤ 450, LogP −3.5–4.5, RotBonds ≤ 10, RingCount 1–4.
        Lead-like compounds have lower MW/LogP than drugs, leaving room
        for optimisation-related property increases.
        """
        ...

    def pfizer_3_75_passes(self) -> bool:
        """True if compound is NOT in the Pfizer 3/75 high-metabolic-liability zone.

        The danger zone is ``LogP > 3 AND TPSA < 75``; compounds there have
        higher CYP3A4 metabolic clearance risk (Leeson & Springthorpe 2007).
        Returns ``True`` = safe (not in danger zone).

        Example::

            ibuprofen = chematic.from_smiles("CC(C)Cc1ccc(cc1)C(C)C(=O)O")
            ibuprofen.pfizer_3_75_passes  # False (LogP≈3.8, TPSA≈37)
        """
        ...

    def cns_mpo_score(self) -> float:
        """CNS Multi-Parameter Optimisation (MPO) score (Wager 2010), range 0–6.

        Combines desirability functions for cLogP, cLogD (pH 7.4), MW, TPSA,
        HBD, and pKa (most basic site). Higher scores indicate better CNS
        drug-like properties. Scores ≥ 4 are generally considered CNS-appropriate.

        Example::

            mol = chematic.from_smiles("Cn1cnc2c1c(=O)n(c(=O)n2C)C")  # caffeine
            mol.cns_mpo_score  # ≥ 3.0 (small, low HBD)
        """
        ...

    # -- pKa and ADMET -------------------------------------------------------

    def pka(self) -> dict[str, Optional[float]]:
        """pKa prediction.

        Returns a dict with keys ``most_acidic`` and ``most_basic``
        (float or ``None`` when no such site is found).

        Example::

            p = mol.pka()
            print(p["most_acidic"])  # e.g. 3.49
        """
        ...

    def admet(self) -> dict[str, float | bool | str]:
        """ADMET profile.

        Returns a dict with keys:
        ``bbb`` (bool), ``bbb_score`` (float),
        ``caco2`` (float, logPCaco2),
        ``herg_risk`` (float, 0–1),
        ``cyp3a4_risk`` (float, 0–1),
        ``ames_risk`` (float, 0–1),
        ``ppb`` (float, plasma protein binding %),
        ``clearance`` (str: ``"Low"`` / ``"Medium"`` / ``"High"``),
        ``gi_absorbed`` (bool), ``bbb_penetrant`` (bool).
        """
        ...

    def boiled_egg(self) -> dict[str, float | bool]:
        """Predict GI absorption and BBB penetration (Daina & Zoete 2016).

        Uses LogP and TPSA thresholds:

        - **GI absorbed** (egg-white): LogP ≤ 5.88 and TPSA ≤ 131.6 Å²
        - **BBB penetrant** (egg-yolk): LogP ∈ [−0.3, 6.1] and TPSA ≤ 71.1 Å²

        Returns a dict with keys:
        ``gi_absorbed`` (bool), ``bbb_penetrant`` (bool),
        ``logp`` (float), ``tpsa`` (float).

        Example::

            egg = mol.boiled_egg()
            print(egg["gi_absorbed"])    # True
            print(egg["bbb_penetrant"])  # False
        """
        ...

    # -- All descriptors in one call ----------------------------------------

    def descriptors(self) -> dict[str, float | int | bool | None]:
        """Return all scalar descriptors as a dict (70+ keys).

        Useful for building a Pandas DataFrame row::

            import pandas as pd
            df = pd.DataFrame([chematic.from_smiles(s).descriptors() for s in smiles_list])
        """
        ...

    def rdkit_descriptors(self) -> dict[str, float]:
        """RDKit's full 2D descriptor list (``Descriptors.CalcMolDescriptors``,
        RDKit 2026.09.3): the 217 names of ``RDKIT_DESCRIPTOR_NAMES`` in RDKit's
        order, computed with RDKit's definitions. NaN where RDKit raises.
        """
        ...

    def ogb_graph_features(self, remove_hs: bool = True) -> dict[str, ndarray | int]:
        """Return an OGB-compatible categorical graph for this molecule.

        ``node_feat`` has shape ``(N, 9)``, ``edge_index`` has shape
        ``(2, 2E)``, and ``edge_feat`` has shape ``(2E, 3)``. All arrays
        have dtype ``int64``; ``num_nodes`` is an integer. Edges are
        emitted in both directions. The default removes hydrogen graph
        atoms as OGB's ``smiles2graph`` does. Pass ``remove_hs=False`` to
        retain them. Coordinate-derived 3D stereo from SDF is not included.
        Unsupported chemistry raises ``ValueError``.
        """
        ...

    # -- Fingerprints --------------------------------------------------------

    def ecfp4(self) -> bytes:
        """ECFP4 fingerprint as bytes (256 bytes = 2048 bits, LSB-first)."""
        ...

    def ecfp6(self) -> bytes:
        """ECFP6 fingerprint as bytes (256 bytes = 2048 bits, LSB-first)."""
        ...

    def ecfp4_chiral(self) -> bytes:
        """ECFP4 with chirality fingerprint as bytes (256 bytes = 2048 bits)."""
        ...

    def fcfp4(self) -> bytes:
        """FCFP4 (functional-class ECFP4) fingerprint as bytes (256 bytes = 2048 bits)."""
        ...

    def atom_pair_fp(self) -> bytes:
        """Atom-pair fingerprint as bytes (256 bytes = 2048 bits, LSB-first)."""
        ...

    def torsion_fp(self) -> bytes:
        """Topological torsion fingerprint as bytes (256 bytes = 2048 bits, LSB-first)."""
        ...

    def rdkit_avalon_fp(self, n_bits: int = 2048, rand: str = "native") -> bytes:
        """RDKit's Avalon fingerprint as ``n_bits // 8`` bytes (LSB-first),
        bit-identical to ``pyAvalonTools.GetAvalonFP(Chem.MolFromSmiles(s),
        nBits=n_bits)`` (default ``bitFlags``, ``isQuery=False``) for a molecule
        read with :func:`from_smiles`. Raises ``ValueError`` for molecules RDKit
        rejects or the RDKit model does not cover."""
        ...

    def rdkit_rdk_fp(self, ignore_atoms: Optional[Sequence[int]] = None) -> bytes:
        """RDKit-compatible RDK fingerprint as 256 packed bytes.

        ``ignore_atoms`` implements RDKit 2026.09.1's fingerprint-generator
        option: every branched path containing a selected atom is excluded.
        Invalid indices raise ``ValueError``.
        """
        ...

    def pubchem_fp(self) -> bytes:
        """PubChem (CACTVS) 881 substructure keys as 111 bytes, LSB first."""
        ...

    def klekota_roth(self) -> bytes:
        """Klekota-Roth 4860 substructure keys as 608 bytes, LSB first."""
        ...

    def mordred(self) -> dict[str, float]:
        """The 1613 Mordred 2D descriptors by name; a missing value is NaN."""
        ...

    def mordred_3d(self, coords: list[list[float]]) -> dict[str, float]:
        """The 213 Mordred 3D descriptors; one coordinate row per atom with H."""
        ...

    def gobbi_pharm2d(self) -> list[int]:
        """Set bits (of 39972) of the Gobbi-Poppinger 2D pharmacophore fingerprint."""
        ...

    def pubchem_fp_numpy(self) -> ndarray:
        """PubChem keys as a ``(881,)`` ``uint8`` array of 0/1."""
        ...

    def klekota_roth_numpy(self) -> ndarray:
        """Klekota-Roth keys as a ``(4860,)`` ``uint8`` array of 0/1."""
        ...

    def maccs(self) -> bytes:
        """MACCS 166-bit keys as bytes (21 bytes, LSB-first)."""
        ...

    def layered_fp_layers(self) -> list[bytes]:
        """Layered fingerprint decomposed into 7 individual layers.

        Each layer is a 2048-bit (256-byte) fingerprint encoding progressively
        more structural detail:

        - Layer 0: raw atom types (element, H count, charge)
        - Layer 1: + bond orders
        - Layer 2: + aromaticity
        - Layer 3: + ring membership
        - Layer 4: + is-ring-bond
        - Layer 5: + stereochemistry
        - Layer 6: all features combined

        Returns a list of 7 ``bytes`` objects compatible with :func:`tanimoto`,
        :func:`dice_similarity`, etc.
        Equivalent to RDKit's ``Chem.LayeredFingerprint(mol, layerFlags=0x7F)``.

        Example::

            layers = mol.layered_fp_layers()
            sim = chematic.tanimoto(layers[3], other.layered_fp_layers()[3])
        """
        ...

    def ecfp4_numpy(self) -> ndarray:
        """ECFP4 fingerprint as a numpy array of shape ``(2048,)``, dtype ``uint8`` (0/1)."""
        ...

    def ecfp6_numpy(self) -> ndarray:
        """ECFP6 fingerprint as a numpy array of shape ``(2048,)``, dtype ``uint8`` (0/1)."""
        ...

    def ecfp4_chiral_numpy(self) -> ndarray:
        """Chiral ECFP4 fingerprint as a numpy bit vector."""
        ...

    def fcfp4_numpy(self) -> ndarray:
        """FCFP4 fingerprint as a numpy array of shape ``(2048,)``, dtype ``uint8`` (0/1)."""
        ...

    def fcfp6_numpy(self) -> ndarray:
        """FCFP6 fingerprint as a numpy bit vector."""
        ...

    def atom_pair_fp_numpy(self) -> ndarray:
        """Atom-pair fingerprint as a numpy array of shape ``(2048,)``, dtype ``uint8``."""
        ...

    def torsion_fp_numpy(self) -> ndarray:
        """Topological-torsion fingerprint as a numpy array of shape ``(2048,)``."""
        ...

    def rdkit_torsion_fp_numpy(self) -> ndarray:
        """RDKit-compatible topological-torsion fingerprint as a numpy bit vector."""
        ...

    def rdkit_atom_pair_fp_numpy(self) -> ndarray:
        """RDKit-compatible atom-pair fingerprint as a numpy bit vector."""
        ...

    def rdkit_layered_fp(self) -> bytes:
        """Fixed 2048-bit RDKit-compatible default Layered fingerprint."""
        ...

    def rdkit_layered_config(self, *, layer_flags: int = 4294967295, min_path: int = 1, max_path: int = 7, nbits: int = 2048, branched_paths: bool = True, from_atoms: Optional[Sequence[int]] = None, set_only_bits: Optional[bytes] = None, atom_counts: Optional[Sequence[int]] = None, max_visits: int = 1000000, max_paths: int = 100000) -> dict[str, Any]:
        """Packed LSB bits, copied accumulated counters and enumeration statistics."""
        ...

    def rdkit_layered_fp_numpy(self) -> ndarray:
        """RDKit-compatible layered fingerprint as a numpy bit vector."""
        ...

    def rdkit_pattern_fp_numpy(self) -> ndarray:
        """RDKit-compatible pattern fingerprint as a numpy bit vector."""
        ...

    def rdkit_rdk_config_detail(
        self,
        *,
        min_path: int = 1,
        max_path: int = 7,
        nbits: int = 2048,
        bits_per_feature: int = 2,
        use_hs: bool = True,
        branched_paths: bool = True,
        use_bond_order: bool = True,
        from_atoms: Optional[Sequence[int]] = None,
        ignore_atoms: Optional[Sequence[int]] = None,
        atom_invariants: Optional[Sequence[int]] = None,
        count_simulation: bool = False,
        count_bounds: Optional[Sequence[int]] = None,
        max_visits: int = 1000000,
        max_paths: int = 100000,
    ) -> tuple[bytes, dict[int, int], dict[int, int]]:
        """Packed RDK bits, folded counts, and sparse counts."""
        ...
    def rdkit_rdk_fp_numpy(
        self, ignore_atoms: Optional[Sequence[int]] = None
    ) -> ndarray:
        """RDKit-compatible RDK fingerprint as a numpy bit vector."""
        ...

    def rdkit_ecfp4_numpy(self) -> ndarray:
        """RDKit-bit-exact ECFP4 as a numpy bit vector."""
        ...

    def rdkit_fcfp(self, radius: int = 2, nbits: int = 2048, include_chirality: bool = False) -> bytes:
        """RDKit-compatible feature Morgan fingerprint (FCFP), packed LSB-first.

        Same bits as RDKit's ``GetMorganGenerator(radius, fpSize,
        atomInvariantsGenerator=GetMorganFeatureAtomInvGen())``.
        :meth:`fcfp4` keeps chematic's own feature classes.
        """
        ...

    def rdkit_fcfp_numpy(self, radius: int = 2, nbits: int = 2048, include_chirality: bool = False) -> ndarray:
        """:meth:`rdkit_fcfp` as a NumPy bit vector."""
        ...

    def rdkit_ecfp_config_numpy(
        self,
        radius: int = 2,
        nbits: int = 2048,
        include_chirality: bool = False,
        count_simulation: bool = False,
    ) -> ndarray:
        """Configurable RDKit-compatible Morgan fingerprint as a numpy bit vector."""
        ...

    def path_fp_numpy(self) -> ndarray:
        """RDKit-style path fingerprint as a numpy bit vector."""
        ...

    def topo_path_fp_numpy(self) -> ndarray:
        """Topological path fingerprint as a numpy bit vector."""
        ...

    def avalon_fp_numpy(self) -> ndarray:
        """Avalon-style fingerprint as a numpy bit vector."""
        ...

    def rdkit_avalon_fp_numpy(self, n_bits: int = 2048, rand: str = "native") -> ndarray:
        """RDKit-compatible Avalon fingerprint as a numpy bit vector."""
        ...

    def pattern_fp_numpy(self) -> ndarray:
        """Native pattern fingerprint as a numpy bit vector."""
        ...

    def pharmacophore_fp_numpy(self, version: int = 2) -> ndarray:
        """Two-dimensional pharmacophore fingerprint as a numpy bit vector."""
        ...

    def pharmacophore_fp_3d_numpy(
        self, coords: Sequence[Sequence[float]], version: int = 2
    ) -> ndarray:
        """Three-dimensional pharmacophore fingerprint as a numpy bit vector."""
        ...

    def erg_numpy(self) -> ndarray:
        """Extended reduced graph fingerprint as a numpy bit vector."""
        ...

    def maccs_numpy(self) -> ndarray:
        """MACCS 166-bit fingerprint as a numpy array of shape ``(166,)``, dtype ``uint8`` (0/1)."""
        ...

    # -- Visualization -------------------------------------------------------

    def svg(self) -> str:
        """2D SVG depiction as a string.

        In Jupyter notebooks, use :meth:`_repr_svg_` (automatic) or::

            from IPython.display import SVG
            SVG(mol.svg())
        """
        ...

    def depict_data(self) -> dict:
        """Structured 2D depiction data (atoms + bonds with layout coordinates).

        Use this instead of :meth:`svg` when you want to drive your own
        renderer (e.g. matplotlib, a custom canvas) rather than parse SVG.

        Returns:
            dict with keys:
            ``atoms`` (list of dicts: ``idx``, ``element`` (symbol string),
            ``x``, ``y``, ``label`` (``None`` when suppressed), ``color``
            (CSS hex string), ``charge``) and ``bonds`` (list of dicts:
            ``idx``, ``atom1``, ``atom2``, ``kind`` — one of ``"Single"``,
            ``"Double"``, ``"Triple"``, ``"Aromatic"``, ``"Up"``, ``"Down"``).
            The coordinates are the stereo depiction (declared E/Z drawn as
            declared); ``"Up"`` and ``"Down"`` are a wedge and a hash drawn
            from ``atom1``, a tetrahedral centre (SMILES ``/`` ``\\`` marks
            are drawn as plain single bonds).

        Example::

            mol = chematic.from_smiles("CCO")
            data = mol.depict_data()
            for atom in data["atoms"]:
                print(atom["element"], atom["x"], atom["y"])
        """
        ...

    def depict_data_matching(
        self,
        reference: Mol,
        atom_map: Optional[list[tuple[int, int]]] = None,
    ) -> dict:
        """:meth:`depict_data` with the atoms matching ``reference`` held
        where ``reference``'s own depiction has them.

        RDKit's ``GenerateDepictionMatching2DStructure``: the rest of the
        molecule grows outward from the held atoms, so a series can be drawn
        in one orientation. ``atom_map`` lists ``(reference_atom,
        self_atom)`` pairs; without it the first substructure match of
        ``reference`` is used. Stereo wedges are chosen on the new
        coordinates.

        Raises:
            ValueError: if ``reference`` does not match, an index is out of
                range, or the template cannot be followed cleanly (several
                fragments, held atoms not bonded together, a ring system
                only partly held, a declared E/Z that would move a held
                atom, or more clashes and crossings than the molecule's own
                layout).

        Example::

            core = chematic.from_smiles("c1ccc2[nH]ccc2c1")
            data = chematic.from_smiles("Cc1c[nH]c2ccccc12").depict_data_matching(core)
        """
        ...

    def _repr_svg_(self) -> str:
        """Jupyter auto-display hook — renders the molecule automatically in a cell.

        Just write ``mol`` in a Jupyter cell and the 2D structure appears.
        No ``IPython.display.SVG(...)`` wrapper needed.
        """
        ...

    def has_substructure(self, smarts: str, use_chirality: bool = True) -> bool:
        """Return True if this molecule matches the SMARTS pattern.

        Raises ``ValueError`` for invalid SMARTS.

        Example::

            mol = chematic.from_smiles("CC(=O)O")
            mol.has_substructure("[OH]")   # True
        """
        ...

    def explain_substructure(
        self,
        smarts: str,
        use_chirality: bool = True,
        *,
        max_relaxed_conditions: int = 3,
        max_attempts: int = 4096,
        visit_budget: int = 1_000_000,
    ) -> SubstructureExplanation:
        """Explain why a SMARTS pattern does or does not match this molecule.

        On a miss, reports the smallest sets of query conditions whose removal
        makes the pattern match, with the values this molecule has there and
        a verified matching alternative::

            report = chematic.from_smiles("c1ccccc1").explain_substructure("[C]")
            report.status   # "explained"
            print(report.summary)

        Raises ``ValueError`` for invalid SMARTS.
        """
        ...

    def explain_substructure_svg(
        self,
        smarts: str,
        use_chirality: bool = True,
        *,
        max_relaxed_conditions: int = 3,
        max_attempts: int = 4096,
        visit_budget: int = 1_000_000,
    ) -> str:
        """SVG for :meth:`explain_substructure`: failed atoms/bonds red,
        the rest of the embedding green, atom indices shown."""
        ...

    def stereo_determination(
        self,
        smarts: str,
        *,
        max_isomers: int = 1024,
        max_relaxed_conditions: int = 3,
        max_attempts: int = 4096,
        visit_budget: int = 1_000_000,
    ) -> StereoDeterminationReport:
        """Does ``smarts`` (with ``use_chirality``) match every, some or none
        of the stereoisomers this molecule stands for (RDKit
        ``EnumerateStereoisomers(onlyUnassigned=True)``)?"""
        ...

    def find_matches(self, smarts: str, use_chirality: bool = True) -> list[list[int]]:
        """Return atom-index lists for all SMARTS matches in this molecule.

        Each inner list contains sorted atom indices for one match.
        Returns an empty list when there are no matches.
        Raises ``ValueError`` for invalid SMARTS.

        Example::

            mol = chematic.from_smiles("OCC(=O)O")
            mol.find_matches("[OH]")          # [[0], [4]]
            mol.find_matches("[CX3](=O)[OH]") # [[1, 2, 4]]
        """
        ...

    def find_cxsmarts_matches(
        self, cxsmarts: str, use_chirality: bool = True
    ) -> list[list[int]]:
        """Return target atoms (in query-atom order) for each CXSMARTS match.

        The pattern may carry a trailing ``|...|`` CX block. RDKit ring
        queries from the release after 2026.09 are enforced: joint rings
        ``"CCCC |jr:0,1,2,-3|"`` (atoms 0-2 in one ring, atom 3 a ring atom
        outside every ring they share) and bond ring counts ``"*@{2}*"``
        (``@{n}``, ``@{n-}``, ``@{-n}``, ``@{n-m}``; each an AND term of its
        bond). Rings are the target's relevant cycles. Raises ``ValueError``
        for invalid CXSMARTS.
        """
        ...

    def find_matches_rdkit_parity(
        self, smarts: str, profile: Literal["2026.03.6", "2026.09.1"] = "2026.09.1"
    ) -> SmartsParityResult:
        """Opt-in RDKit-style match sets with explicit refusal.

        The default ``profile="2026.09.1"`` counts ``[R<n>]`` rings in RDKit
        2026.09.1's ring list (all relevant cycles); nothing is then refused
        as ``ring_model_ambiguous``. ``profile="2026.03.6"`` (the default
        through 1.3.x) uses RDKit 2026.03.6's symmetrized SSSR. Any other profile raises ``ValueError``.

        ``status == "ok"`` provides sorted atom-index sets in ``matches``;
        an empty list means a completed search with no match. For
        ``typed_unsupported`` or ``typed_refusal``, ``matches`` is ``None``
        and ``reason`` is a stable machine-readable code. This is a bounded
        compatibility profile, not a general RDKit equivalence guarantee.
        Invalid SMARTS raises ``ValueError``.
        """
        ...

    def svg_highlighted(
        self,
        atom_indices: list[int],
        color: str = "#FFFF00",
    ) -> str:
        """2D SVG depiction with highlighted atoms.

        Args:
            atom_indices: Zero-based atom indices to highlight.
            color: CSS color string (default ``"#FFFF00"`` yellow).

        Example::

            svg = mol.svg_highlighted([0, 1, 2])
            svg = mol.svg_highlighted([0], color="#FF0000")
        """
        ...

    # -- Transformations -----------------------------------------------------

    def cleanup(self) -> Mol:
        """Apply the supported RDKit Cleanup stages and return a new molecule.

        Proton transfers use the ordered acid/base catalog and check the
        resulting acid before moving a proton. Metal disconnection covers
        the supported ligand and coordination patterns.

        Raises:
            ChematicInputError: If a metal hydrogen change cannot be accounted
                for (``cleanup_metal_hydrogen``), or a detached metal would
                change on repeat (``cleanup_unstable_metal``), or a metal-bound
                tetrahedral center has five ligands (``cleanup_metal_stereo``).
        """
        ...

    def standardize(self, largest_fragment_only: bool = False) -> Mol:
        """Standardize the molecule; optionally retain only the largest fragment."""
        ...

    def fragment_parent(self) -> Mol:
        """RDKit's fragment parent: cleanup, then the largest fragment.

        The same molecule as :meth:`rdkit_fragment_parent`. Where cleanup
        refuses the input (see :meth:`cleanup`), the result is that of
        :meth:`native_fragment_parent` instead of an exception.

        Returns:
            New Mol. Python properties are not copied.
        """
        ...

    def charge_parent(self) -> Mol:
        """RDKit's charge parent: the fragment parent, uncharged and cleaned up.

        The same molecule as :meth:`rdkit_charge_parent`, with the fallback of
        :meth:`fragment_parent`. A quaternary ammonium ion stays charged.

        Returns:
            New Mol. Python properties are not copied.
        """
        ...

    def native_fragment_parent(self) -> Mol:
        """Select one fragment using chematic's native fragment policy.

        This was :meth:`fragment_parent` up to 1.4.

        Returns:
            New Mol selected by salt/water/ion classification, then heavy-atom
            count, carbon preference and canonical-SMILES tie breaking. A
            size-ranked fallback is used when every fragment is classified
            for removal. Python properties are not copied.
        """
        ...

    def native_charge_parent(self) -> Mol:
        """Select a fragment, then apply native local charge neutralization.

        This was :meth:`charge_parent` up to 1.4.

        Returns:
            New Mol. Neutralizes supported carbon-bound O- and protonated N+/O+
            motifs; it does not promise a neutral total charge or model pH.
            Isotope/stereo parent steps are not performed. Python properties
            are not copied.
        """
        ...

    def isotope_parent(self) -> Mol:
        """Clear isotope labels across the whole input graph.

        Returns:
            New Mol, retaining all fragments and explicit graph atoms. An
            explicit deuterium atom becomes ordinary H, not an implicit H.
            No stereo-parent step runs. Python properties are not copied.
        """
        ...

    def stereo_parent(self) -> Mol:
        """Remove stored stereochemical annotations across the whole graph.

        Returns:
            New Mol with atom chirality cleared, directional single bonds
            made ordinary single bonds, and stereo metadata omitted. All
            fragments and isotope labels remain. Python properties are not
            copied.
        """
        ...

    def tautomer_parent(
        self, max_transforms: int = 16, max_tautomers: int = 32,
        timeout_ms: Optional[int] = None,
    ) -> tuple[Mol, str]:
        """Choose the native bounded tautomer parent, with completion status.

        Args:
            max_transforms: Nonnegative native transformation budget, default 16.
            max_tautomers: Native candidate-comparison budget, default 32. Zero
                skips direct-aromatic-shift comparison, not all tautomer work.
            timeout_ms: Optional nonnegative wall-clock budget in milliseconds.
                None disables wall-clock checks. Timing may depend on load.

        Returns:
            (new Mol, status string). Completed means this native search
            completed. Limits/timeouts return a partial result, with
            MaxTransformsReached, MaxTautomersReached or TimedOut. Empty input
            returns InvalidInput(EmptyMolecule). Inspect status before accepting
            a grouping key. Python properties are not copied. This is distinct
            from the RDKit-profile rdkit_canonical_tautomer method.

        Raises:
            TypeError: Non-integer budget argument.
            OverflowError: Negative or out-of-range unsigned integer budget.
        """
        ...

    def super_parent(
        self, max_transforms: int = 16, max_tautomers: int = 32,
        timeout_ms: Optional[int] = None,
    ) -> tuple[Mol, str]:
        """Compose fragment, charge, isotope, stereo, then tautomer parents.

        Args:
            max_transforms: Nonnegative native tautomer budget, default 16.
            max_tautomers: Native candidate-comparison budget, default 32.
                Zero skips direct-aromatic-shift comparison.
            timeout_ms: Optional nonnegative native tautomer timeout in ms.
                It does not cover the preceding four transformations.

        Returns:
            (new Mol, status string) from the final tautomer-parent stage.
            Each preceding stage feeds the next. Python properties are not
            copied. Empty input returns InvalidInput(EmptyMolecule). The same
            completion/limit rules as tautomer_parent apply.

        Raises:
            TypeError: Non-integer budget argument.
            OverflowError: Negative or out-of-range unsigned integer budget.
        """
        ...

    def super_parent_report(
        self, max_transforms: int = 16, max_tautomers: int = 32,
        timeout_ms: Optional[int] = None,
    ) -> SuperParentReport:
        """Return a typed dictionary of final SMILES, status and five stages.

        Args:
            max_transforms: Nonnegative native tautomer budget, default 16.
            max_tautomers: Native candidate-comparison budget, default 32.
                Zero skips direct-aromatic-shift comparison.
            timeout_ms: Optional nonnegative final-stage timeout in ms.

        Returns:
            SuperParentReport with smiles, status, and stages. Every stage
            contains name and smiles; order is fragment, charge, isotope,
            stereo, tautomer. These strings expose intermediate structures,
            not the full Rust audit with fragment-selection reasons or applied
            rule records. For an empty graph, strings may be empty and status
            is InvalidInput(EmptyMolecule).

        Raises:
            TypeError: Non-integer budget argument.
            OverflowError: Negative or out-of-range unsigned integer budget.
        """
        ...

    def scaffold(self) -> Mol:
        """Return the Bemis–Murcko scaffold as a new Mol."""
        ...

    def generic_scaffold(self) -> Mol:
        """Return the generic Murcko scaffold (all atoms replaced with carbons, all bonds single)."""
        ...

    def rdkit_fragment_parent(self) -> Mol:
        """RDKit-compatible ``rdMolStandardize.FragmentParent(mol)``."""
        ...

    def rdkit_charge_parent(self) -> Mol:
        """RDKit-compatible ``rdMolStandardize.ChargeParent(mol)``."""
        ...

    def rdkit_tautomer_parent(self) -> Mol:
        """RDKit-compatible ``rdMolStandardize.TautomerParent(mol)``.

        Uses the port of RDKit's ``TautomerEnumerator``; :meth:`tautomer_parent`
        keeps chematic's own bounded rules.
        """
        ...

    def rdkit_largest_fragment(self) -> Mol:
        """RDKit-compatible ``rdMolStandardize.LargestFragmentChooser().choose(mol)``."""
        ...

    def rdkit_uncharge(self) -> Mol:
        """RDKit-compatible ``rdMolStandardize.Uncharger().uncharge(mol)``."""
        ...

    def rdkit_isotope_parent(self) -> Mol:
        """RDKit-compatible ``rdMolStandardize.IsotopeParent(mol)``."""
        ...

    def rdkit_stereo_parent(self) -> Mol:
        """RDKit-compatible ``rdMolStandardize.StereoParent(mol)``."""
        ...

    def rdkit_super_parent(self) -> Mol:
        """RDKit-compatible ``rdMolStandardize.SuperParent(mol)``."""
        ...

    def canonical_tautomer_checked(self) -> Mol:
        """:meth:`canonical_tautomer` without its fallback: raises ``ValueError``
        where RDKit's algorithm cannot handle the molecule."""
    def canonical_tautomer_with_report(self) -> tuple[Mol, dict[str, str | None]]:
        """:meth:`canonical_tautomer` with ``{"method": "rdkit" or "native", "reason": ...}``."""
    def fragment_parent_with_report(self) -> tuple[Mol, dict[str, str | None]]:
        """:meth:`fragment_parent` with ``{"method": "rdkit" or "native", "reason": ...}``."""
    def charge_parent_with_report(self) -> tuple[Mol, dict[str, str | None]]:
        """:meth:`charge_parent` with ``{"method": "rdkit" or "native", "reason": ...}``."""
    def canonical_tautomer(self) -> Mol:
        """RDKit's canonical tautomer as a new Mol with the same atom order.

        The molecule of ``TautomerEnumerator().Canonicalize(mol)``;
        :meth:`rdkit_canonical_tautomer` gives its RDKit SMILES. As in RDKit, a
        stereocentre through which a proton can move loses its configuration
        (L-alanine comes back without ``@``). Explicit hydrogen atoms are merged
        into their neighbours. Where RDKit cannot sanitize the
        molecule, the result is that of :meth:`native_canonical_tautomer`.
        """
        ...

    def native_canonical_tautomer(self) -> Mol:
        """Canonical tautomer by chematic's own rules, as :meth:`standardize` uses.

        It keeps stereocentres. This was :meth:`canonical_tautomer` up to 1.4.
        """
        ...

    def enumerate_tautomers(self) -> list[Mol]:
        """Return all tautomers as a list of Mol objects."""
        ...

    def local_cation_resonance(
        self, max_forms: int = 32, max_transforms: int = 1024, max_atoms: int = 256,
    ) -> dict:
        """Enumerate bounded local N/O/S-C-N/O/S cation shifts.

        Returns forms, status, scope and transforms_attempted. Preserves indexed
        H/isotope placement; rejects stereo/query inputs and invalid limits.
        """
        ...

    def resonance_structures(
        self,
        *,
        allow_incomplete_octets: bool = False,
        allow_charge_separation: bool = False,
        kekule_all: bool = False,
        unconstrained_cations: bool = False,
        unconstrained_anions: bool = False,
        max_structures: int = 1000,
        max_steps: int = 20_000_000,
    ) -> dict:
        """Enumerate resonance structures as RDKit's ResonanceMolSupplier does.

        Returns structures (Kekulé Mols, most important first), status,
        conjugated_systems and changes_stereo_bond. Hydrogens never move.
        """
        ...

    def enumerate_stereoisomers(self) -> list[Mol]:
        """Return the unique stereoisomers of unspecified centres and double
        bonds (C, N, P, S) as Mol objects.

        The six-site budget excludes CH2 and identical terminal ligands;
        symmetric ring candidates remain eligible for pseudoasymmetry.
        Returns an empty list above that budget. Preserves graph metadata and
        independently copies molecule properties.
        """
        ...

    def rdkit_parsed(self) -> Mol:
        """``Chem.MolFromSmiles(s)`` (RDKit 2026.03.1) as a chematic molecule:
        RDKit's atom order and hydrogen removal, aromaticity, hydrogen counts
        and kept stereo tags."""
        ...
    def rdkit_add_hydrogens(self) -> Mol:
        """``Chem.AddHs(Chem.MolFromSmiles(s))`` (RDKit 2026.03.1): SMILES
        ``[H]`` atoms removed as RDKit's reader removes them, then all
        hydrogens added after the heavy atoms."""
        ...
    def rdkit_atropisomers(self) -> list[tuple[int, int, str]]:
        """Atropisomer (axial) bonds as RDKit 2026.09.3 stores them:
        ``[(begin_atom, end_atom, "CW" | "CCW")]`` in bond order, the sense
        taken from the lower-numbered other neighbour of each end. Read from
        MolBlock wedges or 3D coordinates and CXSMILES ``wU``/``wD``."""
        ...
    def add_hydrogens(self) -> Mol:
        """Return a copy with all implicit hydrogens made explicit."""
        ...

    def remove_hydrogens(self) -> Mol:
        """Return a copy with all explicit hydrogen atoms removed."""
        ...

    def remove_stereo(self) -> Mol:
        """Return a copy with all stereochemistry assignments removed."""
        ...

    def remove_isotopes(self) -> Mol:
        """Return a copy with all isotope labels removed."""
        ...

    def largest_fragment(self) -> Mol:
        """Return the largest covalently connected fragment."""
        ...

    def connected_components_with_atom_indices(self) -> list[tuple[Mol, list[int]]]:
        """Connected components with ``source[i]`` = original index of fragment atom ``i``."""
        ...

    def connected_components(self) -> list[Mol]:
        """Split this molecule into its connected components (fragments).

        Returns one :class:`Mol` per connected component.
        A fully connected molecule returns a single-element list.

        Equivalent to RDKit ``Chem.GetMolFrags(mol, asMols=True)``.

        Example::

            mol = chematic.from_smiles("CC.[NH3]")
            parts = mol.connected_components()   # [Mol("CC"), Mol("N")]
            assert len(parts) == 2
        """
        ...

    def is_same_as(self, other: Mol) -> bool:
        """Return True if this molecule and other represent the same chemical structure.

        Uses canonical SMILES comparison (reliable after fix for issue #14).
        Equivalent to :func:`chematic.are_identical`.

        Example::

            m1 = chematic.from_smiles("CC(=O)O")
            m2 = chematic.from_smiles("OC(C)=O")
            assert m1.is_same_as(m2)    # True — same acetic acid
            assert not m1.is_same_as(chematic.from_smiles("CCO"))
        """
        ...

    def neutralize(self) -> Mol:
        """Return a charge-neutralized copy."""
        ...

    def brics_fragments(self) -> list[Mol]:
        """Fragment the molecule using BRICS rules.

        When no BRICS-breakable bonds are found, returns a list containing the
        original molecule (not an empty list).
        """
        ...

    # -- Extended fingerprints -----------------------------------------------

    def map4(self) -> list[int]:
        """MAP4 fingerprint (Minervini 2020) — 1024 u32 hash values.

        Use :func:`tanimoto_map4` for similarity (not :func:`tanimoto`).

        Example::

            sim = chematic.tanimoto_map4(mol1.map4(), mol2.map4())
        """
        ...

    def map4_numpy(self) -> ndarray:
        """MAP4 fingerprint as a numpy array of shape ``(1024,)`` dtype ``uint32``."""
        ...

    def erg(self) -> bytes:
        """Extended Reduced Graph (ERG) fingerprint as bytes (256 bytes = 2048 bits)."""
        ...

    # -- Extended descriptors ------------------------------------------------

    def logd(self, ph: float = 7.4) -> float:
        """LogD at a given pH — accounts for ionization of acids/bases.

        Default pH is 7.4 (physiological). More relevant than LogP for ADMET.
        """
        ...

    def logd_profile(self) -> list[tuple[float, float]]:
        """LogD profile — list of ``(pH, LogD)`` pairs from pH 0 to 14 (28 steps)."""
        ...

    def mqn(self) -> list[int]:
        """Molecular Quantum Numbers — 42-element topological descriptor vector.

        Returns a list of 42 integers. Reference: Ertl et al., *J. Chem. Inf. Model.* 2009.
        """
        ...

    def logp_per_atom(self) -> list[float]:
        """Per-atom Crippen LogP contributions — one float per heavy atom, in atom order."""
        ...

    def tpsa_per_atom(self) -> list[float]:
        """Per-atom TPSA contributions (Ertl 2000) — one float per heavy atom, in atom order.

        Only N and O atoms have non-zero contributions. ``sum(mol.tpsa_per_atom()) == mol.tpsa``.

        Example::

            aspirin = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
            ta = aspirin.tpsa_per_atom()
            assert len(ta) == aspirin.heavy_atoms
        """
        ...

    def logp_map_svg(self) -> str:
        """2D SVG with atoms coloured by their Crippen LogP contribution.

        Positive (lipophilic) atoms → blue; negative (hydrophilic) atoms → red;
        zero-contribution atoms → white (no tint).

        Example::

            svg = mol.logp_map_svg()
            with open("logp_map.svg", "w") as f:
                f.write(svg)
        """
        ...

    def tpsa_map_svg(self) -> str:
        """2D SVG with atoms coloured by their TPSA contribution.

        TPSA-contributing atoms (N, O) → blue; carbon and halogens → white.

        Example::

            svg = mol.tpsa_map_svg()
        """
        ...

    def similarity_map_svg(self, weights: list[float]) -> str:
        """2D SVG with atoms coloured by custom per-atom weights.

        ``weights``: one float per heavy atom. Positive → blue, negative → red, zero → white.
        Weights are normalised to the maximum absolute value before colour mapping.

        Example::

            weights = mol.logp_per_atom()
            svg = mol.similarity_map_svg(weights)
        """
        ...

    def isotope_distribution(self, resolution: float = 0.001, max_peaks: int = 1_000_000, *, mass_source: Literal["rdkit", "nubase2020"] = "rdkit") -> list[tuple[float, float]]:
        """Isotopic distribution — list of ``(mass, relative_intensity)`` pairs.

        The highest-intensity peak is normalised to 1.0. ``mass_source`` is
        ``"rdkit"`` or ``"nubase2020"``; natural abundances remain RDKit's.
        """
        ...

    def isotope_distribution_approximate(
        self, bin_width_da: float = 0.001, max_discarded_probability: float = 1e-6,
        max_peaks: int = 10_000, max_intermediate_peaks: int = 100_000,
        max_interactions: int = 5_000_000, *,
        mass_source: Literal["rdkit", "nubase2020"] = "rdkit",
    ) -> ApproximateIsotopeDistribution:
        """Approximate neutral isotope peaks with probability and work limits.

        Probability accounting is an estimate, not a certified per-peak error.
        Mass source defaults to RDKit; natural abundances always use RDKit's table.
        Missing isotope data, impossible budgets and resource limits raise ValueError.
        """
        ...

    # -- Chemical analysis ---------------------------------------------------

    def functional_groups(self) -> list[dict]:
        """Identify functional groups (Ertl 2017 algorithm).

        Returns a list of dicts, each with:
          ``atom_indices`` (list of int), ``atom_types`` (str, e.g. ``"N,O"``).
        """
        ...

    def scaffold_network(self) -> list[str]:
        """Schuffenhauer scaffold parents — list of SMILES (outermost scaffold first)."""
        ...

    # -- 3D generation -------------------------------------------------------

    def generate_3d(self) -> list[list[float]]:
        """Generate 3D coordinates with RDKit-compatible ETKDG (seed 42).

        The same coordinates as :meth:`generate_3d_etkdg` and
        :func:`chematic.bulk.generate_3d`: they keep the stereo of the molecule,
        and DREIDING-minimised coordinates are returned when embedding fails.
        :meth:`generate_3d_dreiding` is the faster method used up to 1.4.

        Returns a list of ``[x, y, z]`` lists (Å), one per heavy atom.
        Use the returned coords with :meth:`whim`, :meth:`getaway`,
        :meth:`mmff94_energy_breakdown`, :meth:`to_pdb`, etc.

        Example::

            coords = mol.generate_3d()
            pdb = mol.to_pdb(coords)
        """
        ...

    def generate_3d_dreiding(self) -> list[list[float]]:
        """Generate rough 3D coordinates (distance geometry + DREIDING minimization).

        About ten times as fast as :meth:`generate_3d`, but the coordinates often
        do not have the configuration of the molecule's stereocentres.
        """
        ...

    def conformer_ensemble(
        self,
        n: int,
        rmsd_threshold: float = 0.5,
    ) -> list[list[list[float]]]:
        """Generate multiple conformers with RMSD-based pruning.

        Deprecated: emits ``DeprecationWarning``. Use ``conformer_ensemble_v2``
        or :meth:`compact_conformer_ensemble`.

        Returns a list of coordinate arrays — each is a ``[[x,y,z], ...]`` list.

        Args:
            n: Number of conformers to attempt.
            rmsd_threshold: Minimum RMSD (Å) between retained conformers.
        """
        ...

    # -- 3D descriptors ------------------------------------------------------

    def whim(self, coords: list[list[float]]) -> list[float]:
        """WHIM 3D descriptors (Todeschini & Gramatica 1997).

        ``coords``: ``[[x,y,z], ...]`` list (Å), one per heavy atom.
        Returns a flat list of floats (shape/symmetry descriptors).
        """
        ...

    def getaway(self, coords: list[list[float]]) -> list[float]:
        """GETAWAY 3D descriptors (Consonni et al. 2002).

        ``coords``: ``[[x,y,z], ...]`` list (Å), one per heavy atom.
        """
        ...

    def rdkit_autocorr3d(
        self, coords: list[list[float]], weights: list[float] | None = None
    ) -> list[float]:
        """RDKit ``CalcAUTOCORR3D`` (80 values; 10 with ``weights``).

        ``coords``: one row per atom, explicit H included. ``weights`` stands in
        for RDKit's ``CustomAtomProperty`` (one value per atom).
        """
        ...

    def rdkit_rdf(
        self, coords: list[list[float]], weights: list[float] | None = None
    ) -> list[float]:
        """RDKit ``CalcRDF`` (210 values; 30 with ``weights``)."""
        ...

    def rdkit_morse(
        self, coords: list[list[float]], weights: list[float] | None = None
    ) -> list[float]:
        """RDKit ``CalcMORSE`` (224 values; 32 with ``weights``).

        Same values as RDKit for the same atom order. As in RDKit, a value on
        a rounding tie can differ by 0.001 between atom orders of one molecule.
        """
        ...

    def rdkit_whim(
        self,
        coords: list[list[float]],
        thresh: float = 0.001,
        weights: list[float] | None = None,
    ) -> list[float]:
        """RDKit ``CalcWHIM`` (114 values; 17 with ``weights``)."""
        ...

    def rdkit_getaway(
        self,
        coords: list[list[float]],
        precision: int = 2,
        weights: list[float] | None = None,
    ) -> list[float]:
        """RDKit ``CalcGETAWAY`` (273 values; 45 with ``weights``)."""
        ...

    def rdkit_coulomb_matrix(self, coords: list[list[float]]) -> list[list[float]]:
        """RDKit ``CalcCoulombMat``: n x n Coulomb matrix."""
        ...

    def rdkit_tfd(
        self,
        coords1: list[list[float]],
        coords2: list[list[float]],
        *,
        use_weights: bool = True,
        max_dev: str = "equal",
        symm_radius: int = 2,
        ignore_colinear_bonds: bool = True,
    ) -> float:
        """RDKit ``TorsionFingerprints.GetTFDBetweenConformers`` for one pair."""
        ...

    def rdkit_tfd_matrix(
        self,
        conformers: list[list[list[float]]],
        *,
        use_weights: bool = True,
        max_dev: str = "equal",
        symm_radius: int = 2,
        ignore_colinear_bonds: bool = True,
    ) -> list[float]:
        """RDKit ``GetTFDMatrix``: lower triangle, row by row."""
        ...

    def rdkit_torsion_lists(
        self,
        *,
        max_dev: str = "equal",
        symm_radius: int = 2,
        ignore_colinear_bonds: bool = True,
    ) -> tuple[list[tuple[list[tuple[int, int, int, int]], float]], list[tuple[list[tuple[int, int, int, int]], float]]]:
        """RDKit ``CalculateTorsionLists``: ``(non_ring, ring)``."""
        ...

    def rdkit_torsion_weights(self, *, ignore_colinear_bonds: bool = True) -> list[float]:
        """RDKit ``CalculateTorsionWeights`` (central bond chosen automatically)."""
        ...

    def eem_charges(self, coords: list[list[float]]) -> list[float]:
        """EEM partial charges; ionic charges sum to the molecule formal charge."""
        ...

    def autocorr_3d(self, coords: list[list[float]]) -> list[float]:
        """3D autocorrelation descriptors.

        ``coords``: ``[[x,y,z], ...]`` list (Å), one per heavy atom.
        """
        ...

    # -- 3D file I/O ---------------------------------------------------------

    def to_pdb(self, coords: list[list[float]]) -> str:
        """Write this molecule's 3D structure to PDB format.

        ``coords``: ``[[x,y,z], ...]`` list (Å), one per heavy atom.
        """
        ...

    def to_xyz(self, coords: list[list[float]], comment: str = "") -> str:
        """Write this molecule's 3D structure to XYZ format.

        ``coords``: ``[[x,y,z], ...]`` list (Å), one per heavy atom.
        """
        ...

    def rdkit_embed_square_planar(self, *, random_seed: int = 42, max_iterations: int = 0, trans_min_degrees: float = 150.0, cis_tolerance_degrees: float = 30.0) -> list[list[float]]: ...
    def rdkit_embed_square_planar_with_retry(self, *, random_seed: int = 42, max_iterations: int = 0, trans_min_degrees: float = 150.0, cis_tolerance_degrees: float = 30.0) -> dict[str, Any]: ...
    def rdkit_embed_square_planar_checked(self, *, max_unit_triple_product: float, random_seed: int = 42, max_iterations: int = 0, trans_min_degrees: float = 150.0, cis_tolerance_degrees: float = 30.0) -> dict[str, Any]: ...
    def square_planar_geometry_diagnostics(self, coords: Iterable[Sequence[float]]) -> list[dict[str, Any]]: ...
    def stereo_3d_diagnostics(self, coords: Iterable[Sequence[float]], *, require_regular_geometry: bool = False) -> dict[str, Any]: ...
    def repair_stereo_3d(self, coords: Iterable[Sequence[float]], *, clash_cutoff: float | None = None, max_alternative_attempts: int = 0, require_regular_geometry: bool = False) -> dict[str, Any]: ...
    def check_geometry(self, coordinates: Iterable[Sequence[float]], *, bond_relative_tolerance: float = 0.5, nonbonded_min_distance: float = 1.2) -> dict[str, Any]:
        """Screen supplied atom-order Cartesian coordinates in Angstrom, read-only.

        Returns atom_count, thresholds used, bonds_checked, skipped_bonds,
        max_relative_bond_deviation (None without supported bonds),
        bond_violations (bond/atoms/distance/reference_length/relative_deviation),
        nonbonded_clashes (atoms/distance), stereo_groups_not_evaluated, and
        stereo (tetrahedral/double_bond rows plus n_declared/n_satisfied/
        n_violations/n_unevaluable). Stereo rows retain status/rejection_reason
        and original atom or bond indices. There is no universal validity flag.

        Bond reference lengths reuse the embedding model's covalent radii and
        bond-order scales. Dative/zero/quadruple/query bonds or wildcard endpoints
        are skipped explicitly. All graph bonds exclude nonbonded comparisons;
        1-3 pairs and separate fragments are included. Declared tetrahedral/E/Z
        stereo only; enhanced group semantics are counted as unchecked.
        Unspecified stereo, valence, angles, torsions and energies are not checked.

        Requires 1..2048 atoms, one finite triple per atom, each component within
        +/-1e6 Angstrom, finite bond tolerance in [0,1) and positive finite clash
        cutoff. Bad inputs raise ValueError; wrong types may raise TypeError.
        Iterables consume at most atom_count + 1 rows; source errors propagate.
        O(N^2) time/output; no embedding, minimization, atom sorting or mutation.
        """

    def sasa_with_radii_checked(self, coordinates: Iterable[Sequence[float]], radii: Iterable[float], *, probe_radius: float = 1.4, sphere_points: int = 960) -> dict[str, Any]:
        """Native Shrake-Rupley total/per_atom SASA with explicit coordinates/radii.

        Uses Angstrom and square Angstrom; one positive radius per atom,
        including explicit H. No defaults or coordinate generation. Accepts
        empty molecules, <=2048 atoms, 32..65536 sphere points, and <=50 million
        potential point-neighbor checks. Invalid/nonfinite data, ambiguous
        coincident equal spheres and numeric/work limits raise ValueError.
        Wrong types raise TypeError; shape errors may raise ValueError.
        Iterables consume at most atom_count + 1 items; source errors propagate.
        Integers outside signed 64-bit range raise OverflowError. Sampling
        error remains; this is not a FreeSASA/RDKit compatibility API.
        """

    def sasa_per_atom_3d(self, coords: list[list[float]]) -> list[float]:
        """Per-atom Solvent-Accessible Surface Area (Å²) from explicit 3D coordinates.

        Uses the Shrake-Rupley algorithm (probe 1.4 Å, 100 sphere points/atom).
        Unlike :meth:`sasa_per_atom` (which generates DG coords internally), this method
        accepts coordinates from :meth:`generate_3d`, :meth:`minimize_mmff94`, etc.

        Example::

            coords = mol.generate_3d()
            per_atom = mol.sasa_per_atom_3d(coords)
            total = sum(per_atom)
        """
        ...

    # -- Force field analysis ------------------------------------------------

    def mmff_force_field(
        self,
        coords: list[list[float]],
        variant: str = "MMFF94",
        non_bonded_thresh: float = 100.0,
        ignore_interfrag_interactions: bool = True,
        *,
        partial_charges: Iterable[float] | None = None,
    ) -> MolecularForceField:
        """Build MMFF94/MMFF94s with optional atom-ordered partial charges.

        Charges use elementary-charge units and require one finite value per
        atom, including explicit H. No normalization or charge-sum check is
        applied. Only electrostatics change; rebuild to change charges.
        Iterables consume at most atom_count + 1 items; source errors propagate.
        Invalid counts, values or included-pair coefficients raise ValueError.
        This opt-in hybrid charge model is not standard MMFF parametrization.
        """
        ...

    def uff_force_field(
        self,
        coords: list[list[float]],
        vdw_thresh: float = 10.0,
        ignore_interfrag_interactions: bool = True,
    ) -> MolecularForceField:
        """Build a reusable RDKit-compatible UFF force field."""
        ...

    def mmff94_total_energy(
        self, coords: list[list[float]], ignore_interfrag_interactions: bool = False
    ) -> float:
        """Total MMFF94 force field energy in kcal/mol for the given 3D coordinates.

        Returns ``0.0`` if MMFF94 typing fails. Complements :meth:`mmff94_energy_breakdown`.

        Example::

            coords = mol.generate_3d()
            e = mol.mmff94_total_energy(coords)
        """
        ...

    def refine_mmff94_with_explicit_hydrogens(
        self,
        coords: list[list[float]],
        max_iters: int = 200,
        hydrogen_variant: int = 0,
    ) -> tuple[list[list[float]], list[list[float]], float, bool, int, float]:
        """Add implicit hydrogens at RDKit-compatible 3D positions, refine the
        complete molecule with MMFF94, and return ``(heavy_coords,
        all_atom_coords, energy, converged, iterations, max_residual_force)``.
        Pair ``all_atom_coords`` with :meth:`add_hydrogens`. Positive
        ``hydrogen_variant`` values deterministically sample terminal
        heteroatom-H rotamers.
        """
        ...

    def mmff94_atom_types(self) -> list[str]:
        """Per-atom MMFF94 force field type names.

        Returns one string per heavy atom (e.g. ``"C_sp3"``, ``"C=O"``, ``"N_amide"``).
        Returns an empty list if MMFF94 typing is not supported for this molecule.
        Equivalent to RDKit ``AllChem.MMFFGetMoleculeProperties(mol).GetMMFFAtomType(i)``.
        """
        ...

    def mmff94_charges_3d(self, coords: list[list[float]]) -> list[float]:
        """MMFF94 partial charges incorporating 3D polarization effects.

        Requires 3D coordinates (from :meth:`generate_3d`).
        More accurate than :meth:`mmff94_charges` (2D topology only) for polar molecules.
        Returns one float per heavy atom.

        Raises:
            ValueError: if MMFF94 typing fails or coords length mismatches atom count.

        Example::

            coords = mol.generate_3d()
            charges = mol.mmff94_charges_3d(coords)
        """
        ...

    def mmff94_energy_breakdown(
        self, coords: list[list[float]], ignore_interfrag_interactions: bool = False
    ) -> dict[str, float]:
        """MMFF94 energy breakdown for given 3D coordinates.

        Returns a dict with keys: ``bond``, ``angle``, ``stretch_bend``,
        ``torsion``, ``oop``, ``vdw``, ``electrostatic``, ``total`` (kcal/mol).
        ``ignore_interfrag_interactions=True`` leaves out van der Waals and
        electrostatic pairs between disconnected fragments, as RDKit's
        ``MMFFGetMoleculeForceField`` does by default.

        Raises:
            ValueError: for atoms not parameterised by MMFF94.
        """
        ...

    def mmff94_bounded_analytic_gradient(
        self, coords: list[list[float]]
    ) -> list[list[float]]:
        """Return the experimental analytic MMFF94 gradient.

        This validation API differentiates the same prepared objective as
        :meth:`mmff94_energy_breakdown`. The default production minimizer still
        uses finite differences until the full A6 gates pass.

        Raises:
            ValueError: for coordinate-count mismatch or unsupported MMFF94 typing.
        """
        ...

    def embed_pipeline_v2(self, config: "PipelineV2Config") -> dict[str, object]:
        """Run the opt-in v2 embedding pipeline.

        Torsion-knowledge-aware distance geometry + stereo verification/repair
        + policy-gated force field, applied directly to this ``Mol``'s own
        atom order (never canonicalizes/reparses first -- coordinates and
        every atom/bond index in the result correspond 1:1 to this ``Mol``'s
        existing atom/bond tables).

        Returns a dict with keys: ``coords``, ``embed_stats``,
        ``bound_adjustment_report``, ``torsion_knowledge_report``,
        ``ring_torsion_evidence``, ``torsion_optimization_report``,
        ``stereo_before``, ``stereo_repair``, ``stereo_after_repair``,
        ``force_field``, ``final_stereo``, ``final_validation``,
        ``elapsed_ms_by_stage``.

        Raises:
            PipelineV2Error: on pipeline failure. ``error.diagnostics`` carries
                the same per-stage partial evidence as a Rust
                ``PipelineV2Failure`` -- ``diagnostics["last_known_coords"]``
                is diagnostic only, never a usable result.
        """
        ...

    def mmff94_torsion_scan(
        self,
        coords: list[list[float]],
        atom_i: int,
        atom_j: int,
        atom_k: int,
        atom_l: int,
        steps: int = 36,
    ) -> list[tuple[float, float]]:
        """Scan a torsion dihedral over 360°.

        Returns a list of ``(angle_deg, energy_kcal)`` pairs.
        The molecule is not modified.
        """
        ...

    # -- Sprint 2: additional descriptors & fingerprints --------------------

    @property
    def xlogp3(self) -> float:
        """XLogP3 — alternative logP (Wang et al. 2000)."""
        ...

    def xlogp3_per_atom(self) -> list[float]:
        """Per-atom XLogP3 contributions — one float per heavy atom."""
        ...

    def autocorr_2d(self) -> list[float]:
        """2D autocorrelation descriptors (mordred/Dragon compatible)."""
        ...

    @property
    def hall_kier_alpha(self) -> float:
        """Hall-Kier alpha — correction term for kappa shape indices."""
        ...

    @property
    def zagreb_m2(self) -> int:
        """Second Zagreb index M2 — Σ(deg(a) × deg(b)) over all heavy-atom bonds.

        Complements :attr:`zagreb_m1` (Σ deg(v)²). Both measure molecular branching;
        M2 is edge-based while M1 is vertex-based.

        Example::

            ethane = chematic.from_smiles("CC")
            ethane.zagreb_m2  # 1 (one bond, degree-1 × degree-1)
            benzene = chematic.from_smiles("c1ccccc1")
            benzene.zagreb_m2  # 24 (6 bonds × (2×2))
        """
        ...

    def peoe_vsa(self) -> list[float]:
        """PEOE VSA — van der Waals surface area bins by partial charge."""
        ...

    def slogp_vsa(self) -> list[float]:
        """SLogP VSA — van der Waals surface area bins by SLogP contribution."""
        ...

    def smr_vsa(self) -> list[float]:
        """SMR VSA — van der Waals surface area bins by molar refractivity."""
        ...

    def estate_vsa(self) -> list[float]:
        """EState VSA — van der Waals surface area bins by E-state index."""
        ...

    def usrcat(self) -> list[float]:
        """USRCAT — 42-element topological shape/pharmacophore descriptor."""
        ...

    def to_sdf_with_charges(
        self,
        coords: list[list[float]],
        charges: list[float],
    ) -> str:
        """Write molecule as 3D SDF with ``> <PARTIAL_CHARGES>`` property."""
        ...

    def pharmacophore_fp(self, version: int = 2) -> bytes:
        """Pharmacophore 2D fingerprint (256 bytes = 2048 bits). Compatible with :func:`tanimoto`.

        ``version=2`` (default, :data:`PHARMACOPHORE_FP_VERSION`) encodes all 21
        feature-type pairs. ``version=1`` reproduces chematic 1.2.12 and older,
        which only encode the 6 donor pairs. Compare only fingerprints of the
        same version.
        """
        ...

    def pharmacophore_fp_3d(
        self, coords: Sequence[Sequence[float]], version: int = 2
    ) -> bytes:
        """3D pharmacophore fingerprint (256 bytes = 2048 bits); same versions as :meth:`pharmacophore_fp`."""
        ...

    def mhfp(self) -> list[int]:
        """MHFP — 128 u64 hash values. Use :func:`tanimoto_mhfp` for similarity."""
        ...

    def mhfp_config(
        self,
        radius: int = 2,
        num_hashes: int = 128,
        seed: int = 0,
    ) -> list[int]:
        """MinHash fingerprint with custom parameters.

        Returns a list of ``num_hashes`` unsigned 64-bit integers.
        Use :func:`tanimoto_mhfp` for similarity comparison.

        Args:
            radius: circular subgraph radius (default 2, like ECFP4).
            num_hashes: fingerprint length in hash slots (default 128).
            seed: hash seed for reproducibility (default 0).

        Example::

            fp = mol.mhfp_config(radius=3, num_hashes=256)
            sim = chematic.tanimoto_mhfp(fp, other.mhfp_config(radius=3, num_hashes=256))
        """
        ...

    def rdkit_mhfp(
        self,
        n_permutations: int = 2048,
        seed: int = 42,
        radius: int = 3,
        rings: bool = True,
        isomeric: bool = False,
        kekulize: bool = False,
        min_radius: int = 1,
        normalize_hydrogens: bool = False,
    ) -> list[int]:
        """RDKit's MHFP: ``MHFPEncoder(n_permutations, seed).EncodeMol(...)`` (RDKit 2026.09).

        ``normalize_hydrogens=True`` (chematic option) rewrites the molecule as
        RDKit's canonical SMILES first, so explicit-hydrogen spellings give one
        value. Compare two with :func:`tanimoto_mhfp`.
        """
        ...

    def rdkit_secfp(
        self,
        length: int = 2048,
        radius: int = 3,
        rings: bool = True,
        isomeric: bool = False,
        kekulize: bool = False,
        min_radius: int = 1,
        normalize_hydrogens: bool = False,
    ) -> bytes:
        """RDKit's SECFP (``MHFPEncoder.EncodeSECFPMol``), packed LSB-first."""
        ...

    def rdkit_secfp_numpy(
        self,
        length: int = 2048,
        radius: int = 3,
        rings: bool = True,
        isomeric: bool = False,
        kekulize: bool = False,
        min_radius: int = 1,
        normalize_hydrogens: bool = False,
    ) -> ndarray:
        """:meth:`rdkit_secfp` as a NumPy bit vector."""
        ...

    def rdkit_mhfp_shingles(
        self,
        radius: int = 3,
        rings: bool = True,
        isomeric: bool = False,
        kekulize: bool = False,
        min_radius: int = 1,
        normalize_hydrogens: bool = False,
    ) -> list[str]:
        """RDKit's MHFP/SECFP shingles (``MHFPEncoder.CreateShinglingFromMol``)."""
        ...

    # -- Sprint 3: charges, structure analysis, 3D shape, conformer tools ----

    def gasteiger_report(
        self,
        *,
        iterations: int = 12,
        parameters: list[tuple[float, float, float] | None] | None = None,
        initial_charges: list[float] | None = None,
        strict: bool = False,
    ) -> dict:
        """Gasteiger charges with chosen inputs, diagnostics and extrema."""
        ...

    def gasteiger_charges(self) -> list[float]:
        """Gasteiger–Marsili partial charges, one float per atom of this
        molecule, bit-identical to RDKit's ``ComputeGasteigerCharges``.

        With implicit hydrogens each heavy atom carries its hydrogens' pooled
        charge. Docking programs need polar hydrogens as atoms (AutoDock Vina
        types hydrogen-bond donors from them), so for docking compute the
        charges on the explicit-hydrogen molecule::

            mh = chematic.from_smiles(smiles).rdkit_add_hydrogens()
            coords = mh.rdkit_embed(random_seed=42)  # every atom, H included
            charges = mh.gasteiger_charges()         # every atom, H included
            pdbqt = mh.to_pdbqt([tuple(p) for p in coords], charges, "LIG")

        ``to_pdbqt`` writes a rigid body without a torsion tree; a flexible
        Vina ligand also needs ``ROOT``/``BRANCH``/``TORSDOF`` records.
        ``scripts/validation/ligand_prep_rdkit_diff.py`` diffs these stages
        against RDKit on your own inputs.
        """
        ...

    def cip_stereo(self, mode: str = "accurate") -> list[dict]:
        """CIP stereochemistry assignments — list of ``{"atom_idx": int, "descriptor": str}`` dicts.

        Double-bond descriptors are ``"E"``, ``"Z"``, ``"seqCis"`` or ``"seqTrans"``.
        Entries for individual bonds carry ``"bond_idx"`` and ``"bond_atoms"``.
        Odd cumulenes in accurate mode carry the full path as ``"cumulene_atoms"``.
        Atropisomer axes in accurate mode get ``"P"``/``"M"`` (``"p"``/``"m"``).
        ``mode="accurate"`` (the default since 1.2.13) uses the
        hierarchical-digraph engine that matches RDKit's ``rdCIPLabeler``;
        ``mode="legacy"`` (deprecated, emits ``DeprecationWarning``) keeps the
        pre-1.2.13 fast engine for reproducing old output only. Accurate labels
        that flip with the ring's Kekulé spelling carry ``"kekule_dependent":
        True``. Saturated ring lone-pair centres use the recorded ligand order.
        Call :meth:`rdkit_parsed` first to apply RDKit's reader conventions.
        Unresolved atoms are listed by :meth:`cip_stereo_unresolved`.
        """
        ...

    def cip_stereo_unresolved(self) -> list[dict]:
        """Atoms ``cip_stereo(mode="accurate")`` leaves without an R/S label.

        ``{"atom_idx": int, "reason": str}`` dicts; ``reason`` is ``"tied"``,
        ``"budget_exceeded"``, ``"oracle_unstable"`` or ``"lone_pair_center"``.
        """
        ...

    def pains_alerts(self) -> list[str]:
        """Names of PAINS structural alerts matched by this molecule."""
        ...

    def brenk_alerts(self) -> list[str]:
        """Names of Brenk instability/toxicity alerts matched by this molecule."""
        ...

    @property
    def bbb_score(self) -> float:
        """Blood-brain barrier penetration score (0 = low, 1 = high penetration).

        See :meth:`admet` for the full profile.
        """
        ...

    @property
    def caco2(self) -> float:
        """Predicted Caco-2 intestinal permeability (nm/s). Higher = better oral absorption."""
        ...

    @property
    def herg_risk(self) -> float:
        """hERG cardiac toxicity risk score (0 = low, 1 = high risk)."""
        ...

    @property
    def cyp3a4_risk(self) -> float:
        """CYP3A4 inhibition risk score (0 = low, 1 = high)."""
        ...

    def ames_alerts(self) -> list[str]:
        """Names of Ames mutagenicity SMARTS alerts matched by this molecule.

        An empty list means the molecule passes all Ames filters
        (equivalent to :attr:`ames_passes` returning ``True``).
        Complements :meth:`pains_alerts` and :meth:`brenk_alerts`.

        Example::

            alerts = mol.ames_alerts()   # ["aromatic_amine", ...]
        """
        ...

    def named_functional_groups(self) -> list[str]:
        """Named functional groups detected — list of group names (e.g. ``"carboxyl"``)."""
        ...

    def pmi(self, coords: list[list[float]]) -> list[float]:
        """Principal Moments of Inertia — ``[PMI1, PMI2, PMI3]`` (ascending order)."""
        ...

    def npr(self, coords: list[list[float]]) -> list[float]:
        """Normalised Principal Moments — ``[NPR1, NPR2]``. Values in [0, 1]."""
        ...

    def asphericity(self, coords: list[list[float]]) -> float:
        """Asphericity — deviation from a perfect sphere. Range [0, 1]."""
        ...

    def eccentricity(self, coords: list[list[float]]) -> float:
        """Eccentricity — elongation measure. Range [0, 1]."""
        ...

    def radius_of_gyration(self, coords: list[list[float]]) -> float:
        """Radius of gyration (Å)."""
        ...

    def plane_of_best_fit(self, coords: list[list[float]]) -> float:
        """Plane of Best Fit (PBF) — deviation from least-squares plane (Å)."""
        ...

    def generate_3d_etkdg(self) -> list[list[float]]:
        """Generate 3D coordinates with RDKit-compatible ETKDG (seed 42).

        One ``[x, y, z]`` per atom of the molecule. Hydrogens are added for the
        embedding and left out of the result. If embedding fails,
        DREIDING-minimised coordinates are returned;
        :meth:`generate_3d_etkdg_report` says which happened.
        """
        ...

    def generate_3d_etkdg_report(self) -> dict[str, object]:
        """:meth:`generate_3d_etkdg` with the method used.

        Returns ``coords``, ``method`` (``"etkdg"`` or ``"dreiding"``) and
        ``etkdg_error`` (None for ETKDG coordinates).
        """
        ...

    def get_dihedral(
        self,
        coords: list[list[float]],
        i: int,
        j: int,
        k: int,
        l: int,
    ) -> Optional[float]:
        """Measure dihedral angle i–j–k–l in degrees. Returns ``None`` if collinear."""
        ...

    def set_dihedral(
        self,
        coords: list[list[float]],
        i: int,
        j: int,
        k: int,
        l: int,
        angle_deg: float,
    ) -> list[list[float]]:
        """Set dihedral i–j–k–l to ``angle_deg`` degrees. Returns new coords."""
        ...

    def get_bond_length(self, coords: list[list[float]], i: int, j: int) -> float:
        """Measure bond length between atoms i and j (Å)."""
        ...

    def get_bond_angle(self, coords: list[list[float]], i: int, j: int, k: int) -> float:
        """Measure bond angle i–j–k in degrees (j is the central atom)."""
        ...

    def set_bond_length(
        self,
        coords: list[list[float]],
        i: int,
        j: int,
        length: float,
    ) -> list[list[float]]:
        """Set bonded atoms i–j to ``length`` Å and return new coordinates.

        Atom i stays fixed. Atom j and every atom on its side of the bond move
        as one rigid fragment. Ring bonds raise ``ValueError``.
        """
        ...

    def set_bond_angle(
        self,
        coords: list[list[float]],
        i: int,
        j: int,
        k: int,
        angle_deg: float,
    ) -> list[list[float]]:
        """Set angle i–j–k to ``angle_deg`` and return new coordinates.

        Atoms i and j stay fixed. Atom k and every atom on its side of the
        j–k bond rotate as one rigid fragment. If both angle bonds belong to a
        ring, ``ValueError`` is raised.
        """
        ...

    def compute_canonical_transform(
        self,
        coords: list[list[float]],
        center: Optional[tuple[float, float, float]] = None,
        normalize_covar: bool = False,
        ignore_hs: bool = True,
    ) -> list[list[float]]:
        """Return the 4x4 transform that aligns a conformer to principal axes.

        This follows RDKit's ``ComputeCanonicalTransform`` geometry contract.
        Eigenvector signs are solver-dependent, so equivalent frames may
        differ by a 180-degree proper rotation across platforms.
        """
        ...

    def canonicalize_conformer(
        self,
        coords: list[list[float]],
        center: Optional[tuple[float, float, float]] = None,
        normalize_covar: bool = False,
        ignore_hs: bool = True,
    ) -> list[list[float]]:
        """Return a copy of ``coords`` centered and aligned to principal axes."""
        ...

    # -- Sprint 9 additions --------------------------------------------------

    def estate_indices(self) -> list[float]:
        """Per-atom E-state electrotopological indices (Kier & Hall).

        Returns one float per heavy atom. Equivalent to RDKit's
        ``EState.EState.EStateIndices(mol)``.

        Example::

            idx = mol.estate_indices()
        """
        ...

    def minimize_mmff94(self, coords: list[list[float]]) -> list[list[float]]:
        """Minimize 3D coordinates with the MMFF94 force field.

        Complements :meth:`minimize_uff`. Returns minimized coords as ``[[x,y,z], ...]``.
        When MMFF94 types every atom this equals RDKit ``MMFFOptimizeMolecule``
        (200 iterations); otherwise the coordinates are returned unchanged.
        :meth:`minimize_mmff94_report` says whether it worked.

        Example::

            coords = mol.generate_3d()
            minimized = mol.minimize_mmff94(coords)
        """
        ...

    def minimize_mmff94_report(
        self, coords: list[list[float]], *, max_iterations: int = 200
    ) -> dict[str, object]:
        """MMFF94 optimization that says whether it worked.

        Returns ``status`` (``"converged"``, ``"not_converged"``,
        ``"line_search_failed"``, ``"mmff_unavailable"`` or
        ``"invalid_coordinates"``), ``coords`` (the input ones when nothing was
        optimized), ``energy``, ``detail`` and ``implicit_hydrogens``.
        """
        ...

    def minimize_dreiding(self, coords: list[list[float]]) -> list[list[float]]:
        """Minimize 3D coordinates with the DREIDING force field.

        Returns minimized coordinates as ``[[x, y, z], ...]``.
        Complements :meth:`minimize_mmff94` and :meth:`minimize_uff`.

        Example::

            coords = mol.generate_3d()
            minimized = mol.minimize_dreiding(coords)
        """
        ...

    @property
    def num_unspecified_stereocenters(self) -> int:
        """Number of stereocenters with unspecified (unknown) configuration.

        Equivalent to RDKit's ``rdMolDescriptors.CalcNumUnspecifiedAtomStereoCenters(mol)``.
        """
        ...

    def whim_getaway(self, coords: list[list[float]]) -> list[float]:
        """Combined WHIM + GETAWAY 3D descriptor vector.

        Equivalent to concatenating :meth:`whim` and :meth:`getaway`.
        Useful for single-call 3D featurisation pipelines (mordred compatible).

        Example::

            coords = mol.generate_3d()
            vec = mol.whim_getaway(coords)
        """
        ...

    # -- Sprint 17: ames_alerts, clearance_score, mr_per_atom, mmff94_charges_3d -

    @property
    def clearance_score(self) -> float:
        """Predicted hepatic clearance score (raw float 0.0–1.0).

        Lower = slower clearance; higher = faster.
        Complements :attr:`clearance_class` which returns ``"Low"``/``"Medium"``/``"High"``.
        Useful for ML regression targets.
        """
        ...

    def mr_per_atom(self) -> list[float]:
        """Per-atom molar refractivity contributions.

        Returns one float per heavy atom. ``sum(mol.mr_per_atom()) ≈ mol.molar_refractivity``.

        Example::

            mr = mol.mr_per_atom()
        """
        ...

    def topological_distance_matrix(
        self, *, max_atoms: int | None = None, max_bonds: int | None = None,
        max_entries: int | None = None,
    ) -> list[list[int]]:
        """Topological (graph) distance matrix for all heavy atoms.

        Entry ``[i][j]`` is the shortest path length in bonds between heavy atom
        ``i`` and heavy atom ``j``. Diagonal entries are 0.  Disconnected atoms
        get ``4294967295`` (``u32::MAX``). Row/column order follows atom-insertion
        order with hydrogen omitted; H cannot be an intermediate path vertex.
        Wildcard atoms are included. Hard caps: 1024 input atoms (including H),
        16384 input bonds, 1048576 output entries. Keyword budgets may only
        tighten these caps. Exceeding a cap or failing native allocation raises
        ValueError. Empty/H-only graphs return []; no RDKit sanitization occurs.

        Useful for scaffold graph analysis (ScaffoldGraph-style topology),
        molecular topology descriptors, and custom fingerprinting.

        Example::

            propane = chematic.from_smiles("CCC")
            dm = propane.topological_distance_matrix()
            # [[0, 1, 2], [1, 0, 1], [2, 1, 0]]
            assert dm[0][2] == 2   # C1 to C3 = 2 bonds
        """
        ...

    def hybridization_per_atom(self) -> list[int]:
        """Per-atom hybridization state as integers.

        Returns one value per heavy atom (index = atom order):
        ``1`` = sp, ``2`` = sp2, ``3`` = sp3, ``0`` = other/wildcard.

        Values follow RDKit's hybridization model: a lone pair counts as an
        orbital, so an amide or enamine N and an aryl ether O are sp2 (2);
        s, sp3d and sp3d2 states report 0. (Before 1.0.35 any atom without a
        multiple bond was reported as sp3.)

        Useful for scaffold modification (PromptSMILES), fragment building
        (BuildAMol), and custom QSAR feature generation.

        Example::

            mol = chematic.from_smiles("CC=O")   # acetaldehyde
            mol.hybridization_per_atom()  # [3, 2, 2] (CH3=sp3, C=sp2, O=sp2)
        """
        ...

    def formal_charge_per_atom(self) -> list[int]:
        """Per-atom formal charge — one ``int`` per heavy atom.

        All values are 0 for neutral molecules.
        Charged atoms (e.g. ``[NH4+]``, ``[O-]``) have non-zero entries.

        Example::

            mol = chematic.from_smiles("[NH4+]")
            mol.formal_charge_per_atom()  # [1, 0, 0, 0, 0]  (N+, 4 H)
        """
        ...

    def implicit_hcount_per_atom(self) -> list[int]:
        """Per-atom implicit hydrogen count — one ``int`` per heavy atom.

        Counts the number of implicit (non-explicit) H atoms attached to each
        heavy atom. Consistent with ``sum(mol.implicit_hcount_per_atom()) ≈``
        total implicit H count.

        Useful for building 3D structures, atom-level featurization (BuildAMol),
        and ML model inputs.

        Example::

            mol = chematic.from_smiles("CC")   # ethane
            mol.implicit_hcount_per_atom()     # [3, 3]
        """
        ...

    # -- Sprint 10: element/bond counts, ring topology, ERG vec, canonical ----

    @property
    def num_fluorines(self) -> int:
        """Number of fluorine atoms."""
        ...

    @property
    def num_chlorines(self) -> int:
        """Number of chlorine atoms."""
        ...

    @property
    def num_bromines(self) -> int:
        """Number of bromine atoms."""
        ...

    @property
    def num_iodines(self) -> int:
        """Number of iodine atoms."""
        ...

    @property
    def num_phosphorus(self) -> int:
        """Number of phosphorus atoms."""
        ...

    @property
    def num_heteroatoms(self) -> int:
        """Number of heteroatoms (non-C, non-H heavy atoms). Equivalent to RDKit ``CalcNumHeteroatoms``."""
        ...

    @property
    def num_carbons(self) -> int:
        """Number of carbon atoms."""
        ...

    @property
    def num_nitrogens(self) -> int:
        """Number of nitrogen atoms."""
        ...

    @property
    def num_oxygens(self) -> int:
        """Number of oxygen atoms."""
        ...

    @property
    def num_sulfurs(self) -> int:
        """Number of sulfur atoms."""
        ...

    @property
    def num_hydrogens(self) -> int:
        """Hydrogen nuclei: H atom nodes (including isotopes/ions) plus attached
        bracket or inferred H, each counted once across all components."""
        ...

    @property
    def num_amide_bonds(self) -> int:
        """Number of amide bonds (–C(=O)–N–). Equivalent to RDKit ``CalcNumAmideBonds``."""
        ...

    @property
    def num_ester_bonds(self) -> int:
        """Number of ester bonds (–C(=O)–O–)."""
        ...

    @property
    def num_spiro_atoms(self) -> int:
        """Number of spiro atoms. Equivalent to RDKit ``CalcNumSpiroAtoms``."""
        ...

    @property
    def num_bridgehead_atoms(self) -> int:
        """Number of bridgehead atoms. Equivalent to RDKit ``CalcNumBridgeheadAtoms``."""
        ...

    def rdkit_sa_score(self) -> float:
        """RDKit's synthetic accessibility score (1 easy .. 10 hard), equal to
        RDKit's C++ ``CalcSAScore`` (release after 2026.09): bundled fragment
        table, new-perception stereocentres, smoothing continuous at 8.
        Raises ``ValueError`` for an empty or unsupported molecule."""
        ...

    def bridgehead_atoms(self) -> list[int]:
        """Sorted bridgehead atom indices under RDKit's unified definition
        (``FindBridgeheadAtoms`` / ``CalcNumBridgeheadAtoms`` 3.0.0, the RDKit
        release after 2026.09)."""
        ...

    def find_bridgeheads(
        self, only_with_atoms: Optional[list[int]] = None
    ) -> list[tuple[int, int, list[int], list[int]]]:
        """``(atom1, atom2, ring1, ring2)`` per bridgehead (RDKit's
        ``findBridgeheads``, release after 2026.09); ``only_with_atoms`` keeps
        bridgeheads involving any of those atoms."""
        ...

    @property
    def num_aromatic_heterocycles(self) -> int:
        """Number of aromatic heterocyclic rings."""
        ...

    @property
    def num_aliphatic_heterocycles(self) -> int:
        """Number of aliphatic (non-aromatic) heterocyclic rings."""
        ...

    @property
    def num_saturated_heterocycles(self) -> int:
        """Number of saturated heterocyclic rings."""
        ...

    @property
    def num_aliphatic_rings(self) -> int:
        """Number of aliphatic (non-aromatic) carbocyclic rings."""
        ...

    def rdkit_erg(self) -> list[float]:
        """RDKit-compatible ErG fingerprint (315 floats).

        Same values as RDKit's ``rdReducedGraphs.GetErGFingerprint(mol)`` with
        the default fuzz 0.3 and paths 1-15. :meth:`erg_vec` keeps chematic's
        own reduced graph.
        """
        ...

    def morgan_fp_counts(self, radius: int = 2) -> dict[int, int]:
        """Count-based Morgan (ECFP) fingerprint — maps substructure hash → occurrence count.

        Unlike :meth:`ecfp4` (bit vector), preserves multiplicity.
        Equivalent to RDKit ``GetMorganFingerprint(mol, radius)``.

        Example::

            counts = mol.morgan_fp_counts(radius=2)
        """
        ...

    def pharmacophore_feature_counts(self) -> list[int]:
        """Count of each pharmacophore feature type: ``[donor, acceptor, aromatic, hydrophobic, positive, negative]``."""
        ...

    def mmff94_charges_typed(self) -> list[float]:
        """MMFF94 partial charges using the atom-type BCI model.

        A more accurate alternative to :meth:`mmff94_charges` (element-pair BCI).
        Returns one float per heavy atom.
        """
        ...

    def mmff94_charges_numeric(self) -> list[float]:
        """MMFF94 numeric PBCI+CHG charges used by the force-field energy model.

        This diagnostic API is separate from :meth:`mmff94_charges_typed` and
        exposes the force-field's numeric RDKit-parity charge path.
        """
        ...

    def mmff94_numeric_atom_types(self) -> list[int]:
        """Numeric MMFF94 atom type IDs used by the force-field model.

        This is the parity diagnostic counterpart of RDKit's
        ``GetMMFFAtomType`` and is separate from :meth:`mmff94_atom_types`.
        """
        ...

    def mmff94_numeric_aromatic_flags(self) -> list[bool]:
        """Per-atom aromatic flags in the MMFF94-specific re-perceived view."""
        ...

    def erg_vec(self) -> list[float]:
        """ERG (Extended Reduced Graph) continuous feature vector (length 315).

        Use with :func:`cosine_erg_vec` or :func:`tanimoto_erg_vec`.

        Example::

            v1 = mol1.erg_vec()
            v2 = mol2.erg_vec()
            sim = chematic.cosine_erg_vec(v1, v2)
        """
        ...

    def morgan_ranks(self) -> list[int]:
        """Morgan canonical rank per heavy atom. Equivalent to RDKit ``CanonicalRankAtoms``."""
        ...

    def canonical_atom_order(self) -> list[int]:
        """Canonical atom permutation — maps original index to canonical position."""
        ...

    def equivalent_atom_classes(self) -> list[int]:
        """Equivalent atom class IDs — atoms with same ID are symmetry-equivalent."""
        ...

    # -- Sprint 12: saturated rings, zwitterion, remove_salts, invert_stereocenter

    @property
    def num_saturated_rings(self) -> int:
        """Number of saturated (sp³) rings. Equivalent to RDKit ``CalcNumSaturatedRings``."""
        ...

    def has_zwitterion(self) -> bool:
        """Return ``True`` if the molecule has simultaneous positive and negative charges."""
        ...

    def normalize_zwitterion(self) -> "Mol":
        """Normalize zwitterion to neutral form via proton transfer."""
        ...

    def remove_salts(self) -> "Mol":
        """Remove salt fragments using the built-in salt catalog."""
        ...

    def invert_stereocenter(self, atom_idx: int) -> "Mol":
        """Invert stereochemistry at atom ``atom_idx`` (flip wedge/dash bonds → enantiomer)."""
        ...

    # -- Sprint 11: topo descriptors, ring perception, stereo validation, pharma

    @property
    def kappa1(self) -> float:
        """Hall-Kier κ₁ shape index — molecular size vs linear chain."""
        ...

    @property
    def kappa2(self) -> float:
        """Hall-Kier κ₂ shape index — branching degree."""
        ...

    @property
    def kappa3(self) -> float:
        """Hall-Kier κ₃ shape index — centrality of branching."""
        ...

    @property
    def wiener_index(self) -> float:
        """Wiener index — sum of topological distances between all heavy atom pairs."""
        ...

    @property
    def bottcher_complexity(self) -> float:
        """Böttcher molecular complexity C_m (J. Chem. Inf. Model. 2016, 56, 462)."""
        ...
    def bottcher_complexity_terms(self) -> list[dict[str, Any]]:
        """Per-heavy-atom Böttcher terms (atom, d, e, s, v, b, complexity, symmetric)."""
        ...
    @property
    def bertz_ct(self) -> float:
        """Bertz complexity index — information-theoretic graph complexity."""
        ...

    @property
    def chi0(self) -> float:
        """Zero-order path connectivity index χ⁰ (Kier & Hall)."""
        ...

    @property
    def chi1(self) -> float:
        """First-order path connectivity index χ¹."""
        ...

    @property
    def chi2(self) -> float:
        """Second-order path connectivity index χ²."""
        ...

    @property
    def chi3(self) -> float:
        """Third-order path connectivity index χ³."""
        ...

    @property
    def chi4(self) -> float:
        """Fourth-order path connectivity index χ⁴."""
        ...

    @property
    def chi0v(self) -> float:
        """Zero-order valence connectivity index χ⁰ᵥ."""
        ...

    @property
    def chi1v(self) -> float:
        """First-order valence connectivity index χ¹ᵥ."""
        ...

    @property
    def labute_asa(self) -> float:
        """Labute approximate surface area (RDKit ``CalcLabuteASA``)."""
        ...

    @property
    def chi2v(self) -> float:
        """Second-order valence connectivity index χ²ᵥ."""
        ...

    @property
    def chi3v(self) -> float:
        """Third-order valence connectivity index χ³ᵥ."""
        ...

    @property
    def chi4v(self) -> float:
        """Fourth-order valence connectivity index χ⁴ᵥ."""
        ...

    def ring_membership(self) -> list[list[int]]:
        """SSSR ring membership per atom.

        Returns a list of N lists (one per heavy atom). Each inner list contains
        the 0-based SSSR ring indices to which that atom belongs.

        Example::

            membership = mol.ring_membership()
            ring_idxs = membership[atom_i]
        """
        ...

    def _rdkit_ring_atoms(self) -> list[list[int]]: ...
    def _rdkit_atom_bond_info(
        self,
    ) -> Optional[
        tuple[list[tuple[int, int, int, int, int, int]], list[tuple[int, bool, int, list[int]]]]
    ]: ...
    def symmetrized_sssr_atom_rings(self) -> list[list[int]]:
        """Symmetrized SSSR rings as atom-index lists for parity diagnostics."""
        ...

    def ring_sizes_for_atom(self, atom_idx: int) -> list[int]:
        """Ring sizes of all SSSR rings containing ``atom_idx``. Empty for acyclic atoms."""
        ...

    def is_fused_ring_system(self) -> bool:
        """Return ``True`` if the molecule has a fused ring system (rings sharing an edge)."""
        ...

    def ring_families(self) -> list[dict]:
        """Classify the ring systems (families) in this molecule by topology.

        Returns a list of dicts, one per connected ring system, each with:

        - ``kind``: ``"simple"`` | ``"fused"`` | ``"spiro"`` | ``"bridged"``
        - ``atom_indices``: list of heavy-atom indices in the ring system
        - ``ring_count``: number of SSSR rings in this family

        Example::

            for fam in mol.ring_families():
                print(fam['kind'], fam['ring_count'])

            # naphthalene → [{'kind': 'fused', 'ring_count': 2, 'atom_indices': [...]}]
        """
        ...

    def validate_stereo(self) -> list[dict]:
        """Validate stereochemistry; return list of errors (empty = consistent).

        Each error dict has keys ``atom_idx`` (int) and ``kind`` (str):
        ``"ImpossibleCenter"``, ``"ConflictingWedges"``, or ``"RedundantStereo"``.
        """
        ...

    def stereo_completeness(self) -> dict[str, int]:
        """Summarise stereocenters: ``{specified, unspecified, total_centers}``."""
        ...

    def stereo_from_coords(self, coords: list[list[float]]) -> list[dict]:
        """Perceive stereochemistry (R/S and E/Z) from 3D coordinates.

        Returns a list of dicts, one per assigned stereocentre:

        - ``atom_idx``: heavy-atom index of the chiral centre or E/Z bond atom
        - ``code``: ``"R"``, ``"S"``, ``"E"``, or ``"Z"``

        An empty list means no stereocentres could be assigned.

        Note:
            Only assigns R/S for atoms with four heavy-atom neighbours (no
            implicit H). Chiral centres with an implicit H (e.g. amino acids)
            are not assigned by this function.

        Equivalent to RDKit ``Chem.AssignStereochemistryFrom3D(mol)``.

        Example::

            mol = chematic.from_smiles("[C@@](N)(C)(F)Cl")
            coords = mol.generate_3d()
            for a in mol.stereo_from_coords(coords):
                print(a['atom_idx'], a['code'])   # 0 R or 0 S
        """
        ...

    def stereo_from_2d_coords(self, coords: list[list[float]]) -> list[dict]:
        """Perceive stereochemistry (R/S and E/Z) from 2D layout coordinates.

        Returns a list of dicts, one per assigned stereocentre:

        - ``atom_idx``: heavy-atom index of the chiral centre or E/Z bond atom
        - ``code``: ``"R"``, ``"S"``, ``"E"``, or ``"Z"``

        Coordinates are typically obtained from :func:`from_mol_block_with_coords`.
        For 3D-coordinate-based assignment use :meth:`stereo_from_coords`.

        Example::

            mol, name, coords_2d = chematic.from_mol_block_with_coords(block)
            for a in mol.stereo_from_2d_coords(coords_2d):
                print(a['atom_idx'], a['code'])
        """
        ...

    def pharmacophore_features(self) -> list[dict]:
        """Detect pharmacophore features (Donor, Acceptor, Aromatic, Hydrophobic, Positive, Negative).

        Each feature dict has keys:
        - ``"type"`` (str): feature type
        - ``"atom_idx"`` (int): primary atom index
        - ``"neighbor_indices"`` (list[int]): secondary atoms

        Example::

            feats = mol.pharmacophore_features()
            donors = [f for f in feats if f["type"] == "Donor"]
        """
        ...

    # -- Dunder methods ------------------------------------------------------

    def __repr__(self) -> str: ...
    def __str__(self) -> str: ...

# ---------------------------------------------------------------------------
# Module-level functions
# ---------------------------------------------------------------------------

class SmilesBatchStream:
    """Stateful accounting for an unknown-length SMILES input source.

    Observe rows as a producer yields them, process rows independently, then
    finish at EOF or stop with a typed terminal reason.  The JSON manifest
    keeps observed-but-unprocessed rows separate from an unread unknown suffix.
    """

    def __init__(self) -> None: ...
    def observe(self, smiles: str) -> int: ...
    def process_next_json(self) -> str:
        """Process one observed row, or return ``"null"`` if none are pending."""
        ...
    def finish_json(self) -> str:
        """Mark normal EOF and return a complete accounting manifest."""
        ...
    def stop_json(self, terminal_reason: str) -> str:
        """Stop with ``cancelled``, ``time_limit``, ``resource_limit``,
        ``producer_error``, or ``consumer_closed`` and return an incomplete
        manifest with ``unread_input="unknown"``.
        """
        ...

def canonicalize_smiles_batch_json(smiles: list[str]) -> str:
    """Canonicalize a known-length batch with one terminal record per input."""
    ...

def tanimoto_erg(mol1: Mol, mol2: Mol) -> float:
    """Tanimoto similarity between two molecules using ERG fingerprints.

    Convenience alternative to ``tanimoto_erg_vec(m1.erg_vec(), m2.erg_vec())``.

    Example::

        sim = chematic.tanimoto_erg(mol1, mol2)
    """
    ...

def tanimoto_matrix(fps_a: list[bytes], fps_b: list[bytes]) -> list[list[float]]:
    """Compute an M×N Tanimoto similarity matrix.

    Returns M rows, each of length N: ``result[i][j] = Tanimoto(fps_a[i], fps_b[j])``.
    All fingerprints must have the same byte length.
    Two all-zero fingerprints have similarity 1.0.

    Raises:
        ValueError: if a compared fingerprint pair has different lengths.

    Example::

        matrix = chematic.tanimoto_matrix(
            [m.ecfp4() for m in queries],
            [m.ecfp4() for m in library],
        )
    """
    ...

def nearest_neighbors_from_fp(
    query_fp: bytes,
    db_fps: list[bytes],
    k: int = 10,
) -> list[tuple[int, float]]:
    """Find top-K nearest neighbors from precomputed fingerprint byte arrays.

    More efficient than :func:`top_k_similar_fp` when ``db_fps`` is reused
    across multiple queries (fingerprints computed only once).

    Returns up to ``k`` ``(index, tanimoto_score)`` tuples, descending by score
    and ascending by index for ties. Zero-score entries are included.
    Two all-zero fingerprints have similarity 1.0.

    Raises:
        ValueError: if a database fingerprint length differs from ``query_fp``.

    Example::

        db_fps = [mol.ecfp4() for mol in library]   # compute once
        hits = chematic.nearest_neighbors_from_fp(query.ecfp4(), db_fps, k=10)
    """
    ...

def tanimoto_slice(query: bytes, db: list[bytes]) -> list[float]:
    """Compute Tanimoto similarity of one fingerprint against a list of fingerprints.

    All byte arrays must be the same length (e.g., all from :meth:`Mol.ecfp4`).
    More efficient than repeated :func:`tanimoto` calls for virtual screening.
    Two all-zero fingerprints have similarity 1.0.

    Raises:
        ValueError: if a database fingerprint length differs from ``query``.

    Example::

        db_fps = [mol.ecfp4() for mol in library]
        scores = chematic.tanimoto_slice(query.ecfp4(), db_fps)
    """
    ...

def tanimoto_reaction_fp(rxn1: str, rxn2: str) -> float:
    """Tanimoto similarity between two reactions using reaction fingerprints.

    Parses both reaction SMILES and computes fingerprint similarity.

    Raises:
        ValueError: on invalid reaction SMILES.

    Example::

        sim = chematic.tanimoto_reaction_fp("CC>>CO", "CC>>CN")
    """
    ...

def named_pattern(name: str) -> Optional[str]:
    """Look up a built-in named SMARTS pattern by name.

    Returns the SMARTS string if ``name`` is known, ``None`` otherwise.

    Available names include: ``"donor"``, ``"donor_strict"``,
    ``"acceptor"``, ``"acceptor_strict"``, ``"aromatic"``,
    ``"aromatic_ring"``, ``"hydrophobic"``, ``"positive"``, ``"negative"``.

    Example::

        if smarts := chematic.named_pattern("donor"):
            hits = chematic.smarts_find(smarts, mol)
    """
    ...

def parse_smi_file(content: str) -> list[tuple[Mol, str]]:
    """Parse a ``.smi`` file into ``(Mol, name)`` pairs.

    Each line is ``SMILES[<tab>name]``. Lines with invalid SMILES, blank lines,
    and ``#``-comment lines are silently skipped.
    Equivalent to RDKit's ``Chem.SmilesMolSupplier``.

    Example::

        records = chematic.parse_smi_file(open("library.smi").read())
        for mol, name in records:
            print(name, mol.mw)
    """
    ...

def write_smi_file(records: list[tuple[Mol, str]]) -> str:
    """Write ``(Mol, name)`` pairs to ``.smi`` format.

    Format: ``SMILES<TAB>name<NEWLINE>`` per record (name omitted if empty).
    Equivalent to RDKit's ``Chem.SmilesWriter``.

    Example::

        text = chematic.write_smi_file([(mol1, "cpd1"), (mol2, "cpd2")])
    """
    ...

def atom_color(atomic_num: int) -> str:
    """CSS color string for an element by atomic number.

    Returns CPK/standard coloring (e.g. ``"#FF0000"`` for oxygen).

    Example::

        print(chematic.atom_color(8))   # "#FF0000"
    """
    ...

def atom_color_rgb(atomic_num: int) -> tuple[int, int, int]:
    """RGB color triple for an element by atomic number.

    Returns the same color as :func:`atom_color` as a ``(R, G, B)`` tuple (0–255).

    Example::

        r, g, b = chematic.atom_color_rgb(8)   # (255, 0, 0)
    """
    ...

def radius_graph(
    coordinates: ndarray, cutoff: float, max_candidate_pairs: int = 10_000_000,
    max_edges: int = 1_000_000,
) -> dict[str, ndarray]:
    """Build a non-periodic graph: edge_index (2, E), displacement (E, 3), distance (E,)."""
    ...

def euclidean_distance_matrix_checked(descriptor_matrix: Iterable[Iterable[float]]) -> list[float]:
    """Condensed Euclidean distances: (1,0), (2,0), (2,1), ...

    Requires rectangular finite numeric vectors; no scaling or normalization.
    Accepts nested iterables and numeric NumPy rows. Limits are 1024 rows,
    256 features and 50 million pair-feature operations. Iterators consume at
    most one excess item per dimension; source exceptions propagate. Empty
    or singleton inputs return []; zero-feature vectors have zero distances.
    Invalid values/shapes/limits or unrepresentable distances raise ValueError,
    wrong types raise TypeError and allocation failure raises MemoryError.
    Stable scaled norms retain tiny/huge representable distances; finite
    precision remains. This returns a Python list, not RDKit's NumPy array.
    """
    ...

class _OnBitPositions(Protocol):
    def GetOnBits(self) -> Iterable[SupportsIndex]: ...

def sparse_tanimoto_matrix_checked(fingerprints: Iterable[Iterable[SupportsIndex] | _OnBitPositions], *, metric: Literal["distance", "similarity"] = "distance") -> list[float]:
    """Condensed binary Tanimoto from unsigned 32-bit on-bit positions.

    Returns (1,0), (2,0), (2,1), ...; metric is distance or similarity.
    Rows are index iterables or sources providing GetOnBits(). Source rows
    stay alive while their returned iterators are consumed.
    Duplicates/order are ignored. Empty/empty similarity is 1; distance is
    1-similarity. No declared bit length or dense allocation. This is binary
    set similarity, not count-weighted similarity or fingerprint generation.
    Limits: 1024 rows, 65536 raw IDs per row, one million raw IDs total and
    50 million pair-bit work units. Iteration consumes at most one excess
    item to detect limits and preserves source exceptions. Invalid metrics
    or limits raise ValueError, wrong types (including Python bool IDs) TypeError,
    out-of-u32 IDs OverflowError and allocation failure MemoryError.
    """
    ...
def write_reaction_cdxml_checked(reaction_smiles: str, coords: Iterable[Iterable[Sequence[float]]], arrow: Sequence[Sequence[float]]) -> str:
    """Single-step CDXML roles and caller layout (reactants, agents, products).

    Arrow is tail then head in CDXML Y-down units. Refuses aromatic, mapped,
    query/stereo atoms and nonterminal double bonds. Bracket H must match native
    normal-valence inference; isolated/bridging H is refused. No automatic depiction.
    Limits: 16 KiB SMILES, 32 components, 256 atoms/component, 1024 atoms total,
    4096 bonds total; exact finite coordinate pairs within +/-1e6.
    Invalid input/profile raises ValueError, wrong types TypeError.
    Source iterator errors propagate; at most one excess item is consumed
    per row or outer iterable to detect coordinate shape errors.
    """
    ...
def embed_smiles_checked(
    smiles: str,
    *,
    num_confs: int = 5,
    max_iterations: int = 2000,
    random_seed: int = 42,
) -> dict[str, object]:
    """Checked 3D coordinates from SMILES (ETKDG, MMFF94, geometry and stereo).

    On success ``ok`` is True with ``mol`` (all hydrogens explicit),
    ``coords``, ``parsed_atom_count`` and ``mmff_energy``. On failure ``ok``
    is False with ``reason`` and ``message``.
    """
    ...

def from_smiles(smiles: str | bytes) -> Mol:
    """Parse a SMILES string and return a :class:`Mol`.

    Raises:
        ValueError: on invalid SMILES.

    Example::

        mol = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
    """
    ...

def from_smiles_rdkit(smiles: str | bytes) -> Mol:
    """Parse a SMILES string the way RDKit's ``Chem.MolFromSmiles`` reads it.

    Removes hydrogens written as atoms, perceives aromaticity and drops stereo
    marks that encode nothing, so SMARTS matches and canonical SMILES compare
    with RDKit's. Atoms are in RDKit's order.

    Raises:
        ChematicInputError: on invalid SMILES, or where RDKit's sanitization
            rejects the molecule.
    """
    ...

def from_smiles_lone_pair_rdkit(smiles: str | bytes) -> Mol:
    """Parse a SMILES string, reading ``@`` at a centre with a lone pair like RDKit.

    Same as :func:`from_smiles`; the name states the choice.
    """
    ...

def from_smiles_lone_pair_as_hydrogen(smiles: str | bytes) -> Mol:
    """Parse a SMILES string, reading ``@`` at a centre with a lone pair (S, P,
    Se, As, N) as if the lone pair were a hydrogen written in the bracket.

    Open Babel, Indigo and CDK read it this way. Two kinds of centre come out as
    the mirror image of :func:`from_smiles`: one written first
    (``[S@](=O)(C)CC``), and one with single bonds only and exactly one
    ring-closure digit (``CC1CC[S@+]1[O-]``).
    """
    ...

def stable_are_identical(mol1: Mol, mol2: Mol) -> Optional[bool]:
    """Compare molecules using the fail-closed canonical identity key.

    Returns ``None`` when either molecule belongs to a known canonical
    residual class, rather than silently claiming that the molecules differ.
    """
    ...

def from_cxsmiles(s: str | bytes) -> tuple[Mol, dict]:
    """Parse a CXSMILES string and return the molecule with CX metadata.

    Returns a 2-tuple ``(mol, cx)`` where ``cx`` is a dict with:

    - ``atom_labels``: list of atom label strings (or ``None`` per atom)
    - ``atom_props``: list of ``{"atom_idx", "key", "value"}`` dicts
    - ``atom_radicals``: list of radical class integers (or ``None`` per atom)
    - ``wavy_bonds``: list of ``(bond_index, start_atom_index_or_None)`` pairs
    - ``coordinates``: list of 3D triples in atom order, or ``None``
    - ``atom_values``: decoded molfile values in atom order, or ``None``
    - ``wedges``: list of ``(start_atom, bond, is_up)`` triples

    CXSMILES without a CX extension block behaves like :func:`from_smiles`
    (all CX fields contain ``None`` entries).

    Raises:
        ValueError: on parse failure.

    Example::

        mol, cx = chematic.from_cxsmiles("CC |$R1;R2$|")
        print(cx['atom_labels'])   # ['R1', 'R2']
    """
    ...

def normalize_cxsmiles_wavy_checked(s: str | bytes) -> str:
    """Write supported wavy pairs, rejecting metadata the writer cannot preserve.

    Atom values, coordinates, zero and dative bonds, supported wedges and atom stereo groups are retained.
    Unrecognized CX field classes are rejected; not all known-field payloads are validated.
    """
    ...

def from_condensed(formula: str) -> Optional[Mol]:
    """Parse a condensed molecular formula (e.g., ``"CH3OH"``, ``"C6H12O6"``) into a :class:`Mol`.

    Returns ``None`` if the formula is unknown or cannot be resolved to a unique structure.
    Equivalent to chempy's condensed formula support.

    Example::

        mol = chematic.from_condensed("CH3OH")   # methanol
        if mol:
            print(mol.smiles)  # CO
    """
    ...

def from_cml(cml_str: str | bytes) -> Mol:
    """Parse a Chemical Markup Language (CML) string and return a :class:`Mol`.

    Raises:
        ValueError: on parse failure.
    """
    ...

def from_cml_strict(cml_str: str | bytes) -> Mol:
    """Parse structurally valid, non-empty CML; reject malformed XML."""
    ...

def from_cml_with_3d(cml_str: str | bytes) -> tuple[Mol, list[list[float]] | None]:
    """Read one CML molecule with complete finite Cartesian Angstrom coordinates.

    Returns source atom order; absent 3D coordinates return None. Requires
    unique nonempty atom IDs and refuses partial triplets/mixed presence.
    Limits: 16 MiB input, 100000 atoms plus native CML line/element/bond caps.
    Resolves CML namespaces, excluding foreign subtrees and qualified metadata
    attributes. Forward bond references are resolved by ID. XML schema, opaque
    metadata and coordinate stereo are not interpreted; source is not retained.
    """
    ...

def from_cjson_checked(cjson_str: str) -> tuple[Mol, list[list[float]]]:
    """Read the strict CJSON record profile into a graph and Cartesian rows.

    Reject duplicate decoded JSON keys, malformed known arrays, duplicate/self
    bonds and unsupported bond orders. Absent optional arrays use the existing
    local defaults. Unknown metadata and stereo semantics are not interpreted.
    Limits: 16 MiB input and 100000 atoms plus native JSON tree/bond limits.
    """
    ...

def from_chemdraw_block(data: bytes, *, format: str = "AUTO", allow_metadata_loss: bool = False) -> dict[str, Any]:
    """Project CDX or UTF-8 CDXML into source-ordered molecules/coordinates.

    Returns format, source_bytes, projected_cdxml, molecules, coordinates and
    omissions. AUTO detects the CDX signature; format may force CDX/CDXML.
    Binary CDX requires the concrete molecular profile. Known presentation
    omissions require opt-in; unsupported chemistry always raises ValueError.
    CDXML retains the existing graph-only reader policy; omissions is CDX-only.
    """
    ...

def from_cdxml(cdxml_str: str, *, infer_nondirectional_stereo: bool = False) -> Mol:
    """Parse a ChemDraw XML (CDXML) string and return a :class:`Mol`.

    Opt in to infer tetrahedral stereo from non-directional Bold/Hash
    bonds. Defaults to False; ambiguous or degenerate drawings abstain.
    Only the first molecular fragment is returned.
    Retains quadruple and directed dative bonds. Unsupported declared bond
    orders raise ValueError rather than becoming single; absence defaults to 1.

    Raises:
        ValueError: on parse failure.
    """
    ...

def nucleic_acid_validate_json(document_json: str) -> str:
    """Validate and normalize a bounded nucleic-acid document.

    Returns a ``chematic.nucleic-acid-validation.v1`` JSON envelope. On
    success it contains the lossless normalized ``document``; on failure it
    contains a typed ``error`` with ``code``, ``path``, and ``message``.
    """
    ...

def nucleic_acid_apply_json_command(document_json: str, command_json: str) -> str:
    """Apply a bounded annotation or residue-identity edit.

    Atom ownership and linkage topology are immutable through this API. The
    return value uses the same envelope as :func:`nucleic_acid_validate_json`.
    """
    ...

def roundtrip_mol_v3000_source(text: str | bytes) -> str:
    """Validate one V3000 MOL block and return the exact UTF-8 source.

    Retains coordinate tokens and opaque fields without editing or verification
    of opaque chemistry/stereo; rejects multiple CTABs and invalid core syntax.
    """
    ...

def from_mol_v3000(block: str | bytes) -> Mol:
    """Parse an MDL MOL V3000 block and return a :class:`Mol`.

    Raises:
        ValueError: on parse failure.
    """
    ...

def from_mol_block_with_coords_3d(block: str | bytes) -> tuple[Mol, str, list[list[float]]]:
    """Return V2000 (Mol, name, source-order xyz in angstroms).

    Requires finite values in all three fixed-width fields. Keeps tiny/flat z
    and signed zero independently of perception and headers. Graph/stereo
    interpretation is unchanged. Bounded to 16 MiB; metadata loss is not audited.
    """
    ...


def from_mol_v3000_with_coords_3d(block: str | bytes) -> tuple[Mol, str, list[list[float]]]:
    """Return Mol, name and source-order x/y/z in Angstrom, including tiny z.

    Independent of dimension headers/perception tolerance; finite f64 values
    and signed zero survive. Input is bounded to 16 MiB. Opaque metadata is
    not returned; existing graph/stereo interpretation is unchanged.
    """
    ...

def from_mol_v3000_with_coords(block: str | bytes) -> tuple[Mol, str, list[list[float]]]:
    """Parse a MDL MOL V3000 block and return the molecule with its 2D layout coordinates.

    Returns a 3-tuple ``(mol, name, coords_2d)`` identical to
    :func:`from_mol_block_with_coords` but for V3000 input.

    Raises:
        ValueError: on parse failure.

    Example::

        mol, name, coords_2d = chematic.from_mol_v3000_with_coords(block)
        new_block = mol.to_mol_v3000(coords_2d, name=name)
    """
    ...

def from_mol_v3000_with_diagnostics(
    block: str | bytes,
) -> tuple[Mol, str, list[list[float]], list[dict[str, object]]]:
    """Parse a MDL MOL V3000 block, returning stereo-perception diagnostics
    alongside the molecule.

    Same shape as :func:`from_mol_block_with_diagnostics` but for V3000 input.

    Raises:
        ValueError: on parse failure.
    """
    ...

def roundtrip_sdf_source(text: str | bytes) -> str:
    """Validate all local-profile records and retain the exact UTF-8 SDF.

    No output on any failed record/limit. Opaque metadata/stereo is retained
    without interpretation/editing. Default limits: 16 MiB input/record,
    1 MiB line, 10000 records, 100000 atoms per record and in total.
    """
    ...

def single_sdf_mol_block(text: str | bytes) -> str:
    """Extract one unchanged MOL CTAB; omit SD fields/delimiter.

    Additional records fail. The source-retention bounds apply with one record;
    this checks a native core projection, not complete chemistry/metadata.
    """
    ...

def from_mol_block(block: str | bytes) -> Mol:
    """Parse a MOL/SDF block and return a :class:`Mol`.

    Raises:
        ValueError: on parse failure.
    """
    ...

def from_mol_block_with_coords(block: str | bytes) -> tuple[Mol, str, list[list[float]]]:
    """Parse a MDL MOL V2000 block and return the molecule with its 2D layout coordinates.

    Returns a 3-tuple ``(mol, name, coords_2d)`` where:

    - ``mol``: :class:`Mol` object
    - ``name``: molecule name from the MOL header (may be empty)
    - ``coords_2d``: list of ``[x, y]`` pairs (one per heavy atom, Å)

    Use :func:`from_mol_block` if you only need the molecule graph.
    Use this function to preserve 2D layout for round-tripping via :meth:`Mol.to_mol_block_2d`.

    Raises:
        ValueError: on parse failure.

    Example::

        mol, name, coords_2d = chematic.from_mol_block_with_coords(block)
        new_block = mol.to_mol_block_2d(coords_2d, name=name)
    """
    ...

def from_mol_block_with_diagnostics(
    block: str | bytes,
) -> tuple[Mol, str, list[list[float]], list[dict[str, object]]]:
    """Parse a MDL MOL V2000 block, returning stereo-perception diagnostics
    alongside the molecule.

    Returns a 4-tuple ``(mol, name, coords_2d, stereo_diagnostics)``.
    ``stereo_diagnostics`` is a list of ``{"atom_idx": int, "reason": str}``
    dicts, one per wedge/hash center that could not be resolved — ``reason``
    is one of ``"contradictory_wedges"``, ``"missing_coordinate"``,
    ``"degenerate_geometry"``, or ``"unsupported_coordination"``. Empty
    unless a wedge/hash bond was present at some center and got rejected; an
    atom with no wedge/hash bond at all never produces an entry.

    Local tetrahedral parity (``Atom.chirality``) is always perceived
    automatically — this function differs from
    :func:`from_mol_block_with_coords` only in also surfacing *why* any
    center was rejected.

    Raises:
        ValueError: on parse failure.
    """
    ...

def parse_sdf_with_coords(text: str) -> list[tuple[Mol, str, list[list[float]]]]:
    """Parse a multi-record SDF string and return all molecules with their 2D layout coordinates.

    Returns a list of 3-tuples ``(mol, name, coords_2d)`` — one per SDF record.
    Invalid records are silently skipped (same behaviour as :func:`iter_sdf`).

    This is the batch equivalent of :func:`from_mol_block_with_coords`.

    Example::

        with open("library.sdf") as f:
            records = chematic.parse_sdf_with_coords(f.read())
        for mol, name, coords_2d in records:
            new_block = mol.to_mol_block_2d(coords_2d, name=name)
    """
    ...

def convert_with_report_json(text: str, input_format: str, output_format: str, policy: str = "strict") -> str:
    """Checked MOL2/CJSON/CML conversion; refusal is a report with null output."""
    ...

def convert_with_report(text: str, input_format: str, output_format: str, /, *, policy: str = "strict") -> dict[str, object]:
    """Return the shared checked MOL2/CJSON/CML conversion report as a dictionary."""
    ...

def parse_cjson_record_json(text: str) -> str:
    """Inspect a strict CJSON record using schematic.cjson-record.v1."""
    ...

def roundtrip_cjson_record(text: str) -> str:
    """Validate the local CJSON profile and return the exact UTF-8 source."""
    ...

def parse_mol2_records_json(
    text: str, *, max_input_bytes: int = 67_108_864,
    max_records: int = 10_000, max_record_bytes: int = 16_777_216,
    max_atoms: int = 100_000, max_bonds: int = 200_000,
) -> str:
    """Inspect all MOL2 records and retain exact sources; invalid records raise ValueError."""
    ...

def mol2_reference_rmsds_json(
    reference_text: str, probe_text: str, *, align: bool = False,
    max_input_bytes: int = 67_108_864, max_records: int = 10_000,
    max_record_bytes: int = 16_777_216, max_atoms: int = 100_000,
    max_bonds: int = 200_000,
) -> str:
    """All-reference heavy-atom RMSD with checked source/indexed-graph identity.

    No symmetry search/remapping. Raw RMSD by default; align=True enables a
    proper rotation and translation. Invalid/mismatched records raise ValueError.
    """
    ...

def parse_mol2_record_json(text: str) -> str:
    """Return source metadata and bounded graph interpretation as MOL2 record JSON."""
    ...

def roundtrip_cml_source(text: str | bytes) -> str:
    """Retain exact bounded XML 1.0 CML source with opaque chemistry.

    Requires one namespaced molecule root; rejects DTDs, nested molecules,
    malformed XML, unsupported encodings and resource-limit violations.
    """
    ...

def project_cjson_to_cml(text: str | bytes) -> str:
    """Preserve the local CJSON graph/XYZ/name profile or raise ValueError.

    Refuses opaque metadata/stereo, partial charges and conflicting names.
    Does not verify chemical validity or geometry-derived stereo.
    """
    ...

def project_cml_to_cjson(text: str | bytes) -> str:
    """Checked graph/XYZ/name profile; refuse unrepresented CML payload."""
    ...

def project_mol2_to_cjson(text: str | bytes) -> str:
    """Project selected MOL2 fields to CJSON with mapped reparse checks.

    Retains xyz, parsed name, projected graph and complete declared partial
    charges. Incomplete/undeclared charge columns fail. Other metadata and
    stereo are not retained or verified; use convert_with_report for losses.
    NO_CHARGES zero placeholders are omitted as explicitly unassigned values.
    Native conversion limits apply (16 MiB input/output, 10,000 atoms).
    """
    ...

def roundtrip_mol2_record(text: str) -> str:
    """Validate one MOL2 record and preserve its exact source."""
    ...

def kekulize_mol2_record(text: str) -> str:
    """Replace only ar bond tokens in a bounded neutral aromatic MOL2 record.

    Other source bytes, including atom types and coordinates, are retained.
    Unsupported profiles and failed matching raise ValueError.
    """
    ...

def from_mol2(mol2_str: str | bytes) -> Mol:
    """Parse a Tripos MOL2 string and return a :class:`Mol`.

    Reads the mandatory @<TRIPOS>MOLECULE, @<TRIPOS>ATOM, and @<TRIPOS>BOND
    sections.  Atom coordinates are parsed but not stored on the :class:`Mol`
    object (use :func:`generate_3d` to generate or reload coordinates).

    Args:
        mol2_str: Complete MOL2-format string (not a file path).

    Returns:
        Mol: Parsed molecule.

    Raises:
        ValueError: If the MOL2 string is malformed or missing required sections.

    Example::

        with open("ligand.mol2") as f:
            mol = chematic.from_mol2(f.read())
        print(mol.mw)
        print(mol.formula)

        # Round-trip
        mol = chematic.from_smiles("c1ccccc1")
        mol2_str = mol.to_mol2()
        mol2 = chematic.from_mol2(mol2_str)
        assert mol2.atom_count() == mol.atom_count()
    """
    ...

def from_pdbqt(pdbqt_str: str) -> Mol:
    """Parse an AutoDock PDBQT string and return a :class:`Mol`.

    Only atom elements are extracted; no bonds are inferred. 3D coordinates
    and partial charges are discarded; use from_pdbqt_with_data to retain them.

    Raises:
        ValueError: on parse failure.

    Example::

        with open("ligand.pdbqt") as f:
            mol = chematic.from_pdbqt(f.read())
        print(mol.mw)
    """
    ...

def from_pdbqt_with_data(
    pdbqt_str: str | bytes,
) -> tuple[Mol, list[list[float]], list[float]]:
    """Return (mol, coords in Å, partial charges in e), in source atom order.

    Retains parsed finite binary64 values. No bonds or formal charges are
    inferred. Source atom identities, AutoDock types and torsion trees are lost.
    """
    ...

def standard_inchi_from_mol_block(block: str | bytes) -> str:
    """Standard InChI of a V2000 or V3000 Mol block as drawn.

    The coordinates, wedges, radicals and explicit valences go to the InChI
    library as they are.

    Raises:
        ValueError: if the block cannot be read or converted.
    """
    ...

def inchi_path_report(block: str | bytes) -> dict:
    """The Standard InChI of one Mol block by each path.

    Keys ``"drawing"``, ``"graph"`` and ``"positions"`` hold the InChI or
    ``None`` (with ``"<path>_error"``); ``"differs"`` is true if any two
    paths disagree.
    """
    ...

def from_inchi(inchi: str) -> Mol:
    """Parse an InChI string and return a :class:`Mol`.

    Raises:
        ValueError: on parse failure.

    Example::

        mol = chematic.from_inchi("InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3")
    """
    ...

def predict_nmr_shifts(mol: Mol, nucleus: str = "13C") -> dict:
    """Estimate the ``"13C"`` or ``"1H"`` NMR shifts of a molecule.

    Returns ``nucleus``, ``method``, ``predictions`` (``atoms``, ``nuclei``,
    ``shift``, ``uncertainty``) and ``unsupported`` (``atom``, ``reason``).
    Model terms were fitted to NMRexp (CC BY 4.0).
    """
    ...

def predict_h1_splitting(mol: Mol) -> dict:
    """First-order 1H splitting for each signal of the 1H shift prediction.

    Returns ``method``, ``signals`` (``atoms``, ``hydrogens``, ``shift``,
    ``multiplicity``, ``diastereotopic``, ``exchangeable_neighbor``,
    ``couplings``) and ``unsupported`` (``atom``, ``reason``). J ranges are
    typical rule-based values, not fitted ones.
    """
    ...

def from_iupac_name(name: str) -> Mol:
    """Read an English chemical name into a :class:`Mol`, offline.

    Trivial names that are not systematic, such as ``aspirin``, are in
    ``chematic.resolve(name, provider="local")``.

    Raises:
        ValueError: for an unsupported or ambiguous name; no structure is
            guessed.

    Example::

        mol = chematic.from_iupac_name("(2R)-butan-2-ol")
    """
    ...

def is_valid_smiles(smiles: str | bytes) -> bool:
    """Return True if the SMILES can be parsed without error."""
    ...

def is_valid_smarts(smarts: str | bytes) -> bool:
    """Return ``True`` if ``smarts`` is a valid SMARTS pattern.

    Mirrors :func:`is_valid_smiles` for SMARTS validation.
    Useful for validating user-supplied patterns before calling
    :func:`smarts_match` or :func:`smarts_find`.

    Example::

        chematic.is_valid_smarts("c1ccccc1")  # True
        chematic.is_valid_smarts("[invalid")  # False
        chematic.is_valid_smarts("[#6]-[#7]") # True
    """
    ...

class CdjsonMolecule(TypedDict):
    mol: Mol
    coordinates: list[list[float]]
    id: str | None
    atom_ids: list[str | None]
    bond_ids: list[str | None]

class CdjsonDocument(TypedDict):
    source_text: str
    molecules: list[CdjsonMolecule]

def parse_cdjson(
    text: str, *, max_input_bytes: int | None = None,
    max_molecules: int | None = None, max_atoms: int | None = None,
    max_bonds: int | None = None,
) -> CdjsonDocument:
    """Read checked molecular ChemDoodle JSON with exact source text.

    Coordinates retain drawing units. Missing l means carbon, missing h/-1
    uses native H inference; h=0 is explicit zero. Returns all molecules.
    Rejects shapes, queries, stereo, radicals, lone pairs and unknown fields.
    Caller limits can only tighten 16 MiB/1024 molecules/65536 atoms/131072 bonds.
    """
    ...

def write_cdjson_graph(mol: Mol, coordinates: list[list[float]]) -> str:
    """Write one graph with explicit H overrides, element symbols and 3D coordinates.

    Rejects unsupported chemistry. Does not export source IDs or metadata;
    use parse_cdjson's source_text for exact same-format preservation.
    """
    ...

class FoldDensityResult(TypedDict):
    fingerprint: bytes
    bit_width: int
    original_bits: int
    on_bit_count: int
    density: float
    folds: int
    target_reached: bool
    stop_reason: Literal["target_reached", "minimum_length"]

def fold_to_target_density(
    fp: bytes, density: float = 0.3, min_length: int = 64, *,
    bit_width: int | None = None,
) -> FoldDensityResult:
    """OR-fold while below density and the next width is >= min_length.

    Bits are LSB-first; bit_width defaults to len(fp)*8. Requires exactly
    ceil(bit_width/8) bytes and zero unused high bits. Supports odd widths,
    capped at 1048576 bits. Density must be finite in [0,1]; min_length > 0.
    Raises ValueError for invalid inputs. Reports an unmet target explicitly.
    The input is unchanged. This implements corrected RDKit #9715 semantics.
    """
    ...

def enrichment_factors(ranked_actives: list[bool], fractions: list[float]) -> list[float]:
    """Return EF for ceil(N*f) entries of an already ranked library, best first.

    Preserves fraction order and duplicates. Fractions must be finite in
    (0, 1]; f=1 returns 1. Raises ValueError for empty inputs, invalid fractions
    or no actives. Does not sort scores or resolve score ties.
    """
    ...

def tanimoto(a: bytes, b: bytes) -> float:
    """Tanimoto similarity between two fingerprint byte arrays.

    Works with any equal-length ``bytes`` objects (ECFP4, ECFP6, MACCS, …).
    Returns a value in [0.0, 1.0]. Two all-zero fingerprints have
    similarity 1.0.

    Raises:
        ValueError: if ``a`` and ``b`` have different lengths.

    Example::

        sim = chematic.tanimoto(mol1.ecfp4(), mol2.ecfp4())
    """
    ...

def smarts_match(smarts: str, mol: Mol, use_chirality: bool = True) -> bool:
    """Test whether a SMARTS pattern matches a molecule.

    ``use_chirality=False`` ignores ``@`` and ``/`` in the pattern, like RDKit's default.

    Raises:
        ValueError: on invalid SMARTS.

    Example::

        if chematic.smarts_match("[OH]", mol):
            print("has hydroxyl")
    """
    ...

def smarts_find(
    smarts: str, mol: Mol, use_chirality: bool = True, uniquify: bool = True
) -> list[list[int]]:
    """Return all substructure matches of a SMARTS pattern in a molecule.

    ``use_chirality=False`` ignores ``@`` and ``/`` in the pattern, like RDKit's default.
    ``uniquify=False`` keeps matches that cover the same atoms in a different order.

    Each inner list contains atom indices (in query-atom order).
    Returns an empty list when there are no matches.

    Raises:
        ValueError: on invalid SMARTS.

    Example::

        matches = chematic.smarts_find("[OH]", mol)
        # → [[3], [7], ...]   (one list per match; each element is a mol atom index)
    """
    ...

def from_pdb_conect(pdb_str: str, *, allow_extended_targets: bool = False) -> dict[str, Any]:
    """Explicit CONECT graph projection, without proximity bonds.

    Returns mol, coords and serials in atom-record order. Requires unmodelled,
    single-location records and valid element/charge fields. Repeated targets
    encode order 1..3; reciprocal orders must agree. Extended slots beyond
    four targets require explicit consent. Other metadata is not retained.
    """
    ...

def from_pdb(pdb_str: str) -> tuple[Mol, list[list[float]]]:
    """Parse a PDB string and return ``(Mol, coords)``.

    ``coords`` is a list of ``[x, y, z]`` lists (Å), one per listed atom,
    including explicit H. No bonds are inferred. Canonical element symbols
    and uppercase two-letter XYZ aliases (e.g. CL) are accepted.
    Bond information is inferred from inter-atom distances.

    Raises:
        ValueError: when no ATOM/HETATM records are found.

    Example::

        mol, coords = chematic.from_pdb(open("ligand.pdb").read())
        print(mol.formula, len(coords))
    """
    ...

def protein_from_pdb_json(pdb_str: str) -> str:
    """Project PDB text into a bounded amino-acid-only hierarchy as JSON.

    The result preserves models, chains, residues, atoms, coordinates,
    occupancy, B-factors, alternate locations, and insertion codes. Water,
    ligands, ions, nucleic acids, and unrecognized residues are excluded.
    """
    ...

def write_xyz_checked(elements: Iterable[str], positions_angstrom: Iterable[Iterable[float]], *, comment: str = "", notation: Literal["fixed", "scientific"] = "fixed", decimal_places: int = 12, min_width: int = 20, max_output_bytes: int = 67108864) -> str:
    """Checked plain XYZ geometry; caller-selected decimal precision and width."""
    ...


def from_xyz(xyz_str: str) -> tuple[Mol, list[list[float]]]:
    """Parse an XYZ string and return ``(Mol, coords)``.

    ``coords`` is a list of ``[x, y, z]`` lists (Å), one per listed atom (including H).

    Raises:
        ValueError: on parse failure, nonfinite coordinates or a nonzero
        decimal that rounds to binary64 zero. Literal signed zero and finite
        subnormals remain valid.

    Example::

        mol, coords = chematic.from_xyz(open("molecule.xyz").read())
    """
    ...

def from_extxyz(text: str) -> dict:
    """Parse an Extended XYZ (extxyz) frame and return a dict describing it.

    A plain XYZ file (free-form comment, no ``Lattice=``/``Properties=``)
    parses too, with ``lattice=None`` and empty ``properties``/``info``.

    Returns:
        dict: ``{"mol": Mol, "coords": list[list[float]],
        "lattice": list[float] | None, "properties": dict, "info": dict,
        "comment": str, "property_schema": dict[str, tuple[str, int]]}``.
        Schema entries retain R/I/S/L kinds and widths, even with no atoms.
        Info stays raw strings; comment is the original second line. Pass the
        complete dict to ``to_extxyz(**result)`` to retain supported typed data.

    Raises:
        ValueError: on malformed input, nonfinite numeric data or nonzero
        coordinates/cell/R atom values that round to binary64 zero. Literal
        signed zero and finite subnormals remain valid.

    Example::

        result = chematic.from_extxyz(open("frame.xyz").read())
        forces = result["properties"].get("forces")
    """
    ...

def from_extxyz_all(text: str) -> list[dict]:
    """Parse every frame of a multi-frame extxyz trajectory.

    See :func:`from_extxyz` for the shape of each returned dict.

    Raises:
        ValueError: on the first parse failure.
    """
    ...

def to_extxyz(
    mol: Mol,
    coords: list[list[float]],
    lattice: Optional[list[float]] = None,
    properties: Optional[dict] = None,
    info: Optional[dict] = None,
    *,
    property_schema: Optional[dict[str, tuple[str, int]]] = None,
    comment: str = "",
) -> str:
    """Write geometry with optional typed Extended XYZ atom columns.

    ``property_schema`` maps each property name to (kind, positive width):
    R = finite binary64, I = signed 64-bit int, S = checked single-token str,
    L = bool. Its names must exactly match ``properties``. Omitting it keeps
    the existing real-column API with widths inferred from nonempty rows.
    Integers not exactly representable as R are refused; declare I instead.
    Python bool is accepted only in L columns. Empty frames need an explicit
    schema for extra properties, since their widths cannot be inferred.

    ``to_extxyz(**from_extxyz(text))`` retains supported types, widths, values,
    atom order, cell, raw info and plain XYZ comments. With structured fields,
    the header is rebuilt and the comment is superseded. Spelling/spacing may
    change. Bonds, formal charges, isotope identity and stereo are not projected.

    Raises:
        ValueError: on invalid schemas, shapes, types, nonfinite values,
        unsafe tokens/names, reserved aliases or duplicate semantic columns.
    """
    ...

def parse_cif(cif_str: str) -> dict:
    """Read atomic positions as {mol, coords, cell}; no symmetry expansion."""
    ...

def write_cif_checked(
    mol: Mol,
    coords: list[list[float]],
    cell: Optional[dict[str, float]] = None,
) -> str:
    """Write minimal P1 CIF atomic positions from finite Cartesian Å coordinates.

    Requires one coordinate per atom. A cell requires all six keys a, b, c,
    alpha, beta, gamma. Raises ValueError for invalid or numerically singular
    cells, non-finite values, coordinate count mismatch or conversion overflow.
    Bonds, occupancies, symmetry operations and metadata are not serialized.
    """
    ...

def write_cif_with_bonds_checked(
    mol: Mol,
    coords: list[list[float]],
    cell: Optional[dict[str, float]] = None,
) -> str:
    """Write checked CIF positions and explicit S/D/T/A molecular bonds.

    Distances use Cartesian Å without periodic wrapping or bond perception.
    Rejects invalid inputs, unsupported bond orders and zero/non-finite bond
    distances. Projects positions and connectivity only: charge, isotopes,
    implicit H, stereo annotations and metadata are not serialized.
    parse_cif still reads positions only. Edgeless graphs have no bond loop.
    """
    ...

def parse_mmcif(
    text: str,
    max_input_bytes: Optional[int] = None,
    max_atoms: Optional[int] = None,
    max_line_len: Optional[int] = None,
) -> dict:
    """Parse an mmCIF (macromolecular CIF, ``_atom_site.*`` loop) string.

    Returns:
        dict: ``{"mol": Mol, "coords": list[list[float]], "atoms":
        list[dict], "cell": dict | None, "space_group": str | None,
        "unhandled_columns": list[str]}``.

    Raises:
        ValueError: on parse failure.
    """
    ...

def protein_from_mmcif_json(text: str) -> str:
    """Project mmCIF text into a bounded amino-acid-only hierarchy as JSON.

    The schema and residue policy match :func:`protein_from_pdb_json`.
    This is not a complete biological-assembly or entity representation.
    """
    ...

def write_mmcif(
    atoms: list[dict],
    cell: Optional[dict] = None,
    space_group: Optional[str] = None,
    data_block_name: str = "chematic",
) -> str:
    """Write an mmCIF file from atom records (same dict shape as
    :func:`parse_mmcif`'s ``"atoms"``).

    Retains finite binary64 coordinates, occupancy, B factors and cell
    parameters without decimal rounding. Original spelling and uncertainty
    suffixes are not retained. Existing identity-namespace limits still apply.
    """
    ...

def parse_pqr(
    text: str,
    max_input_bytes: Optional[int] = None,
    max_atoms: Optional[int] = None,
    max_line_len: Optional[int] = None,
) -> dict:
    """Parse a PQR (PDB-like ATOM/HETATM + per-atom charge/radius) string.

    Returns:
        dict: ``{"mol": Mol, "coords": list[list[float]], "atoms": list[dict]}``.

    Raises:
        ValueError: on parse failure.
    """
    ...

def write_pqr(atoms: list[dict]) -> str:
    """Write a PQR file from atom records (same dict shape as
    :func:`parse_pqr`'s ``"atoms"``); ``element`` is inferred via
    :func:`infer_element` when omitted.
    """
    ...


def write_pqr_checked(atoms: Iterable[dict], *, max_output_bytes: int = 67_108_864) -> str:
    """Write ordered PQR atom fields with exact finite f64 values, without rounding.

    Requires group_pdb/serial/atom_name/res_name/res_seq/x/y/z/charge/radius.
    Optional chain_id/icode/element; rejects unknown fields, bool values,
    negative radii and incompatible inferred elements. At most 100000 atoms,
    64 MiB output. Non-atom source records/formatting are not represented.
    """
    ...

def infer_element(group_pdb: str, res_name: str, atom_name: str) -> Optional[str]:
    """Infer an element symbol from a PQR/PDB atom name."""
    ...

def parse_orca_input(text: str) -> dict:
    """Parse an ORCA input file (``.inp``).

    Returns:
        dict: ``{"comments": list[str], "keywords": list[str], "blocks":
        list[dict], "coords": dict | None}``.

    Raises:
        ValueError: on parse failure.
    """
    ...

def parse_orca_cartesian(text: str, *, max_input_bytes: int = 16_777_216, max_atoms: int = 100_000) -> dict[str, Any]:
    """Read ordered Cartesian coordinates with coordinate_units/units_explicit.

    Values are not rescaled; Angs/Bohrs or default Angstrom. Refuses conflicting
    unit declarations, %coords overrides, internal/external geometry and limits.
    Opaque extras are not interpreted; JSON output is limited to 16 MiB.
    """
    ...

def write_orca_input_checked(input: dict[str, Any], *, max_output_bytes: int = 67_108_864) -> str:
    """Write represented xyz ORCA fields with exact finite coordinate values.

    Preserves unit keywords, charge/spin, freeze flags, extras and opaque blocks;
    refuses unsupported units, defaults for missing required fields and any
    represented metadata that would change on reparse. Not source/job validation.
    """
    ...

def write_orca_input(input: dict) -> str:
    """Write an ORCA input file from a dict, same shape as
    :func:`parse_orca_input`'s return value.
    """
    ...

def parse_orca_output(text: str) -> dict:
    """Parse an ORCA output file (``.out``/``.log``).

    Returns:
        dict: ``{"charge": int | None, "multiplicity": int | None,
        "final_energy_hartree": float | None, "trajectory": list[dict],
        "frequencies_cm1": list[float], "termination": dict,
        "optimization_convergence": str}``.

    Raises:
        ValueError: on a non-finite value or oversized input.
    """
    ...

def parse_qcschema_molecule(text: str) -> dict:
    """Parse a QCSchema ``Molecule`` JSON document.

    Returns every QCSchema ``Molecule`` field plus ``"mol"``/``"coords"``
    convenience keys; :func:`write_qcschema_molecule` strips both before
    re-serializing, so this dict round-trips through it directly.

    Raises:
        ValueError: on malformed JSON or a schema violation.
    """
    ...

def write_qcschema_molecule(molecule: dict) -> str:
    """Serialize a QCSchema ``Molecule`` dict to canonical JSON text."""
    ...

def chematic_to_qc_molecule(
    mol: Mol,
    coords: list[list[float]],
    molecular_charge: float = 0.0,
    molecular_multiplicity: int = 1,
) -> dict:
    """Convert a chematic ``Mol`` + coordinates into a QCSchema ``Molecule`` dict."""
    ...

def qc_molecule_to_chematic(molecule: dict) -> tuple[Mol, list[list[float]], float, int]:
    """Convert a QCSchema ``Molecule`` dict into ``(Mol, coords,
    molecular_charge, molecular_multiplicity)``.
    """
    ...

def parse_atomic_input(text: str) -> dict:
    """Parse a QCSchema ``AtomicInput`` JSON document.

    Returns every ``AtomicInput`` field plus ``"mol"``/``"coords"``
    convenience keys built from ``"molecule"``.

    Raises:
        ValueError: on malformed JSON or a schema violation.
    """
    ...

def write_atomic_input(input: dict) -> str:
    """Serialize an ``AtomicInput`` dict to canonical QCSchema JSON text."""
    ...

def parse_atomic_result(text: str) -> dict:
    """Parse a QCSchema ``AtomicResult`` JSON document.

    Raises:
        ValueError: on malformed JSON or a schema violation.
    """
    ...

def write_atomic_result(result: dict) -> str:
    """Serialize an ``AtomicResult`` dict to canonical QCSchema JSON text."""
    ...

def parse_lammps_data(text: str, atom_style: str) -> dict:
    """Parse a LAMMPS data file (``read_data`` command format).

    ``atom_style`` is one of ``"atomic"``/``"charge"``/``"molecular"``/``"full"``.

    Returns:
        dict: ``{"counts": dict[str, int], "atom_style": str, "box": dict,
        "masses": list[dict], "atoms": list[dict], "velocities": list[dict],
        "bonds": list[dict], "unparsed_sections": list[tuple[str, str]]}``.

    Raises:
        ValueError: on parse failure.
    """
    ...

def write_lammps_data(data: dict) -> str:
    """Write a LAMMPS data file from a dict, same shape as
    :func:`parse_lammps_data`'s return value.
    """
    ...

def box_bounds_to_true(
    bound_lo: tuple[float, float, float],
    bound_hi: tuple[float, float, float],
    tilt: Optional[tuple[float, float, float]] = None,
) -> dict:
    """Convert a dump file's ``ITEM: BOX BOUNDS`` values into the true box."""
    ...

def true_to_box_bounds(
    box_dict: dict,
) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
    """Inverse of :func:`box_bounds_to_true`."""
    ...

def parse_lammps_dump_frame(text: str) -> LammpsDumpFrame:
    """Parse a single LAMMPS dump frame.

    Raises:
        ValueError: on parse failure.
    """
    ...

def parse_lammps_dump_all(text: str) -> list[LammpsDumpFrame]:
    """Parse every frame of a LAMMPS dump/trajectory file.

    Raises:
        ValueError: on the first parse failure.
    """
    ...

def write_lammps_dump_frame(frame: LammpsDumpFrame) -> str: ...
def write_lammps_trajectory(frames: list[LammpsDumpFrame]) -> str: ...
def tanimoto_map4(a: list[int], b: list[int]) -> float:
    """Estimate MAP4 Tanimoto similarity between two MAP4 fingerprints.

    ``a`` and ``b`` must be lists of 1024 integers as returned by :meth:`Mol.map4`.
    Uses position-wise matching (not bitwise AND/OR), so do NOT use :func:`tanimoto`.

    Returns:
        float in [0, 1].

    Example::

        sim = chematic.tanimoto_map4(mol1.map4(), mol2.map4())
    """
    ...

def shape_screen(query: Mol, smiles_list: list[str]) -> list[tuple[int, float]]:
    """Screen a SMILES library by 3D shape similarity.

    Invalid SMILES are skipped. Returned indices always refer to the original
    ``smiles_list`` positions.
    """
    ...

def rdkit_usr_descriptors(coords: list[tuple[float, float, float]]) -> list[float]:
    """Return RDKit-compatible 12-value USR moments for supplied coordinates.

    Include explicit hydrogen coordinates when the reference conformer has
    them. Raises ValueError for fewer than three atoms or nonfinite geometry.
    """
    ...

def top_k_similar(query: str, smiles: list[str], k: int = 10) -> list[tuple[int, float]]:
    """Find the top-K ECFP4 matches for a query SMILES.

    Invalid SMILES are skipped. Returned indices always refer to the original
    ``smiles`` positions.

    Raises:
        ValueError: if ``query`` is invalid.
    """
    ...

def butina_cluster_distances(distances: list[float], n: int, cutoff: float) -> list[list[int]]:
    """Cluster lower-triangular distances in RDKit's default Butina ordering."""
    ...

def butina_cluster(smiles: list[str], cutoff: float = 0.65) -> list[list[int]]:
    """Butina clustering — group molecules by ECFP4 Tanimoto similarity.

    Returns a list of clusters; each cluster is a list of SMILES indices (centroid first).
    Clusters are sorted by size (largest first). Invalid SMILES are silently
    skipped without renumbering valid entries.

    Args:
        smiles: list of SMILES strings.
        cutoff: Tanimoto similarity threshold (default 0.65).

    Example::

        clusters = chematic.butina_cluster(smiles, 0.65)
        for c in clusters:
            print(f"centroid: {smiles[c[0]]}, size: {len(c)}")
    """
    ...

def maxmin_picks(smiles: list[str], n: int, first: Optional[int] = None) -> list[int]:
    """MaxMin diversity picking — select ``n`` maximally diverse molecules.

    Returns a list of indices into ``smiles``, in selection order.
    Uses ECFP4 Tanimoto distance. Invalid SMILES are silently skipped without
    renumbering valid entries.

    ``first`` is the index of the first pick. Without it, the entry with the
    largest total distance is taken, which compares every pair; with it, the
    selection takes about ``n * len(smiles)`` comparisons.

    Example::

        picks = chematic.maxmin_picks(smiles, 100)
        diverse_set = [smiles[i] for i in picks]
    """
    ...

def normalize_reaction_cxsmiles(text: str | bytes, *, canonical: bool = True) -> str:
    """Preserve enhanced atom-group membership through reaction ordering.

    Supports a/&n/on groups with global reactant/agent/product atom indices.
    Other CX fields, titles, invalid references and non-tetrahedral members
    raise ValueError. Group numbers are reaction-wide and preserved. This is
    not a unique enhanced-stereo reaction key; legacy writers are unchanged.
    """
    ...

def from_rxn_file(text: str) -> str:
    """Parse a MDL RXN V2000 or V3000 file and return the reaction SMILES.

    A ``$RXN V3000`` header selects the V3000 reader. When a component carries
    enhanced stereo groups, the result is reaction CXSMILES with atom groups.

    Raises:
        ValueError: on parse failure.

    Example::

        with open("reaction.rxn") as f:
            rxn_smiles = chematic.from_rxn_file(f.read())
        ae = chematic.atom_economy(rxn_smiles)
    """
    ...

def to_rxn_file(reaction_smiles: str, v3000: bool = False) -> str:
    """Convert a reaction SMILES string to MDL RXN V2000 or V3000.
    By default, use V2000 unless a reactant or product map exceeds 999.

    With ``v3000=True`` the input may be reaction CXSMILES with enhanced
    stereo atom groups. Agents go to an ``AGENT`` section, and stereo is kept
    as wedge bonds, 2D geometry and V3000 stereo collections.

    Raises:
        ValueError: on invalid reaction SMILES.

    Example::

        block = chematic.to_rxn_file("CC(=O)Cl.[NH3]>>CC(=O)N.HCl")
        with open("output.rxn", "w") as f:
            f.write(block)
    """
    ...

def atom_economy(reaction_smiles: str) -> float:
    """Atom economy of a reaction (green chemistry metric).

    atom_economy = MW(desired products) / MW(all reactants) × 100.

    Example::

        ae = chematic.atom_economy("CC(=O)Cl.[NH3]>>CC(=O)N.HCl")
        print(f"{ae:.1f}%")
    """
    ...

def balance_check(reaction_smiles: str) -> dict[str, object]:
    """Check whether a reaction SMILES is atom-balanced.

    Returns a dict with keys ``balanced`` (bool) and ``diff`` (list of str).

    Example::

        result = chematic.balance_check("C+O>>CO")
        print(result["balanced"], result["diff"])
    """
    ...

def enumerate_library(
    smirks: str,
    fragment_sets: list[list[str]],
    max_size: int = 1_000_000,
) -> list[str]:
    """Enumerate a combinatorial library from a SMIRKS template and fragment SMILES.

    Args:
        smirks: Reaction SMIRKS template.
        fragment_sets: List of SMILES lists (one per reactant slot).
        max_size: Maximum library size.

    Returns:
        List of product SMILES strings.

    Example::

        products = chematic.enumerate_library(
            "[C:1]C(=O)Cl.[N:2]>>[C:1]C(=O)[N:2]",
            [["c1ccccc1", "CC"], ["N", "CN"]],
        )
    """
    ...

def enumerate_library_2way(
    smirks: str,
    scaffolds: list[str],
    building_blocks: list[str],
    max_size: int = 1_000_000,
) -> list[str]:
    """Enumerate a 2-fragment combinatorial library (scaffold × building block).

    Convenience alternative to ``enumerate_library(smirks, [scaffolds, building_blocks])``.
    The most common combinatorial chemistry pattern.

    Args:
        smirks: Reaction SMIRKS template.
        scaffolds: SMILES for the first reactant slot (scaffolds).
        building_blocks: SMILES for the second reactant slot (building blocks).
        max_size: Maximum library size (default 1,000,000).

    Returns:
        List of product SMILES strings.

    Example::

        products = chematic.enumerate_library_2way(
            "[C:1]C(=O)Cl.[N:2]>>[C:1]C(=O)[N:2]",
            scaffolds=["c1ccccc1C(=O)Cl", "CC(=O)Cl"],
            building_blocks=["N", "CN"],
        )
    """
    ...

def enumerate_library_3way(
    smirks: str,
    scaffolds: list[str],
    r1_set: list[str],
    r2_set: list[str],
    max_size: int = 1_000_000,
) -> list[str]:
    """Enumerate a 3-fragment combinatorial library (scaffold × R1 × R2).

    Convenience alternative to ``enumerate_library(smirks, [scaffolds, r1_set, r2_set])``.
    Covers scaffold-decoration with two variable positions.

    Args:
        smirks: Reaction SMIRKS template.
        scaffolds: SMILES for the scaffold slot.
        r1_set: SMILES for the R1 slot.
        r2_set: SMILES for the R2 slot.
        max_size: Maximum library size (default 1,000,000).

    Returns:
        List of product SMILES strings.

    Example::

        products = chematic.enumerate_library_3way(
            "[C:1]C(=O)Cl.[N:2]>>[C:1]C(=O)[N:2]",
            scaffolds=["CC(=O)Cl"],
            r1_set=["N", "CN"],
            r2_set=["c1ccccc1", "CC"],
        )
    """
    ...

def dice_similarity(a: bytes, b: bytes) -> float:
    """Dice similarity between two fingerprint byte arrays.

    Dice = 2|A∩B| / (|A| + |B|). Compatible with ECFP4, MACCS, ERG, etc.

    Example::

        sim = chematic.dice_similarity(mol1.ecfp4(), mol2.ecfp4())
    """
    ...

def tversky_similarity(a: bytes, b: bytes, alpha: float, beta: float) -> float:
    """Tversky similarity between two fingerprint byte arrays.

    Tversky(α, β) = |A∩B| / (α|A\\B| + β|B\\A| + |A∩B|).

    - α=β=0.5 → Dice;  α=β=1.0 → Tanimoto
    - α=0, β=1 → recall-biased (useful for sub-structure queries)

    Example::

        sim = chematic.tversky_similarity(query.ecfp4(), target.ecfp4(), 0.0, 1.0)
    """
    ...

def tanimoto_mhfp(a: list[int], b: list[int]) -> float:
    """Estimate MHFP Tanimoto similarity between two MHFP fingerprints.

    ``a`` and ``b`` must be lists of 128 u64 values as returned by :meth:`Mol.mhfp`.

    Example::

        sim = chematic.tanimoto_mhfp(mol1.mhfp(), mol2.mhfp())
    """
    ...

def cosine_erg_vec(a: list[float], b: list[float]) -> float:
    """Cosine similarity between two ERG continuous feature vectors.

    Both ``a`` and ``b`` must have length 315 (from :meth:`Mol.erg_vec`).
    Returns a value in [0, 1].

    Example::

        sim = chematic.cosine_erg_vec(mol1.erg_vec(), mol2.erg_vec())
    """
    ...

def tanimoto_erg_vec(a: list[float], b: list[float]) -> float:
    """Tanimoto similarity between two ERG continuous feature vectors.

    Both ``a`` and ``b`` must have length 315 (from :meth:`Mol.erg_vec`).
    Returns a value in [0, 1].

    Example::

        sim = chematic.tanimoto_erg_vec(mol1.erg_vec(), mol2.erg_vec())
    """
    ...

def top_k_similar_fp(
    query: str,
    smiles: list[str],
    k: int = 10,
    fp: Optional[str] = None,
) -> list[tuple[int, float]]:
    """Find top-K similar molecules using a selectable fingerprint type.

    Args:
        query: SMILES of the query molecule.
        smiles: Library of SMILES to search.
        k: Number of results to return.
        fp: Fingerprint type — ``"ecfp4"`` (default), ``"ecfp6"``,
            ``"ecfp4_chiral"``, ``"fcfp4"``, ``"maccs"``, ``"topo_path"``.

    Returns:
        List of ``(index, tanimoto_score)`` tuples, descending by score. Invalid
        SMILES are skipped and indices refer to the original ``smiles`` list.

    Raises:
        ValueError: if ``query`` is invalid or ``fp`` is unsupported.

    Example::

        results = chematic.top_k_similar_fp("c1ccccc1", smiles, k=5, fp="maccs")
    """
    ...

def align_coords(
    probe: list[list[float]],
    reference: list[list[float]],
) -> tuple[list[list[float]], float]:
    """Align ``probe`` onto ``reference`` using the Kabsch algorithm.

    Both lists must have the same number of ``[x,y,z]`` entries (atom correspondence
    is assumed). Returns ``(aligned_coords, rmsd)``.

    Example::

        aligned, rmsd = chematic.align_coords(mol.generate_3d(), ref_coords)
    """
    ...

def rmsd(coords_a: list[list[float]], coords_b: list[list[float]]) -> float:
    """RMSD between two sets of paired 3D coordinates **without** alignment.

    Example::

        r = chematic.rmsd(mol.generate_3d(), ref_coords)
    """
    ...

def depict_grid(mols: list[Mol], cols: int) -> str:
    """Render a list of molecules as a grid SVG.

    Example::

        svg = chematic.depict_grid([mol1, mol2, mol3], cols=3)
    """
    ...

def query_reaction(reaction_smiles: str, smarts: str) -> bool:
    """Check whether a reaction SMILES matches a reaction SMARTS pattern.

    Returns ``True`` if matched. Raises ``ValueError`` on invalid input.

    Example::

        matched = chematic.query_reaction("CC>>CO", "[C:1]>>[C:1]O")
    """
    ...

def batch_query_reactions(reactions: list[str], smarts: str) -> dict[str, object]:
    """Query a list of reaction SMILES against a single SMARTS pattern.

    Returns a dict with keys:
    - ``total`` (int): reactions processed
    - ``matching`` (int): reactions that matched
    - ``match_pct`` (float): match percentage (0–100)
    - ``matches`` (list[tuple[int, bool]]): per-reaction (original_index, matched) pairs

    Invalid SMILES are silently skipped. Raises ``ValueError`` on invalid SMARTS.

    Example::

        r = chematic.batch_query_reactions(["CC>>CO", "c1ccccc1>>c1ccccc1N"], "[C:1]>>[C:1]O")
        print(r["matching"], "/", r["total"])
    """
    ...

def tanimoto_pharmacophore_3d(a: bytes, b: bytes) -> float:
    """Tanimoto similarity between two 3D pharmacophore fingerprints.

    Both ``a`` and ``b`` must be byte arrays from :meth:`Mol.pharmacophore_fp_3d`.
    Returns a value in [0, 1]. Two all-zero fingerprints have similarity 1.0.

    Raises:
        ValueError: if ``a`` and ``b`` have different lengths.

    Example::

        fp1 = mol1.pharmacophore_fp_3d(coords1)
        fp2 = mol2.pharmacophore_fp_3d(coords2)
        sim = chematic.tanimoto_pharmacophore_3d(fp1, fp2)
    """
    ...

def reaction_coords(
    reaction_smiles: str, *, align_products: bool = True
) -> dict[str, list[list[tuple[float, float]]]]:
    """2D coordinates of each reaction component as :func:`reaction_svg` draws them.

    Like RDKit's ``Compute2DCoordsForReaction``, but each product's kept
    atoms sit where its mapped reactant has them when ``align_products``.
    Returns ``{"reactants": [...], "agents": [...], "products": [...]}``,
    one ``[(x, y), ...]`` per molecule, in :meth:`Mol.depict_data` units
    (y down).

    Raises:
        ValueError: on invalid reaction SMILES.
    """
    ...

def reaction_svg(
    reaction_smiles: str,
    *,
    show_agents: bool = True,
    show_atom_maps: bool = False,
    highlight_by_reactant: bool = False,
    reactant_colors: Optional[list[str]] = None,
    highlight_reaction_center: bool = False,
    reaction_center_color: Optional[str] = None,
    align_products: bool = True,
    dark: bool = False,
    kekulize: bool = False,
    background: Optional[str] = None,
) -> str:
    """Render a reaction SMILES as an SVG diagram.

    Reactants → products with ``+`` separators; the agents
    (``reactants>agents>products``) are drawn smaller above the arrow, like
    RDKit's ``Draw.ReactionToImage(rxn)``. With atom maps, each product is
    drawn with its kept atoms where its main reactant has them
    (``align_products``).

    Args:
        show_agents: draw the agents above the arrow.
        show_atom_maps: write each mapped atom's map number beside it.
        highlight_by_reactant: color each reactant's mapped atoms, and the
            same atoms and their kept bonds in the products (RDKit's
            ``highlightByReactant``).
        reactant_colors: CSS colors for ``highlight_by_reactant``, cycled.
        highlight_reaction_center: highlight bonds broken, formed or
            changed (and their atoms, plus atoms whose element or charge
            changes), from the atom maps.
        reaction_center_color: CSS color of the reaction centre
            (default ``"#FF4D4D"``).
        align_products: draw products in their reactant's orientation.
        dark: white bonds and labels for dark backgrounds.
        kekulize: draw aromatic rings as alternating single/double bonds.
        background: background color (default ``"white"``;
            ``"transparent"`` for none).

    Raises:
        ValueError: on invalid reaction SMILES.

    Example::

        svg = chematic.reaction_svg("CC(=O)Cl.[NH3]>>CC(=O)N.HCl")
        svg = chematic.reaction_svg(
            "[CH3:1][C:2](=[O:3])[OH:4].[OH:5][CH3:6]>[H+]>[CH3:1][C:2](=[O:3])[O:5][CH3:6].[OH2:4]",
            highlight_by_reactant=True,
            highlight_reaction_center=True,
        )
    """
    ...

def rgroup_decompose(
    scaffold_smarts: str, mols: list[Mol]
) -> list[dict[str, object] | None]:
    """R-group decomposition — split molecules into a scaffold core and R-group substituents.

    ``scaffold_smarts``: SMARTS pattern defining the common scaffold.
    ``mols``: list of :class:`Mol` objects to decompose.

    Returns a list parallel to ``mols``.  Each element is either:
    - A dict with keys ``mol_idx`` (int), ``core`` (str, scaffold SMILES with ``[*]``
      at attachment points), and ``R1``, ``R2``, … (str, R-group SMILES).
    - ``None`` if the scaffold did not match that molecule.

    R-group numbering is 1-based and determined by ascending core-atom index.

    Raises:
        ValueError: if ``scaffold_smarts`` is an invalid SMARTS pattern.

    Example::

        mols = [chematic.from_smiles(s) for s in ["CCc1ccccc1", "CCCc1ccccc1", "Nc1ccccc1"]]
        results = chematic.rgroup_decompose("c1ccccc1", mols)
        for r in results:
            if r is not None:
                print(r["R1"])  # e.g. "[*]CC", "[*]CCC", "[*]N"
    """
    ...

def rgroup_decompose_labeled(
    scaffold_smarts: str, mols: list[Mol]
) -> list[dict[str, object] | None]:
    """Decompose molecules into stable, explicitly labelled R-group rows.

    The core may use terminal mapped wildcards such as
    ``c1cc([*:1])ccc1[*:2]`` or mapped core atoms such as
    ``[c:1]1ccccc1``. Returned dictionaries contain ``Core`` and stable
    ``R1``, ``R2``, ... keys. Output wildcards retain their atom-map labels.

    This is a bounded subset of RDKit's R-group decomposition. Ambiguous
    multiple attachments, duplicate labels, non-terminal mapped wildcards,
    and searches that reach the match cap raise ``ValueError``.
    """
    ...

def rgroup_decompose_columns(
    scaffold_smarts: str, mols: list[Mol]
) -> dict[str, list[str | None]]:
    """Return labelled R-group decomposition as ``Core``/``R<n>`` columns.

    Every column remains parallel to ``mols``. Unmatched molecules and missing
    substituents are represented by ``None``.
    """
    ...

def similarity_map_svg(mol: Mol, weights: list[float]) -> str:
    """Render a molecule SVG with atoms coloured by per-atom weights.

    ``mol``: molecule to render.
    ``weights``: list of floats, one per heavy atom.
    Positive → blue tint, negative → red tint, zero → white (no tint).
    Weights are normalised to the maximum absolute value before colour mapping.

    Example::

        weights = mol.logp_per_atom()
        svg = chematic.similarity_map_svg(mol, weights)
    """
    ...

def activity_cliffs(
    mols: list[Mol],
    activities: list[float],
    sim_threshold: float = 0.65,
    cliff_delta: float = 2.0,
) -> list[dict[str, object]]:
    """Detect activity cliffs in a set of molecules with known activity values.

    An activity cliff is a structurally similar pair with a large activity gap —
    a classic signal of SAR sensitivity, as used in MolScore and mol-eval.

    ``mols``: list of :class:`Mol` objects.
    ``activities``: list of floats (one per mol, e.g. pIC50 values).
    ``sim_threshold``: minimum ECFP4 Tanimoto similarity (default 0.65).
    ``cliff_delta``: minimum ``|activity_i − activity_j|`` to be a cliff (default 2.0).

    Returns a list of dicts sorted by ``similarity`` descending:
      ``mol_a_idx`` (int), ``mol_b_idx`` (int), ``similarity`` (float), ``activity_delta`` (float).

    Example::

        mols = [chematic.from_smiles(s) for s in ["c1ccccc1", "Cc1ccccc1"]]
        cliffs = chematic.activity_cliffs(mols, [5.0, 8.5], sim_threshold=0.0, cliff_delta=2.0)
        # [{"mol_a_idx": 0, "mol_b_idx": 1, "similarity": 0.xx, "activity_delta": 3.5}]
    """
    ...

def parse_formula(formula: str) -> dict[str, int]:
    """Parse a Hill-notation molecular formula string into an element count dict.

    Mirrors the API of PyPI libraries **chemparse** and **chemformula**.

    Supported syntax:
      - Simple formulas: ``"H2O"``, ``"C6H12O6"``
      - Parentheses with multipliers: ``"Ca(OH)2"`` → ``{"Ca":1,"O":2,"H":2}``
      - SMILES-style brackets: ``"[NH4]+"`` → ``{"N":1,"H":4}``
      - Trailing charge signs are ignored: ``"NH4+"`` → same as ``"NH4"``

    Raises:
        ValueError: on empty formula or unbalanced parentheses.

    Example::

        chematic.parse_formula("C6H12O6")  # {"C": 6, "H": 12, "O": 6}
        chematic.parse_formula("Ca(OH)2")  # {"Ca": 1, "O": 2, "H": 2}
        chematic.parse_formula("[NH4]+")   # {"N": 1, "H": 4}
    """
    ...

def scaffold_network_counts(smiles: list[str]) -> dict[str, object]:
    """Compute scaffold network statistics across a molecule library.

    Returns a dict with three parallel lists:
    - ``scaffolds``: canonical SMILES of each unique scaffold
    - ``counts``: how many input molecules contain each scaffold
    - ``parents``: index of the parent scaffold, or ``None`` for root

    Invalid SMILES are silently skipped.

    Example::

        result = chematic.scaffold_network_counts(smiles_list)
        for smi, n in zip(result["scaffolds"], result["counts"]):
            print(smi, n)
    """
    ...

def run_smirks(smirks: str, reactants: list[Mol]) -> list[list[Mol]]:
    """Apply a SMIRKS reaction template to a list of reactant molecules.

    Returns a list of product sets; each product set is a list of :class:`Mol`.

    Raises:
        ValueError: on SMIRKS parse failure or reactant count mismatch.

    Example::

        products = chematic.run_smirks("[OH:1]>>[O-:1]", [mol])
        # → [[product_mol], ...]
    """
    ...

def run_smirks_checked(
    smirks: str, reactants: list[Mol], rdkit_compat: bool = False
) -> dict[str, Any]:
    """Apply a reaction with typed status, reason, diagnostics and products.

    ``rdkit_compat=True`` explicitly declines tetrahedral reactant templates
    where RDKit 2026.03.6 and CheMatic have different semantics. Status is one
    of ``products``, ``no_match``, ``partial_products``, ``typed_refusal`` or
    ``typed_unsupported``. ``partial_products`` is not a parity claim.
    With ``rdkit_compat=True``, ``rejected_products`` holds the
    valence-rejected product sets as RDKit returns them, as
    ``[[(mol, sanitizable), ...], ...]``. ``rejection_diagnostics`` is aligned
    with those sets and gives a stable rejection reason plus implicated atom
    indices, product-template maps, elements, explicit H counts and reliable
    observed/maximum valences.
    """
    ...

def mol_substruct_matches(
    mol: Mol,
    query: Mol,
    uniquify: bool = True,
    max_matches: int = 1000,
    use_chirality: bool = False,
) -> list[list[int]]:
    """Matches of a concrete ``query`` molecule in ``mol``, in query-atom order.

    RDKit ``GetSubstructMatches(query_mol)`` semantics: equal atomic numbers
    (a dummy matches only a dummy), a nonzero query charge, isotope or radical
    count must agree, H counts are ignored and bond types must be equal after
    aromaticity perception. With ``use_chirality=True`` (RDKit
    ``useChirality``) a tetrahedral centre or E/Z double bond that RDKit's
    ``MolFromSmiles`` keeps in the query must have the same configuration in
    the target; unspecified query stereo matches anything.
    """
    ...

def has_mol_substruct(mol: Mol, query: Mol, use_chirality: bool = False) -> bool:
    """Whether ``query`` (a concrete molecule) occurs in ``mol``."""
    ...

def delete_substructs(
    mol: Mol, query: str | Mol, only_frags: bool = False, use_chirality: bool = False
) -> Mol:
    """``Chem.DeleteSubstructs``: remove every atom of every unique match.

    ``query`` is SMARTS text or a :class:`Mol` (mol-query semantics). With
    ``only_frags`` only matches covering a whole fragment are removed.
    """
    ...

def replace_substructs(
    mol: Mol,
    query: str | Mol,
    replacement: Mol,
    replace_all: bool = False,
    replacement_connection_point: int = 0,
    use_chirality: bool = False,
) -> list[Mol]:
    """``Chem.ReplaceSubstructs``: one product per unique match.

    Bonds from the match's first atom to the rest of ``mol`` are re-attached
    to ``replacement`` atom ``replacement_connection_point``; the matched atoms
    are removed. ``replace_all`` replaces every match in one product. Unlike
    RDKit, a stereocentre next to a replaced atom keeps its configuration.
    Raises ``ValueError`` for an out-of-range connection point.
    """
    ...

def replace_sidechains(
    mol: Mol, core: str | Mol, use_chirality: bool = False
) -> Optional[Mol]:
    """``Chem.ReplaceSidechains``: the first ``core`` match with side chains
    replaced by ``[1*]``, ``[2*]``, ... dummies; ``None`` without a match."""
    ...

class SubstructLibrary:
    """``rdSubstructLibrary.SubstructLibrary`` with RDKit Pattern-fingerprint
    screening of molecule queries (SMARTS queries are matched unscreened).
    Results are ascending molecule indices."""

    def __init__(self, molecules: Optional[Iterable[Mol]] = None) -> None: ...
    @staticmethod
    def from_smiles(smiles: Iterable[str]) -> SubstructLibrary: ...
    def add_mol(self, mol: Mol) -> int: ...
    def get_mol(self, index: int) -> Mol: ...
    def __len__(self) -> int: ...
    def get_matches(
        self, query: str | Mol, max_results: Optional[int] = None, use_chirality: bool = False
    ) -> list[int]: ...
    def count_matches(self, query: str | Mol, use_chirality: bool = False) -> int: ...
    def has_match(self, query: str | Mol, use_chirality: bool = False) -> bool: ...

class SubstructureExplanation:
    """Why a SMARTS query does or does not match (see :meth:`Mol.explain_substructure`)."""

    @property
    def status(self) -> str:
        """``"matched"``, ``"explained"``, ``"unexplained"``, ``"unsupported"`` or ``"limit_exceeded"``."""
        ...
    @property
    def matched(self) -> bool: ...
    @property
    def summary(self) -> str: ...
    @property
    def limit(self) -> str | None: ...
    @property
    def attempts(self) -> int: ...
    @property
    def matches(self) -> list[list[int]]: ...
    @property
    def failed_atoms(self) -> list[int]: ...
    @property
    def failed_bonds(self) -> list[int]: ...
    @property
    def causes(self) -> list[dict[str, Any]]: ...
    def to_json(self) -> str: ...
    def to_dict(self) -> dict[str, Any]: ...

class StereoDeterminationReport:
    """Whether a chiral SMARTS matches the stereoisomers of a molecule with unassigned stereo (see :meth:`Mol.stereo_determination`)."""

    @property
    def determination(self) -> str:
        """``"all_match"``, ``"some_match"``, ``"none_match"`` or ``"undetermined"``."""
        ...
    @property
    def unassigned(self) -> int | None: ...
    @property
    def isomers(self) -> int: ...
    @property
    def matching(self) -> int: ...
    @property
    def matching_example(self) -> str | None: ...
    @property
    def non_matching_example(self) -> str | None: ...
    @property
    def non_matching_explanation(self) -> SubstructureExplanation | None: ...
    @property
    def deciding_atoms(self) -> list[int]: ...
    @property
    def reason(self) -> str | None: ...
    @property
    def summary(self) -> str: ...
    def to_json(self) -> str: ...
    def to_dict(self) -> dict[str, Any]: ...

class SmartsRewriteReport:
    """Which molecules a SMARTS rewrite gains and loses (see :func:`compare_smarts_rewrite`)."""

    @property
    def molecules(self) -> int: ...
    @property
    def both(self) -> int: ...
    @property
    def neither(self) -> int: ...
    @property
    def gained(self) -> list[int]: ...
    @property
    def lost(self) -> list[int]: ...
    @property
    def same(self) -> bool: ...
    @property
    def gained_examples(self) -> list[dict[str, Any]]:
        """Dicts with ``index``, ``heavy_atoms`` and the ``old`` / ``new`` :class:`SubstructureExplanation`."""
        ...
    @property
    def lost_examples(self) -> list[dict[str, Any]]: ...
    @property
    def summary(self) -> str: ...
    def to_json(self) -> str: ...
    def to_dict(self) -> dict[str, Any]: ...

def compare_smarts_rewrite(
    old: str,
    new: str,
    mols: Sequence[Mol],
    use_chirality: bool = True,
    *,
    examples: int = 1,
    max_relaxed_conditions: int = 3,
    max_attempts: int = 4096,
    visit_budget: int = 1_000_000,
) -> SmartsRewriteReport:
    """Which molecules a SMARTS rewrite gains (only ``new`` matches) and
    loses (only ``old`` matches), with the smallest ``examples`` of each
    explained; matching is that of :meth:`Mol.has_substructure`."""
    ...

class SmartsSet:
    """SMARTS patterns compiled once and matched against many molecules
    (reaction-template applicability, structural alerts).

    ``get_matches(mol)`` equals
    ``[i for i, p in enumerate(patterns) if mol.has_substructure(p)]``,
    computed with exact feature screens and shared per-molecule work."""

    def __init__(
        self, patterns: Iterable[str], use_chirality: bool = True, use_isotopes: bool = True
    ) -> None: ...
    def __len__(self) -> int: ...
    def get_matches(self, mol: Mol) -> list[int]: ...
    def has_match(self, mol: Mol) -> bool: ...
    def screen(self, mol: Mol) -> list[int]: ...
    def get_matches_many(
        self, mols: Iterable[Mol], n_threads: Optional[int] = None
    ) -> list[list[int]]: ...
    def get_matches_smiles(
        self, smiles: Iterable[str], n_threads: Optional[int] = None
    ) -> list[Optional[list[int]]]: ...

class ReactionTemplateSet:
    """Reaction templates (SMIRKS) compiled once and judged against many
    molecules: which templates a molecule is a reactant of
    (``get_reactant_slots`` / ``get_reactant_of``, RDKit
    ``IsMoleculeReactant``) and which templates can run on a molecule pool
    (``get_applicable_to_pool``). ``profile="native"`` follows chematic's
    ``run_reactants`` (reactant ``@``/``@@`` must hold), ``profile="rdkit"``
    RDKit's ``RunReactants`` matching."""

    def __init__(self, templates: Iterable[str], profile: str = "native") -> None: ...
    def __len__(self) -> int: ...
    def num_reactant_templates(self, index: int) -> int: ...
    def get_reactant_slots(self, mol: Mol) -> list[tuple[int, int]]: ...
    def get_reactant_of(self, mol: Mol) -> list[int]: ...
    def get_reactant_slots_many(
        self, mols: Iterable[Mol], n_threads: Optional[int] = None
    ) -> list[list[tuple[int, int]]]: ...
    def get_reactant_slots_smiles(
        self, smiles: Iterable[str], n_threads: Optional[int] = None
    ) -> list[Optional[list[tuple[int, int]]]]: ...
    def get_applicable_to_pool(
        self, mols: Iterable[Mol], n_threads: Optional[int] = None
    ) -> list[tuple[int, list[list[int]]]]: ...

class SaltRemover:
    """``rdkit.Chem.SaltRemover.SaltRemover``: removes whole fragments that
    match salt SMARTS, applied in definition order (RDKit ``Salts.txt``
    format; ``None`` = RDKit's default list). ``strip_mol_with_deleted`` also
    reports how many fragments each pattern removed."""

    def __init__(self, defn_data: Optional[str] = None, use_chirality: bool = False) -> None: ...
    @property
    def salts(self) -> list[tuple[str, str]]: ...
    def strip_mol(self, mol: Mol, dont_remove_everything: bool = False) -> Mol: ...
    def strip_mol_with_deleted(
        self, mol: Mol, dont_remove_everything: bool = False
    ) -> tuple[Mol, list[dict[str, Any]]]: ...
    def __len__(self) -> int: ...

class TautomerQuery:
    """``rdTautomerQuery.TautomerQuery``: matches when any tautomer of the
    query matches (molecule-query semantics, query-atom order). Tautomers
    come from chematic's native enumerator."""

    def __init__(self, query: Mol) -> None: ...
    def tautomers(self) -> list[Mol]: ...
    def substruct_matches(
        self, target: Mol, max_matches: int = 1000, use_chirality: bool = False
    ) -> list[list[int]]: ...
    def is_substruct_of(self, target: Mol, use_chirality: bool = False) -> bool: ...

def find_mcs(
    mols: list[Mol],
    match_bonds: bool = True,
    min_atoms: int = 1,
    timeout_ms: Optional[int] = None,
    ring_matches_ring_only: bool = False,
    complete_rings_only: bool = False,
    atom_compare: McsAtomComparison = "elements",
    bond_compare: McsBondComparison = "order",
    match_chiral_tag: bool = False,
    match_charge: bool = False,
    match_isotope: bool = False,
    maximize_bonds: bool = True,
    *,
    threshold: float = 1.0,
    match_valences: bool = False,
    ring_compare: McsRingComparison = "ignore",
    seed_smarts: Optional[str] = None,
    bond_count_first: bool = True,
) -> Optional[Mol]:
    """Find the Maximum Common Substructure (MCS) of a list of molecules.

    Returns the MCS as a :class:`Mol`, or ``None`` when there is no common substructure.
    If ``timeout_ms`` is reached before the search finishes, returns the best result
    found so far -- indistinguishable here from an exhaustive result; use
    :func:`find_mcs_checked` when that distinction matters.

    ``atom_compare`` is one of ``"elements"`` (default), ``"any_heavy_atom"``,
    ``"rdkit_any_heavy_atom"``, ``"any"``, or ``"isotopes"`` (RDKit
    ``CompareIsotopes``: atoms match by isotope label only, giving ``[N*]``).
    ``bond_compare`` is one of ``"order"`` (default, RDKit ``CompareOrder``:
    single and aromatic bonds may match), ``"order_or_aromatic"`` (RDKit
    ``CompareOrderExact``) or ``"any"``. ``bond_count_first=True`` (default)
    maximizes bonds first, as RDKit ``FindMCS`` does with
    ``maximizeBonds=True``; ``False`` maximizes atoms first. Through 1.3.x the
    defaults were ``"order_or_aromatic"`` and atom-first.
    Typed choices are :class:`McsAtomCompare` and :class:`McsBondCompare`.
    The result is a first-input-side concrete projection. It preserves the
    formal charge and isotope constraints selected by ``match_charge`` and
    ``match_isotope``. Isotope-only comparison returns wildcard atoms with
    their isotope labels. With ``match_chiral_tag``, the concrete molecule
    preserves absolute tetrahedral stereo when all four ligands survive
    and the projected center is stereogenic. Use :func:`find_mcs_smarts_checked`
    for a query that can represent partial stereo and multiple alternatives.

    Example::

        mcs = chematic.find_mcs([mol1, mol2])
        if mcs:
            print(mcs.smiles)

        # Ring-aware scaffold extraction
        scaffold = chematic.find_mcs(mols, ring_matches_ring_only=True, complete_rings_only=True)
    """
    ...

def find_mcs_checked(
    mols: list[Mol],
    match_bonds: bool = True,
    min_atoms: int = 1,
    timeout_ms: Optional[int] = None,
    ring_matches_ring_only: bool = False,
    complete_rings_only: bool = False,
    atom_compare: McsAtomComparison = "elements",
    bond_compare: McsBondComparison = "order",
    match_chiral_tag: bool = False,
    match_charge: bool = False,
    match_isotope: bool = False,
    maximize_bonds: bool = True,
    max_search_nodes: Optional[int] = None,
    *,
    threshold: float = 1.0,
    match_valences: bool = False,
    ring_compare: McsRingComparison = "ignore",
    seed_smarts: Optional[str] = None,
    bond_count_first: bool = True,
) -> tuple[Optional[Mol], bool]:
    """Like :func:`find_mcs`, but also reports whether ``timeout_ms`` was reached
    before the search finished exhaustively.

    Accepts :class:`McsAtomCompare` and :class:`McsBondCompare`, or valid legacy
    literal strings. Comparator callbacks are outside the native API modes.

    Returns ``(mcs, was_timed_out)``: ``mcs`` is the MCS as a :class:`Mol` (or ``None``
    if there is no common substructure), and ``was_timed_out`` is ``True`` if the search
    was cut off by the deadline before proving ``mcs`` optimal. If the input-size
    or search-node limit is reached, raises ``ChematicInputError`` with category
    ``"resource_limit"`` and code ``"mcs_resource_limit"`` instead of returning
    ``was_timed_out=False``. Without ``timeout_ms`` the search stops at a default
    limit of 20,000,000 search nodes; with ``timeout_ms`` the timeout alone bounds it, as in RDKit
    ``FindMCS``. ``max_search_nodes`` sets a node limit in either case.

    Example::

        mcs, timed_out = chematic.find_mcs_checked(mols, timeout_ms=500)
        if timed_out:
            print("warning: MCS may not be optimal")
    """
    ...

def find_mcs_smarts_checked(
    mols: list[Mol],
    match_bonds: bool = True,
    min_atoms: int = 1,
    timeout_ms: Optional[int] = None,
    ring_matches_ring_only: bool = False,
    complete_rings_only: bool = False,
    atom_compare: McsAtomComparison = "elements",
    bond_compare: McsBondComparison = "order",
    maximize_bonds: bool = True,
    max_search_nodes: Optional[int] = None,
    *,
    match_charge: bool = False,
    match_isotope: bool = False,
    bond_count_first: bool = True,
    match_chiral_tag: bool = False,
    rdkit_view: bool = False,
    threshold: float = 1.0,
    match_valences: bool = False,
    ring_compare: McsRingComparison = "ignore",
    seed_smarts: Optional[str] = None,
) -> tuple[Optional[str], bool]:
    """Return the MCS SMARTS query and whether the deadline stopped the search.

    RDKit FMCS options: ``threshold`` is the fraction of inputs that must
    contain the MCS (RDKit ``Threshold``; with ``threshold < 1`` chirality,
    complete rings, ring fusion and seeds raise ``ValueError``),
    ``match_valences`` compares total valence, ``ring_compare`` checks fused
    rings (:class:`McsRingCompare`), and ``seed_smarts`` is a fragment the MCS
    must contain (ignored, as in RDKit, when it is not common to all inputs).

    Unlike :func:`find_mcs_checked`, this retains all observed atom and bond
    alternatives under relaxed comparison. A resource limit raises
    ``ChematicInputError``. Charge and isotope constraints are preserved when
    requested. ``bond_count_first=True`` (default, RDKit ``maximizeBonds``)
    maximizes bonds first, then atoms; ``False`` maximizes atoms first.
    Set ``match_chiral_tag=True`` to retain absolute tetrahedral orientation
    with at least three common bonds and chirality presence on smaller frames.
    ``rdkit_view=True`` searches RDKit-parity aromatic and cleanup views.
    The result describes those views, and preprocessing is outside the search timeout.
    Non-tetrahedral and relative stereo raise ``ValueError``.
    """
    ...

# ---------------------------------------------------------------------------
# PipelineV2Config / PipelineV2Error (Mol.embed_pipeline_v2)
# ---------------------------------------------------------------------------

class PipelineV2Config:
    """Configuration for :meth:`Mol.embed_pipeline_v2`.

    Every field is required -- there is no hidden default, matching the Rust
    ``PipelineV2Config``'s own deliberate lack of a ``Default`` impl (force
    field / stereo / ring-torsion policy are judgment calls). Use
    :meth:`safe` for a convenience constructor that still requires those
    three policies explicitly.

    ``stereo_policy``: one of ``"ignore"``, ``"verify_only"``,
    ``"repair_and_verify"``.

    ``ring_torsion_policy``: one of ``"fail_closed"``, ``"diagnostic_only"``.

    ``force_field_policy``: one of ``"mmff94_bond_angle_strict"``,
    ``"mmff94_with_uff_fallback"``, ``"uff_only"``, ``"dreiding"``, ``"none"``.
    """

    def __init__(
        self,
        embed_seed: int,
        max_attempts: int,
        embed_timeout_ms: Optional[int],
        use_exp_torsions: bool,
        use_small_ring_torsions: bool,
        use_macrocycle_torsions: bool,
        use_macrocycle_14_bounds: bool,
        include_legacy_torsion_heuristic: bool,
        stereo_policy: str,
        fail_on_unevaluable_stereo: bool,
        force_field_policy: str,
        force_field_max_iterations: int,
        gate_mmff94_torsion_oop: bool,
        gate_mmff94_stretch_bend: bool,
        ring_torsion_policy: str,
        total_timeout_ms: Optional[int],
        enforce_chirality: bool = False,
        expand_implicit_h_through_pipeline: bool = False,
    ) -> None: ...
    @staticmethod
    def safe(
        force_field: str,
        stereo_policy: str,
        ring_torsion_policy: str,
        fail_on_unevaluable_stereo: bool = False,
        embed_seed: int = ...,
        max_attempts: int = 8,
        embed_timeout_ms: Optional[int] = None,
        use_exp_torsions: bool = False,
        use_small_ring_torsions: bool = False,
        use_macrocycle_torsions: bool = False,
        use_macrocycle_14_bounds: bool = False,
        include_legacy_torsion_heuristic: bool = False,
        force_field_max_iterations: int = 1000,
        gate_mmff94_torsion_oop: bool = False,
        gate_mmff94_stretch_bend: bool = False,
        total_timeout_ms: Optional[int] = None,
        enforce_chirality: bool = False,
        expand_implicit_h_through_pipeline: bool = False,
    ) -> "PipelineV2Config":
        """Convenience constructor.

        ``force_field``, ``stereo_policy``, and ``ring_torsion_policy`` are
        still required, explicit arguments -- never hidden defaults --
        everything else takes a conservative default (every torsion-knowledge
        flag off, ``fail_on_unevaluable_stereo=False``, no timeouts).
        """
        ...
    @staticmethod
    def stereo_safe(
        force_field: str,
        ring_torsion_policy: str,
        fail_on_unevaluable_stereo: bool = False,
        embed_seed: int = ...,
        max_attempts: int = 8,
        embed_timeout_ms: Optional[int] = None,
        use_exp_torsions: bool = False,
        use_small_ring_torsions: bool = False,
        use_macrocycle_torsions: bool = False,
        use_macrocycle_14_bounds: bool = False,
        include_legacy_torsion_heuristic: bool = False,
        force_field_max_iterations: int = 1000,
        gate_mmff94_torsion_oop: bool = False,
        gate_mmff94_stretch_bend: bool = False,
        total_timeout_ms: Optional[int] = None,
    ) -> "PipelineV2Config":
        """Convenience constructor for the "stereo-safe" configuration (issue
        #291/#383): sets ``stereo_policy="repair_and_verify"``,
        ``enforce_chirality=True``, and
        ``expand_implicit_h_through_pipeline=True`` together -- the exact
        combination measured to correctly handle ring-fused declared
        stereocenters (e.g. testosterone, cholesterol) that
        ``enforce_chirality`` alone cannot repair. Prefer this over setting
        those three individually via :meth:`safe`/the constructor: they only
        work correctly as a set, and forgetting one silently falls back to a
        configuration issue #291 measured as unsound for that molecule
        class. ``force_field``/``ring_torsion_policy`` are still required,
        explicit arguments; everything else takes the same conservative
        defaults :meth:`safe` does.
        """
        ...

    embed_seed: int
    max_attempts: int
    embed_timeout_ms: Optional[int]
    use_exp_torsions: bool
    use_small_ring_torsions: bool
    use_macrocycle_torsions: bool
    use_macrocycle_14_bounds: bool
    include_legacy_torsion_heuristic: bool
    stereo_policy: str
    fail_on_unevaluable_stereo: bool
    force_field_policy: str
    force_field_max_iterations: int
    gate_mmff94_torsion_oop: bool
    gate_mmff94_stretch_bend: bool
    ring_torsion_policy: str
    total_timeout_ms: Optional[int]
    enforce_chirality: bool
    """When True, each embedding attempt is checked against declared E/Z and
    tetrahedral stereo; violations are repaired where the raw embedder's own
    repair can reach them. Compatible with every ``stereo_policy`` value,
    including ``"repair_and_verify"`` (validated as of issue #291 Step A --
    composing the two repair mechanisms measurably improves correctness with
    no observed regressions). Default ``False``, matching the Rust
    ``EmbedParameters`` default -- existing callers are unaffected."""

    expand_implicit_h_through_pipeline: bool
    """Issue #291/#383: for declared stereocenters whose only non-ring
    substituent is an implicit H (ring-fused steroid-like centers such as
    testosterone/cholesterol), run the whole pipeline on a temporary
    ``add_hydrogens``-expanded copy of the molecule instead of the original,
    then map the result back onto the original atom count before returning.
    Requires ``enforce_chirality=True`` (raises :class:`PipelineV2Error`
    otherwise). Prefer :meth:`stereo_safe` over setting this flag alone --
    it only works correctly combined with ``stereo_policy="repair_and_verify"``
    and ``enforce_chirality=True``, which ``stereo_safe`` sets together so a
    caller can't set one but forget another. Default ``False``, matching the
    Rust ``PipelineV2Config`` default -- existing callers are unaffected."""

    def __repr__(self) -> str: ...

class StereoLossWarning(UserWarning):
    """A MOL block written without part of the molecule's stereo.

    Emitted by :meth:`Mol.to_mol_block`, :meth:`Mol.to_mol_block_2d`,
    :meth:`Mol.to_mol_v3000` and :meth:`Mol.rdkit_mol_block_2d` when a
    tetrahedral centre is left unwedged, a declared E/Z bond is written
    "either", a square-planar, trigonal-bipyramidal or octahedral centre is
    dropped or enhanced stereo groups do not fit V2000. The block is still
    returned; filter with ``warnings.simplefilter("error",
    chematic.StereoLossWarning)`` or pass ``strict=True`` to refuse it.
    """

class PipelineV2Error(ValueError):
    """A failed :meth:`Mol.embed_pipeline_v2` call.

    ``.diagnostics`` carries the same per-stage partial evidence a Rust
    caller sees on ``PipelineV2Failure`` --
    ``diagnostics["last_known_coords"]`` is diagnostic only, never a usable
    result (see ``diagnostics["coords_are_diagnostic_only"]``).
    """

    diagnostics: dict[str, object]

class ChematicInputError(ValueError):
    """Input a parser could not read (:func:`from_smiles`, :func:`from_inchi`,
    :func:`from_mol_block`, :func:`from_mol_block_with_coords`,
    :func:`parse_mmcif`, SMARTS patterns).

    A ``ValueError``, so ``except ValueError`` keeps working; the attributes
    say why without matching message text.
    """

    category: Literal["malformed", "unsupported", "ambiguous", "resource_limit"]
    """``"malformed"`` for input that is not the format; ``"resource_limit"``
    for input past a declared limit (e.g. ``parse_mmcif(max_input_bytes=...)``)."""
    code: str
    """Stable identifier: ``"smiles_parse"``, ``"smiles_valence"``, ``"smarts_parse"``,
    ``"mol_block_parse"``, ``"inchi_parse"``, ``"mmcif_parse"``,
    ``"input_too_large"``, ``"line_too_long"``, ``"too_many_atoms"``."""
    format: str
    """The format being read: ``"smiles"``, ``"smarts"``, ``"mol_block"``,
    ``"inchi"`` or ``"mmcif"``."""

# ---------------------------------------------------------------------------
# SimilarityIndex (MHFP LSH)
# ---------------------------------------------------------------------------

class SimilarityIndex:
    """Locality-sensitive hashing index for fast approximate similarity search.

    Uses MinHash fingerprints (MHFP). Much faster than brute-force Tanimoto
    for large libraries (10k+ molecules).

    Example::

        idx = chematic.SimilarityIndex.from_smiles(smiles_list)
        hits = idx.search("c1ccccc1", threshold=0.7, k=10)
        # hits → [(index, score), ...]
    """

    def __new__(cls, num_hashes: int = 128) -> SimilarityIndex:
        """Create an empty index.

        Args:
            num_hashes: Number of hash functions (default 128). Higher = more accurate.
        """
        ...

    @staticmethod
    def from_smiles(smiles: list[str]) -> SimilarityIndex:
        """Build an index from a list of SMILES strings.

        Invalid SMILES are silently skipped.
        """
        ...

    def add(self, smiles: str) -> int:
        """Add a molecule and return its index in the library."""
        ...

    def search(
        self,
        query: str,
        threshold: float = 0.7,
        k: Optional[int] = None,
    ) -> list[tuple[int, float]]:
        """Search for similar molecules.

        Args:
            query: SMILES string of the query molecule.
            threshold: Minimum similarity (default 0.7).
            k: Maximum number of results (``None`` = all above threshold).

        Returns:
            List of ``(index, similarity)`` tuples, sorted by descending similarity.
        """
        ...

    def get_smiles(self, index: int) -> str:
        """Return the SMILES stored at the given index."""
        ...

    def __len__(self) -> int: ...
    def __repr__(self) -> str: ...


class PreparedFingerprintIndex:
    """Exact reusable top-k fingerprint search over a fixed SMILES library."""

    @staticmethod
    def from_smiles(
        smiles: Iterable[str], fp: str = "ecfp4", *, population_sorted: bool = True,
        threads: int = 1,
    ) -> PreparedFingerprintIndex: ...
    def save_snapshot(self, path: _FileSystemPath, *, max_metadata_bytes: int = 268_435_456, portable: bool = True, deduplicate_smiles: bool = False) -> None: ...
    @staticmethod
    def migrate_legacy_snapshot(source: _FileSystemPath, destination: _FileSystemPath, *, max_entries: int, max_metadata_bytes: int = 268_435_456) -> str: ...
    @staticmethod
    def inspect_snapshot(path: _FileSystemPath, *, max_metadata_bytes: int = 268_435_456) -> dict[str, object]: ...
    @staticmethod
    def load_snapshot(path: _FileSystemPath, *, max_entries: int, max_metadata_bytes: int = 268_435_456, verify_smiles: bool = False) -> PreparedFingerprintIndex: ...
    def search(self, query: str, k: int = 10) -> list[tuple[int, float]]: ...
    def search_threshold(
        self, query: str, threshold: float, k: int = 10
    ) -> list[tuple[int, float]]: ...
    def search_threshold_batch(
        self, queries: list[tuple[str, float, int]], *, threads: int = 1, max_queries: int = 1024,
        max_results_per_query: int = 100_000, max_total_results: int = 1_000_000,
    ) -> list[list[tuple[int, float]]]: ...
    def population_screen_count(self, query: str, threshold: float) -> int: ...
    def get_smiles(self, index: int) -> str: ...
    def failed_indices(self) -> list[int]:
        """Return original input positions rejected during index construction."""
        ...
    def __len__(self) -> int: ...
    def __repr__(self) -> str: ...

# ---------------------------------------------------------------------------
# SDF I/O
# ---------------------------------------------------------------------------

class SdfRecord:
    """One record from an SDF file."""

    mol: Mol
    name: str

    def ogb_graph_features(self, remove_hs: bool = True) -> dict[str, ndarray | int]:
        """OGB graph, retaining V2000 code-3 or V3000 CFG=2 double-bond stereo.

        The output has the same keys, shapes, and dtype as
        :meth:`Mol.ogb_graph_features`. Coordinate-derived 3D chirality is
        not included.
        """
        ...

    @property
    def smiles(self) -> str:
        """Canonical SMILES of the molecule."""
        ...

    def properties(self) -> dict[str, str]:
        """Return all SD data fields as a dict."""
        ...

    def get(self, key: str) -> Optional[str]:
        """Get one SD property by name, or ``None`` if absent."""
        ...

    def stereo_diagnostics(self) -> list[dict[str, object]]:
        """Rejected wedge/hash stereocenters for this record.

        A list of ``{"atom_idx": int, "reason": str}`` dicts — see
        :func:`from_mol_block_with_diagnostics` for the reason vocabulary.
        Empty unless a wedge/hash bond was present at some center and got
        rejected.
        """
        ...

    def __repr__(self) -> str: ...

class SdfRecordMetadata:
    """Byte-range metadata collected without parsing the molecular graph."""

    index: int
    byte_offset: int
    byte_len: int
    title: str

class SdfDataset:
    """Indexed, bounded-memory random access to a seekable SDF file."""

    def __init__(self, path: _FileSystemPath) -> None: ...

    @staticmethod
    def open(path: _FileSystemPath) -> SdfDataset: ...

    def __len__(self) -> int: ...
    @overload
    def __getitem__(self, index: int) -> SdfRecord: ...
    @overload
    def __getitem__(self, index: Union[slice, list[int], tuple[int, ...], list[bool], tuple[bool, ...]]) -> SdfSelectionBatch: ...
    def select(self, key: Union[int, slice, list[int], tuple[int, ...], list[bool], tuple[bool, ...]], *, errors: Literal["keep", "raise"] = "keep", max_bytes: int = 67108864) -> SdfSelectionBatch: ...
    def batches(self, size: int = 1024, *, errors: Literal["keep", "raise"] = "keep", max_bytes: int = 67108864) -> SdfDatasetBatches: ...
    def get(self, index: int) -> SdfRecord: ...
    def raw_record(self, index: int) -> str: ...
    def metadata(self, index: int) -> SdfRecordMetadata: ...
    def read_range(self, start: int, stop: Optional[int] = None) -> list[SdfRecord]: ...

class SdfSelectionBatch:
    """Source-indexed selected records, with None placeholders for rejected input."""
    def __len__(self) -> int: ...
    def __getitem__(self, index: int) -> Optional[SdfRecord]: ...
    def source_indices(self) -> list[int]: ...
    def records(self) -> list[Optional[SdfRecord]]: ...
    def valid_mask(self) -> list[bool]: ...
    def to_smiles_list(self) -> list[Optional[str]]: ...
    def errors(self) -> list[dict[str, Any]]: ...

class SdfDatasetBatches:
    """Pull iterator over bounded SdfSelectionBatch values; len is remaining batches."""
    def __iter__(self) -> Iterator[SdfSelectionBatch]: ...
    def __next__(self) -> SdfSelectionBatch: ...
    def __len__(self) -> int: ...
    def cancel(self) -> None: ...

class SdfIter:
    """Lazy iterator over SDF records."""

    def __iter__(self) -> Iterator[SdfRecord]: ...
    def __next__(self) -> SdfRecord: ...
    def __len__(self) -> int: ...

class SdfCheckedIter:
    """Stream SDF records with zero-based indices and parse errors."""

    def __iter__(self) -> Iterator[tuple[int, Optional[SdfRecord], Optional[str]]]: ...
    def __next__(self) -> tuple[int, Optional[SdfRecord], Optional[str]]: ...

def iter_sdf(path: _FileSystemPath) -> SdfIter:
    """Lazily iterate over records in an SDF file.

    Example::

        for record in chematic.iter_sdf("library.sdf"):
            print(record.name, record.mol.mw)
    """
    ...

class ValidatedSdfRecord:
    """One record yielded by :func:`validate_sdf`."""

    @property
    def index(self) -> int: ...
    @property
    def line(self) -> int: ...
    @property
    def byte_offset(self) -> int: ...
    @property
    def raw(self) -> bytes: ...
    @property
    def name(self) -> str: ...
    @property
    def status(self) -> Literal["accepted", "accepted_with_warnings", "rejected"]: ...
    @property
    def accepted(self) -> bool: ...
    @property
    def issues(self) -> list[dict[str, Any]]: ...
    @property
    def record(self) -> Optional[SdfRecord]: ...

class SdfValidator:
    """Iterator returned by :func:`validate_sdf`."""

    def __iter__(self) -> SdfValidator: ...
    def __next__(self) -> ValidatedSdfRecord: ...
    @property
    def summary(self) -> dict[str, Any]: ...

def validate_sdf(
    path: _FileSystemPath,
    *,
    compression: Literal["plain", "gzip", "auto"] = "auto",
    chemistry: bool = True,
    max_record_bytes: Optional[int] = None,
    keep_records: bool = False,
) -> SdfValidator:
    """Validate every record of an SDF file, streaming.

    Each record carries its status, issue codes, line, byte offset and exact
    source bytes; a bad record never stops the iteration.
    """
    ...

def iter_sdf_checked(
    path: _FileSystemPath,
    *,
    compression: Literal["plain", "gzip", "auto"] = "plain",
    max_input_bytes: Optional[int] = None,
    max_record_bytes: Optional[int] = None,
    max_line_bytes: Optional[int] = None,
    max_records: Optional[int] = None,
) -> SdfCheckedIter:
    """Yield ``(index, record, error)`` for every non-empty SDF record.

    Malformed records have ``record=None`` and an error message. Opening
    failures raise ``IOError``; read errors are yielded and end the stream.
    Indices are zero-based source record positions.
    Positive limit overrides can be set for larger inputs; defaults are
    1 GiB total, 16 MiB per record and line, and 100,000 records.
    Limits count decoded bytes. Auto detects gzip magic independently per input;
    filenames are ignored. Concatenated members are supported. Probe failures
    raise IOError at construction; decompression failures are yielded in place.
    """
    ...

def iter_sdf_str(content: str) -> SdfIter:
    """Lazily iterate over records in an SDF string (already loaded into memory)."""
    ...

class XyzBatchIter:
    """Bounded, input-ordered stream of XYZ or Extended XYZ frame dicts.

    Malformed frames are counted in ``manifest_json()`` and recovery continues
    after an unambiguous subsequent atom-count line.
    """

    def __iter__(self) -> Iterator[list[dict[str, object]]]: ...
    def __next__(self) -> list[dict[str, object]]: ...
    def cancel(self) -> None: ...
    def manifest_json(self) -> str: ...

def iter_sdf_batched(path: _FileSystemPath, batch_size: int = 1000) -> Iterator[list[SdfRecord]]:
    """Stream SDF records in bounded batches with cancellation and progress."""
    ...

def iter_xyz_batched(path: _FileSystemPath, batch_size: int = 1000) -> XyzBatchIter:
    """Stream plain XYZ frames in bounded batches with malformed-frame recovery."""
    ...

def iter_extxyz_batched(path: _FileSystemPath, batch_size: int = 1000) -> XyzBatchIter:
    """Stream Extended XYZ frames in bounded batches with malformed-frame recovery."""
    ...

# ---------------------------------------------------------------------------
# Crystal (chematic-crystal bindings) — Lattice / PeriodicStructure / Site
# ---------------------------------------------------------------------------

class CifSymmetryStatus:
    """How a CIF's declared symmetry relates to a PeriodicStructure's sites.

    ``is_complete_cell`` is true for P1 or expansion of the source's explicit
    operations. Non-P1 structures with ``is_expanded=False`` contain only the
    asymmetric unit. Expansion does not verify the operation list against a
    space-group database.
    """

    is_p1: bool
    @property
    def is_expanded(self) -> bool: ...
    @property
    def is_complete_cell(self) -> bool: ...
    @property
    def asymmetric_site_count(self) -> Optional[int]: ...
    @property
    def expanded_site_count(self) -> Optional[int]: ...
    space_group_name: Optional[str]
    operation_count: int

    def __repr__(self) -> str: ...

class CrystalMolecule:
    """One symmetry-distinct molecule from ``cif_molecules``."""

    @property
    def mol(self) -> Mol: ...
    coordinates: list[tuple[float, float, float]]
    source_labels: list[str]
    copies_in_cell: int

    def __repr__(self) -> str: ...

class CrystalExtendedComponent:
    """A connected component that bonds to its own lattice translation
    (chain, layer or framework)."""

    dimensionality: int
    source_labels: list[str]
    atoms_in_cell: int

    def __repr__(self) -> str: ...

class CifMoleculeSet:
    """Result of ``cif_molecules``."""

    molecules: list[CrystalMolecule]
    extended: list[CrystalExtendedComponent]
    cell_atom_count: int
    symmetry_operation_count: int
    dropped_disorder_labels: list[str]
    has_special_position_disorder: bool

    def __repr__(self) -> str: ...

def cif_molecules(
    text: str,
    *,
    bond_tolerance: float = 0.4,
    disorder: str = "major",
    space_group_table: bool = True,
) -> CifMoleculeSet:
    """Complete, symmetry-distinct molecules from a crystal CIF (text).

    Applies the CIF's own symmetry operations, bonds atoms across cell
    boundaries, keeps the major disorder part (``disorder="major"``, or
    ``"all"``) and reports extended (polymeric/framework) components in
    ``extended``. A CIF that lists no operations gets those of its declared
    space group (Hall symbol, Hermann-Mauguin name, or an IT number with a
    single standard setting) unless ``space_group_table=False``. Raises
    ``ValueError`` for unreadable input, or a space group that is unknown,
    fits several settings (an unstated origin choice) or contradicts
    another declaration.
    """
    ...

def space_group(
    name: str | None = None, *, hall: str | None = None, number: int | None = None
) -> dict[str, Any]:
    """One space-group setting, by Hermann-Mauguin ``name`` (full, short,
    ``"P2(1)/c"``, ``"R -3:H"``), ``hall`` symbol or IT ``number`` (exactly
    one). Returns ``number``, ``hm``, ``xhm``, ``hall``, ``short_name``,
    ``standard_setting`` and ``operations`` (``"x,y,z"`` triplets, identity
    first). A valid Hall symbol outside the table has ``None`` for the
    table fields. Raises ``ValueError`` when the name is unknown or fits
    several settings (the message lists them).
    """
    ...

class PeriodicNeighbor:
    """One periodic neighbor relationship from ``PeriodicStructure.neighbors()``."""

    center_index: int
    neighbor_index: int
    image: tuple[int, int, int]
    displacement: tuple[float, float, float]
    distance: float

    def __repr__(self) -> str: ...

class Site:
    """A periodic site: one or more ``(element_symbol, occupancy)`` species
    (more than one models disorder), a fractional position, and an optional
    label.
    """

    def __new__(
        cls,
        species: list[tuple[str, float]],
        fractional: tuple[float, float, float],
        label: Optional[str] = None,
    ) -> Site:
        """Construct a validated site.

        Raises:
            ValueError: unknown element symbol, non-finite/negative
                occupancy, occupancy sum over 1.0 (+ tolerance), empty
                species list, or non-finite fractional position.
        """
        ...

    @property
    def species(self) -> list[tuple[str, float]]: ...
    @property
    def fractional(self) -> tuple[float, float, float]: ...
    @property
    def label(self) -> Optional[str]: ...
    def __repr__(self) -> str: ...

class Lattice:
    """A validated 3x3 lattice matrix (rows = lattice vectors a, b, c)."""

    @staticmethod
    def from_matrix(matrix: list[list[float]]) -> Lattice: ...
    @staticmethod
    def from_parameters(
        a: float, b: float, c: float, alpha: float, beta: float, gamma: float
    ) -> Lattice: ...
    @staticmethod
    def cubic(a: float) -> Lattice: ...
    @staticmethod
    def orthorhombic(a: float, b: float, c: float) -> Lattice: ...
    @property
    def matrix(self) -> ndarray: ...
    @property
    def inverse_matrix(self) -> ndarray: ...
    @property
    def reciprocal_matrix(self) -> ndarray: ...
    @property
    def volume(self) -> float: ...
    @property
    def lengths(self) -> tuple[float, float, float]: ...
    @property
    def angles_degrees(self) -> tuple[float, float, float]: ...
    def frac_to_cart(self, point: tuple[float, float, float]) -> tuple[float, float, float]: ...
    def cart_to_frac(self, point: tuple[float, float, float]) -> tuple[float, float, float]: ...
    def __repr__(self) -> str: ...

class PeriodicStructure:
    """A periodic structure: a Lattice plus an ordered list of Sites.

    Immutable by convention — ``wrap_into_cell()``/``make_supercell()``
    return a new ``PeriodicStructure`` rather than mutating in place.

    Example::

        s = chematic.PeriodicStructure.from_cif(cif_text)
        s.lattice.volume
        s.cartesian_positions()
        s.neighbors(cutoff=3.0)
        s.make_supercell((2, 2, 2)).to_cif()
    """

    def __new__(cls, lattice: Lattice, sites: list[Site]) -> PeriodicStructure: ...
    @staticmethod
    def from_cif(text: str, expand_symmetry: bool = True) -> PeriodicStructure: ...
    @staticmethod
    def from_poscar(text: str) -> PeriodicStructure: ...
    @property
    def lattice(self) -> Lattice: ...
    @property
    def sites(self) -> list[Site]: ...
    def site_count(self) -> int: ...
    def cartesian_positions(self) -> ndarray: ...
    def fractional_positions(self) -> ndarray: ...
    def neighbors(self, cutoff: float) -> list[PeriodicNeighbor]: ...
    def make_supercell(self, mult: tuple[int, int, int]) -> PeriodicStructure: ...
    def wrap_into_cell(self) -> PeriodicStructure: ...
    @property
    def symmetry_status(self) -> Optional[CifSymmetryStatus]: ...
    @property
    def formula(self) -> str: ...
    def to_cif(self) -> str: ...
    def to_poscar(self) -> str: ...
    def __repr__(self) -> str: ...

# ---------------------------------------------------------------------------
# VolumetricGrid (Gaussian Cube / OpenDX)
# ---------------------------------------------------------------------------

class SurfaceMesh(TypedDict):
    vertices: list[tuple[float, float, float]]
    triangles: list[tuple[int, int, int]]
    units: str

class VolumetricGrid:
    """A scalar field on a regular 3D grid, shared by Gaussian Cube and OpenDX.

    ``values`` is a flat numpy array in row-major, third-axis-fastest order:
    ``index = (i * shape[1] + j) * shape[2] + k``.
    """

    @staticmethod
    def from_xsf(
        text: str, grid_index: int = 0, max_input_bytes: int = 1_073_741_824,
        max_grid_points: int = 100_000_000,
    ) -> VolumetricGrid: ...
    def __new__(
        cls,
        origin: tuple[float, float, float],
        axes: list[list[float]],
        shape: tuple[int, int, int],
        values: list[float],
        atoms: list[tuple[str, float, tuple[float, float, float]]] = [],
        units: str = "angstrom",
    ) -> VolumetricGrid: ...
    @staticmethod
    def from_mrc(
        data: bytes,
        origin_policy: str,
        max_input_bytes: int = 1_073_741_824,
        max_grid_points: int = 100_000_000,
    ) -> VolumetricGrid: ...
    @staticmethod
    def from_cube(
        text: str,
        max_input_bytes: Optional[int] = None,
        max_atoms: Optional[int] = None,
        max_grid_points: Optional[int] = None,
    ) -> VolumetricGrid: ...
    @staticmethod
    def from_delphi_phi(
        data: bytes, max_input_bytes: int = 1_073_741_824,
        max_grid_points: int = 100_000_000,
    ) -> VolumetricGrid: ...
    @staticmethod
    def from_opendx(
        text: str,
        max_input_bytes: Optional[int] = None,
        max_grid_points: Optional[int] = None,
    ) -> VolumetricGrid: ...
    def to_cube(self) -> str: ...
    def interpolate(self, point: tuple[float, float, float]) -> float: ...
    def interpolate_many(self, points: list[tuple[float, float, float]], max_points: int = ...) -> list[float]: ...
    def isosurface(self, level: float, max_triangles: int = 1000000, method: str = "classic") -> SurfaceMesh: ...
    def to_opendx(self) -> str:
        """Raises ``ValueError`` for a Bohr-units grid or a grid with atoms."""
        ...
    def to_opendx_lossy(self) -> str: ...
    @property
    def origin(self) -> tuple[float, float, float]: ...
    @property
    def axes(self) -> ndarray: ...
    @property
    def shape(self) -> tuple[int, int, int]: ...
    @property
    def values(self) -> ndarray: ...
    @property
    def values_3d(self) -> ndarray:
        """``values`` reshaped to ``self.shape`` (``(nx, ny, nz)``)."""
        ...
    @property
    def units(self) -> str: ...
    @property
    def atoms(self) -> list[tuple[str, float, tuple[float, float, float]]]: ...
    def point_count(self) -> int: ...
    def checked_index(self, i: int, j: int, k: int) -> Optional[int]: ...
    def get(self, i: int, j: int, k: int) -> Optional[float]: ...
    def to_molecule(self) -> tuple[Mol, list[list[float]]]: ...
    def __repr__(self) -> str: ...

# ---------------------------------------------------------------------------
# LammpsDumpFrame
# ---------------------------------------------------------------------------

class LammpsDumpFrame:
    """One frame of a LAMMPS dump/trajectory file."""

    def __new__(
        cls,
        timestep: int,
        box_bounds: dict,
        column_names: list[str],
        rows: list[list[float]],
        boundary_flags: tuple[str, str, str] = ("pp", "pp", "pp"),
        num_atoms: Optional[int] = None,
    ) -> LammpsDumpFrame: ...
    @property
    def timestep(self) -> int: ...
    @property
    def num_atoms(self) -> int: ...
    @property
    def box_bounds(self) -> dict: ...
    @property
    def boundary_flags(self) -> tuple[str, str, str]: ...
    @property
    def column_names(self) -> list[str]: ...
    @property
    def rows(self) -> ndarray: ...
    def column_index(self, name: str) -> Optional[int]: ...
    def column(self, name: str) -> Optional[list[float]]: ...
    def cartesian_positions(self) -> Optional[ndarray]: ...
    def __repr__(self) -> str: ...

# ---------------------------------------------------------------------------
# bulk submodule
# ---------------------------------------------------------------------------

class bulk:
    """Parallel batch operations for processing large molecule libraries.

    All functions use Rayon for multi-core parallelism.
    """

    @staticmethod
    def parse(smiles: list[str]) -> list[Optional[Mol]]:
        """Parse a list of SMILES in parallel. Returns ``None`` for invalid entries."""
        ...

    @staticmethod
    def rdkit_tpsa(
        smiles: list[str], n_threads: Optional[int] = None
    ) -> list[Optional[float]]:
        """RDKit-compatible TPSA (``Mol.rdkit_tpsa``) for every SMILES.

        Parses and computes in Rust with the GIL released, without creating
        a ``Mol`` per row. ``None`` marks a SMILES that does not parse.
        ``n_threads=None`` uses all cores; ``n_threads=1`` runs on one thread.
        """
        ...

    @staticmethod
    def rdkit_morgan(
        smiles: list[str],
        radius: int = 2,
        nbits: int = 2048,
        include_chirality: bool = False,
        n_threads: Optional[int] = None,
    ) -> list[Optional[bytes]]:
        """RDKit-compatible packed Morgan bits (``Mol.rdkit_ecfp_config``) for every SMILES.

        Parses and computes in Rust with the GIL released. ``None`` marks a
        SMILES that does not parse or a molecule the fingerprint refuses.
        ``n_threads=None`` uses all cores; ``n_threads=1`` runs on one thread.
        """
        ...

    @staticmethod
    def rdkit_ecfp4(
        smiles: list[str],
        keep_invalid: bool = False,
        n_threads: Optional[int] = None,
    ) -> ndarray:
        """RDKit-compatible ECFP4 (``Mol.rdkit_ecfp4_numpy``) as a ``(N, 2048)`` uint8 array.

        A SMILES that does not parse or a molecule the fingerprint refuses is
        skipped; with ``keep_invalid=True`` its row is all zeros. Runs with the
        GIL released; ``n_threads=None`` uses all cores.
        """
        ...

    @staticmethod
    def canonical_smiles(
        smiles: list[str], n_threads: Optional[int] = None
    ) -> list[Optional[str]]:
        """chematic canonical SMILES (``Mol.smiles``) for every SMILES.

        Parses and writes in Rust with the GIL released. ``None`` marks a
        SMILES that does not parse. ``n_threads=None`` uses all cores;
        ``n_threads=1`` runs on one thread.
        """
        ...

    @staticmethod
    def rdkit_smiles(
        smiles: list[str], n_threads: Optional[int] = None
    ) -> list[Optional[str]]:
        """RDKit-compatible canonical SMILES (``Mol.rdkit_smiles``) for every SMILES.

        Parses and writes in Rust with the GIL released. ``None`` marks a
        SMILES that does not parse or a molecule for which
        ``Mol.rdkit_smiles`` raises ``ValueError``. ``n_threads=None`` uses
        all cores; ``n_threads=1`` runs on one thread.
        """
        ...

    @staticmethod
    def approximate_inchi(
        smiles: list[str], n_threads: Optional[int] = None
    ) -> list[Optional[str]]:
        """Non-standard pure-Rust identifier (``Mol.approximate_inchi``) for every SMILES.

        ``None`` marks a SMILES that does not parse. Runs with the GIL
        released; ``n_threads=None`` uses all cores.
        """
        ...

    @staticmethod
    def inchi(
        smiles: list[str], n_threads: Optional[int] = None
    ) -> list[Optional[str]]:
        """Deprecated name of ``bulk.approximate_inchi``; warns once per call."""
        ...

    @staticmethod
    def approximate_inchikey(
        smiles: list[str], n_threads: Optional[int] = None
    ) -> list[Optional[str]]:
        """Non-standard pure-Rust identifier (``Mol.approximate_inchikey``) for every SMILES.

        ``None`` marks a SMILES that does not parse. Runs with the GIL
        released; ``n_threads=None`` uses all cores.
        """
        ...

    @staticmethod
    def inchikey(
        smiles: list[str], n_threads: Optional[int] = None
    ) -> list[Optional[str]]:
        """Deprecated name of ``bulk.approximate_inchikey``; warns once per call."""
        ...

    @staticmethod
    def standard_inchi(
        smiles: list[str], n_threads: Optional[int] = None
    ) -> list[Optional[str]]:
        """Standard IUPAC output (``Mol.standard_inchi``) for every SMILES.

        ``None`` marks a SMILES that does not parse or a molecule the InChI
        library refuses. Requires ``native-inchi`` (included in PyPI wheels).
        """
        ...

    @staticmethod
    def standard_inchikey(
        smiles: list[str], n_threads: Optional[int] = None
    ) -> list[Optional[str]]:
        """Standard IUPAC output (``Mol.standard_inchikey``) for every SMILES.

        ``None`` marks a SMILES that does not parse or a molecule the InChI
        library refuses. Requires ``native-inchi`` (included in PyPI wheels).
        """
        ...

    class ParallelSdfBatchIter:
        @property
        def closed(self) -> bool: ...
        def close(self) -> None: ...
        def __enter__(self) -> bulk.ParallelSdfBatchIter: ...
        def __exit__(self, exc_type: object, exc_val: object, exc_tb: object) -> bool: ...
        def __iter__(self) -> bulk.ParallelSdfBatchIter: ...
        def __next__(self) -> list[tuple[int, Optional[SdfRecord], Optional[str]]]: ...

    @staticmethod
    def iter_sdf(
        path: _FileSystemPath, *, batch_size: int = 1024, max_batch_bytes: int = 67108864,
        compression: Literal["plain", "gzip", "auto"] = "plain",
        max_input_bytes: Optional[int] = None,
        max_record_bytes: Optional[int] = None,
        max_line_bytes: Optional[int] = None,
        max_records: Optional[int] = None,
        n_threads: Optional[int] = None,
    ) -> bulk.ParallelSdfBatchIter:
        """Stream checked records in input-order batches with parallel parsing.

        The byte budget applies to framed input per batch. One larger record
        may be emitted alone and one look-ahead record may be buffered. Parsed
        results use additional memory. Reader input and record-count limits
        still apply, and gzip trailers are checked when consumed to EOF.
        """
        ...

    @staticmethod
    def read_sdf(
        path: _FileSystemPath,
        *,
        compression: Literal["plain", "gzip", "auto"] = "plain",
        max_input_bytes: Optional[int] = None,
        max_record_bytes: Optional[int] = None,
        max_line_bytes: Optional[int] = None,
        max_records: Optional[int] = None,
        n_threads: Optional[int] = None,
    ) -> list[tuple[int, Optional[SdfRecord], Optional[str]]]:
        """Read a whole SDF file, parsing records on several threads.

        Returns exactly ``list(iter_sdf_checked(path, ...))``: one
        ``(index, record, error)`` tuple per non-empty record, with exactly
        one of ``record`` and ``error`` set; a read or resource-limit error is
        the last tuple. ``n_threads=None`` uses all cores; ``n_threads=1``
        runs on one thread. Holds the whole result in memory.
        """
        ...

    @staticmethod
    def ecfp4(smiles: list[str | Mol], keep_invalid: bool = False) -> ndarray:
        """Compute ECFP4 fingerprints in parallel.

        Returns:
            numpy array of shape ``(N, 2048)``, dtype ``uint8``.
            Invalid SMILES are skipped; with ``keep_invalid=True`` there is one
            row per input and an invalid SMILES gives zeros.
        """
        ...

    @staticmethod
    def maccs(smiles: list[str | Mol], keep_invalid: bool = False) -> ndarray:
        """Compute MACCS 166-bit fingerprints in parallel.

        Returns:
            numpy array of shape ``(N, 166)``, dtype ``uint8``.
            Invalid SMILES are skipped; with ``keep_invalid=True`` there is one
            row per input and an invalid SMILES gives zeros.
        """
        ...

    @staticmethod
    def mordred(molecules: list[str | Mol]) -> tuple[list[str], ndarray, list[bool]]:
        """Mordred 2D descriptors in parallel: names, ``(N, 1613)`` values and a
        flag per row (a SMILES that does not parse gives NaN)."""
        ...

    @staticmethod
    def pubchem_fp(smiles: list[str | Mol], keep_invalid: bool = False) -> ndarray:
        """PubChem 881 keys in parallel, shape ``(N, 881)``, ``uint8``."""
        ...

    @staticmethod
    def klekota_roth(smiles: list[str | Mol], keep_invalid: bool = False) -> ndarray:
        """Klekota-Roth keys in parallel, shape ``(N, 4860)``, ``uint8``."""
        ...

    @staticmethod
    def descriptors(
        smiles: list[str], keep_invalid: bool = False
    ) -> list[Optional[dict[str, float | int | bool | None]]]:
        """Compute 55+ descriptors for each SMILES in parallel.

        Returns:
            List of descriptor dicts, one per valid SMILES. With
            ``keep_invalid=True`` there is one entry per input, ``None`` for an
            invalid SMILES.
        """
        ...

    @staticmethod
    def rdkit_descriptors(
        molecules: Sequence[Union[str, Mol, None]],
        names: Optional[Sequence[str]] = None,
    ) -> tuple[list[str], ndarray, list[bool]]:
        """RDKit's 217 2D descriptors for many molecules, in parallel without the GIL.

        Returns ``(names, values, valid)``: ``values`` is ``float64`` with one
        row per input (NaN rows for unparsable SMILES or ``None``), ``valid``
        marks the computed rows. ``names`` selects and orders columns
        (default: ``chematic.RDKIT_DESCRIPTOR_NAMES``).

        Example::

            names, values, valid = chematic.bulk.rdkit_descriptors(smiles)
            df = pd.DataFrame(values, columns=names)
        """
        ...

    @staticmethod
    def descriptors_array(
        smiles: list[str],
        columns: list[str],
    ) -> dict[str, ndarray]:
        """Compute descriptors and return selected columns as numpy arrays.

        Faster than ``descriptors()`` + ``pd.DataFrame()`` for column-oriented access
        because it avoids per-molecule Python dict allocation.

        Args:
            smiles: List of SMILES strings. Invalid entries are silently skipped.
            columns: Descriptor column names to return (e.g. ``["mw", "logp", "tpsa"]``).
                Float columns use ``float64``; bool columns use ``bool``; optional float
                columns (``"pka_acid"``, ``"pka_base"``) use ``float64`` with ``NaN`` for None.

        Returns:
            Dict mapping column name to 1-D numpy array.

        Raises:
            ValueError: If any column name is unknown.

        Example::

            result = chematic.bulk.descriptors_array(smiles, ["mw", "logp", "tpsa"])
            df = pd.DataFrame(result)          # fast, no per-molecule dict
            mw = result["mw"]                  # numpy.ndarray, dtype float64
        """
        ...

    @staticmethod
    def tanimoto(smiles_a: list[str], smiles_b: list[str]) -> ndarray:
        """Compute pairwise ECFP4 Tanimoto similarity matrix.

        Returns:
            numpy array of shape ``(M, N)``, dtype ``float32``.
        """
        ...

    @staticmethod
    def map4(smiles: list[str]) -> ndarray:
        """Compute MAP4 fingerprints in parallel.

        Returns:
            numpy array of shape ``(N, 1024)``, dtype ``uint32``.
            Invalid SMILES are silently skipped.

        Note:
            Use :func:`chematic.tanimoto_map4` for similarity between MAP4 fps,
            not :func:`chematic.tanimoto` (which is bitwise).
        """
        ...

    @staticmethod
    def tanimoto_search(query: str, smiles: list[str]) -> ndarray:
        """Compute ECFP4 Tanimoto similarity of one query against a library.

        Returns:
            numpy array of shape ``(N,)``, dtype ``float32``.
        """
        ...

# ---------------------------------------------------------------------------
# Convenience functions (pure Python layer)
# ---------------------------------------------------------------------------

def from_smiles_list(
    smiles: Iterable[str],
    /,
    *,
    skip_invalid: bool = True,
) -> list[Mol]:
    """Parse a list of SMILES strings into Mol objects.

    Runs in parallel (Rayon). Invalid SMILES are silently dropped by default.

    Args:
        smiles: Iterable of SMILES strings.
        skip_invalid: If True (default), drop invalid entries.
                      If False, keep ``None`` for invalid entries.

    Returns:
        List of :class:`Mol` objects.

    Example::

        mols = chematic.from_smiles_list(["CCO", "c1ccccc1", "INVALID"])
        # → [<Mol CCO>, <Mol c1ccccc1>]
    """
    ...

def convert_format(
    text: str,
    input_format: str,
    output_format: str,
    /,
    *,
    coords: Optional[list[list[float]]] = None,
    charges: Optional[list[float]] = None,
    name: str = "LIG",
    comment: str = "",
) -> str:
    """Convert formats; same-format MOL2/CJSON validate and retain exact source.

    Coordinate, charge, name and comment overrides are refused on those paths.
    CJSON source retention validates the immutable local record profile;
    opaque fields are retained without interpreting their chemistry.
    V2000/V3000 inputs supply source xyz for CJSON, PDB, XYZ and PDBQT output;
    target precision/metadata limits apply. Explicit coords retains precedence.
    """
    ...

def descriptors_df(smiles: Iterable[str], keep_invalid: bool = False) -> Any:
    """Compute 55+ descriptors for a list of SMILES and return a DataFrame.

    Requires pandas (``pip install pandas``). Runs in parallel via Rayon.

    Args:
        smiles: Iterable of SMILES strings. Invalid entries are skipped.
        keep_invalid: Keep one row per input, NaN for an invalid SMILES.

    Returns:
        ``pd.DataFrame`` with one row per valid molecule and 55+ descriptor
        columns (mw, logp, tpsa, hbd, hba, qed, sa_score, pains_passes, …).

    Example::

        df = chematic.descriptors_df(["CCO", "c1ccccc1", "CC(=O)O"])
        df[["mw", "logp", "tpsa"]].head()
    """
    ...


def screen(
    smiles: Union[str, list[str]],
    profile: str = "druglike",
    filters: Optional[list[str]] = None,
) -> list[dict]:
    """Screen compounds against a preset or custom filter profile.

    Args:
        smiles: One or more SMILES strings.
        profile: Preset profile — "druglike" (default), "fragment", or "leadlike".
            Ignored when *filters* is provided.
        filters: Explicit filter list (overrides *profile*). Supported values:
            "lipinski", "veber", "pains", "brenk", "egan", "ghose", "ro3",
            "lead_like", "reos", "mcf", "ames", "pfizer_3_75", "qed", "sa_score".

    Returns:
        One dict per SMILES with fields ``smiles``, ``valid``, ``mw``, ``logp``,
        ``tpsa``, ``hbd``, ``hba``, ``qed``, ``sa_score``, one ``<filter>_pass``
        bool per requested filter, and ``overall_pass``.

    Example::

        results = chematic.screen(smiles_list, profile="druglike")
        df = pd.DataFrame(results)
        passing = df[df.overall_pass]
    """
    ...

def rdkit_detect_chemistry_problems(smiles: str) -> list[tuple[str, list[int]]]:
    """``Chem.DetectChemistryProblems(Chem.MolFromSmiles(smiles, sanitize=False))``
    (RDKit 2026.03.1) as ``[(type, atom_indices)]``."""
    ...

def rdkit_reaction_to_smarts(reaction_smarts: str) -> str:
    """``ReactionToSmarts(ReactionFromSmarts(s))`` (RDKit 2026.09.2)."""
    ...

def rdkit_smarts_to_smarts(smarts: str) -> str:
    """``Chem.MolToSmarts(Chem.MolFromSmarts(s))`` (RDKit 2026.09.2)."""
    ...

def explain_rdkit_atom_code(code: int) -> tuple[str, int, int]:
    """Decode an RDKit atom code as ``(symbol, branches, pi_electrons)``."""
    ...

def explain_rdkit_topological_torsion_code(
    code: int, size: int = 4
) -> list[tuple[str, int, int]]:
    """Decode a legacy RDKit torsion code into one tuple per path atom."""
    ...


def from_hin(text: str) -> Mol:
    """Checked HIN graph projection; charges/types/coordinates remain in the source record."""
    ...


def parse_hin_record_json(text: str) -> str:
    """Inspect a single HIN record as chematic.hin-record.v1 JSON."""
    ...


def roundtrip_hin_record(text: str) -> str:
    """Validate one bounded HIN record and preserve its exact source text."""
    ...


def pqr_to_pdbqt(text: str, atom_types: list[str], *, allow_radius_loss: bool = False) -> dict[str, Any]:
    """Convert PQR to rigid PDBQT with source charges and a loss sidecar."""
    ...


def parse_mmcif_residues(text: str, *, max_input_bytes: Optional[int] = None, max_atoms: Optional[int] = None, max_line_len: Optional[int] = None) -> dict[str, Any]:
    """Read all residue variants with complete auth/label identities and source row indices."""
    ...


class MmcifLigandResult(TypedDict):
    mol: Mol
    alternate_location: str | None
    observations: list[tuple[int, tuple[float, float, float]] | None]
    missing_heavy_atom_ids: list[str]
    covalent_connection_ids: list[str]
    stereo_lost: bool

class MmcifResidueContact(TypedDict):
    residue_index: int
    ligand_atom_index: int
    neighbor_atom_index: int
    distance_angstrom: float

def parse_mmcif_structure(text: str) -> dict[str, Any]:
    """Read deposited residues and atom rows for ligand and contact selection."""
    ...

class MmcifSequenceAlias(TypedDict):
    component_id: str
    pdb_seq_num: str | None
    auth_seq_num: str | None
    insertion_code: str | None
    author_chain_id: str | None

class MmcifPolymerPosition(TypedDict):
    label_seq_id: int
    component_ids: list[str]
    aliases: list[MmcifSequenceAlias]
    residue_indices: list[int]
    atom_indices: list[int]

class MmcifPolymerChain(TypedDict):
    model_num: int
    label_asym_id: str
    entity_id: str | None
    polymer_type: str | None
    canonical_sequence: str | None
    positions: list[MmcifPolymerPosition] | None
    observed_residue_indices: list[int]

class MmcifPolymerDocument(TypedDict):
    source: dict[str, Any]
    chains: list[MmcifPolymerChain]
    assembly_ids: list[str]

def parse_mmcif_polymers(text: str, *, model_num: int = 1) -> MmcifPolymerDocument:
    """Map registered polymer positions to deposited residue and atom rows in one model."""
    ...

class MmcifConnectionEndpoint(TypedDict):
    number: int
    label_asym_id: str | None
    auth_asym_id: str | None
    label_comp_id: str | None
    auth_comp_id: str | None
    label_seq_id: int | None
    auth_seq_id: str | None
    insertion_code: str | None
    label_atom_id: str | None
    auth_atom_id: str | None
    alt_id: str | None
    symmetry: str | None
    requires_symmetry: bool | None
    atom_indices: list[int]

class MmcifDepositedConnection(TypedDict):
    source_index: int
    id: str
    kind: str
    endpoints: list[MmcifConnectionEndpoint]

def mmcif_deposited_connections(text: str, *, model_num: int = 1, residue_index: int | None = None) -> list[MmcifDepositedConnection]:
    """Resolve deposited struct_conn partners to source atom rows."""
    ...

class MmcifSecondaryStructureRange(TypedDict):
    id: str
    kind: Literal["helix", "strand", "turn", "other"]
    conformation_type: str | None
    sheet_id: str | None
    start_label_asym_id: str
    start_label_seq_id: int
    end_label_asym_id: str
    end_label_seq_id: int

def mmcif_secondary_structure(text: str, *, label_asym_id: str | None = None, label_seq_id: int | None = None) -> list[MmcifSecondaryStructureRange]:
    """Return deposited secondary structure ranges, optionally filtered by chain or position."""
    ...

class MmcifChainInstance(TypedDict):
    label_asym_id: str
    operation_ids: list[str]
    atoms: list[tuple[int, tuple[float, float, float]]]

class MmcifCoordinateSet(TypedDict):
    model_num: int
    assembly_id: str | None
    chains: list[MmcifChainInstance]

class MmcifChainContact(TypedDict):
    left_residue_index: int
    right_residue_index: int
    left_atom_index: int
    right_atom_index: int
    left_label_seq_id: int | None
    right_label_seq_id: int | None
    distance_angstrom: float

class MmcifAlignmentAtomPair(TypedDict):
    atom_name: str
    reference_atom_index: int
    mobile_atom_index: int
    distance_angstrom: float

class MmcifAlignmentOmission(TypedDict):
    atom_name: str
    reference: tuple[Literal["observed", "missing", "ambiguous"], int | None]
    mobile: tuple[Literal["observed", "missing", "ambiguous"], int | None]

class MmcifAlignedResidue(TypedDict):
    reference_label_seq_id: int
    mobile_label_seq_id: int
    atom_pairs: list[MmcifAlignmentAtomPair]
    omissions: list[MmcifAlignmentOmission]
    rmsd_angstrom: float | None

class MmcifChainAlignment(TypedDict):
    rmsd_angstrom: float
    rotation: list[tuple[float, float, float]]
    translation: tuple[float, float, float]
    residues: list[MmcifAlignedResidue]

def mmcif_chain_instances(text: str, *, model_num: int = 1, assembly_id: str | None = None, max_atoms: int | None = None) -> MmcifCoordinateSet:
    """Read a deposited model or apply the registered assembly operations."""
    ...

def mmcif_chain_contacts(text: str, left_chain: int, right_chain: int, cutoff_angstrom: float, *, model_num: int = 1, assembly_id: str | None = None) -> list[MmcifChainContact]:
    """Return the closest deposited or transformed pair for each contacting residue pair."""
    ...

def align_mmcif_chains(
    reference_text: str, reference: tuple[str, int, str | None],
    mobile_text: str, mobile: tuple[str, int, str | None], *,
    correspondence: list[tuple[int, int]] | None = None,
    atom_names: list[str] | None = None,
) -> MmcifChainAlignment:
    """Superpose chains selected by label, model, and optional alternate ID."""
    ...

def extract_mmcif_ligand(text: str, residue_index: int, ccd_text: str, *, alt_id: str | None = None, allow_stereo_loss: bool = False) -> MmcifLigandResult:
    """Return the isolated CCD graph with observations in graph atom order."""
    ...

def mmcif_residue_contacts(text: str, residue_index: int, cutoff_angstrom: float, *, alt_id: str | None = None) -> list[MmcifResidueContact]:
    """Return nearest atom pairs to the selection within the same model."""
    ...

def mmcif_to_pdb_checked(text: str, *, namespace: str = "auth", allow_metadata_loss: bool = False) -> dict[str, Any]:
    """Checked single-model PDB coordinate block with original source sidecar."""
    ...

class MmcifSelection:
    """A set of zero-based source ``_atom_site`` rows of one :class:`MmcifStructure`."""

    @property
    def atom_indices(self) -> list[int]: ...
    @property
    def residue_indices(self) -> list[int]: ...
    def union(self, other: MmcifSelection) -> MmcifSelection: ...
    def intersection(self, other: MmcifSelection) -> MmcifSelection: ...
    def difference(self, other: MmcifSelection) -> MmcifSelection: ...
    def __or__(self, other: MmcifSelection) -> MmcifSelection: ...
    def __and__(self, other: MmcifSelection) -> MmcifSelection: ...
    def __sub__(self, other: MmcifSelection) -> MmcifSelection: ...
    def __len__(self) -> int: ...
    def __bool__(self) -> bool: ...
    def __contains__(self, atom_index: int) -> bool: ...
    def __iter__(self) -> Iterator[int]: ...

class MmcifStructure:
    """A parsed mmCIF data block kept for repeated selection and analysis."""

    @staticmethod
    def from_text(
        text: str,
        *,
        max_input_bytes: int | None = None,
        max_atoms: int | None = None,
        max_line_len: int | None = None,
    ) -> MmcifStructure: ...
    @property
    def atom_count(self) -> int: ...
    @property
    def residue_count(self) -> int: ...
    def model_numbers(self) -> list[int]: ...
    def document(self) -> dict[str, Any]: ...
    def molecule_kind(self, residue_index: int) -> Literal["polymer", "branched", "ligand", "water", "metal"]: ...
    def polymer_type(self, residue_index: int) -> Literal["protein", "dna", "rna", "hybrid", "other"] | None: ...
    def all(self) -> MmcifSelection: ...
    def selection(self, atom_indices: Sequence[int]) -> MmcifSelection: ...
    def map_trajectory_selection(self, selection: MmcifSelection, frame_to_row: Sequence[int]) -> TrajectorySelection: ...
    def select(
        self,
        *,
        kind: str | Sequence[str] | None = None,
        polymer_type: str | Sequence[str] | None = None,
        chain: str | Sequence[str] | None = None,
        label_chain: str | Sequence[str] | None = None,
        residues: int | tuple[int, int] | None = None,
        label_seq: int | tuple[int, int] | None = None,
        component: str | Sequence[str] | None = None,
        atom_name: str | Sequence[str] | None = None,
        element: str | Sequence[str] | None = None,
        model: int | None = None,
        alt_id: str | None = None,
        first_alt: bool = False,
    ) -> MmcifSelection: ...
    def contacts(
        self, selection: MmcifSelection, cutoff: float = 4.0, *, among: MmcifSelection | None = None
    ) -> list[MmcifResidueContact]: ...
    def assembly_ids(self) -> list[str]: ...
    def environments(
        self,
        selection: MmcifSelection,
        cutoff: float = 4.0,
        *,
        model: int = 1,
        assembly_id: str | None = None,
        include_water: bool = True,
        include_metals: bool = True,
        whole_residues: bool = True,
        among: MmcifSelection | None = None,
        max_atoms: int | None = None,
    ) -> list[dict[str, Any]]: ...
    def to_mmcif(
        self, target: MmcifSelection | dict[str, Any], *, data_block: str = "chematic"
    ) -> dict[str, Any]: ...
    def to_pdb(
        self,
        target: MmcifSelection | dict[str, Any],
        *,
        namespace: str = "auth",
        allow_metadata_loss: bool = False,
    ) -> dict[str, Any]: ...
    def ligand_sdf(
        self,
        residue_index: int,
        ccd_text: str,
        *,
        alt_id: str | None = None,
        allow_stereo_loss: bool = False,
    ) -> dict[str, Any]: ...
    def to_json(self, selection: MmcifSelection) -> str: ...
    def environments_json(
        self,
        selection: MmcifSelection,
        cutoff: float = 4.0,
        *,
        model: int = 1,
        assembly_id: str | None = None,
        include_water: bool = True,
        include_metals: bool = True,
        whole_residues: bool = True,
        among: MmcifSelection | None = None,
        max_atoms: int | None = None,
    ) -> str: ...
    def sasa(
        self,
        selection: MmcifSelection,
        *,
        probe_radius: float = 1.4,
        sphere_points: int = 100,
        include_hydrogens: bool = False,
    ) -> dict[str, Any]:
        """Shrake-Rupley solvent-accessible surface area (Å²) of the selected
        atoms alone: ``total``, ``polar``, ``apolar``, ``unclassified``,
        ``atoms``, ``residues`` and ``skipped_hydrogens``. ProtOr radii
        (FreeSASA's default classifier) for standard residues, element radii
        otherwise; one model and one alternate location per residue;
        elements without a radius (metals) raise ``ValueError``."""
        ...


def parse_gro(text: str, *, elements: Optional[Sequence[str]] = None, max_input_bytes: Optional[int] = None, max_atoms: Optional[int] = None, max_line_len: Optional[int] = None) -> dict[str, Any]:
    """Read one GRO frame, with unresolved or caller-supplied elements and explicit nm units."""
    ...

def gro_to_lammps_atomic(text: str, atom_types: Sequence[int], masses: Sequence[float], *, units: Literal["real", "metal"]) -> dict[str, Any]:
    """Convert GRO nm geometry to LAMMPS atomic data, retaining source identity.

    Types are 1-based indices into caller masses in grams/mole. Units are
    mandatory; velocity factors are 0.01 (real) or 10 (metal). Orthogonal and
    restricted triclinic cells only. No topology, charges or image inference.
    Returns data_text, units, atom_style, scaling factors, atom_identity and
    exact source_text. Invalid profiles or values raise ValueError.
    """
    ...

def parse_turbomole(text: str, *, max_input_bytes: Optional[int] = None, max_atoms: Optional[int] = None, max_line_len: Optional[int] = None) -> dict[str, Any]:
    """Read standalone nonperiodic/3D TURBOMOLE geometry in Cartesian angstroms."""
    ...

def write_turbomole(elements: Sequence[str], positions_angstrom: Sequence[Sequence[float]], *, lattice_angstrom: Optional[Sequence[Sequence[float]]] = None, frozen: Optional[Sequence[bool]] = None) -> str:
    """Write explicit geometry, 3D row lattice vectors and frozen flags in bohr."""
    ...

def parse_rdfile(text: str, *, max_input_bytes: Optional[int] = None, max_records: Optional[int] = None, max_fields_per_record: Optional[int] = None, max_line_len: Optional[int] = None, max_reaction_components: Optional[int] = None) -> dict[str, Any]:
    """Read RDFile v1 records with embedded MOL/RXN payloads and ordered data."""
    ...

def write_rdfile(document: dict[str, Any], *, wrap_data: bool = True) -> str:
    """Serialize current RDFile records without replaying stale source text."""
    ...

def rdfile_to_smiles(text: str) -> list[Optional[str]]:
    """Project records to molecular/reaction SMILES; references remain None."""
    ...


def cartesian_to_zmatrix(elements: Sequence[str], positions_angstrom: Sequence[Sequence[float]], references: Sequence[Sequence[int]]) -> list[dict[str, Any]]:
    """Caller-referenced rows; zero-based indices, angstrom lengths and degree angles."""
    ...

def write_gzmat(elements: Sequence[str], positions_angstrom: Sequence[Sequence[float]], references: Sequence[Sequence[int]], *, charge: int, multiplicity: int, significant_digits: int = 17, title: str = "chematic internal coordinates", route: str = "#") -> str:
    """Gaussian-style geometry template with explicit spin, references and precision."""
    ...


def parse_tinker_xyz(text: Union[str, bytes]) -> dict[str, Any]:
    """Read one Tinker XYZ frame with names, types, neighbors and optional cell."""
    ...

def write_tinker_xyz(record: dict[str, Any]) -> str:
    """Write an edited Tinker record; refuse invalid or unknown fields."""
    ...

def parse_dlpoly_config(text: Union[str, bytes]) -> dict[str, Any]:
    """Read CONFIG/REVCON retaining source-unit vectors, names, IDs and cell."""
    ...

def write_dlpoly_config(record: dict[str, Any]) -> str:
    """Write an edited CONFIG record; refuse unknown or inconsistent data."""
    ...

def parse_molden(text: Union[str, bytes]) -> dict[str, Any]:
    """Read the Molden geometry/vibration profile; refuse unsupported sections."""
    ...

def write_molden(record: dict[str, Any]) -> str:
    """Write edited Molden geometry/vibration data with explicit source units."""
    ...

def parse_exyz(text: str, *, max_input_bytes: Optional[int] = None, max_atoms: Optional[int] = None, max_line_len: Optional[int] = None) -> dict[str, Any]:
    """Read ORCA-AICCM EXYZ with explicit virtual flags, lattice and offset."""
    ...

def write_exyz(elements: Sequence[str], positions_angstrom: Sequence[Sequence[float]], *, header: str = "", lattice_angstrom: Optional[Sequence[Sequence[float]]] = None, offset_angstrom: Optional[Sequence[float]] = None, virtual_atoms: Optional[Sequence[bool]] = None) -> str:
    """Write EXYZ in angstroms, adding required PBC/virtual header directives."""
    ...


def parse_fhiaims(text: str, *, max_input_bytes: Optional[int] = None, max_atoms: Optional[int] = None, max_line_len: Optional[int] = None) -> dict[str, Any]:
    """Read geometry.in with coordinate kind, 0D-3D lattice and initial-density metadata."""
    ...

def write_fhiaims(elements: Sequence[str], coordinates: Sequence[Sequence[float]], *, coordinate_kinds: Optional[Sequence[str]] = None, lattice_angstrom: Optional[Sequence[Sequence[float]]] = None, constraints: Optional[Sequence[Sequence[bool]]] = None, initial_charges: Optional[Sequence[Optional[float]]] = None, initial_moments: Optional[Sequence[Optional[float]]] = None, lattice_constraints: Optional[Sequence[Sequence[bool]]] = None) -> str:
    """Write current explicit geometry without discarding fractional kinds or metadata."""
    ...

def parse_fract(text: str | bytes, *, max_input_bytes: Optional[int] = None, max_atoms: Optional[int] = None, max_line_len: Optional[int] = None) -> dict[str, Any]:
    """Read title, cell and element/fractional tokens, retaining uncertainty digits."""
    ...

def write_fract(record: dict[str, Any], *, max_input_bytes: Optional[int] = None, max_atoms: Optional[int] = None, max_line_len: Optional[int] = None) -> str:
    """Write current checked fields; numeric entries must be decimal strings."""
    ...

def parse_fchk(text: str | bytes) -> dict[str, Any]:
    """Read a Gaussian formatted checkpoint; reals stay source decimal strings."""
    ...

def write_fchk(record: dict[str, Any]) -> str:
    """Write a parse_fchk record in Gaussian's layout."""
    ...

def fchk_geometry(record: dict[str, Any]) -> tuple[list[int], list[list[float]]]:
    """Atomic numbers and Angstrom positions of a parse_fchk record."""
    ...

def parse_cssr(text: str | bytes) -> dict[str, Any]:
    """Read a CSSR file: cell, title, atoms with neighbours, plus atomic_numbers and cartesian_positions."""
    ...

def write_cssr(record: dict[str, Any]) -> str:
    """Write a parse_cssr record in the CCDC column layout."""
    ...

def parse_alchemy(text: str | bytes) -> dict[str, Any]:
    """Read an Alchemy file: header, typed atoms and bonds, plus atomic_numbers."""
    ...

def write_alchemy(record: dict[str, Any]) -> str:
    """Write a parse_alchemy record in Open Babel's column layout."""
    ...

def parse_chem3d(text: str | bytes) -> dict[str, Any]:
    """Read a Chem3D Cartesian file (c3d1/c3d2): atoms with types and neighbours, plus atomic_numbers and bonds."""
    ...

def write_chem3d(record: dict[str, Any]) -> str:
    """Write a parse_chem3d record in Open Babel's column layout."""
    ...

def parse_biosym_car(text: str | bytes) -> dict[str, Any]:
    """Read a Biosym/Materials Studio CAR file: header, cell, molecules of atoms, plus atomic_numbers."""
    ...

def write_biosym_car(record: dict[str, Any]) -> str:
    """Write a parse_biosym_car record in the Materials Studio layout."""
    ...

def parse_fps_document(text: str | bytes) -> dict[str, Any]: ...
def write_fps_document(document: dict[str, Any]) -> str: ...

def parse_cml_reaction(text: str | bytes) -> dict[str, Any]: ...
def write_cml_reaction(document: dict[str, Any]) -> str: ...
def write_cml_reaction_direct(document: dict[str, Any]) -> str: ...
def parse_cml_reaction_geometry(text: str | bytes) -> dict[str, Any]: ...
def write_cml_reaction_geometry(document: dict[str, Any]) -> str: ...
def write_cml_reaction_geometry_direct(document: dict[str, Any]) -> str: ...

def parse_dalton_input(text: str | bytes) -> dict[str, Any]: ...
def write_dalton_input(record: dict[str, Any]) -> str: ...

def parse_feat(text: str | bytes) -> dict[str, Any]: ...
def write_feat(record: dict[str, Any]) -> str: ...

def parse_pcmodel(text: str | bytes) -> dict[str, Any]: ...
def write_pcmodel(record: dict[str, Any]) -> str: ...

def parse_macromodel(text: str | bytes) -> dict[str, Any]: ...
def write_macromodel(record: dict[str, Any]) -> str: ...

def parse_cacao(text: str | bytes) -> dict[str, Any]: ...
def write_cacao(record: dict[str, Any]) -> str: ...

def parse_ball_stick(text: str | bytes) -> dict[str, Any]: ...
def write_ball_stick(record: dict[str, Any]) -> str: ...

def parse_crk(text: str | bytes) -> dict[str, Any]: ...
def write_crk(record: dict[str, Any]) -> str: ...

def parse_pqs(text: str | bytes) -> dict[str, Any]: ...
def write_pqs(record: dict[str, Any]) -> str: ...

def parse_jaguar_input(text: str | bytes) -> dict[str, Any]: ...
def write_jaguar_input(record: dict[str, Any]) -> str: ...
def parse_pos(text: str | bytes) -> dict[str, Any]: ...
def parse_mdff(text: str | bytes) -> dict[str, Any]: ...
def parse_mdff_with_ions(text: str | bytes, ions: str | bytes | None = None) -> dict[str, Any]: ...
def write_mdff_with_ions(record: dict[str, Any]) -> tuple[str, str | None]: ...
def write_mdff(record: dict[str, Any]) -> str: ...
def parse_mdff_labeled_with_ions(text: str | bytes, ions: str | bytes | None = None) -> dict[str, Any]: ...
def write_mdff_labeled_with_ions(record: dict[str, Any]) -> tuple[str, str | None]: ...

def write_pubchem_json(records: list[dict[str, Any]]) -> str: ...

def parse_pubchem_xml(text: str | bytes) -> dict[str, Any]: ...
def write_pubchem_xml(document: dict[str, Any]) -> str: ...

def parse_pubchem_json(text: str | bytes) -> list[dict[str, Any]]:
    """Read PubChem compound JSON: per compound atoms, bonds, charge, conformers, source and smiles."""
    ...

def parse_castep_output(text: str | bytes) -> dict[str, Any]:
    """Read a CASTEP .castep output: every run and ionic step with cell, energies, forces, stress."""
    ...

def parse_gamess_output(text: str | bytes) -> dict[str, Any]:
    """Read a GAMESS (US) or Firefly log: atoms, charge, multiplicity, frames, SCF energies."""
    ...

def parse_jaguar_output(text: str | bytes) -> dict[str, Any]:
    """Read a Jaguar log: geometry frames with SCF energies, LMP2, charge, multiplicity."""
    ...

def parse_molpro_output(text: str | bytes) -> dict[str, Any]:
    """Read a Molpro output: geometry frames, ! energy lines, charge, multiplicity."""
    ...

def convert(
    text: str | bytes,
    input_format: str,
    output_format: str,
    *,
    file_name: Optional[str] = None,
    all_frames: bool = False,
    perceive_bonds: bool = True,
    bond_tolerance: Optional[float] = None,
    pdb_explicit_connectivity: bool = False,
    total_charge: Optional[int] = None,
) -> str:
    """Convert between any two registered formats, like ``obabel -i<in> -o<out>``.

    Format IDs are Open Babel's (``xyz``, ``sdf``, ``mol2``, ``pdb``, ``g09``,
    ``orca``, ``nwo``, ``tmol``, ...; see :func:`formats`).
    ``input_format="auto"`` detects the format from ``file_name`` and the
    content. Coordinate-only input written to a graph format gets bonds,
    bond orders and 3D stereo perceived from the geometry unless
    ``perceive_bonds=False``. ``bond_tolerance`` is the finite distance in Å
    added to the covalent-radius sum; None uses the Rust default (0.40 Å).
    Program outputs give their last geometry
    unless ``all_frames=True``. ``pdb_explicit_connectivity=True`` uses only
    PDB CONECT bonds, including an empty or partial list, and applies the
    strict single-model PDB profile. ``total_charge`` sets the net charge of
    every structure read, so that bond perception places formal charges
    (e.g. ``total_charge=1`` for a pyridinium XYZ); an XYZ comment line's
    ``charge=<int>`` key is read the same way. A ChemDraw CDX file may be passed as raw
    ``bytes`` with ``input_format="cdx"``; binary output (``cdx``) is returned
    base64-encoded. Refusals raise ValueError.
    """
    ...

def smiles_to_mol2_3d_checked(smiles: str | bytes, *, random_seed: int = 42, max_seeds: int = 2) -> str:
    """Generate screened 3D MOL2 and check chematic's read-back identity.

    Unsupported cases and failed checks raise ValueError. Other readers may
    interpret stereo differently. Generated coordinates are not experimental.
    """
    ...

def convert_to_mol2_with_report(
    text: str | bytes,
    input_format: str,
    *,
    file_name: Optional[str] = None,
    all_frames: bool = False,
    perceive_bonds: bool = True,
    bond_tolerance: Optional[float] = None,
    pdb_explicit_connectivity: bool = False,
) -> dict[str, Any]:
    """Return MOL2 text and selected source-graph losses and stereo risks.

    The report does not cover all information lost during parsing or writing.
    Atom and bond indices refer to each source graph, before adding hydrogens.
    """
    ...

def diff_molecules(source: Mol, target: Mol) -> dict[str, Any]:
    """Compare two molecules aspect by aspect.

    Returns ``same``, ``worst``, ``source_smiles``, ``target_smiles`` and
    ``aspects`` (``aspect``, ``status``, ``detail``, ``source_atoms``). Statuses:
    ``preserved``, ``normalized``, ``inferred``, ``unverified``, ``lost``,
    ``changed``.
    """
    ...

def convert_checked(
    text: str | bytes,
    input_format: str,
    output_format: str,
    *,
    policy: str = "strict",
    file_name: Optional[str] = None,
    all_frames: bool = False,
    perceive_bonds: bool = True,
    bond_tolerance: Optional[float] = None,
    pdb_explicit_connectivity: bool = False,
    check_input_stereo: bool = False,
) -> dict[str, Any]:
    """Convert and check every record: write it alone, read it back, compare.

    The result has ``accepted``, ``rejected``, ``output`` (accepted records;
    ``bytes`` for CDX) and ``records`` (``index``, ``title``, ``accepted``,
    ``output``, ``diff``, ``fields``, ``error``). ``check_input_stereo``
    additionally checks for unresolved source MOL/SDF 2D stereo diagnostics.
    """
    ...

def convert_to_mol2_checked(
    text: str | bytes,
    input_format: str,
    *,
    file_name: Optional[str] = None,
    random_seed: int = 42,
    max_seeds: int = 2,
    allow_mol_fallback: bool = True,
    all_frames: bool = False,
    perceive_bonds: bool = True,
    bond_tolerance: Optional[float] = None,
    pdb_explicit_connectivity: bool = False,
) -> dict[str, Any]:
    """Convert to MOL2, reading every record back before returning it.

    Each record keeps the ordinary MOL2 text when it reads back to the source
    identity, else a screened 3D MOL2 conformer, else (``allow_mol_fallback``)
    a checked 2D V2000 MOL block. ``records`` gives each record's ``format``
    (``"mol2"``, ``"mol"`` or None when refused), ``method`` (``"plain_mol2"``,
    ``"mol2_3d"``, ``"mol_v2000"``), ``text``, ``expected_identity``,
    ``plain_mol2_identity``, ``plain_mol2_preserved`` and ``reason``. The
    top-level ``text`` is the MOL2 file only when every record is MOL2.
    Counts: ``mol2_records``, ``mol_records``, ``refused_records``,
    ``plain_mol2_losses``. Other readers can still interpret output differently.
    """
    ...

def smiles_to_mol2_or_mol_checked(smiles: str | bytes, *, random_seed: int = 42, max_seeds: int = 2) -> tuple[str, str, Optional[str]]:
    """Return (text, format, mol2_rejection): checked 3D MOL2 or 2D V2000 MOL.

    The format is ``"mol2"`` or ``"mol"``. The in-process identity check
    cannot guarantee other readers agree. A MOL fallback is not a 3D conformer;
    its third field explains why MOL2 failed. The field is None for MOL2.
    """
    ...

def read_structures(
    text: str | bytes,
    input_format: str,
    *,
    file_name: Optional[str] = None,
    all_frames: bool = False,
    perceive_bonds: bool = True,
    bond_tolerance: Optional[float] = None,
    pdb_explicit_connectivity: bool = False,
) -> list[dict[str, Any]]:
    """Read every structure of a file in any registered format.

    Each dict has ``title``, ``atomic_numbers``, ``positions`` (Å or None),
    ``two_dimensional``, ``cell``, ``formal_charges``, ``partial_charges``, ``charge``,
    ``multiplicity``, ``energy_hartree``, ``properties``, ``residues`` and
    ``mol`` (the molecular graph; bonds perceived for coordinate formats).
    ``bond_tolerance`` is a finite offset in Å added to the covalent-radius
    sum; None uses the default (0.40 Å).
    ``pdb_explicit_connectivity=True`` uses only explicit PDB CONECT bonds.
    """
    ...

def formats() -> list[dict[str, Any]]:
    """Registered conversion formats: ``{id, aliases, description, read, write}``."""
    ...

def detect_format(file_name: Optional[str] = None, text: str = "") -> Optional[str]:
    """Conversion format ID for a file from its name and/or content, or None."""
    ...

def parse_adf_output(text: str | bytes) -> dict[str, Any]:
    """Read an ADF output: ATOMS table, optimization frames, energies, charge, multiplicity."""
    ...

def parse_nwchem_output(text: str | bytes) -> dict[str, Any]:
    """Read an NWChem log: geometry frames with SCF/DFT energies, total energies, gradients."""
    ...

def parse_pwscf_output(text: str | bytes) -> dict[str, Any]:
    """Read a Quantum ESPRESSO pw.x output: every configuration with cell, energy, forces, stress."""
    ...

def parse_qchem_output(text: str | bytes) -> dict[str, Any]:
    """Read a Q-Chem log: orientation frames with SCF energies, charge, multiplicity."""
    ...

def parse_shelx(text: str | bytes) -> dict[str, Any]:
    """Read a SHELX .ins/.res file: cell, LATT, SYMM, SFAC, FVAR, atoms, Q peaks."""
    ...

def shelx_geometry(text: str | bytes) -> dict[str, Any]:
    """Decoded asymmetric unit of a SHELX file (Angstrom positions, occupancies)."""
    ...

def parse_xsf(text: str | bytes) -> dict[str, Any]:
    """Read an XCrySDen XSF/AXSF file; numbers stay source decimal strings."""
    ...

def write_xsf(record: dict[str, Any]) -> str:
    """Write a parse_xsf record."""
    ...

def xsf_frame_geometry(record: dict[str, Any], frame: int = 0) -> dict[str, Any]:
    """Atomic numbers, Angstrom positions, cell and forces of one frame."""
    ...

def parse_gpr(text: str | bytes, *, max_input_bytes: Optional[int] = None, max_atoms: Optional[int] = None, max_bonds: Optional[int] = None, max_line_len: Optional[int] = None) -> dict[str, Any]:
    """Read gpr 100: consecutive atom IDs, bond codes, nm/partial-charge decimal strings."""
    ...

def write_gpr(record: dict[str, Any], *, max_input_bytes: Optional[int] = None, max_atoms: Optional[int] = None, max_bonds: Optional[int] = None, max_line_len: Optional[int] = None) -> str:
    """Write current checked fields; absent partial charges remain absent."""
    ...

def parse_unixyz(text: str | bytes, *, max_input_bytes: Optional[int] = None, max_atoms: Optional[int] = None, max_line_len: Optional[int] = None) -> dict[str, Any]:
    """Read one UniChem XYZ record: exact title, atomic numbers and coordinate decimal strings."""
    ...

def write_unixyz(record: dict[str, Any], *, max_input_bytes: Optional[int] = None, max_atoms: Optional[int] = None, max_line_len: Optional[int] = None) -> str:
    """Write current validated fields in Angstrom; unknown fields refuse."""
    ...

def parse_viewmol(text: str | bytes, *, max_input_bytes: Optional[int] = None, max_atoms: Optional[int] = None, max_line_len: Optional[int] = None) -> dict[str, Any]:
    """Read geometry with raw conversion factor, coordinate decimals and fixed axes."""
    ...

def write_viewmol(record: dict[str, Any], *, max_input_bytes: Optional[int] = None, max_atoms: Optional[int] = None, max_line_len: Optional[int] = None) -> str:
    """Write current checked fields without rescaling or metadata inference."""
    ...

def viewmol_positions_angstrom(record: dict[str, Any], *, max_input_bytes: Optional[int] = None, max_atoms: Optional[int] = None, max_line_len: Optional[int] = None) -> list[list[float]]:
    """Explicit binary64 projection; overflow and underflow to zero refuse."""
    ...

def parse_lpmd(text: str | bytes, *, max_input_bytes: Optional[int] = None, max_atoms: Optional[int] = None, max_line_len: Optional[int] = None, max_frames: Optional[int] = None) -> dict[str, Any]:
    """Read all frames of bounded LPMD 2.0 L, retaining column and decimal tokens."""
    ...

def write_lpmd(record: dict[str, Any], *, max_input_bytes: Optional[int] = None, max_atoms: Optional[int] = None, max_line_len: Optional[int] = None, max_frames: Optional[int] = None) -> str:
    """Write current validated fields; never replay stale source or omit frames."""
    ...

def lpmd_positions_angstrom(record: dict[str, Any], *, max_input_bytes: Optional[int] = None, max_atoms: Optional[int] = None, max_line_len: Optional[int] = None, max_frames: Optional[int] = None) -> list[list[list[float]]]:
    """Explicit Cartesian positions grouped by frame, without wrapping or bonds."""
    ...

def parse_gromos96(text: str | bytes, *, length_unit: str = "unspecified", max_input_bytes: Optional[int] = None, max_atoms: Optional[int] = None, max_line_len: Optional[int] = None, max_frames: Optional[int] = None) -> dict[str, Any]:
    """Read bounded GROMOS96 blocks, retaining source labels/comments/fields and external unit context."""
    ...

def write_gromos96(record: dict[str, Any], *, max_input_bytes: Optional[int] = None, max_atoms: Optional[int] = None, max_line_len: Optional[int] = None, max_frames: Optional[int] = None) -> str:
    """Validate and write current blocks. Unit context is external to the unmarked text format."""
    ...

def gromos96_geometry_angstrom(record: dict[str, Any], *, max_input_bytes: Optional[int] = None, max_atoms: Optional[int] = None, max_line_len: Optional[int] = None, max_frames: Optional[int] = None) -> list[dict[str, Any]]:
    """Project every frame's positions and BOX together, refusing unspecified units or overflow."""
    ...


def parse_mopac_cartesian(text: str, *, max_input_bytes: Optional[int] = None, max_atoms: Optional[int] = None, max_line_len: Optional[int] = None) -> dict[str, Any]:
    """Read checked MOPAC Cartesian geometry, including bounded standalone + keyword continuations."""
    ...

def write_mopac_cartesian(elements: Sequence[str], positions_angstrom: Sequence[Sequence[float]], *, keywords: str = "", title: str = "", comment: str = "", labels: Optional[Sequence[Optional[str]]] = None, optimization_flags: Optional[Sequence[Optional[Sequence[str]]]] = None, translation_vectors_angstrom: Optional[Sequence[Sequence[float]]] = None, translation_flags: Optional[Sequence[Optional[Sequence[str]]]] = None) -> str:
    """Write current geometry; flags are string codes -2/-1/0/1/2/T, or None per row."""
    ...


def parse_dmol3(text: str, *, max_input_bytes: Optional[int] = None, max_atoms: Optional[int] = None, max_line_len: Optional[int] = None) -> dict[str, Any]:
    """Read standalone DMol3 .incoor; retain raw Bohr and project to CODATA 2022 Angstrom."""
    ...

def write_dmol3(elements: Sequence[str], positions_bohr: Sequence[Sequence[float]], *, cell_bohr: Optional[Sequence[Sequence[float]]] = None) -> str:
    """Write current Bohr values; optional cell is exactly three ordered Cartesian vectors."""
    ...


def select_pdb_atoms(text: str, atom_indices: Optional[Sequence[int]] = None, *, allow_metadata_loss: bool = False, max_input_bytes: Optional[int] = None, max_atoms: Optional[int] = None, max_line_len: Optional[int] = None, max_records: Optional[int] = None) -> dict[str, Any]:
    """Select source atom rows without identity perception; None keeps all, [] keeps none."""
    ...


def gasteiger_reports(
    mols: list[Mol], *, iterations: int = 12, strict: bool = False
) -> list[dict]:
    """``Mol.gasteiger_report`` for many molecules, without the GIL."""
    ...


def resonance_structures_batch(
    mols: list[Mol],
    *,
    allow_incomplete_octets: bool = False,
    allow_charge_separation: bool = False,
    kekule_all: bool = False,
    unconstrained_cations: bool = False,
    unconstrained_anions: bool = False,
    max_structures: int = 1000,
    max_steps: int = 20_000_000,
) -> list[dict]:
    """``Mol.resonance_structures`` for many molecules, without the GIL."""
    ...


def parse_ccd_json(text: str, *, max_input_bytes: int | None = None, max_atoms: int | None = None, max_bonds: int | None = None) -> str:
    """Single-component CCD record with explicit topology and stereo annotations."""
    ...


def from_ccd(text: str, *, allow_stereo_loss: bool = False) -> Mol:
    """Explicit CCD graph; unassigned R/S and E/Z require loss consent."""
    ...

def from_ccd_stereo(
    text: str, *, mode: str = "strict_consensus", coordinates: str = "ideal"
) -> dict:
    """CCD molecule with stereochemistry and one check per centre or bond."""
    ...


class FeaturePatternSet:
    """Owned SMARTS feature definitions; maximum 32 patterns.

    Pattern i sets bit i on every atom in any match. Empty sets use no default
    definitions. Fingerprints use native FNV hashing, not RDKit Morgan bits.
    Targets are limited to 256 atoms/512 bonds; matching budget failures raise
    ValueError without partial masks. Native SSSR SMARTS semantics apply.
    """
    def __init__(self, patterns: Iterable[str]) -> None: ...
    @property
    def patterns(self) -> list[str]: ...
    def invariants(self, mol: Mol, *, max_visits: int = 100_000) -> list[int]: ...
    def fingerprint(self, mol: Mol, *, radius: int = 2, nbits: int = 2048, max_visits: int = 100_000) -> bytes: ...

# Native filesystem APIs accept the same path protocol as os.fspath/fsdecode.
class SDMolSupplier(Iterator[Mol | None]):
    def __init__(self, path: _FileSystemPath, sanitize: bool = True, removeHs: bool = True, strictParsing: bool = True, *, perceiveStereo: bool = True) -> None: ...
    def __iter__(self) -> SDMolSupplier: ...
    def __next__(self) -> Mol | None: ...

class ForwardSDMolSupplier(Iterator[Mol | None]):
    """Forward SDF reader over a binary file object with callable read(size).

    Raises ValueError if read is missing/non-callable; TypeError on non-bytes
    results. Original read exceptions propagate. The source is never closed.
    sanitize/removeHs are accepted no-ops; strictParsing controls graph errors.
    """
    def __init__(self, fileobj: object, sanitize: bool = True, removeHs: bool = True, strictParsing: bool = True) -> None: ...
    def __iter__(self) -> ForwardSDMolSupplier: ...
    def __next__(self) -> Mol | None: ...

class SmilesMolSupplier(Iterator[Mol | None]):
    def __init__(self, path: _FileSystemPath, delimiter: str = " ", smilesColumn: int = 0, nameColumn: int = 1, titleLine: bool = True, sanitize: bool = True) -> None: ...
    def __iter__(self) -> SmilesMolSupplier: ...
    def __next__(self) -> Mol | None: ...

class TDTMolSupplier(Iterator[Mol | None]):
    def __init__(self, path: _FileSystemPath, nameRecord: str = "NAME", confId2D: int = -1, confId3D: int = -1, sanitize: bool = True) -> None: ...
    def __iter__(self) -> TDTMolSupplier: ...
    def __next__(self) -> Mol | None: ...

class SDWriter:
    def __init__(self, path: _FileSystemPath, compute2d: bool = True) -> None: ...
    def write(self, mol: Mol) -> None: ...
    def SetProps(self, props: list[str]) -> None: ...
    def SetKekulize(self, _val: bool) -> None: ...
    def SetCompute2D(self, val: bool) -> None: ...
    def SetForceV3000(self, val: bool) -> None: ...
    def flush(self) -> None: ...
    def close(self) -> None: ...
    def __enter__(self) -> SDWriter: ...
    def __exit__(self, exc_type: object, exc_val: object, exc_tb: object) -> bool: ...

class SmilesWriter:
    def __init__(self, path: _FileSystemPath, delimiter: str = " ", nameHeader: str = "Name", includeHeader: bool = True, isomericSmiles: bool = True, kekuleSmiles: bool = False) -> None: ...
    def write(self, mol: Mol) -> None: ...
    def SetProps(self, props: list[str]) -> None: ...
    def flush(self) -> None: ...
    def close(self) -> None: ...
    def __enter__(self) -> SmilesWriter: ...
    def __exit__(self, exc_type: object, exc_val: object, exc_tb: object) -> bool: ...

class TDTWriter:
    def __init__(self, path: _FileSystemPath) -> None: ...
    def write(self, mol: Mol) -> None: ...
    def SetProps(self, props: list[str] | None) -> None: ...
    def SetWriteNames(self, value: bool) -> None: ...
    def SetWrite2D(self, _value: bool) -> None: ...
    def SetNumDigits(self, digits: int) -> None: ...
    def NumMols(self) -> int: ...
    def flush(self) -> None: ...
    def close(self) -> None: ...
    def __enter__(self) -> TDTWriter: ...
    def __exit__(self, _exc_type: object, _exc_val: object, _exc_tb: object) -> bool: ...

class Report:
    def save(self, path: _FileSystemPath) -> None: ...
    def _repr_html_(self) -> str: ...
    def __str__(self) -> str: ...
    def __repr__(self) -> str: ...

def report(mols: list[Mol], names: list[str | None] | None = None, title: str = "chematic report", output: _FileSystemPath | None = None) -> Report: ...

def write_pdbqt_checked(mol: Mol, coords: Sequence[Sequence[float]], charges: Sequence[float], name: str = "LIG") -> str:
    """Rigid PDBQT with exact counts, finite values and checked field widths.

    Coordinates are in angstroms, partial charges in e, per graph atom including
    explicit H. Raises ValueError for isotope labels or unrepresentable input. AutoDock types use
    the existing heuristic; no charge calculation or ligand preparation.
    """
    ...


def project_pdbqt_isotopes(mol: Mol, coords: Sequence[Sequence[float]], charges: Sequence[float], name: str = "LIG") -> dict:
    """Explicit isotope omission: returns rigid pdbqt and isotopes_omitted.

    Each loss has source_atom_index (zero based), pdbqt_serial (one based),
    atomic_number and mass_number. Every explicit atom is retained. Coordinates
    and supplied partial charges round to three decimals. The source Mol is
    unchanged. This is not a lossless graph round trip or ligand preparation.
    """
    ...


class AnnotatedMol:
    """Molecule with properties, conformers, S-groups and source indices that
    survive every edit, including identity renumbering. Edits return a new
    object and an outcome dict with ``atom_map``, ``bond_map`` (old index ->
    new index or ``None``) and ``dropped_sgroups``; the receiver is unchanged.
    """
    def __init__(self, mol: Mol, input: int = 0) -> None: ...
    @property
    def mol(self) -> Mol: ...
    @property
    def atom_count(self) -> int: ...
    @property
    def bond_count(self) -> int: ...
    @property
    def properties(self) -> list[tuple[str, str]]: ...
    def get_property(self, key: str) -> str | None: ...
    def set_property(self, key: str, value: str) -> None: ...
    def atom_properties(self, idx: int) -> list[tuple[str, str]]: ...
    def set_atom_property(self, idx: int, key: str, value: str) -> None: ...
    def bond_properties(self, idx: int) -> list[tuple[str, str]]: ...
    def set_bond_property(self, idx: int, key: str, value: str) -> None: ...
    def add_conformer(
        self, points: Sequence[tuple[float, float, float]], is_3d: bool = True
    ) -> int: ...
    @property
    def conformers(self) -> list[tuple[bool, list[tuple[float, float, float]]]]: ...
    def add_sgroup(
        self,
        kind: str,
        atoms: Sequence[int],
        bonds: Sequence[int] = ...,
        parent: int | None = None,
        fields: Sequence[tuple[str, str]] = ...,
    ) -> int: ...
    @property
    def sgroups(
        self,
    ) -> list[tuple[str, list[int], list[int], int | None, list[tuple[str, str]]]]: ...
    def atom_source(self, idx: int) -> tuple[int, int] | None: ...
    def bond_source(self, idx: int) -> tuple[int, int] | None: ...
    def renumber_atoms(self, order: Sequence[int]) -> tuple[AnnotatedMol, dict[str, Any]]: ...
    def remove_atoms(
        self, atoms_to_remove: Sequence[int]
    ) -> tuple[AnnotatedMol, dict[str, Any]]: ...
    def remove_bonds(self, bonds: Sequence[int]) -> tuple[AnnotatedMol, dict[str, Any]]: ...
    def extract_atoms(
        self, atoms_to_keep: Sequence[int]
    ) -> tuple[AnnotatedMol, dict[str, Any]]: ...
    def insert_molecule(self, other: AnnotatedMol) -> tuple[AnnotatedMol, dict[str, Any]]: ...
    def replace_atom_element(self, idx: int, symbol: str) -> AnnotatedMol: ...
    @staticmethod
    def from_molblock(text: str, input: int = 0) -> AnnotatedMol: ...
    def to_molblock(self, v3000: bool = False) -> tuple[str, list[str]]: ...
    @staticmethod
    def from_bigsmiles(text: str) -> AnnotatedMol: ...
    def to_bigsmiles(self) -> str: ...
    @staticmethod
    def from_sdf(text: str) -> list[AnnotatedMol]: ...
    @staticmethod
    def to_sdf(
        docs: Sequence[AnnotatedMol], v3000: bool = False
    ) -> tuple[str, list[tuple[int, str]]]: ...
    @staticmethod
    def from_cdxml(text: str) -> list[AnnotatedMol]: ...
    def to_cdxml(self) -> tuple[str, list[str]]: ...
    @staticmethod
    def from_sequence(sequence: str, flavor: int = 0) -> AnnotatedMol: ...
    @staticmethod
    def from_fasta(text: str, flavor: int = 0, input: int = 0) -> list[AnnotatedMol]: ...
    def to_sequence(self) -> str: ...
    @staticmethod
    def to_fasta(docs: Sequence[AnnotatedMol]) -> tuple[str, list[str]]: ...
    def sgroup_index_fields(
        self, sgroup: int
    ) -> list[tuple[str, list[int | None], list[int | None], str]]: ...

class RWMol:
    """Independent editable graph; Clear also resets title and properties."""
    def __init__(self, mol: Mol | None = None) -> None: ...
    def Clear(self) -> None:
        """Reset all graph state, title and properties; keep existing snapshots unchanged."""
        ...
    def AddAtom(self, atomic_num: int) -> int: ...
    def AddBond(self, begin_idx: int, end_idx: int, order: str) -> int: ...
    def RemoveAtom(self, idx: int) -> None: ...
    def RemoveBond(self, begin_idx: int, end_idx: int) -> None: ...
    def GetNumAtoms(self) -> int: ...
    def GetNumBonds(self) -> int: ...
    def GetName(self) -> str: ...
    def SetName(self, name: str) -> None: ...
    def GetMol(self) -> Mol: ...

def parse_mopac_archive(text: str, *, max_input_bytes: Optional[int] = None, max_atoms: Optional[int] = None, max_line_len: Optional[int] = None) -> dict[str, Any]:
    """Read one MOPAC archive restart deck, preserving coordinate references and raw sections."""
    ...
from ._conformer_alignment import align_conformers_checked as align_conformers_checked
def write_gamess_zmat(elements: Sequence[str], positions_angstrom: Sequence[Sequence[float]], references: Sequence[Sequence[int]], *, charge: int, multiplicity: int, significant_digits: int = 17, title: str = "chematic GAMESS internal coordinates") -> str:
    """Write GAMESS-US Cartesian $DATA plus explicit $ZMAT internal definitions; no basis or method."""
    ...

def xyz_to_gamess_zmat(text: str, references: Sequence[Sequence[int]], *, charge: int, multiplicity: int, significant_digits: int = 17, title: str = "chematic GAMESS internal coordinates") -> str:
    """Convert exactly one bounded plain XYZ frame, retaining all atoms, to a GAMESS geometry template."""
    ...
from ._pymatgen_json import (
    PymatgenStructureRecord as PymatgenStructureRecord,
    parse_pymatgen_structures as parse_pymatgen_structures,
)
from ._nucleic_linear_svg import nucleic_acid_linear_svg as nucleic_acid_linear_svg
from ._cml_collection import (
    CmlMoleculeRecord as CmlMoleculeRecord,
    read_cml_collection as read_cml_collection,
    write_cml_collection as write_cml_collection,
)
from ._tautomer_control import (
    TautomerEnumeration as TautomerEnumeration,
    TautomerProgress as TautomerProgress,
    enumerate_tautomers_checked as enumerate_tautomers_checked,
)
from ._crystal_obj import (
    ObjMeshExport as ObjMeshExport,
    write_crystal_obj_checked as write_crystal_obj_checked,
)
from ._parent_types import (
    ParentStage as ParentStage,
    SuperParentReport as SuperParentReport,
)
from ._bond_fragment import (
    BondFragmentation as BondFragmentation,
    FragmentAttachment as FragmentAttachment,
    FragmentCutCounts as FragmentCutCounts,
    fragment_on_bonds_checked as fragment_on_bonds_checked,
)

from ._periodic_geometry import (
    PeriodicGeometryConversion as PeriodicGeometryConversion,
    turbomole_to_poscar_checked as turbomole_to_poscar_checked,
    poscar_to_turbomole_checked as poscar_to_turbomole_checked,
)

from ._inchi_batch import (
    InchiKeyRecord as InchiKeyRecord,
    InchiKeyStatus as InchiKeyStatus,
    inchi_keys_checked as inchi_keys_checked,
)

from ._core_replacement import (
    CoreAttachment as CoreAttachment,
    CoreReplacement as CoreReplacement,
    replace_core_checked as replace_core_checked,
)
from ._mcs_comparators import (
    McsAtomCompare as McsAtomCompare,
    McsAtomComparison as McsAtomComparison,
    McsBondCompare as McsBondCompare,
    McsBondComparison as McsBondComparison,
    McsRingCompare as McsRingCompare,
    McsRingComparison as McsRingComparison,
)

from ._crystal_stl import (
    StlMeshExport as StlMeshExport,
    write_crystal_stl_checked as write_crystal_stl_checked,
)

from ._pdb_hydrogen_names import (
    PdbHydrogenName as PdbHydrogenName,
    PdbHydrogenNaming as PdbHydrogenNaming,
    name_pdb_hydrogens_checked as name_pdb_hydrogens_checked,
)

from ._maestro import MaeExport as MaeExport, write_mae_checked as write_mae_checked, v2000_to_mae_checked as v2000_to_mae_checked
from ._scored_tautomer import rdkit_pick_tautomer_scored as rdkit_pick_tautomer_scored

class GjfGeometry(TypedDict):
    elements: list[str]
    mol: Mol
    coords: list[list[float]]
    freeze_codes: list[int | None]
    charge: int
    multiplicity: int

def parse_gjf_geometry(
    text: str, *, max_input_bytes: int = 16_777_216, max_atoms: int = 100_000,
) -> GjfGeometry:
    """Read Cartesian input values and freeze codes; route units are not converted.

    This geometry projection omits route/title/basis sets and infers no bonds
    or atom formal charges. Unsupported and malformed geometries raise ValueError.
    """
    ...


def write_gjf_cartesian(
    elements: Iterable[str], coords: Iterable[Iterable[float]], *,
    charge: int, multiplicity: int, units: Literal["angstrom", "bohr"],
    freeze_codes: Iterable[int | None] | None = None,
    title: str = "chematic Cartesian geometry", route: str = "#",
) -> str:
    """Write explicit geometry with exact f64 values and optional freeze codes.

    Values retain their numeric units, explicitly emitted as Units=Ang/AU.
    Refuses invalid counts, nonfinite values, header injection and unit overrides.
    Bounded to 100000 atoms; this does not serialize a graph or complete source job.
    """
    ...


def roundtrip_gjf_record(
    text: str, *, max_input_bytes: int = 16_777_216, max_atoms: int = 100_000,
) -> str:
    """Retain exact single Cartesian GJF source; opaque job sections are not validated.

    Refuses malformed/unsupported geometry, multiple Link1 jobs, invalid text
    framing and resource limits. Accepts LF/CRLF and an optional leading BOM.
    """
    ...


def roundtrip_gjf_document(
    text: str, *, max_input_bytes: int = 16_777_216, max_atoms: int = 100_000,
    max_jobs: int = 128,
) -> str:
    """Retain all explicit Cartesian Link1 jobs and delimiters as exact UTF-8.

    Budgets count the whole document. Refuses empty, unsupported or malformed
    jobs; no checkpoint resources are opened. Single-job APIs still reject Link1.
    """
    ...


def parse_gjf_document_json(
    text: str, *, max_input_bytes: int = 16_777_216, max_atoms: int = 100_000,
    max_jobs: int = 128,
) -> str:
    """Inspect ordered Cartesian jobs and UTF-8 source ranges as JSON.

    Opaque sections/route keywords are not validated; coordinate units are not
    converted and no bonds are inferred. JSON output is capped at 16 MiB.
    """
    ...

# Classic formatted DL-POLY HISTORY; raw source units, all frames.
def parse_dlpoly_history(text: str | bytes) -> dict[str, Any]: ...
def write_dlpoly_history(record: dict[str, Any]) -> str: ...

# Cartesian GEOMETRY blocks, not full NWChem calculation decks.
def parse_nwchem_geometry(text: str | bytes) -> dict[str, Any]: ...
def write_nwchem_geometry(record: dict[str, Any]) -> str: ...
def parse_adf_input(text: str | bytes) -> dict[str, Any]: ...
def write_adf_input(record: dict[str, Any]) -> str: ...
def write_molpro_geometry(atoms: list[dict[str, Any]]) -> str: ...
def parse_qchem_input(text: str | bytes) -> dict[str, Any]: ...
def write_qchem_input(record: dict[str, Any]) -> str: ...
def write_openbabel_adf(record: dict[str, Any]) -> str: ...

# Nonperiodic BIOGRF 200 records (no inferred element or formal charge).
def parse_bgf(text: str | bytes) -> dict[str, Any]: ...
def write_bgf(record: dict[str, Any]) -> str: ...

def generate_conformers_timed(
    smiles: str,
    num_confs: int,
    *,
    timeout_seconds: float,
    random_seed: int = 42,
    max_iterations: int = 0,
    max_mmff_iters: int = 200,
    repair_mmff_iters: int = 0,
    return_partial: bool = False,
    return_preview: bool = False,
    preview_require_regular_geometry: bool = False,
    conformer_require_regular_geometry: bool = False,
) -> dict[str, object]: ...

def molecular_graph_batch(molecules: list[Mol]) -> dict[str, Any]:
    """Batch molecular graph arrays using the versioned chematic-graph-v1 schema."""
    ...

def spatial_contacts(coordinates: ndarray, references: list[int], candidates: list[int], cutoff: float, include_self: bool = False, max_pair_checks: int = 10_000_000, max_edges: int = 1_000_000) -> list[tuple[int, int, float]]: ...
def select_within(coordinates: ndarray, references: list[int], candidates: list[int], cutoff: float, include_self: bool = False, max_pair_checks: int = 10_000_000, max_edges: int = 1_000_000) -> list[int]: ...
def nearest_atoms(coordinates: ndarray, references: list[int], candidates: list[int], include_self: bool = False, max_pair_checks: int = 10_000_000) -> list[Optional[tuple[int, float]]]: ...
def aromatic_ring_geometries(mol: Mol, coordinates: ndarray, planarity_tolerance: float) -> list[dict[str, Any]]: ...
def ring_stacking_geometry(coordinates: ndarray, ring_a: list[int], ring_b: list[int], planarity_tolerance: float, max_centroid_distance: float, max_normal_angle_degrees: float, max_lateral_offset: float) -> dict[str, Any]: ...
def rdkit_shape_tanimoto_dist(
    mol1: Mol,
    coords1: list[list[float]],
    mol2: Mol,
    coords2: list[list[float]],
    *,
    grid_spacing: float = 0.5,
    bits_per_point: int = 2,
    vdw_scale: float = 0.8,
    step_size: float = 0.25,
    max_layers: int = -1,
    ignore_hs: bool = True,
) -> float:
    """RDKit ``rdShapeHelpers.ShapeTanimotoDist`` on the given coordinates."""
    ...

def rdkit_shape_protrude_dist(
    mol1: Mol,
    coords1: list[list[float]],
    mol2: Mol,
    coords2: list[list[float]],
    *,
    bits_per_point: int = 2,
    vdw_scale: float = 0.8,
    step_size: float = 0.25,
    max_layers: int = -1,
    ignore_hs: bool = True,
    allow_reordering: bool = True,
) -> float:
    """RDKit ``rdShapeHelpers.ShapeProtrudeDist`` (0.5 A grid, as in RDKit)."""
    ...

def rdkit_shape_tversky_index(
    mol1: Mol,
    coords1: list[list[float]],
    mol2: Mol,
    coords2: list[list[float]],
    alpha: float,
    beta: float,
    *,
    grid_spacing: float = 0.5,
    bits_per_point: int = 2,
    vdw_scale: float = 0.8,
    step_size: float = 0.25,
    max_layers: int = -1,
    ignore_hs: bool = True,
) -> float:
    """RDKit ``rdShapeHelpers.ShapeTverskyIndex`` on the given coordinates."""
    ...

def rdkit_shape_align(
    ref_mol: Mol,
    ref_coords: list[list[float]],
    probe: Mol,
    probe_coords: list[list[float]],
    *,
    use_colors: bool = True,
    opt_param: float = 1.0,
    max_preiters: int = 10,
    max_postiters: int = 30,
) -> tuple[float, float, list[list[float]]]:
    """RDKit ``rdShapeAlign.AlignMol``: (shape Tanimoto, colour Tanimoto, aligned probe coordinates)."""
    ...

def rdkit_shape_score(
    mol1: Mol,
    coords1: list[list[float]],
    mol2: Mol,
    coords2: list[list[float]],
    *,
    use_colors: bool = True,
) -> tuple[float, float]:
    """RDKit ``rdShapeAlign.ScoreMol`` without moving either molecule: (shape, colour) Tanimoto."""
    ...


def find_brics_bonds(mol: Mol) -> list[tuple[tuple[int, int], tuple[str, str]]]:
    """``BRICS.FindBRICSBonds(mol)``: ``((a, b), (label_a, label_b))`` in RDKit's order."""
    ...

def break_brics_bonds(
    mol: Mol, bonds: Optional[Sequence[tuple[tuple[int, int], tuple[str, str]]]] = None
) -> Mol:
    """``BRICS.BreakBRICSBonds``: cut the bonds (default: all BRICS bonds), capped with ``[n*]``."""
    ...

def brics_reaction_smarts() -> list[list[str]]:
    """BRICS reaction SMARTS grouped as ``BRICS.smartsGps``."""
    ...

def recap_reaction_smarts() -> list[str]:
    """The 12 RECAP reaction SMARTS (``Recap.reactionDefs``)."""
    ...

def ipc_exact_coefficients(mol: Mol) -> Optional[list[int]]:
    """Exact integer characteristic-polynomial coefficients behind Ipc (leading first)."""
    ...

def ipc_exact(mol: Mol) -> Optional[tuple[float, float]]:
    """``(Ipc, AvgIpc)`` from the exact integer characteristic polynomial."""
    ...


def point_charge_potential_grid(positions: list[tuple[float, float, float]], charges: list[float], origin: tuple[float, float, float], axes: list[tuple[float, float, float]], shape: tuple[int, int, int], *, epsilon_r: float = 1.0, max_points: int = 1_000_000, max_interactions: int = 100_000_000) -> VolumetricGrid: ...

class ElementInfo:
    @property
    def electron_shells(self) -> tuple[int, int, int, int, int, int, int]: ...
    @property
    def outer_shell_electrons(self) -> int: ...
    @property
    def group_style_valence_electrons(self) -> int: ...
    @property
    def atomic_number(self) -> int: ...
    @property
    def symbol(self) -> str: ...
    @property
    def name(self) -> str: ...
    @property
    def group(self) -> int | None: ...
    @property
    def period(self) -> int: ...
    @property
    def electron_configuration(self) -> str: ...
    @property
    def oxidation_states(self) -> str: ...
    @property
    def standard_state(self) -> str: ...
    @property
    def category(self) -> str: ...
    @property
    def electronegativity(self) -> float | None: ...
    @property
    def atomic_radius_pm(self) -> float | None: ...
    @property
    def ionization_energy_ev(self) -> float | None: ...
    @property
    def electron_affinity_ev(self) -> float | None: ...
    @property
    def melting_point_k(self) -> float | None: ...
    @property
    def boiling_point_k(self) -> float | None: ...
    @property
    def density_g_cm3(self) -> float | None: ...

def element_info(query: str) -> ElementInfo | None: ...
def search_elements(*, period: int | None = ..., group: int | None = ..., block: str | None = ..., category: str | None = ..., min_electronegativity: float | None = ..., ranges: dict[str, tuple[float | None, float | None]] | None = ...) -> list[ElementInfo]: ...
from . import elements as elements

class NuclideLifetime(TypedDict):
    kind: str
    value: str
    unit: str
    uncertainty: str

class NuclideInfo(TypedDict):
    mass_number: int
    mass_da: float | None
    natural_abundance: float | None
    lifetime: NuclideLifetime | None

def nuclide_info(atomic_number: int) -> list[NuclideInfo]:
    """Join RDKit mass and abundance with NUBASE2020 lifetime records."""
    ...

class EnsembleV2Config:
    """Ensemble options. Symmetry-aware pruning fails explicitly when it
    cannot decide a comparison within the search limits. Set
    ``use_symmetric_rmsd_pruning=False`` for fixed-index RMSD, or set
    ``rmsd_threshold=0`` to disable pruning; these change the selection rule.
    """
    def __init__(self, per_conformer: PipelineV2Config, count: int, base_seed: int, rmsd_threshold: float = 0.5, use_symmetric_rmsd_pruning: bool = True, ensemble_timeout_ms: int | None = None, max_symmetry_mappings: int = 10_000, max_symmetry_visits: int = 1_000_000) -> None: ...
    @property
    def count(self) -> int: ...
    @property
    def base_seed(self) -> int: ...
    @property
    def rmsd_threshold(self) -> float: ...
    @property
    def use_symmetric_rmsd_pruning(self) -> bool: ...
    @property
    def ensemble_timeout_ms(self) -> int | None: ...
    @property
    def max_symmetry_mappings(self) -> int: ...
    @property
    def max_symmetry_visits(self) -> int: ...
    @property
    def per_conformer(self) -> PipelineV2Config: ...

def conformer_ensemble_batch_v2(molecules: list[Mol], config: EnsembleV2Config, threads: int = 1) -> list[dict[str, object]]: ...

def conformer_ensemble_smiles_batch_v2(smiles: list[str], config: EnsembleV2Config, threads: int = 1, add_hydrogens: bool = True) -> list[dict[str, object]]: ...

def isotope_catalog(atomic_number: int) -> list[tuple[int, float, float | None]]:
    """Nuclide mass number, mass in Da and natural abundance fraction or None."""
    ...

class TrajectoryAtomSelection:
    """Ordered zero-based indices applied to frames with the same atom order."""
    def __init__(self, atom_count: int, indices: Sequence[int]) -> None: ...
    @property
    def indices(self) -> list[int]: ...
    def project(self, frame: dict[str, Any]) -> dict[str, Any]: ...

class TrajectorySelection:
    @staticmethod
    def from_pdb(text: str, selected_rows: Sequence[int], frame_to_row: Sequence[int], *, allow_metadata_loss: bool = False) -> TrajectorySelection: ...
    def aligned_rmsd(self, reference: dict[str, Any], mobile: dict[str, Any]) -> float: ...
    @property
    def frame_indices(self) -> list[int]: ...
    @property
    def source_rows(self) -> list[int]: ...
    def project(self, frame: dict[str, Any]) -> dict[str, Any]: ...
