/* tslint:disable */
/* eslint-disable */

/**
 * A molecule with properties, conformers, S-groups and source indices that
 * survive every graph edit (including identity renumbering, where RDKit
 * drops molecule properties and S-groups).
 */
export class AnnotatedMolHandle {
    free(): void;
    [Symbol.dispose](): void;
    /**
     * Add a conformer from flat `[x0, y0, z0, x1, ...]` coordinates.
     * Returns its index.
     */
    add_conformer(xyz: Float64Array | number[], is_3d: boolean): number;
    /**
     * Add an S-group from `{"kind", "atoms", "bonds", "parent", "fields"}`
     * (`fields` is `[[key, value], ...]`; a parent must be an earlier
     * S-group). Returns its index.
     */
    add_sgroup_json(sgroup: string): number;
    atom_count(): number;
    atom_properties_json(idx: number): string;
    bond_count(): number;
    bond_properties_json(idx: number): string;
    /**
     * Conformers as `[{"is_3d": bool, "points": [[x, y, z], ...]}, ...]`.
     */
    conformers_json(): string;
    /**
     * Induced sub-graph on `atoms`, in that order.
     */
    extract_atoms(atoms: Uint32Array | number[]): AnnotatedMolHandle;
    /**
     * Read every CDXML molecule; abbreviations become `SUP` S-groups.
     */
    static from_cdxml(text: string): AnnotatedMolHandle[];
    /**
     * Read every FASTA record; the header text becomes `_Name`.
     */
    static from_fasta(text: string, flavor: number): AnnotatedMolHandle[];
    /**
     * Read one MOL block (V2000 or V3000) with S-groups, coordinates and
     * header.
     */
    static from_molblock(text: string, input: number): AnnotatedMolHandle;
    /**
     * Read every SD record; data items become molecule properties.
     */
    static from_sdf(text: string): AnnotatedMolHandle[];
    /**
     * Build the all-atom molecule for a one-letter sequence (RDKit
     * `MolFromSequence` flavors 0-9); atoms carry `pdb:*` properties.
     */
    static from_sequence(sequence: string, flavor: number): AnnotatedMolHandle;
    /**
     * Append `other` as a disjoint fragment. `last_edit_json()` maps
     * `other`'s indices.
     */
    insert_molecule(other: AnnotatedMolHandle): AnnotatedMolHandle;
    /**
     * Index maps of the edit that produced this handle:
     * `{"atom_map": [new | null, ...], "bond_map": [...], "dropped_sgroups": [...]}`,
     * or `null` for a handle not produced by an edit.
     */
    last_edit_json(): string;
    /**
     * The graph as an ordinary molecule handle.
     */
    molecule(): MolHandle;
    /**
     * Wrap a molecule. Every atom and bond gets the source `[input, index]`.
     */
    constructor(mol: MolHandle, input: number);
    /**
     * Molecule properties as `[[key, value], ...]` in insertion order.
     */
    properties_json(): string;
    property(key: string): string | undefined;
    /**
     * Remove atoms and the bonds touching them.
     */
    remove_atoms(atoms: Uint32Array | number[]): AnnotatedMolHandle;
    /**
     * Remove bonds; atoms are untouched.
     */
    remove_bonds(bonds: Uint32Array | number[]): AnnotatedMolHandle;
    /**
     * Reorder atoms with `order[new] = old`.
     */
    renumber_atoms(order: Uint32Array | number[]): AnnotatedMolHandle;
    /**
     * Change atom `idx`'s element, keeping its index and every annotation.
     */
    replace_atom_element(idx: number, symbol: string): AnnotatedMolHandle;
    set_atom_property(idx: number, key: string, value: string): void;
    set_bond_property(idx: number, key: string, value: string): void;
    set_property(key: string, value: string): void;
    /**
     * Index-bearing fields of S-group `sgroup` as JSON
     * `[{"key", "atoms", "bonds", "text"}]` (`null` for a removed atom).
     */
    sgroup_index_fields_json(sgroup: number): string;
    /**
     * S-groups in the same shape `add_sgroup_json` accepts.
     */
    sgroups_json(): string;
    /**
     * `{"atoms": [[input, index] | null, ...], "bonds": [...]}`.
     */
    sources_json(): string;
    /**
     * Write a CDXML document: JSON `{"text", "omitted"}`.
     */
    to_cdxml_json(): string;
    /**
     * Write one FASTA record: JSON `{"text", "omitted"}`.
     */
    to_fasta_json(): string;
    /**
     * Write a MOL block: JSON `{"text", "omitted"}`.
     */
    to_molblock_json(v3000: boolean): string;
    /**
     * One-letter sequence from the residue labels (RDKit `MolToSequence`).
     */
    to_sequence(): string;
}

/**
 * A conformer ensemble: one molecule geometry with multiple 3D coordinate sets.
 *
 * Create with `new(smiles)`, then add conformers with `add_generated_conformer`
 * or `add_minimized_conformer`.  Retrieve coordinates as PDB strings via
 * `get_conformer_pdb(idx)`.  Compare conformers with `conformer_rmsd`.
 */
export class ConformerHandle {
    free(): void;
    [Symbol.dispose](): void;
    /**
     * Generate a new 3D conformer using distance-geometry and add it to the ensemble.
     *
     * Returns the index of the newly added conformer.
     */
    add_generated_conformer(): number;
    /**
     * Generate a new 3D conformer, run force-field minimization, and add it.
     *
     * Returns the index of the newly added conformer.
     */
    add_minimized_conformer(): number;
    /**
     * Cluster conformers by Kabsch-aligned RMSD and return a JSON object
     * describing which conformers to keep.
     *
     * Uses greedy leader-linkage: conformers are visited in index order; each
     * is compared against existing cluster representatives. If the RMSD to any
     * representative is < `rms_threshold`, the conformer is discarded; otherwise
     * it starts a new cluster and is kept.
     *
     * Returns `{"kept_indices":[0,3,7,...],"removed_count":5}` on success.
     */
    cluster_conformers_json(rms_threshold: number): string;
    /**
     * Number of conformers currently stored.
     */
    conformer_count(): number;
    /**
     * Kabsch-aligned RMSD (Å) between conformers `a` and `b`.
     *
     * Returns `NaN` if either index is out of range.
     */
    conformer_rmsd(a: number, b: number): number;
    /**
     * Un-aligned (translation + rotation NOT removed) RMSD (Å) between conformers `a` and `b`.
     *
     * Returns `NaN` if either index is out of range.
     */
    conformer_rmsd_no_align(a: number, b: number): number;
    /**
     * Return conformer `idx` as a PDB string, or `null` if `idx` is out of range.
     */
    get_conformer_pdb(idx: number): string | undefined;
    /**
     * The ensemble's molecule as a `MolHandle`.
     */
    mol(): MolHandle;
    /**
     * Create a new empty ensemble for the molecule given by `smiles`.
     *
     * Returns a JS error on SMILES parse failure.
     */
    constructor(smiles: string);
    /**
     * Remove conformer `idx` and return `true`, or `false` if `idx` is out of range.
     */
    remove_conformer(idx: number): boolean;
}

/**
 * Style options for [`MolHandle::depict_svg_opts`].
 *
 * Construct with `new DepictOptions()`, then call setters:
 * ```js
 * const opts = new DepictOptions();
 * opts.set_background("transparent");
 * opts.set_dark(true);
 * opts.set_width(240);
 * opts.set_height(240);
 * ```
 */
export class DepictOptions {
    free(): void;
    [Symbol.dispose](): void;
    /**
     * Remove all element and per-atom label color overrides.
     */
    clear_label_colors(): void;
    constructor();
    /**
     * Set a per-atom color override (CSS color string).  Calling multiple times
     * for the same `idx` uses the last value.  The atom is highlighted even if
     * not in `set_highlight_atoms`.
     */
    set_atom_color(idx: number, color: string): void;
    set_atom_ids(v: boolean): void;
    /**
     * Set the label text color of one atom (CSS color). Takes precedence over
     * `set_element_label_color` and the default palette; unlike
     * `set_atom_color` it does not highlight the atom. Last call wins.
     */
    set_atom_label_color(idx: number, color: string): void;
    set_background(bg: string): void;
    set_dark(dark: boolean): void;
    /**
     * Set the atom-label text color for every atom of `atomic_number`
     * (CSS color). Only the label fill changes: no highlight is added and
     * bond/highlight colors are untouched. Overridden by `set_atom_label_color`.
     */
    set_element_label_color(atomic_number: number, color: string): void;
    set_height(h: number): void;
    set_highlight_atoms(atoms: Uint32Array | number[]): void;
    set_highlight_bonds(bonds: Uint32Array | number[]): void;
    set_highlight_color(color: string): void;
    set_kekulize(v: boolean): void;
    set_padding(p: number): void;
    set_show_atom_indices(v: boolean): void;
    set_width(w: number): void;
    /**
     * Apply an accessible label palette preset: `"light"` (checked at
     * >= 4.5:1 on `#FFFFFF`) or `"dark"` (checked on `#0E2231`). Replaces
     * any element label colors set before; per-atom label colors still win.
     * Returns `false` (and changes nothing) for any other name. Contrast on
     * other backgrounds is the caller's responsibility.
     */
    use_accessible_label_palette(theme: string): boolean;
}

export class MhfpLshHandle {
    free(): void;
    [Symbol.dispose](): void;
    /**
     * Add a molecule by SMILES; returns its 0-based index in the index.
     */
    add_smiles(smiles: string): number;
    /**
     * True if the index contains no molecules.
     */
    is_empty(): boolean;
    /**
     * Number of molecules in the index.
     */
    len(): number;
    /**
     * Create a new LSH index for MHFP fingerprints with `num_hashes` hash lanes.
     * Default band decomposition: 16 bands × (num_hashes / 16) rows.
     * `num_hashes` must be a multiple of 16 (e.g. 128).
     */
    constructor(num_hashes: number);
    /**
     * Query by SMILES for all entries with similarity ≥ threshold.
     *
     * Returns a JSON array `[{"index":N,"similarity":0.xxx},...]` sorted by
     * descending similarity.  Empty array `[]` when nothing qualifies.
     */
    query_json(query_smiles: string, threshold: number): string;
}

/**
 * A handle to a parsed molecule.  Owns the molecule behind an `Rc` so that
 * it can be cheaply cloned on the JS side without copying atom/bond data.
 */
export class MolHandle {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    /**
     * Non-standard InChI-like string (pure-Rust, starts with `InChI=1/`); not
     * IUPAC standard InChI.
     */
    approximate_inchi(): string;
    /**
     * Non-standard InChIKey-shaped identifier (second block ends in `NA`); not
     * a standard IUPAC InChIKey.
     */
    approximate_inchikey(): string;
    /**
     * Number of aromatic rings (all ring atoms aromatic).
     */
    aromatic_ring_count(): number;
    /**
     * Assign CIP (R/S/E/Z) stereocenters and return JSON.
     *
     * Format: `{"centers":[{"atom":0,"code":"R"},{"atom":3,"code":"E"}]}`
     */
    assign_cip_json(): string;
    /**
     * Number of heavy atoms (explicit atoms in the graph; does not count implicit H).
     */
    atom_count(): number;
    /**
     * Index-aligned pseudoatom labels as stable JSON.
     *
     * Real atoms are `null`; wildcard entries are objects with `kind`,
     * `label`, and nullable `r_group_number` fields. A drawn element list has
     * kind `element_list` and a label such as `[C,N]` or `[!C,N]`; the `G`
     * label has kind `any_group`.
     */
    atom_pseudo_labels_json(): string;
    /**
     * Returns true when TPSA < 90 Å², MW < 400, HBD ≤ 3.
     */
    bbb_passes(): boolean;
    /**
     * Clark (2000) blood-brain barrier logBB score.
     * logBB > −1.0 = likely CNS penetrant.
     */
    bbb_score(): number;
    /**
     * Bertz complexity index (BertzCT).
     */
    bertz_ct(): number;
    /**
     * Number of bonds.
     */
    bond_count(): number;
    /**
     * Returns `true` if the molecule has no Brenk structural alerts.
     *
     * This uses the same conservative core contract as the Rust, Python, and
     * MCP bindings: an alert-search budget exhaustion is not reported as a
     * clean pass.
     */
    brenk_passes(): boolean;
    /**
     * Palm (1997) Caco-2 intestinal permeability (logPCaco2).
     * > −5.5 = high permeability.
     */
    caco2_permeability(): number;
    /**
     * Canonical SMILES string.
     */
    canonical_smiles(): string;
    /**
     * Kier–Hall χ0 molecular connectivity index.
     */
    chi0(): number;
    /**
     * Kier–Hall χ0v valence-weighted connectivity index.
     */
    chi0v(): number;
    /**
     * Kier–Hall χ1 molecular connectivity index.
     */
    chi1(): number;
    /**
     * Kier–Hall χ1v valence-weighted connectivity index.
     */
    chi1v(): number;
    /**
     * Kier–Hall χ2 molecular connectivity index.
     */
    chi2(): number;
    /**
     * Kier–Hall χ2v valence-weighted connectivity index.
     */
    chi2v(): number;
    /**
     * Kier–Hall χ3 molecular connectivity index.
     */
    chi3(): number;
    /**
     * Kier–Hall χ3v valence-weighted connectivity index.
     */
    chi3v(): number;
    /**
     * Kier–Hall χ4 molecular connectivity index.
     */
    chi4(): number;
    /**
     * Kier–Hall χ4v valence-weighted connectivity index.
     */
    chi4v(): number;
    /**
     * Embed `candidates` RDKit-compatible ETKDGv3 conformers, minimize them
     * with MMFF94 (UFF when MMFF94 cannot type the molecule) and return at
     * most `max_conformers` distinct low-energy ones as JSON
     * `{conformers: [{coordinates, energy, converged, candidateIndex}],
     * embedded, forceField}`. Converged conformers come first by increasing
     * energy; one within `rms_threshold` Å (symmetry-aware heavy-atom RMSD)
     * of a kept conformer is skipped. `forceField` is `NOT_EVALUATED` when
     * no candidate embeds. Call on an explicit-hydrogen molecule.
     * At most 512 atoms, 200 candidates and 10,000 iterations.
     * Returns an error if neither force field has parameters for every atom.
     */
    compact_conformer_ensemble_json(max_conformers: number, candidates: number, rms_threshold: number, random_seed: number, max_iters: number): string;
    /**
     * Keep the ordinary compact result as a prefix, then fill spare slots
     * using `fill_rms_threshold` against all retained conformers. The JSON
     * field `primaryCount` identifies the prefix; the suffix only meets the
     * smaller threshold. This does not certify stereochemistry or pose quality.
     */
    compact_conformer_ensemble_with_fill_json(max_conformers: number, candidates: number, rms_threshold: number, fill_rms_threshold: number, random_seed: number, max_iters: number): string;
    /**
     * CYP3A4 metabolic inhibition risk score (0.0–1.0).
     */
    cyp3a4_inhibition_risk(): number;
    /**
     * 2D PNG depiction — not available in the WASM build (PNG stack disabled to reduce bundle size).
     * Use `depict_svg()` in browser contexts; rasterize client-side if needed.
     */
    depict_png(): Uint8Array;
    /**
     * 2D SVG depiction of the molecule (CPK coloring).
     */
    depict_svg(): string;
    /**
     * 2D SVG depiction with style options.
     */
    depict_svg_opts(opts: DepictOptions): string;
    /**
     * Returns `true` if the molecule passes Egan's absorption criteria
     * (TPSA ≤ 131.6 Å² and LogP ≤ 5.88).
     */
    egan_passes(): boolean;
    /**
     * Sequential Gaussian ETDG (ETversion 4) without basic knowledge.
     * This is not the all-in-one ETKDGv4 preset. Call on an explicit-H
     * molecule; at most 512 atoms are accepted.
     */
    etdg_v4_sequential_json(random_seed: number, max_iterations: number, use_small_ring_torsions: boolean, use_macrocycle_torsions: boolean): string;
    /**
     * Sequential version-4 Gaussian embedding with independent experimental
     * torsion and basic-knowledge options. This is not all-in-one ETKDGv4.
     */
    etdg_v4_sequential_with_options_json(random_seed: number, max_iterations: number, use_exp_torsion_angle_prefs: boolean, use_basic_knowledge: boolean, use_small_ring_torsions: boolean, use_macrocycle_torsions: boolean): string;
    /**
     * Bounded corrected-gradient embedding with heuristic bond, heavy-contact
     * and declared-stereo screens. JSON contains coordinates/seed or null
     * and separate rejection counts. This is not a chemical-quality proof.
     */
    etkdg_embed_corrected_checked_json(random_seed: number, max_iterations: number, et_version: number, max_seeds: number): string;
    /**
     * Seeded ETKDGv3 coordinates using the exact sixth-order torsion
     * gradient tracked by RDKit issue #8715. At most 512 atoms are accepted.
     * RDKit 2026.09.2 and later include the same mathematical fix. Rounding
     * can make results differ from `rdkit_embed_json` even without a
     * sixth-order term.
     * Near-collinear inversion terms use a numerically stable gradient.
     */
    etkdg_embed_corrected_json(random_seed: number, max_iterations: number): string;
    /**
     * Experimental corrected embedding with widened fused beta-lactam
     * nitrogen bounds. Requires one component; not a geometry guarantee.
     */
    etkdg_embed_corrected_relaxed_ring_nitrogen_json(random_seed: number, max_iterations: number, et_version: number): string;
    /**
     * Bounded corrected-gradient retries. Returns JSON `null` on exhaustion,
     * otherwise `{coords, seed, attempts}`. Each seed may consume a complete
     * embedding budget; returned coordinates need not match the first seed.
     */
    etkdg_embed_corrected_retry_json(random_seed: number, max_iterations: number, et_version: number, max_seeds: number): string;
    /**
     * Corrected cosine and near-collinear inversion gradients. Version 4
     * uses sequential Gaussian torsions, not the all-in-one preset.
     */
    etkdg_embed_corrected_version_json(random_seed: number, max_iterations: number, et_version: number): string;
    /**
     * Search seeded ETKDG/MMFF94 conformers with bounded torsion moves.
     * Call on an explicit-hydrogen molecule. `candidate_confs` must be at
     * least `num_confs` and at most 64; at most 512 atoms are accepted.
     * Both iteration limits must be at most 1,000,000.
     *
     * Set `gradient_tolerance` to a finite, nonnegative maximum MMFF
     * gradient component in kcal/mol/Å to recheck apparent convergence.
     * Omit it for the unchecked profile. The checked profile rejects
     * enhanced stereo groups. This is not a geometry or stereo guarantee.
     *
     * Returns JSON objects with `status`, `energy` (null when non-finite),
     * and `coords` in molecule atom order. Status 0 means converged; status 1
     * means unfinished. The lowest-energy result may still be unfinished.
     * This synchronous calculation can be run in a Web Worker.
     */
    etkdg_mmff_torsion_search_json(num_confs: number, candidate_confs: number, random_seed: number, max_iterations: number, max_mmff_iters: number, gradient_tolerance?: number | null): string;
    /**
     * Experimental v4 with fused distance interpolation. It can produce
     * different conformers from `etkdg_v4_aio_embed_json`; the pinned native
     * RDKit macOS arm64 wheel uses fused interpolation. Other platforms and
     * general conformer quality remain unverified. One explicit-H fragment,
     * at most 512 atoms, and one conformer are supported.
     */
    etkdg_v4_aio_embed_fused_json(random_seed: number, max_iterations: number, corrected_gradient: boolean): string;
    /**
     * Experimental seeded ETKDGv4 all-in-one coordinates as JSON. Call on
     * an explicit-hydrogen, single-fragment molecule (at most 512 atoms).
     * Coordinates and success may vary by platform. This does not support
     * coordinate maps, internal constraints or multiple conformers.
     */
    etkdg_v4_aio_embed_json(random_seed: number, max_iterations: number, corrected_gradient: boolean): string;
    /**
     * JSON array of results in seed order. Each entry is coordinates or null
     * when that seed exhausts its attempts. At most 64 nonnegative i32 seeds
     * and 512 atoms are supported; no ranking or RMS pruning is performed.
     */
    etkdg_v4_aio_embed_seeds_json(seeds_json: string, max_iterations: number, corrected_gradient: boolean, fused_distances: boolean): string;
    /**
     * Generate and stereo-check MMFF94-optimized explicit-seed conformers.
     * `best_index` selects a converged finite-energy entry or is null. At
     * most 64 seeds, 512 atoms, and 10,000 MMFF iterations are supported.
     * Enhanced, allene and other unsupported stereochemistry is rejected.
     */
    etkdg_v4_aio_embed_seeds_mmff_checked_json(seeds_json: string, max_iterations: number, max_mmff_iters: number, repair_mmff_iters: number, corrected_gradient: boolean, fused_distances: boolean): string;
    /**
     * Embed and optimize, then continue only unfinished MMFF minima from their
     * saved coordinates. Returns initial/final reports and attempted/accepted
     * seed indices. No embedding is repeated. Each iteration budget is capped
     * at 10,000; no experimental-pose guarantee is implied.
     */
    etkdg_v4_aio_embed_seeds_mmff_continued_json(seeds_json: string, max_iterations: number, max_mmff_iters: number, continuation_mmff_iters: number, repair_mmff_iters: number, corrected_gradient: boolean, fused_distances: boolean): string;
    /**
     * Monoisotopic (exact) mass.
     */
    exact_mass(): number;
    /**
     * Sum of formal charges.
     */
    formal_charge_sum(): number;
    /**
     * Molecular formula string (Hill notation: C first, H second, then alphabetical).
     */
    formula(): string;
    /**
     * Total formula with explicit isotope labels, hydrogens and net charge.
     * D/T use [2H]/[3H]; maps/stereo and isotope locations are not encoded.
     */
    formula_with_isotopes(): string;
    /**
     * Fraction of sp3 carbons (Fsp3).
     */
    fsp3(): number;
    /**
     * Returns `true` if the molecule passes Ghose's drug-likeness filter
     * (MW 160–480, LogP −0.4–5.6, HeavyAtoms 20–70, MR 40–130).
     */
    ghose_passes(): boolean;
    /**
     * Number of hydrogen bond acceptors (Lipinski: all N and O atoms).
     */
    hba_count(): number;
    /**
     * Number of hydrogen bond donors (N-H or O-H groups).
     */
    hbd_count(): number;
    /**
     * Number of non-hydrogen heavy atoms.
     */
    heavy_atom_count(): number;
    /**
     * hERG cardiac toxicity risk score (0.0–1.0).
     */
    herg_risk_score(): number;
    /**
     * Approximate neutral isotope distribution as JSON. Coordinates are not
     * involved; `bin_width_da` and the three limits have the same meaning as
     * the Rust API. Probability accounting is an estimate, not a certified
     * per-peak bound. Browser work is capped at 10,000 retained peaks,
     * 100,000 intermediate products and 5,000,000 interactions.
     */
    isotope_distribution_approximate_json(bin_width_da: number, max_discarded_probability: number, max_peaks: number, max_intermediate_peaks: number, max_interactions: number): string;
    /**
     * Bounded approximate isotope peaks using NUBASE2020 masses.
     */
    isotope_distribution_approximate_nubase2020_json(bin_width_da: number, max_discarded_probability: number, max_peaks: number, max_intermediate_peaks: number, max_interactions: number): string;
    /**
     * Neutral isotope distribution as JSON without fixed-decimal rounding.
     *
     * Returns `[{"mass":100.0,"abundance":0.9},...]` sorted by mass.
     * `resolution` is the peak-merging threshold in Da. Output exceeding
     * the WASM byte limit is rejected.
     */
    isotope_distribution_json(resolution: number): string;
    /**
     * Neutral isotope peaks using NUBASE2020 masses and RDKit abundances.
     * Each JSON object has `mass` (u) and normalized `abundance` fields.
     */
    isotope_distribution_nubase2020_json(resolution: number): string;
    /**
     * Generate IUPAC systematic name for the molecule.
     *
     * Returns the name string on success, or an empty string when the
     * structure is outside the supported naming scope (complex polycyclics,
     * multi-functional groups, etc.).
     */
    iupac_name(): string;
    /**
     * IUPAC name with CIP stereo descriptors: `(R)-butan-2-ol`,
     * `(E)-but-2-ene`, `(2R,3S)-3-methylpentan-2-ol`.
     *
     * Returns an empty string when the structure is outside the naming
     * scope or a stereo descriptor cannot be given a locant.
     */
    iupac_name_stereo(): string;
    /**
     * Hall–Kier κ1 shape index.
     */
    kappa1(): number;
    /**
     * Hall–Kier κ2 shape index.
     */
    kappa2(): number;
    /**
     * Hall–Kier κ3 shape index.
     */
    kappa3(): number;
    /**
     * Labute approximate surface area (Å²).
     */
    labute_asa(): number;
    /**
     * Returns `true` if the molecule satisfies Lipinski's Rule of Five.
     */
    lipinski_passes(): boolean;
    /**
     * LogD (distribution coefficient) at a specific pH.
     *
     * Accounts for ionization state: neutral molecules return LogP unchanged,
     * ionizable molecules are adjusted by log(neutral_fraction).
     */
    logd_at_ph(ph: number): number;
    /**
     * LogD profile across a pH range as JSON.
     *
     * Returns `[{"ph":0.0,"logd":2.5}, ...]` with `steps` evenly-spaced pH points.
     */
    logd_profile_json(ph_start: number, ph_end: number, steps: number): string;
    /**
     * Crippen–Wildman octanol/water partition coefficient (LogP).
     */
    logp_crippen(): number;
    /**
     * Maximum EState index across all heavy atoms.
     */
    max_estate(): number;
    /**
     * Minimum EState index across all heavy atoms.
     */
    min_estate(): number;
    /**
     * Wildman–Crippen molar refractivity (MR).
     */
    molar_refractivity(): number;
    /**
     * Average molecular weight (Da).
     */
    molecular_weight(): number;
    /**
     * Morgan count fingerprint as a JSON object string (`{"<hash>": count, …}`).
     *
     * `radius` controls the ECFP radius (2 = ECFP4-equivalent).
     */
    morgan_fp_counts_json(radius: number): string;
    /**
     * Number of non-aromatic rings containing at least one heteroatom.
     */
    num_aliphatic_heterocycles(): number;
    /**
     * Count of aliphatic (non-aromatic) rings in the SSSR.
     */
    num_aliphatic_rings(): number;
    /**
     * Number of aromatic rings containing at least one heteroatom (N, O, S, …).
     */
    num_aromatic_heterocycles(): number;
    /**
     * Number of bridgehead atoms (shared by ≥2 rings with ≥3 ring bonds).
     */
    num_bridgehead_atoms(): number;
    /**
     * Number of heteroatoms (non-C, non-H heavy atoms).
     */
    num_heteroatoms(): number;
    /**
     * Number of rings using RDKit's symmetrized-SSSR semantics.
     */
    num_rings(): number;
    /**
     * Number of fully saturated rings containing at least one heteroatom.
     */
    num_saturated_heterocycles(): number;
    /**
     * Count of fully saturated rings in the SSSR.
     */
    num_saturated_rings(): number;
    /**
     * Number of spiro atoms (sole shared atom between exactly 2 rings).
     */
    num_spiro_atoms(): number;
    /**
     * Number of assigned stereocenters (R/S).
     */
    num_stereocenters(): number;
    /**
     * Count of tetrahedral stereocenters with unspecified configuration.
     */
    num_unspecified_stereocenters(): number;
    /**
     * MMFF minimization with tetrahedral/E-Z checks of atom-ordered conformers.
     * Enhanced, allene and other non-tetrahedral stereo are rejected.
     * Returns named outcomes; an output is not necessarily a converged minimum.
     */
    optimize_embedded_mmff_checked_report_json(conformers_json: string, max_mmff_iters: number, repair_mmff_iters: number): string;
    /**
     * Returns `true` if the molecule has no PAINS structural alerts.
     */
    pains_passes(): boolean;
    /**
     * Generate a schema-1 versioned 2D pharmacophore fingerprint record.
     * The layout is explicit: use 1 for legacy fingerprints or 2 for the
     * current layout. JSON is compatible with Python's record `to_dict()`.
     */
    pharmacophore_record_2d_json(layout_version: number): string;
    /**
     * Generate a schema-1 versioned 3D pharmacophore record from finite
     * coordinates in zero-based molecule atom order. The layout is explicit.
     */
    pharmacophore_record_3d_json(coords_json: string, layout_version: number): string;
    /**
     * Most acidic pKa in the molecule, or NaN if no acidic site.
     */
    pka_acid_value(): number;
    /**
     * Most basic pKa in the molecule, or NaN if no basic site.
     */
    pka_base_value(): number;
    /**
     * Preset for poses close to crystal structures: 50 ETKDGv3 candidates,
     * MMFF94 with a distance-dependent dielectric (ε = 4), at most 10
     * conformers 1 Å apart. Same JSON as `compact_conformer_ensemble_json`.
     * Opt-in; the other functions keep RDKit-compatible defaults.
     */
    pose_accuracy_conformers_json(random_seed: number): string;
    /**
     * Atom indices of potential tetrahedral stereocenters.
     */
    potential_stereocenter_indices(): Uint32Array;
    /**
     * Quantitative Estimate of Drug-likeness (QED); range [0, 1].
     */
    qed(): number;
    /**
     * Randić connectivity index (χ₀).
     *
     * χ₀ = Σ 1/√(d_i × d_j) over all bonds, where d is heavy-atom degree.
     */
    randic_index(): number;
    /**
     * RDKit `AlignMol` result JSON. Coordinates and optional atom map and
     * weights use zero-based molecule atom order.
     */
    rdkit_align_json(probe_coords_json: string, reference_coords_json: string, atom_map_json: string | null | undefined, weights_json: string | null | undefined, reflect: boolean, max_iterations: number): string;
    /**
     * RDKit `GetAllConformerBestRMS` as a JSON number array in
     * `(1,0), (2,0), (2,1), ...` order. Atom mappings are computed once for
     * the entire batch.
     */
    rdkit_all_conformer_best_rms_json(conformers_json: string, max_matches: number, symmetrize: boolean, weights_json?: string | null): string;
    /**
     * RDKit 2026.09.1 `GetAllConformerBestRMSToRef` as a JSON number array
     * in reference-major order. Atom mappings are computed once for the
     * entire Cartesian product.
     */
    rdkit_all_conformer_best_rms_to_reference_json(reference: MolHandle, probe_conformers_json: string, reference_conformers_json: string, max_matches: number, symmetrize: boolean, weights_json?: string | null): string;
    /**
     * RDKit `GetBestAlignmentTransform` as JSON, bounded by `max_matches`.
     */
    rdkit_best_alignment_json(probe_coords_json: string, reference_coords_json: string, max_matches: number, symmetrize: boolean, weights_json?: string | null): string;
    /**
     * RDKit `GetBestRMS`, bounded by `max_matches <= 1_000_000`.
     */
    rdkit_best_rms(probe_coords_json: string, reference_coords_json: string, max_matches: number, symmetrize: boolean, weights_json?: string | null): number;
    /**
     * RDKit distance-geometry bounds matrix JSON. Row and column `i`
     * refer to zero-based molecule atom `i`; upper bounds are above the
     * diagonal and lower bounds below it. At most 512 atoms are accepted.
     */
    rdkit_bounds_matrix_json(set15bounds: boolean, do_triangle_smoothing: boolean, use_macrocycle_14_config: boolean): string;
    /**
     * Distance-geometry bounds with user bond-length, angle and torsion
     * constraints injected before triangle smoothing.
     *
     * `constraintsJson` contains optional camelCase arrays `bondLengths`,
     * `bondAngles`, and `torsions`; atom indices are zero based. Lengths use
     * angstrom and angles use degrees.
     */
    rdkit_bounds_matrix_with_constraints_json(constraints_json: string, set15bounds: boolean, do_triangle_smoothing: boolean, use_macrocycle_14_config: boolean): string;
    /**
     * RDKit `CalcRMS`, bounded by `max_matches <= 1_000_000`.
     */
    rdkit_calc_rms(probe_coords_json: string, reference_coords_json: string, max_matches: number, symmetrize: boolean, weights_json?: string | null): number;
    /**
     * Chiral centres as `[[atomIndex,"R"|"S"|"?"], ...]` JSON.
     */
    rdkit_chiral_centers_json(include_unassigned: boolean): string;
    /**
     * `AllChem.ConstrainedEmbed(mh, core, useTethers, randomseed=…)` with
     * the core given as `coord_map_json` (`[[atom, [x, y, z]], ...]`).
     * Returns `{"coordinates": [...], "rms": EmbedRMS}`. Refuses molecules
     * with atoms that lack UFF parameters.
     */
    rdkit_constrained_embed_json(coord_map_json: string, random_seed: number, use_tethers: boolean): string;
    /**
     * RDKit-compatible CXSMARTS.
     */
    rdkit_cx_smarts(): string;
    /**
     * Checked 3D matrix in prepared RDKit atom order. JSON has one [x,y,z]
     * row per prepared atom; malformed/nonfinite/unrepresentable input refuses.
     */
    rdkit_distance_matrix_3d_checked_json(coords_json: string, use_atom_wts: boolean): string;
    /**
     * Seeded RDKit ETKDGv3 coordinates as JSON. Call on an
     * explicit-hydrogen molecule. At most 512 atoms are accepted.
     */
    rdkit_embed_json(random_seed: number, max_iterations: number): string;
    /**
     * `AllChem.EmbedMultipleConfs(mh, numConfs, randomSeed=…,
     * pruneRmsThresh=…, coordMap=…)`: seeded ETKDGv3 conformers as JSON
     * (failed attempts omitted). `prune_rms_thresh <= 0` keeps all;
     * otherwise conformers within that heavy-atom RMSD of an earlier kept
     * one are dropped, with symmetry-aware matching when `use_symmetry`.
     * `coord_map_json` (`[[atom, [x, y, z]], ...]`) is optional. At most 256
     * conformers.
     */
    rdkit_embed_multiple_confs_json(num_confs: number, random_seed: number, prune_rms_thresh: number, use_symmetry: boolean, coord_map_json?: string | null): string;
    /**
     * Like `rdkit_embed_with_constraints_json`, selecting ETversion 1, 2,
     * or sequential Gaussian version 4. The constraints are soft bounds,
     * not guaranteed final distances.
     */
    rdkit_embed_with_constraints_and_version_json(constraints_json: string, random_seed: number, max_iterations: number, et_version: number): string;
    /**
     * Seeded ETKDG embedding using constraints injected before triangle
     * smoothing. Returns one `[x,y,z]` row per atom as JSON.
     */
    rdkit_embed_with_constraints_json(constraints_json: string, random_seed: number, max_iterations: number): string;
    /**
     * `AllChem.EmbedMolecule(mh, coordMap=…, randomSeed=…)`: seeded ETKDGv3
     * coordinates in which the mapped atoms keep their pairwise distances.
     * `coord_map_json` is `[[atom, [x, y, z]], ...]`. The result is not
     * superimposed on the map (see `rdkit_constrained_embed_json`). Call on
     * an explicit-hydrogen, single-fragment molecule (at most 512 atoms).
     */
    rdkit_embed_with_coord_map_json(coord_map_json: string, random_seed: number, max_iterations: number): string;
    /**
     * Seeded coordinates with independent experimental-torsion and basic
     * knowledge switches. Set (true, false) for plain ETDG. Call on an
     * explicit-hydrogen molecule. At most 512 atoms are accepted.
     */
    rdkit_embed_with_torsion_options_json(random_seed: number, max_iterations: number, use_exp_torsion_angle_prefs: boolean, use_basic_knowledge: boolean): string;
    /**
     * RDKit-compatible MMFF94/MMFF94s/UFF energy and minimization with
     * restraints (`MMFFAddDistanceConstraint`, `…AngleConstraint`,
     * `…TorsionConstraint`, `…PositionConstraint`, fixed points), the WASM
     * form of Python's `MolecularForceField`.
     *
     * `spec_json` is `{"force_field": "MMFF94"|"MMFF94s"|"UFF",
     * "max_iters": 200, "non_bonded_thresh": 100, "vdw_thresh": 10,
     * "ignore_interfrag_interactions": true, "restraints": [...]}` (all
     * optional). Restraints, in RDKit's argument order and units (Å,
     * degrees, kcal/mol):
     * `{"kind": "fixed", "atom": i}`,
     * `{"kind": "distance", "atoms": [i, j], "relative": false, "min", "max", "force_constant"}`,
     * `{"kind": "angle", "atoms": [i, j, k], …}`,
     * `{"kind": "torsion", "atoms": [i, j, k, l], …}`,
     * `{"kind": "position", "atom": i, "max_displacement", "force_constant"}`.
     * Relative bounds and position restraints use the input coordinates.
     * Returns `{"status", "energy", "coordinates"}`; `max_iters` 0 only
     * evaluates the energy. UFF refuses atoms without parameters.
     */
    rdkit_force_field_optimize_json(coords_json: string, spec_json: string): string;
    /**
     * RDKit-compatible MMFF94 energy (`nonBondedThresh = 100`,
     * `ignoreInterfragInteractions = true`) at `coords_json`, a JSON array of
     * `[x, y, z]` in atom order. `variant` is `"MMFF94"` or `"MMFF94s"`.
     */
    rdkit_mmff_energy(coords_json: string, variant: string): number;
    /**
     * RDKit-compatible `MMFFOptimizeMolecule(maxIters = max_iters)` from
     * `coords_json`; returns JSON `{status, energy, coordinates}` with
     * RDKit's status (0 converged, 1 more iterations needed).
     */
    rdkit_mmff_optimize_json(coords_json: string, max_iters: number, variant: string): string;
    /**
     * RDKit MolHash by case-insensitive function name.
     */
    rdkit_mol_hash(_function: string, use_cx_smiles: boolean): string;
    /**
     * RDKit Morgan folded bitInfo as `{bit:[[atomIndex,radius],...]}` JSON.
     */
    rdkit_morgan_bit_info_json(radius: number, n_bits: number, include_chirality: boolean): string;
    /**
     * RDKit-compatible Murcko scaffold SMILES.
     */
    rdkit_murcko_scaffold(): string;
    /**
     * Copy the molecule with RDKit's SMILES reader conventions, including
     * its stereo tags and hydrogen suppression. Throws when conversion
     * cannot represent the input.
     */
    rdkit_parsed(): MolHandle;
    /**
     * RDKit-compatible PDB block. Optional coordinates are a JSON array in
     * zero-based molecule atom order; omit them to write zero coordinates.
     */
    rdkit_pdb_block(coords_json?: string | null): string;
    /**
     * Indices of the conformers RDKit keeps for `pruneRmsThresh =
     * threshold` (heavy-atom RMSD, in input order), as JSON. Each
     * conformer has one `[x, y, z]` row per atom. At most 256 conformers.
     */
    rdkit_prune_conformers_by_rms_json(conformers_json: string, threshold: number, use_symmetry: boolean): string;
    /**
     * RDKit-compatible SMARTS in input atom order.
     */
    rdkit_smarts(isomeric: boolean, rooted_at_atom?: number | null): string;
    /**
     * Canonical SMILES exactly as RDKit 2026.03.1 writes it
     * (`Chem.MolToSmiles(Chem.MolFromSmiles(s))` for a molecule parsed
     * from the SMILES `s`). Throws instead of returning a string for
     * inputs the RDKit port does not model or that RDKit's sanitization
     * rejects; `canonical_smiles` is unchanged.
     */
    rdkit_smiles(): string;
    /**
     * Number of default RDKit stereoisomers as a decimal string (u128-safe).
     */
    rdkit_stereoisomer_count(): string;
    /**
     * Sorted RDKit stereoisomer SMILES JSON. `max_isomers` is required and
     * must be between 1 and 4096 so browser work remains bounded.
     */
    rdkit_stereoisomer_smiles_json(max_isomers: number): string;
    /**
     * Optimize explicit-H UFF and report both cached and returned-position energy.
     * `status == 0` is not a certificate of a small final gradient or a minimum.
     * The gradient is raw kcal/mol/Å, evaluated in the initial-coordinate field.
     * Accepts at most 512 atoms, 10,000 iterations and 100,000 JSON bytes.
     */
    rdkit_uff_optimize_report_json(coords_json: string, max_iters: number, vdw_thresh: number, ignore_interfrag_interactions: boolean): string;
    /**
     * Returns `true` if the molecule passes the REOS (Rapid Elimination Of Swill) filter.
     */
    reos_passes(): boolean;
    /**
     * Total number of rings (SSSR count).
     */
    ring_count(): number;
    /**
     * Number of rotatable bonds.
     */
    rotatable_bond_count(): number;
    /**
     * Return input indices in ascending-energy order, pruning aligned RMS
     * duplicates. The caller must supply stereo-checked, converged conformers
     * and comparable energies. At most 64 conformers are accepted.
     */
    select_energy_ranked_diverse_json(conformers_json: string, energies_json: string, max_conformers: number, rmsd_threshold: number, use_symmetry: boolean): string;
    /**
     * Checked rooted SMILES as {smiles, atom_order}; order maps parsed to original indices.
     * Limited to 256 atoms and verified ordinary tetrahedral frames; see the Rust API.
     */
    smiles_rooted_checked_json(rooted_at_atom: number): string;
    /**
     * Sum of EState indices over all heavy atoms.
     */
    sum_estate(): number;
    /**
     * @deprecated Not standard InChI. Use `to_standard_inchi`, or
     * `approximate_inchi` for the same value under its new name.
     */
    to_inchi(): string;
    /**
     * @deprecated Not a standard InChIKey. Use `to_standard_inchikey`, or
     * `approximate_inchikey` for the same value under its new name.
     */
    to_inchikey(): string;
    /**
     * Standard IUPAC InChI (`InChI=1S/...`) from the bundled IUPAC InChI
     * library 1.07.5, the same output as the native builds. Throws when the
     * library refuses the molecule. Needs the `standard-inchi` feature (on in
     * the published npm package).
     */
    to_standard_inchi(): string;
    /**
     * Standard IUPAC InChIKey (`XXXXXXXXXXXXXX-XXXXXXXXSA-N`) of
     * [`Self::to_standard_inchi`]. Throws when the library refuses the molecule.
     */
    to_standard_inchikey(): string;
    /**
     * Topological polar surface area (Å²): the N and O contributions, like
     * RDKit's default.
     */
    tpsa(): number;
    /**
     * TPSA (Å²) with the S and P contributions as well (RDKit's
     * `includeSandP=True`). Up to 1.4 this was `tpsa`.
     */
    tpsa_including_s_and_p(): number;
    /**
     * Experimentally retry short-angle UFF stalls using terminal heavy-atom moves.
     * Screened declared stereo and geometry are bounded diagnostics; unspecified
     * stereo and physical conformer quality are not certified.
     */
    uff_terminal_angle_rescue_json(coords_json: string, max_iters: number, gradient_tolerance: number, max_trials: number): string;
    /**
     * Returns `true` if the molecule passes Veber's oral bioavailability criteria
     * (TPSA ≤ 140 Å² and rotatable bonds ≤ 10).
     */
    veber_passes(): boolean;
    /**
     * Wiener topological index (sum of all pairwise shortest-path distances).
     */
    wiener_index(): number;
    /**
     * Zagreb index M1: Σ d_i² over all heavy atoms.
     */
    zagreb_index_m1(): number;
}

/**
 * Exact in-memory pharmacophore index with a fixed dimension and layout.
 * Record metadata is caller-supplied and is not authenticated. The index
 * retains up to 1,024 records and does not store molecule identifiers.
 */
export class PharmacophoreFingerprintIndex {
    free(): void;
    [Symbol.dispose](): void;
    /**
     * Append a schema-1 JSON record and return its zero-based insertion index.
     */
    add(record_json: string): number;
    /**
     * Append a JSON array of schema-1 records atomically.
     */
    extend_json(records_json: string): void;
    /**
     * Whether the index contains no records.
     */
    is_empty(): boolean;
    /**
     * Number of records currently in the index.
     */
    len(): number;
    /**
     * Create an empty index for `2d` or `3d` records and layout 1 or 2.
     */
    constructor(dimension: string, layout_version: number);
    /**
     * Search with an inclusive threshold; returns JSON `[index, score]` rows
     * sorted by descending score and then ascending insertion index. Two
     * all-zero fingerprints score 1.0, matching chematic's byte API.
     */
    search_json(query_json: string, k: number, threshold: number): string;
}

/**
 * Immutable RDKit-compatible ECFP4 preprocessing cache.
 *
 * Create it with [`prepare_rdkit_ecfp4`], then call [`bitvec`](Self::bitvec)
 * repeatedly without repeating aromaticity and ring perception.
 */
export class PreparedRdkitEcfp4Handle {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    /**
     * Compute the cached radius-2, 2048-bit fingerprint as 256 packed bytes.
     */
    bitvec(): Uint8Array;
}

/**
 * Result of an RDKit-compatible PDB, XYZ, or MOL2 reader.
 *
 * `coords_json()` is a JSON array with one `[x,y,z]` row per zero-based
 * molecule atom. `smiles` is empty for XYZ and unsanitized readers.
 */
export class RdkitReadResult {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    /**
     * Coordinates as JSON, in zero-based molecule atom order.
     */
    coords_json(): string;
    /**
     * A cloned handle to the parsed molecule.
     */
    molecule(): MolHandle;
    /**
     * RDKit canonical SMILES when the reader sanitized the molecule.
     */
    readonly smiles: string;
}

/**
 * Reusable prepared index for the RDKit-compatible Morgan profile.
 *
 * Build one index per input chunk (the WASM batch limit is 1,024 molecules),
 * then call [`RdkitSearchIndex::search_json`] for multiple queries without
 * reparsing or refingerprinting the database.
 */
export class RdkitSearchIndex {
    free(): void;
    [Symbol.dispose](): void;
    /**
     * Whether the prepared index contains no molecules.
     */
    is_empty(): boolean;
    /**
     * Number of molecules in this chunk.
     */
    len(): number;
    /**
     * Build an index from a JSON array of SMILES strings.
     */
    constructor(db_smiles_json: string);
    /**
     * Search the prepared index with a query SMILES.
     */
    search_json(query_smiles: string, k: number): string;
    /**
     * Search without the historical six-decimal JSON score truncation.
     *
     * This opt-in endpoint is for exact parity measurements. Callers that
     * need the stable historical wire format should continue using
     * RdkitSearchIndex::search_json.
     */
    search_json_precise(query_smiles: string, k: number): string;
    /**
     * Search with an inclusive Tanimoto threshold and precise JSON scores.
     * A threshold of `0.0` includes zero-score candidates.
     */
    search_json_threshold_precise(query_smiles: string, threshold: number, k: number): string;
}

/**
 * Stateful, bounded adapter for an unknown-length SMILES source.
 *
 * Callers distinguish observation from processing: this lets a Worker report
 * rows already read but not yet processed when it is cancelled.  `finish_json`
 * is the only normal EOF path; `stop_json` reports an unknown unread suffix
 * and never fabricates skipped or successful rows.
 */
export class SmilesBatchStreamHandle {
    free(): void;
    [Symbol.dispose](): void;
    /**
     * Mark EOF and process every observed pending row into a complete manifest.
     */
    finish_json(): string;
    /**
     * Start an unknown-length batch.  A handle is terminal after `finish_json`
     * or `stop_json` and cannot be reused for a second source.
     */
    constructor();
    /**
     * Register one row observed from the source without processing it yet.
     */
    observe(smiles: string): number;
    /**
     * Process one previously observed row, returning `null` when none remain.
     */
    process_next_json(): string;
    /**
     * Stop before EOF with a typed reason and an explicitly unknown unread suffix.
     */
    stop_json(terminal_reason: string): string;
}

/**
 * One proof result. The witness maps original atoms to a copy with only the
 * selected tetrahedral declaration inverted; it fixes that selected atom.
 */
export class TetrahedralCleanupResult {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    report_json(): string;
    readonly atom_index: number;
    /**
     * Independent molecule; all source labels and other configurations remain.
     */
    readonly molecule: MolHandle;
    readonly removed: boolean;
    readonly search_visits: number;
}

/**
 * Ordered zero-based indices for extracting atoms from streamed frames.
 * The caller must verify atom correspondence and unwrap periodic motion if
 * needed. Input frames must all have `atom_count` atoms in the same order.
 */
export class TrajectoryAtomSelection {
    free(): void;
    [Symbol.dispose](): void;
    constructor(atom_count: number, indices: Uint32Array | number[]);
    /**
     * Project coordinates, velocities and forces in the requested order.
     * Cell, time and step are retained. The returned offset and byte length
     * still refer to the original, unprojected frame in the source file.
     */
    project(source: TrajectoryStreamFrame): TrajectoryStreamFrame;
}

/**
 * Decode XTC, TRR or DCD frames from chunks pushed in file order. Call
 * `push` per chunk, take frames with `next_frame` until it returns
 * `undefined`, and call `finish` after the last chunk (it refuses a file
 * that ends inside a frame). The file size is not limited.
 * `dcd_cell_angles`: `"cosines"`, `"degrees"`, `"charmm-matrix"`, `"auto"`,
 * or `"unambiguous"` to reject conflicting valid interpretations.
 */
export class TrajectoryChunkReader {
    free(): void;
    [Symbol.dispose](): void;
    /**
     * DCD header bytes once read (pass to [`read_trajectory_frame`]).
     */
    dcd_header(): Uint8Array | undefined;
    /**
     * End of input; returns the number of frames waiting.
     */
    finish(): number;
    constructor(format: string, dcd_cell_angles: string);
    /**
     * The oldest waiting frame, or `undefined`.
     */
    next_frame(): TrajectoryStreamFrame | undefined;
    /**
     * Add the next chunk; returns the number of frames waiting.
     */
    push(chunk: Uint8Array | number[]): number;
    /**
     * Frames decoded so far (including those still waiting).
     */
    readonly frames_read: number;
}

/**
 * Online population RMSF. Align and unwrap frames before pushing.
 */
export class TrajectoryRmsf {
    free(): void;
    [Symbol.dispose](): void;
    /**
     * Number of accepted frames, represented as JavaScript BigInt.
     */
    frame_count(): bigint;
    /**
     * Construct an accumulator for 1..=10,000 atoms.
     */
    constructor(atom_count: number);
    /**
     * Add one frame encoded as a JSON array of [x, y, z] arrays.
     */
    push(positions_json: string): void;
    /**
     * Population RMSF as a JSON array, in the coordinate input units.
     */
    rmsf_json(): string;
}

/**
 * One decoded frame and its byte span in the source.
 */
export class TrajectoryStreamFrame {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    /**
     * Cell vectors a, b, c as 9 numbers (Å), or `undefined`.
     */
    cell(): Float64Array | undefined;
    /**
     * Forces (kJ/(mol Å)), or `undefined`.
     */
    forces(): Float64Array | undefined;
    /**
     * Positions as `[x0, y0, z0, x1, ...]` (Å).
     */
    positions(): Float64Array;
    /**
     * Velocities (Å/ps), or `undefined` when the format has none.
     */
    velocities(): Float64Array | undefined;
    readonly atom_count: number;
    /**
     * Bytes the frame occupies; `offset` and `byte_length` locate it for
     * [`read_trajectory_frame`].
     */
    readonly byte_length: number;
    /**
     * Byte offset of the frame in the source.
     */
    readonly offset: number;
    readonly step: number | undefined;
    readonly time_ps: number | undefined;
}

/**
 * Return a copy of the molecule with all implicit hydrogens converted to explicit H atoms.
 */
export function add_hydrogens(mol: MolHandle): MolHandle;

/**
 * Compute a full ADMET property profile for a molecule.
 *
 * Returns a JSON object with fields:
 * `bbb_score`, `bbb_passes`, `caco2`, `herg_risk`, `cyp3a4_risk`,
 * `pka_acid` (null if absent), `pka_base` (null if absent),
 * `esol`, `logd74`, `mw`, `logp`, `tpsa`, `hbd`, `hba`, `rotatable_bonds`
 *
 * Returns `{"error":"..."}` on parse failure.
 */
export function admet_profile_json(smiles: string): string;

/**
 * Non-standard InChI-like string from SMILES (pure-Rust, starts with
 * `InChI=1/`). It is not IUPAC standard InChI and does not match standard
 * InChI strings or keys. Use `standard_inchi_from_smiles` from a build with
 * the `standard-inchi` feature for standard InChI.
 *
 * Returns `"error:<msg>"` on parse failure.
 */
export function approximate_inchi_from_smiles(smiles: string): string;

/**
 * Non-standard InChIKey-shaped identifier from SMILES (27 characters, second
 * block ends in `NA`). It is not a standard IUPAC InChIKey and must not be
 * compared with one. Use `standard_inchikey_from_smiles` from a build with
 * the `standard-inchi` feature for database lookup.
 *
 * Returns `"error:<msg>"` on parse failure.
 */
export function approximate_inchikey_from_smiles(smiles: string): string;

/**
 * chematic's approximate Synthetic Accessibility Score (1 = easy, 10 = hard).
 * It is not RDKit's SA score and the values are not comparable. `sa_score`
 * was removed in 1.4.0: the 2.9 MB table behind RDKit's value is not in WASM.
 */
export function approximate_sa_score(mol: MolHandle): number;

/**
 * AtomPair fingerprint as a bit-packed byte vector (256 bytes = 2048 bits).
 */
export function atom_pair_bitvec(mol: MolHandle): Uint8Array;

/**
 * AutoCorr2D descriptor (7 values: topological distance lags 1-7).
 */
export function autocorr_2d_json(mol: MolHandle): string;

/**
 * AutoCorr3D descriptor (8 values: Euclidean distance bins 1-8 Å).
 * Requires 3D coordinates (generated automatically).
 */
export function autocorr_3d_json(mol: MolHandle): string;

/**
 * Check whether a reaction SMILES is atom-balanced.
 *
 * Returns JSON: `{ "balanced": true|false, "diff": ["C: 1 reactant vs 2 product", ...] }`
 * Returns `"error:<msg>"` on parse failure.
 */
export function balance_check_json(reaction_smiles: string): string;

/**
 * MinHash LSH index: insert MHFP fingerprints and query by approximate similarity.
 *
 * ```js
 * const idx = new MhfpLshHandle(128);
 * const i0 = idx.add_smiles("c1ccccc1");    // benzene → index 0
 * const i1 = idx.add_smiles("Cc1ccccc1");   // toluene → index 1
 * const hits = JSON.parse(idx.query_json("c1ccccc1", 0.5));
 * // hits: [{index:0,similarity:1.0}, {index:1,similarity:0.xxx}]
 * ```
 * Generate a self-contained HTML report for a newline-separated list of SMILES.
 *
 * Empty lines and invalid SMILES are silently skipped.
 * Returns the same card-grid HTML as Python's `chematic.report()`.
 * The input is limited to 1 MiB, 1,024 non-empty records, and 10,000 atoms
 * per successfully parsed molecule. Limit violations return an HTML error.
 *
 * ```js
 * const html = mod.batch_report_html("CCO\nc1ccccc1\nCC(=O)O");
 * const blob = new Blob([html], {type:'text/html'});
 * const url  = URL.createObjectURL(blob);
 * ```
 */
export function batch_report_html(smiles_lines: string): string;

export function bgf_from_record_json(json: string): string;

export function bgf_record_json(text: string): string;

/**
 * Predict GI absorption and BBB penetration using the BOILED-Egg method
 * (Daina & Zoete 2016).
 *
 * Returns JSON: `{"gi_absorbed":bool,"bbb_penetrant":bool,"logp":f64,"tpsa":f64}`
 */
export function boiled_egg_json(smiles: string): string;

/**
 * `BRICS.BreakBRICSBonds(mol)`: every BRICS bond cut and capped with `[n*]`.
 */
export function break_brics_bonds(mol: MolHandle): MolHandle;

/**
 * Brenk structural-alert identifiers matched by `mol` as a JSON array.
 *
 * Returns `[]` when no alerts fire. Identifiers and ordering are identical to
 * the Rust, Python, and MCP bindings.
 */
export function brenk_matches_json(mol: MolHandle): string;

/**
 * Parse `smiles` and return a complete Brenk report as JSON.
 *
 * The stable result shape is `{"passes":boolean,"alerts":string[]}`.
 * Invalid or oversized SMILES throw the same ordinary JavaScript input error
 * as `parse_smiles`; this function never converts invalid input into a clean
 * report.
 */
export function brenk_report_json(smiles: string): string;

/**
 * `BRICS.BRICSDecompose`: sorted fragment SMILES as a JSON array.
 */
export function brics_decompose_json(mol: MolHandle, min_fragment_size: number, keep_non_leaf_nodes: boolean, single_pass: boolean): string;

/**
 * Number of BRICS fragments produced by fragmenting the molecule.
 *
 * Returns 1 if no BRICS-breakable bonds exist (whole molecule is one fragment).
 */
export function brics_fragment_count(mol: MolHandle): number;

/**
 * BRICS fragment SMILES as a JSON array.
 *
 * Applies the BRICS fragmentation rules and returns the canonical SMILES of
 * every resulting fragment.  Returns `[]` for molecules with no BRICS-breakable
 * bonds (e.g. benzene).
 *
 * The count of fragments equals `brics_fragment_count`.
 */
export function brics_fragments_json(mol: MolHandle): string;

/**
 * Cluster molecules by structural similarity (Butina algorithm, ECFP4 Tanimoto).
 *
 * `smiles_json` — a JSON array of SMILES strings.
 * `cutoff` — Tanimoto similarity threshold (0.0–1.0); molecules within this
 *   distance of a cluster centre are assigned to that cluster.
 * Returns a JSON array of clusters, each cluster being an array of 0-based input indices.
 * Returns a JS error if any SMILES fails to parse.
 */
export function butina_cluster_ecfp4_json(smiles_json: string, cutoff: number): string;

/**
 * RDKit's canonical tautomer of `mol` (`TautomerEnumerator.Canonicalize`) as
 * a new `MolHandle` with the same atom order.
 */
export function canonical_tautomer(mol: MolHandle): MolHandle;

/**
 * Compute the canonical tautomer with specific atoms blocked from H-transfer.
 *
 * `blocked_atom_indices_json`: JSON array of 0-based atom indices, e.g. `[0, 3]`.
 * Any tautomer move whose donor, bridge, or acceptor is in the blocked set is suppressed.
 *
 * Returns canonical SMILES of the result, or `{"error":"..."}` on failure.
 * Out-of-range indices are silently ignored (no effect).
 */
export function canonical_tautomer_with_blocked_atoms_json(mol: MolHandle, blocked_atom_indices_json: string): string;

/**
 * Return caller coordinates centered and aligned to their principal axes.
 */
export function canonicalize_conformer_from_coords_json(mol: MolHandle, coords_json: string, center_json: string | null | undefined, normalize_covar: boolean, ignore_hs: boolean): string;

/**
 * Canonicalize a bounded delimiter-separated SMILES batch.
 *
 * Each result retains its input index and original text. Invalid records are
 * returned inline with `status: "rejected"`; later records are still
 * processed in deterministic input order. The manifest includes explicit
 * outcome accounting so callers do not infer full success from a zero error
 * list while inputs were skipped elsewhere.
 */
export function canonicalize_smiles_batch_json(smiles_batch: string, delimiter: string): string;

/**
 * Validate a versioned CDXML JSON envelope and serialize its exact source.
 */
export function cdxml_document_from_json_v1(document_json: string): string;

/**
 * Parse a CDXML document while preserving page and presentation objects.
 * The returned JSON contains an opaque `raw_xml` for each object so unknown
 * ChemDraw extensions are never silently discarded.
 */
export function cdxml_document_json(cdxml: string): string;

/**
 * Return a loss-preserving, versioned JSON envelope for a CDXML document.
 *
 * `source` is retained for exact re-serialization; `document` is the stable
 * structural summary used by editors. Unknown objects remain in the summary
 * and are listed under `document.diagnostics`.
 */
export function cdxml_document_json_v1(cdxml: string): string;

/**
 * Project a CDXML document to its first molecular fragment only when no
 * presentation data would be lost. Unknown/presentation objects are reported
 * as an explicit lossy conversion instead of being silently dropped.
 */
export function cdxml_document_projection_json_v1(cdxml: string): string;

/**
 * Parse all molecular fragments from a CDXML string.
 *
 * Returns a JSON array of SMILES strings, one per fragment:
 * `["CC","c1ccccc1"]`
 *
 * Stereochemistry (wedge/dash bonds) is read from the `Display` attribute
 * of bond elements.
 */
export function cdxml_to_smiles_json(cdxml: string): string;

/**
 * Read all CDXML fragments with optional Bold/Hash stereo inference.
 * Retains the existing input/atom/fragment limits and JSON result shape.
 */
export function cdxml_to_smiles_json_with_options(cdxml: string, infer_nondirectional_stereo: boolean): string;

/**
 * Compute RDKit's charge Parent and return a status-shaped JSON result.
 */
export function charge_parent_json(mol: MolHandle): string;

/**
 * The `chematic-wasm` crate version (matches the workspace release version).
 *
 * Lets callers (e.g. the browser playground demo) display the running
 * version without hardcoding it — `demo/index.html` previously had a
 * static version string that silently went stale across releases.
 */
export function chematic_version(): string;

/**
 * Exact source bytes, projected XML, fragment coordinates and CDX omission tags.
 * CDXML uses the existing graph projection; omissions lists CDX tags only.
 */
export function chemdraw_block_report_json(data: Uint8Array | number[], format: string, allow_metadata_loss: boolean): string;

/**
 * CIP stereo assignments via the accurate hierarchical-digraph engine, as a JSON
 * array of `{atomIdx, cipCode}` objects -- same shape as [`cip_assignments_json`],
 * but merges the accurate engine's tetrahedral R/S (~99.6% oracle-stable agreement,
 * see `docs/rfcs/cip_accurate_rfc.md`), E/Z ranked by the same engine and legacy's
 * allene answers. Atoms it can't resolve are omitted here -- see
 * [`cip_unresolved_json`] -- never a silently-guessed label. A phosphorus on an
 * unsaturated ring (cyclophosphazene) gets RDKit's CIPLabeler label, which flips
 * with the ring's Kekulé spelling; its object carries `"kekuleDependent": true`.
 * `seqCis` and `seqTrans` entries carry `bondIdx` and `bondAtoms`.
 * Configured odd cumulenes carry the full path as `cumuleneAtoms`, from `atomIdx`.
 * Saturated ring lone-pair centres use the molecule's recorded ligand order.
 * Returns `"null"` on an internal engine error (budget-independent computations
 * should not normally hit this).
 */
export function cip_assignments_accurate_json(mol: MolHandle): string;

/**
 * CIP stereo assignments as a JSON array of `{atomIdx, cipCode}` objects.
 * From 1.4.0 this is the accurate engine's output, equal to
 * [`cip_assignments_accurate_json`] (before, the old fast labels, now
 * [`cip_assignments_legacy_json`]).
 *
 * `cipCode` is one of `"R"`, `"S"`, `"E"`, or `"Z"`.
 * Returns `[]` for molecules with no specified stereocenters.
 */
export function cip_assignments_json(mol: MolHandle): string;

/**
 * The old fast CIP labels, as a JSON array of `{atomIdx, cipCode}` objects.
 * They disagree with RDKit's `rdCIPLabeler` on ring centres; for reproducing
 * pre-1.4.0 output only.
 */
export function cip_assignments_legacy_json(mol: MolHandle): string;

/**
 * Atoms the accurate CIP engine could not resolve a tetrahedral R/S for, as a JSON
 * array of `{atomIdx, reason}` objects. `reason` is `"tied"` (a genuine CIP-rule tie,
 * not a missing rule), `"budgetExceeded"`, or `"oracleUnstable"`. Always `[]` for the legacy engine (see
 * [`cip_assignments_json`]) -- it never reports "I don't know". Returns `"null"` on
 * an internal engine error.
 */
export function cip_unresolved_json(mol: MolHandle): string;

/**
 * Apply Cleanup and return a new molecule with all fragments retained.
 */
export function cleanup_mol(mol: MolHandle): MolHandle;

/**
 * Compare multiple SMILES strings (up to 256 by default).
 * Accepts a delimiter-separated list (e.g., newline or comma).
 * The input is limited to 1 MiB, 1,024 records, and 10,000 atoms per parsed
 * molecule.
 *
 * # Example (JS)
 * ```javascript
 * const smilesList = "c1ccccc1\nCc1ccccc1\nCCc1ccccc1";
 * const json = module.compare_molecules_batch_json(smilesList, "\n");
 * const comparison = JSON.parse(json);
 * ```
 */
export function compare_molecules_batch_json(smiles_batch: string, delimiter: string): string;

/**
 * Compare two or more SMILES strings (JSON string output).
 * Returns the JSON representation of a `MoleculeComparison` struct.
 *
 * # Example (JS)
 * ```javascript
 * const json = module.compare_molecules_json("c1ccccc1", "Cc1ccccc1");
 * const comparison = JSON.parse(json);
 * console.log(comparison.pairwise[0].similarities.ecfp4_tanimoto);
 * ```
 */
export function compare_molecules_json(smiles1: string, smiles2: string): string;

/**
 * Which molecules a SMARTS rewrite gains and loses, as JSON (the document
 * of Python `compare_smarts_rewrite(...).to_json()` plus `unreadable`, the
 * line numbers of SMILES that did not parse).
 *
 * `smiles` holds one molecule per line (a title may follow the SMILES;
 * blank lines and `#` comments are skipped). `config_json` takes the
 * options of [`explain_substructure_json`] and `examples` (explained
 * molecules per direction, default 1, at most 16).
 */
export function compare_smarts_rewrite_json(old_smarts: string, new_smarts: string, smiles: string, config_json: string): string;

/**
 * Compute an RDKit-style principal-axis transform from caller coordinates.
 *
 * Returns a row-major 4x4 JSON matrix. `center_json`, when supplied, must be
 * `[x,y,z]`; otherwise the selected-atom centroid is used.
 */
export function compute_canonical_transform_from_coords_json(mol: MolHandle, coords_json: string, center_json: string | null | undefined, normalize_covar: boolean, ignore_hs: boolean): string;

/**
 * Generate multiple conformers with RMSD-based pruning.
 * Returns JSON: `{"conformers": [[[x,y,z],...], ...], "count": int}`.
 */
export function conformer_ensemble_json(mol: MolHandle, n: number, rmsd_threshold: number): string;

/**
 * Registered conversion formats as JSON: [{id, aliases, description, read, write}].
 */
export function conversion_formats_json(): string;

/**
 * Convert and check every record (write alone, read back, compare). JSON
 * with `accepted`, `rejected`, `output` (accepted records concatenated)
 * and `records` (`index`, `title`, `accepted`, `output`, `diff`, `fields`,
 * `error`). `policy`: `strict`, `allow_loss` or `report_only`, with optional
 * `+title`, `+properties`, `+coordinates`, `+cell`, `+formal_charges`,
 * `+partial_charges`, `+charge`, `+multiplicity`, `+energy`, `+residues`
 * and/or `+dimensionality` requirements. CDX output is unavailable (binary).
 */
export function convert_checked_json(text: string, input_format: string, output_format: string, policy: string, file_name: string | null | undefined, all_frames: boolean, perceive_bonds: boolean): string;

/**
 * Convert between common topology-bearing molecular formats.
 *
 * This is the WASM counterpart of Python's `convert_format`. It supports
 * SMILES, MOL/SDF, MOL V3000, MOL2, CML, ChemicalJSON, MolJSON, and CDXML.
 * MOL2-to-MOL2, CJSON-to-CJSON, and V3000-to-V3000 validate and retain exact source.
 * GJF/COM supports only
 * same-format retention of a bounded single Cartesian job, including opaque
 * job sections (not a Gaussian job validator).
 * V2000/V3000-to-CJSON also
 * CJSON-to-CML retains the local indexed graph, source XYZ and name after reparse;
 * opaque fields/stereo/unit cells, partial charges and conflicting names throw.
 * Source chemistry and coordinate-derived stereo are not validated.
 * V2000/V3000-to-CJSON also
 * carries source-order x/y/z values; it does not retain opaque metadata or
 * verify cross-format stereo.
 * MOL2-to-CJSON checks
 * graph/xyz/name/complete declared partial charges on reparse and refuses
 * incomplete or undeclared charge columns. Other MOL2 metadata and stereo
 * are not retained or verified; use convert_with_report_json for losses.
 * NO_CHARGES zero placeholders are omitted as explicitly unassigned values.
 * Other conversions use
 * the topology-only bridge and do not carry format-specific metadata.
 * CML-to-CML retains one bounded XML 1.0 CML-namespace molecule document exactly;
 * chemistry/references/stereo remain opaque, with no edits or validation promised.
 * SDF-to-SDF retains every validated source record. Other MOL/SDF input routes
 * require exactly one CTAB and omit SD fields; SDF output is one framed record.
 * CML-to-CJSON verifies a bounded graph/Cartesian/name profile on reparse,
 * including inferred H counts, and refuses unrepresented payload (2D, stereo,
 * aromatic/query/zero bonds, unknown attributes/elements).
 * Molecule/atom/bond IDs are document-local references; their spelling and
 * lexical XML are omitted.
 * Graph-projected CJSON output refuses in-memory properties outside the local
 * profile. MOL2 projection and exact CJSON retention keep separate contracts.
 */
export function convert_common_format(text: string, input_format: string, output_format: string): string;

/**
 * Convert text between registered formats with the default bond tolerance.
 */
export function convert_formats(text: string, input_format: string, output_format: string, file_name: string | null | undefined, all_frames: boolean, perceive_bonds: boolean): string;

/**
 * Convert formats with a caller-specified finite bond tolerance in Å.
 */
export function convert_formats_with_tolerance(text: string, input_format: string, output_format: string, file_name: string | null | undefined, all_frames: boolean, perceive_bonds: boolean, bond_tolerance: number): string;

/**
 * Convert a single-model PDB using only explicitly listed CONECT bonds.
 * Unlisted pairs stay unbonded; alternate locations and models are refused.
 */
export function convert_pdb_with_explicit_connectivity(text: string, output_format: string): string;

/**
 * Convert to MOL2, reading every record back before returning it. Returns
 * JSON with `text` (null unless every record is MOL2), per-record `records`
 * (`format`, `method`, `text`, `expected_identity`, `plain_mol2_identity`,
 * `plain_mol2_preserved`, `reason`) and counts. A record that cannot be
 * written as checked MOL2 becomes V2000 MOL when `allow_mol_fallback`.
 */
export function convert_to_mol2_checked_json(text: string, input_format: string, file_name: string | null | undefined, all_frames: boolean, perceive_bonds: boolean, random_seed: number, max_seeds: number, allow_mol_fallback: boolean): string;

/**
 * Return MOL2 text and selected source-graph losses and stereo risks as JSON.
 * This is not an exhaustive loss report. Indices refer to source graphs.
 */
export function convert_to_mol2_with_report_json(text: string, input_format: string, file_name: string | null | undefined, all_frames: boolean, perceive_bonds: boolean): string;

/**
 * Checked MOL2/CJSON/CML conversion using the shared report schema.
 */
export function convert_with_report_json(text: string, input_format: string, output_format: string, policy: string): string;

/**
 * Return the CPK color (CSS hex string) for the given element symbol.
 *
 * Returns `"#000000"` (black) for carbon and unknown elements.
 */
export function cpk_color(element_symbol: string): string;

/**
 * Parse a Gaussian Cube file and return its full [`chematic_mol::VolumetricGrid`]
 * as JSON: `{"origin":[x,y,z],"axes":[[..],[..],[..]],"shape":[nx,ny,nz],
 * "values":[...flat, row-major third-axis-fastest...],
 * "atoms":[{"element":"C","charge":6.0,"position":[x,y,z]}],
 * "units":"bohr"|"angstrom"}`. See module docs for the perf tradeoff of a
 * full `values` JSON round trip on a large grid.
 */
export function cube_grid_json(text: string): string;

/**
 * Extract an isosurface directly from bounded Cube input. Output positions
 * retain the grid's units and triangle indices are zero-based.
 */
export function cube_isosurface_json(text: string, level: number, max_triangles: number): string;

/**
 * Sample Cube values at JSON-encoded Cartesian points, in the Cube grid's
 * units. Useful for assigning another scalar field to surface vertices.
 */
export function cube_sample_points_json(text: string, points_json: string): string;

/**
 * `[nx, ny, nz]` for a Gaussian Cube file's grid, as a `Uint32Array`.
 */
export function cube_shape_u32(text: string): Uint32Array;

/**
 * Extract a piecewise-linear tetrahedral surface for grids with ambiguous cells.
 */
export function cube_tetrahedral_isosurface_json(text: string, level: number, max_triangles: number): string;

/**
 * Flat `values` from a Gaussian Cube file's grid, as a `Float64Array` --
 * same data [`cube_grid_json`]'s `"values"` field carries (row-major,
 * third-axis-fastest order -- see `chematic_mol::volumetric`'s module
 * docs for the exact index formula), as a real typed array instead of a
 * JSON number array.
 */
export function cube_values_f64(text: string): Float64Array;

/**
 * Read a bounded DelPhi/GRASP binary PHI map as volumetric-grid JSON.
 * The original labels and scalar quantity are not represented by the grid.
 */
export function delphi_phi_grid_json(bytes: Uint8Array | number[]): string;

/**
 * Compute structured depiction data for `mol` as a JSON object.
 *
 * Returns:
 * ```json
 * {
 *   "atoms": [
 *     {"idx": 0, "element": "C", "x": 1.5, "y": 0.0, "charge": 0,
 *      "label": null, "color": "#000000"},
 *     ...
 *   ],
 *   "bonds": [
 *     {"idx": 0, "atom1": 0, "atom2": 1, "kind": "Single"},
 *     ...
 *   ]
 * }
 * ```
 *
 * `label` is `null` for carbon atoms in skeletal structures (label suppressed).
 * `kind` is one of `"Single"`, `"Double"`, `"Triple"`, `"Aromatic"`, `"Up"`, `"Down"`.
 */
export function depict_data_json(mol: MolHandle): string;

/**
 * Compute structured depiction data using caller-supplied 2D coordinates.
 *
 * `coords_json` — JSON array of `[x, y]` pairs, one per atom in order.
 *
 * Returns the same JSON format as `depict_data_json`.
 */
export function depict_data_with_coords_json(mol: MolHandle, coords_json: string): string;

/**
 * Render a reaction SMILES string (e.g. `"CC(=O)O.CCO>>CC(=O)OCC.O"`) as a
 * single SVG showing reactants → products with `+` separators.
 *
 * Returns a self-contained SVG string.  Returns a JS error on invalid input.
 */
export function depict_reaction_svg(rxn_smiles: string): string;

/**
 * Reaction SVG with the shared reaction renderer (the one Python's
 * `reaction_svg` uses): agents above the arrow, products drawn in their
 * mapped reactant's orientation, and optional atom-map labels,
 * per-reactant colors and reaction-centre highlight.
 *
 * `options_json` is a JSON object (or empty) with any of `showAgents`,
 * `showAtomMaps`, `highlightByReactant`, `reactantColors` (array of CSS
 * colors), `highlightReactionCenter`, `reactionCenterColor`,
 * `alignProducts`, `dark`, `kekulize`, `background`.
 */
export function depict_reaction_svg_with_options(rxn_smiles: string, options_json: string): string;

/**
 * Render a grid SVG from newline-separated SMILES (one per line).
 *
 * Lines that fail to parse are silently skipped.
 * `cols` controls the number of columns (each cell is 200×200 px).
 * The input is limited to 1 MiB, 1,024 non-empty records, and 10,000 atoms
 * per successfully parsed molecule. Limit violations return an empty SVG
 * containing an error title.
 */
export function depict_svg_grid(smiles_block: string, cols: number): string;

/**
 * Render a molecule grid with SMARTS-based atom highlighting.
 *
 * `smiles_block` — newline-separated SMILES strings (same format as `depict_svg_grid`).
 * `cols` — number of grid columns.
 * `match_smarts` — SMARTS pattern; matched atoms in each molecule are highlighted.
 *   Pass an empty string `""` to render without any highlighting.
 *
 * Invalid SMILES are rendered as empty cells; SMARTS parse failure returns an
 * unhighlighted grid (the SMARTS is silently ignored).
 * The input is limited to 1 MiB, 1,024 non-empty records, and 10,000 atoms
 * per successfully parsed molecule. Limit violations return an empty SVG
 * containing an error title.
 */
export function depict_svg_grid_highlighted(smiles_block: string, cols: number, match_smarts: string): string;

/**
 * Format ID detected from a file name and/or content, or undefined.
 */
export function detect_conversion_format(file_name: string | null | undefined, text: string): string | undefined;

/**
 * Detect named functional groups in `mol`.
 *
 * Returns a JSON array of `{"name":"hydroxyl","atoms":[3]}` objects.
 * Multiple matches of the same group (e.g. two hydroxyl groups) each appear
 * as a separate entry.  Overlapping groups (carboxylic acid → "carboxyl" +
 * "hydroxyl" + "carbonyl") are all returned.
 */
export function detect_functional_groups(mol: MolHandle): string;

/**
 * Dice similarity between `a` and `b` using ECFP4 fingerprints.
 */
export function dice_ecfp4(a: MolHandle, b: MolHandle): number;

/**
 * Dice similarity between `a` and `b` using ECFP6 fingerprints.
 */
export function dice_ecfp6(a: MolHandle, b: MolHandle): number;

/**
 * Dice similarity between `a` and `b` using MACCS 166-bit fingerprints.
 */
export function dice_maccs(a: MolHandle, b: MolHandle): number;

/**
 * Compare two molecules aspect by aspect: JSON with `same`, `worst`,
 * `source_smiles`, `target_smiles` and `aspects` (`aspect`, `status`,
 * `detail`, `source_atoms`), as Python `diff_molecules`.
 */
export function diff_molecules_json(source: MolHandle, target: MolHandle): string;

export function dlpoly_config_from_record_json(json: string): string;

export function dlpoly_config_record_json(text: string): string;

export function dlpoly_history_from_json(json: string): string;

export function dlpoly_history_json(text: string): string;

/**
 * Compute the ECFP4 fingerprint as a bit-packed byte vector (256 bytes = 2048 bits).
 */
export function ecfp4_bitvec(mol: MolHandle): Uint8Array;

/**
 * Like `ecfp4_bitvec` but with explicit chirality control.
 *
 * When `use_chirality=true`, tetrahedral stereochemistry is included in the
 * initial atom hash, making enantiomers have different fingerprints.
 * When `false` (default), chirality is ignored.
 */
export function ecfp4_bitvec_with_chirality(mol: MolHandle, use_chirality: boolean): Uint8Array;

/**
 * ECFP6 (radius-3) fingerprint as a bit-packed byte vector (256 bytes = 2048 bits).
 */
export function ecfp6_bitvec(mol: MolHandle): Uint8Array;

/**
 * Like `ecfp6_bitvec` but with explicit chirality control.
 *
 * When `use_chirality=true`, tetrahedral stereochemistry is included in the
 * initial atom hash, making enantiomers have different fingerprints.
 * When `false` (default), chirality is ignored.
 */
export function ecfp6_bitvec_with_chirality(mol: MolHandle, use_chirality: boolean): Uint8Array;

/**
 * Compute a fingerprint bit-vector with configurable ECFP radius and bit width.
 *
 * `radius` — Morgan radius (1 = ECFP2, 2 = ECFP4, 3 = ECFP6).
 * `nbits` — bit width; must be one of 256, 512, 1024, or 2048.
 *   Returns a `Uint8Array` of `nbits/8` bytes.
 *
 * The hash modulo is applied at fingerprint-generation time (`id % nbits`),
 * so no post-processing fold is needed.
 * Compute a custom ECFP (Extended Connectivity FingerPrint) with specified radius and bit count.
 *
 * When `use_chirality=true`, tetrahedral stereochemistry is included in the initial
 * atom hash. When `false` (default), chirality is ignored.
 */
export function ecfp_bitvec_custom(mol: MolHandle, radius: number, nbits: number, use_chirality: boolean): Uint8Array;

/**
 * Apply a loss-preserving page/presentation edit to a CDXML document.
 * `edit_json` is a `CdxmlEdit` command object; unknown presentation XML is
 * retained and the result is reparsed before it is returned.
 */
export function edit_cdxml_document_json(cdxml: string, edit_json: string): string;

/**
 * Apply a bounded CDXML edit to a versioned JSON envelope and return the
 * updated envelope. The source is reparsed after editing, so paths and
 * diagnostics cannot drift from the returned document summary.
 */
export function edit_cdxml_document_json_v1(document_json: string, edit_json: string): string;

/**
 * Apply a bounded, stable-ID reaction-document edit and return canonical JSON.
 */
export function edit_reaction_document_json_v1(document_json: string, edit_json: string): string;

/**
 * EEM partial charges from caller-supplied 3D coordinates.
 *
 * Returns `{"charges":[...]}`. Unlike RDKit 2026.09.1 and earlier (issue
 * #9688), ionic charges sum to the molecule's formal charge rather than its
 * negation. Errors are returned as `{"error":"..."}`.
 */
export function eem_charges_json(mol: MolHandle, coords_json: string): string;

/**
 * Look up an element by English name or symbol, ignoring ASCII case.
 * Returns a JSON object or `null` when the name is unknown. Numeric fields
 * are `null` when unavailable. Atomic radii are van der Waals radii in pm;
 * density is in g/cm³ at 0 °C and 1 atm. Group-style valence and
 * outer-shell electron counts use different conventions; the former is
 * not a prediction of the electrons in a particular chemical bond.
 */
export function element_info_json(query: string): string;

/**
 * Run `embed_ensemble_v2` on `mol`'s own atom order (never canonicalizes/
 * reparses, same convention as `embed_pipeline_v2_json`). See the module doc
 * for the config JSON shape and the success/failure envelope shape.
 *
 * Never throws. Always returns a JSON string tagged `schemaVersion: 1` and
 * `ok: true`/`false`. `ok: false` covers both a WASM-level rejection
 * (oversized input, too many atoms, malformed/incomplete config JSON) and a
 * config or symmetry search `embed_ensemble_v2` rejects -- distinguished by `error.stage` /
 * `error.cause.kind`, same as `embed_pipeline_v2_json`.
 */
export function embed_ensemble_v2_json(mol: MolHandle, config_json: string): string;

/**
 * Run the opt-in v2 embedding pipeline, applied directly to `mol`'s own atom
 * order (never canonicalizes/reparses -- see the module doc).
 *
 * `config_json` must be an object with the 15 required fields
 * `PipelineV2Config` requires (camelCase keys: `embedSeed`, `maxAttempts`,
 * `embedTimeoutMs`, `useExpTorsions`, `useSmallRingTorsions`,
 * `useMacrocycleTorsions`, `useMacrocycle14Bounds`,
 * `includeLegacyTorsionHeuristic`, `stereoPolicy`, `failOnUnevaluableStereo`,
 * `forceFieldPolicy`, `forceFieldMaxIterations`, `gateMmff94TorsionOop`,
 * `ringTorsionPolicy`, `totalTimeoutMs`), plus one optional field added in
 * Priority 2 (issue #227): `gateMmff94StretchBend` (`#[serde(default)]` ->
 * `false` if omitted, so pre-Priority-2 caller configs keep working
 * unmodified, matching `false`'s meaning of "existing/unchanged behavior"
 * everywhere else in this codebase). An unknown field, a missing *required*
 * field, an unknown `stereoPolicy`/`ringTorsionPolicy`/`forceFieldPolicy`
 * string, or a wrong-typed/out-of-range integer all fail closed rather than
 * silently defaulting.
 *
 * Never throws. Always returns a JSON string tagged with `schemaVersion: 1` and
 * `ok: true`/`false` -- see the module doc for both shapes.
 */
export function embed_pipeline_v2_json(mol: MolHandle, config_json: string): string;

/**
 * Generate ensembles from a JSON array of SMILES using one WASM worker.
 * Uses the same explicit configuration and per-attempt result format as
 * `embed_ensemble_v2_json`. Every input has an independent result or error;
 * coordinates and atom symbols share the output molecule's atom order.
 */
export function embed_smiles_batch_v2_json(smiles_json: string, config_json: string, add_hydrogens: boolean): string;

/**
 * Checked 3D coordinates from SMILES: hydrogens added, ETKDG, MMFF94, then
 * bond-length, overlap and stereo checks.
 *
 * Returns JSON. `{"ok":true,"elements":[...],"coords":[[x,y,z],...],
 * "parsed_atom_count":N,"mmff_energy":E}` (all hydrogens explicit), or
 * `{"ok":false,"reason":"...","message":"..."}` with the reasons of the
 * Python `embed_smiles_checked` plus `"too_large"`.
 */
export function embed_smiles_checked_json(smiles: string, num_confs: number, max_iterations: number, random_seed: number): string;

/**
 * Enumerate a combinatorial library from a SMIRKS template and two fragment sets.
 *
 * Generates all products by combining every scaffold with every building block.
 * Input format: `scaffolds_smiles` and `building_blocks_smiles` are pipe-delimited
 * SMILES strings (e.g., `"c1ccccc1|Cc1ccccc1"`).
 *
 * Returns JSON array of product SMILES strings.
 * Example: `enumerate_library_2way("[C:1][Cl].[C:2][NH2]>>[C:1]N[C:2]", "c1ccccc1|Cc1ccccc1", "NCc1ccccc1|NCC")`
 */
export function enumerate_library_2way(template: string, scaffolds_smiles: string, building_blocks_smiles: string): string;

/**
 * Enumerate all stereoisomers arising from unspecified stereocenters and
 * double bonds, like Python's `Mol.enumerate_stereoisomers`.
 *
 * Considers carbon, nitrogen, phosphorus and sulfur centers without `@`/`@@`
 * and double bonds without E/Z. CH2 and carbons with identical terminal
 * substituents are not centers. What is already specified stays unchanged.
 * Returns a JSON array of objects with the canonical SMILES and identifiers.
 *
 * At most 2^6 = 64 combinations are enumerated; if more than 6 unspecified
 * centers and double bonds are present this function returns a JS error to avoid combinatorial
 * explosion.
 */
export function enumerate_stereo_isomers_json(mol: MolHandle): string;

/**
 * All enumerated tautomers of `mol` as a JSON array of canonical SMILES strings.
 *
 * Example return value: `["Oc1cccc2ccccc12","O=C1C=CC=Cc2ccccc21"]`
 */
export function enumerate_tautomers_json(mol: MolHandle): string;

/**
 * Compute ERG-style 315-element float histogram fingerprint.
 * Returns JSON: {"len":315,"values":[f64,...]} or {"error":"..."}.
 * Format: 21 pharmacophore-feature-pair × 15 distance bins with Gaussian fuzzing.
 * See `chematic_fp::erg_vec` for details.
 */
export function erg_vec_json(mol: MolHandle): string;

/**
 * Per-atom EState values as a JSON array of f64.
 *
 * Indices match `mol.atoms()` order.  Hydrogen atoms get 0.0.
 */
export function estate_indices_json(mol: MolHandle): string;

/**
 * Return a NUBASE2020 ground-state mass as JSON, or JSON null when absent.
 */
export function evaluated_nuclide_mass_json(atomic_number: number, mass_number: number): string;

/**
 * Decode an RDKit atom code as stable JSON.
 *
 * Returns `{"symbol":"C","branchCount":3,"piElectronCount":1}`.
 */
export function explain_rdkit_atom_code_json(code: number): string;

/**
 * Decode a decimal legacy RDKit torsion code as stable JSON.
 */
export function explain_rdkit_topological_torsion_code_json(code_decimal: string, size: number): string;

/**
 * Explain why `smarts` does or does not match `mol`, as JSON (the same
 * document as Python `Mol.explain_substructure(...).to_json()` and the CLI
 * `substructure --explain` `explanation` object).
 *
 * `config_json` takes `useChirality`, `useIsotopes`,
 * `maxRelaxedConditions` (1-3), `maxAttempts` (at most 4096) and
 * `visitBudget` (at most 1,000,000 per search); pass `"{}"` for defaults.
 */
export function explain_substructure_json(smarts: string, mol: MolHandle, config_json: string): string;

/**
 * SVG of `mol` for [`explain_substructure_json`]: atoms and bonds where a
 * dropped condition failed are red, the rest of the embedding green, with
 * atom indices shown.
 */
export function explain_substructure_svg(smarts: string, mol: MolHandle, config_json: string): string;

/**
 * Extract an extxyz frame's coordinates, cell, per-atom properties and
 * frame metadata as JSON, in the SAME atom order [`mol_from_extxyz`]
 * returns topology for (both read the identical frame via
 * `chematic_mol::parse_extxyz`, so atom-index correspondence between the
 * two calls is structural, not just conventional).
 *
 * Returns JSON `{"coords":[[x,y,z],...],
 * "lattice":[9 numbers]|null,
 * "properties":{"name":[[...atom values...], ...], ...},
 * "info":{"key":"value", ...}}`.
 *
 * Returns a JS error on parse failure or if the frame exceeds the WASM
 * atom-count limit. Coordinates, cell entries and R atom data must be finite;
 * nonzero decimals that round to binary64 zero are refused.
 */
export function extxyz_frame_json(text: string): string;

/**
 * Return one deterministic, resumable Extended-XYZ batch as a JSON manifest.
 * Stopping before requesting the next offset is the cancellation boundary.
 */
export function extxyz_frames_batch_json(text: string, offset: number, batch_size: number): string;

/**
 * FCFP4 (pharmacophore, radius-2) fingerprint as a bit-packed byte vector (256 bytes).
 */
export function fcfp4_bitvec(mol: MolHandle): Uint8Array;

/**
 * FCFP6 (pharmacophore, radius-3) fingerprint as a bit-packed byte vector (256 bytes).
 */
export function fcfp6_bitvec(mol: MolHandle): Uint8Array;

/**
 * Atomic numbers and Angstrom positions of a formatted checkpoint as JSON
 * `{"atomic_numbers": [...], "positions": [[x, y, z], ...]}`.
 */
export function fchk_geometry_json(text: string): string;

/**
 * `BRICS.FindBRICSBonds`: JSON `[[a, b, "label_a", "label_b"], ...]` in RDKit's order.
 */
export function find_brics_bonds_json(mol: MolHandle): string;

/**
 * Analyze a reaction SMILES and return the reaction center as JSON.
 *
 * JSON schema: `{ broken: [[a1,a2],...], formed: [[a1,a2],...], changed: [a,...] }`
 * where atom indices are 0-based within the first reactant molecule.
 * Returns an error string prefixed with `"error:"` on failure.
 */
export function find_reaction_center_json(reaction_smiles: string): string;

/**
 * Compute RDKit's fragment Parent and return a status-shaped JSON result.
 */
export function fragment_parent_json(mol: MolHandle): string;

/**
 * Strict Gasteiger charges in atom order, refusing missing parameters or
 * non-finite values instead of using the permissive zero-parameter fallback.
 */
export function gasteiger_charges_checked_json(mol: MolHandle): string;

/**
 * Gasteiger-Marsili PEOE partial charges as a JSON array of f64.
 */
export function gasteiger_charges_json(mol: MolHandle): string;

/**
 * Generate 3D coordinates as raw JSON array [[x,y,z], ...].
 *
 * RDKit-compatible ETKDG (seed 42), the same as `generate_3d_etkdg_coords_json`:
 * the coordinates have the stereo of the molecule. DREIDING-minimised
 * coordinates are returned when embedding fails.
 *
 * Unlike `generate_3d_pdb`, this returns coordinates that can be passed
 * to descriptor functions like `whim_descriptors_json` or `shape_descriptors_json`.
 */
export function generate_3d_coords_json(mol: MolHandle): string;

/**
 * Rough 3D coordinates from rule-based placement and DREIDING minimization
 * (`generate_3d_coords_json` up to 1.4). Faster, but the stereo may be wrong.
 */
export function generate_3d_dreiding_coords_json(mol: MolHandle): string;

/**
 * Generate 3D coordinates using ETKDG as raw JSON array [[x,y,z], ...].
 */
export function generate_3d_etkdg_coords_json(mol: MolHandle): string;

/**
 * Generate 3D coordinates using ETKDG and minimize with DREIDING force field.
 */
export function generate_3d_etkdg_minimized_pdb(mol: MolHandle): string;

/**
 * Generate 3D coordinates with RDKit-compatible ETKDG (seed 42) and return a PDB block.
 * Falls back to DREIDING-minimised coordinates when embedding fails.
 */
export function generate_3d_etkdg_pdb(mol: MolHandle): string;

/**
 * `generate_3d_etkdg_coords_json` with the method used:
 * `{"coords":[...],"method":"etkdg"|"dreiding","etkdg_error":...}`.
 */
export function generate_3d_etkdg_report_json(mol: MolHandle): string;

/**
 * Generate 3D coordinates from SMILES (raw distance geometry, no minimization).
 * Returns PDB format string with atoms positioned in 3D space.
 *
 * # Example (JS)
 * ```javascript
 * const pdbStr = module.generate_3d_from_smiles("c1ccccc1");
 * console.log(pdbStr);  // PDB file content
 * ```
 */
export function generate_3d_from_smiles(smiles: string): string;

/**
 * Generate energy-minimized 3D coordinates and return a PDB string.
 *
 * Runs distance-geometry placement followed by gradient-descent force-field
 * minimization. Faster than `generate_3d_pdb`, but the stereo may be wrong;
 * the force field is approximate (not MMFF94/UFF).
 */
export function generate_3d_minimized_pdb(mol: MolHandle): string;

/**
 * Generate 3D coordinates and minimize from SMILES string.
 * Pipeline: distance geometry → DREIDING minimization.
 * Better geometry quality than raw DG; suitable for graphics.
 *
 * # Example (JS)
 * ```javascript
 * const pdbStr = module.generate_3d_optimized_pdb("c1ccccc1");
 * console.log(pdbStr);  // PDB file with optimized geometry
 * ```
 */
export function generate_3d_optimized_pdb(smiles: string): string;

/**
 * Generate 3D coordinates for the molecule and return a PDB string.
 *
 * RDKit-compatible ETKDG (seed 42), the same as `generate_3d_etkdg_pdb`: the
 * coordinates have the stereo of the molecule. DREIDING-minimised coordinates
 * are returned when embedding fails.
 * Returns heavy-atom PDB (HETATM records, no explicit H).
 */
export function generate_3d_pdb(mol: MolHandle): string;

/**
 * Generic (atom-type-erased) Murcko scaffold of `mol`.
 *
 * All atoms become carbon and all bonds become single bonds, giving the pure
 * graph topology of the scaffold.
 */
export function generic_murcko_scaffold(mol: MolHandle): MolHandle;

/**
 * Return information about a single atom as a JSON object.
 *
 * `idx` is the 0-based atom index (matching `atoms()` order).
 * Returns `"null"` if `idx` is out of range.
 *
 * Fields: `element` (symbol), `hybridization` ("sp"/"sp2"/"sp3"),
 * `charge` (formal charge integer), `isAromatic` (bool),
 * `totalHydrogens` (attached H: bracket/inferred plus explicit H neighbors).
 * This excludes the atom itself when it is H; use `num_hydrogens` for the
 * molecule's total. Isotopic H neighbors count as hydrogen.
 * sp3d/sp3d2 (hypervalent P/S) are not distinguished from sp3/sp2.
 */
export function get_atom_info(mol: MolHandle, idx: number): string;

/**
 * Measure angle i-j-k in degrees from caller-supplied coordinates.
 */
export function get_bond_angle_from_coords_json(mol: MolHandle, coords_json: string, i: number, j: number, k: number): number;

/**
 * Return bond information as a JSON object, looked up by the two bonded atom indices.
 *
 * Useful when you know the atom indices from SMARTS matching or `data-atom-idx` SVG
 * attributes but not the bond index.  Returns `"null"` if no bond exists between them.
 *
 * Fields: same as `get_bond_info` plus `bondIdx` (u32).
 */
export function get_bond_between(mol: MolHandle, atom1: number, atom2: number): string;

/**
 * Return bond information as a JSON object, looked up by bond index.
 *
 * `idx` is the 0-based bond index (order matches `mol.bonds()` iteration).
 * Returns `"null"` if `idx` is out of range.
 *
 * Fields: `bondOrder` (1.0/1.5/2.0/3.0), `isAromatic` (bool),
 * `isInRing` (bool), `atomFrom` (u32), `atomTo` (u32).
 */
export function get_bond_info(mol: MolHandle, idx: number): string;

/**
 * Measure a bond length from caller-supplied coordinates.
 *
 * `coords_json` is `[[x,y,z], ...]` in molecule atom order. Unlike the
 * legacy SMILES convenience function, this does not generate a new
 * conformer, so callers can measure an imported or previously edited one.
 */
export function get_bond_length_from_coords_json(mol: MolHandle, coords_json: string, i: number, j: number): number;

/**
 * Get bond length in Ångströms between two atoms from a SMILES string.
 * Returns -1.0 if parsing fails or atom indices are out of range.
 *
 * # Arguments
 * - `smiles`: SMILES string
 * - `a`: first atom index
 * - `b`: second atom index
 *
 * # Example
 * ```javascript
 * const len = get_bond_length_json("CC", 0, 1);  // C-C single bond ≈ 1.54 Å
 * ```
 */
export function get_bond_length_json(smiles: string, a: number, b: number): number;

/**
 * All scalar molecular descriptors as a single JSON object.
 *
 * Keys use camelCase and match the individual `MolHandle` method names.
 * Drug-likeness rule outcomes are included as boolean fields.
 */
export function get_descriptors_json(mol: MolHandle): string;

/**
 * Measure dihedral i-j-k-l in degrees from caller-supplied coordinates.
 */
export function get_dihedral_from_coords_json(mol: MolHandle, coords_json: string, i: number, j: number, k: number, l: number): number;

/**
 * Get dihedral angle A—B—C—D in degrees from a SMILES string.
 * Returns null (JSON null) if any atom index is out of range or atoms are collinear.
 *
 * # Arguments
 * - `smiles`: SMILES string
 * - `a`, `b`, `c`, `d`: atom indices
 *
 * # Example
 * ```javascript
 * const dihedral = get_dihedral_json("CCCC", 0, 1, 2, 3);  // A-B-C-D
 * ```
 */
export function get_dihedral_json(smiles: string, a: number, b: number, c: number, d: number): any;

/**
 * RDKit-compatibility descriptor profile as JSON.
 *
 * This is deliberately separate from [`get_descriptors_json`]: the latter is
 * the historical native profile, while this profile uses the opt-in RDKit
 * molecular-weight, HBA, and aromatic-ring implementations.  Keeping the
 * boundary explicit prevents a compatibility correction from silently
 * changing the browser's native descriptor contract.
 */
export function get_rdkit_descriptors_json(mol: MolHandle): string;

/**
 * Compute GETAWAY descriptors (GEometry, Topology and Atom-Weights AssemblY) from 3D coords.
 *
 * Returns a JSON array of **19** values:
 * - `[0..7]`  H[1..8]  — leverage autocorrelation at topological lags 1–8
 * - `[8..15]` R[1..8]  — H[k] normalised by pair count W_k
 * - `[16]` Hmax, `[17]` Hmean, `[18]` Htot — per-atom leverage statistics
 *
 * Note: requires 3D coordinates (non-planar); for flat/2D structures the hat matrix
 * is degenerate and descriptors reflect squared centroid distances, not true leverage.
 */
export function getaway_descriptors_json(mol: MolHandle): string;

/**
 * Explicit checked binary64 Angstrom positions; raw parse/write is independent.
 */
export function gromos96_geometry_angstrom_json(text: string): string;

/**
 * Parse a ChemDraw XML (CDXML) string into a `MolHandle`.
 *
 * Compute an HDF fingerprint and return it as a JSON array of float32 values.
 *
 * Returns a unit-norm vector of length `dim` as a JSON number array.
 * Use cosine dot product for similarity: `a · b = sum(a[i]*b[i])`.
 *
 * ```js
 * const fp = JSON.parse(hdf_json(mol));        // float[] of length 1024
 * const sim = fp.reduce((s, v, i) => s + v * fp2[i], 0);  // cosine similarity
 * ```
 */
export function hdf_json(mol: MolHandle, dim: number, radius: number, seed: bigint): string;

/**
 * Identify functional groups. Returns a JSON array of objects:
 * `[{"atoms":[0,2,3],"type":"C,N,O"}, …]`
 */
export function identify_functional_groups(mol: MolHandle): string;

/**
 * @deprecated Not standard InChI. Use `standard_inchi_from_smiles` for database
 * lookup, or `approximate_inchi_from_smiles` for the same value under its new name.
 */
export function inchi_from_smiles(smiles: string): string;

/**
 * @deprecated Not standard InChI. Use `standard_inchikey_from_smiles` for database
 * lookup, or `approximate_inchikey_from_smiles` for the same value under its new name.
 */
export function inchikey_from_smiles(smiles: string): string;

/**
 * Invert a tetrahedral stereocenter and synchronize incident U/D wedge bonds.
 *
 * Recorded chirality is inverted even without a wedge; when a wedge/hash is
 * present its depiction marker is inverted too.
 * Returns error if atom_idx is invalid.
 */
export function invert_stereocenter_at(mol: MolHandle, atom_idx: number): MolHandle;

/**
 * Returns `true` if the SMILES string can be parsed without error.
 */
export function is_valid_smiles(s: string): boolean;

/**
 * Return a JSON array of `[mass_number, mass_da, natural_abundance]` tuples.
 * Abundance is a fraction or null if no positive value is reported. Null does
 * not imply instability. Half-lives and stability are not included.
 */
export function isotope_catalog_json(atomic_number: number): string;

/**
 * Compute the isotope Parent and return a status-shaped JSON result.
 */
export function isotope_parent_json(mol: MolHandle): string;

/**
 * Replace only ar bond tokens in a bounded neutral aromatic MOL2 record.
 * Retains atom types and every other source byte; errors throw, no partial text.
 */
export function kekulize_mol2_record(text: string): string;

/**
 * Per-atom Labute approximate surface area contributions as a JSON array of f64.
 *
 * Non-finite values (single-atom molecules etc.) are emitted as JSON `null`.
 */
export function labute_asa_per_atom_json(mol: MolHandle): string;

/**
 * Parse a LAMMPS data file (`read_data` format) and return every section
 * as JSON: `{"counts":[["atoms",120],["atom types",4],...],
 * "atom_style":"atomic"|"charge"|"molecular"|"full"|"<other>",
 * "simulation_box":{"lo":[x,y,z],"hi":[x,y,z],"tilt":[xy,xz,yz]|null},
 * "masses":[{"atom_type":N,"mass":N}],
 * "atoms":[{"id":N,"molecule_id":N|null,"atom_type":N,"charge":N|null,"x":N,"y":N,"z":N,"image":[ix,iy,iz]|null}],
 * "velocities":[{"atom_id":N,"vx":N,"vy":N,"vz":N}],
 * "bonds":[{"id":N,"bond_type":N,"atom1":N,"atom2":N}],
 * "unparsed_sections":[["Angles","<raw row text>"],...]}`. `atom_type`
 * must be exactly `"atomic"`/`"charge"`/`"molecular"`/`"full"` -- LAMMPS's
 * atom style is not recoverable from the file itself (see
 * [`chematic_mol::LammpsData`]'s module doc comment); any other value is
 * rejected with a JS error, matching
 * [`chematic_mol::LammpsDataError::UnsupportedAtomStyle`].
 *
 * This module has no bond-perception step of its own: `Angles`/
 * `Dihedrals`/`Impropers`/`*Coeffs`/any other section not listed above
 * are preserved verbatim (byte-for-byte, `#` comments included) in
 * `unparsed_sections`, not modeled field-by-field.
 */
export function lammps_data_to_json(text: string, atom_style: string): string;

/**
 * Like [`lammps_dump_cartesian_positions_json`], but returns a flat
 * `Float64Array` (`[x0,y0,z0,x1,y1,z1,...]`, 3 values per atom) instead
 * of a JSON `[[x,y,z],...]` array.
 *
 * **Behavioral difference from the JSON sibling**: when the frame has no
 * recognized coordinate columns, [`lammps_dump_cartesian_positions_json`]
 * returns JSON `null`; a `Float64Array` has no `null`, so this function
 * returns `Err` instead, with a message naming the columns it looked for.
 */
export function lammps_dump_cartesian_positions_f64(frame_json: string): Float64Array;

/**
 * Real Cartesian positions for a LAMMPS dump frame (in the JSON shape
 * [`lammps_dump_frame_to_json_str`] returns), resolved by delegating
 * directly to [`chematic_mol::LammpsDumpFrame::cartesian_positions`] --
 * this function does not reimplement any part of the box-bounds or
 * scaled-coordinate math itself; that method is the single place this
 * crate gets the (orthogonal or triclinic) transform right, and every
 * WASM caller must go through it rather than re-deriving the transform in
 * JS (the same reasoning behind this crate's OpenDX fail-closed unit
 * handling and QCSchema's single Bohr<->Ångström conversion point).
 *
 * - `x y z` columns: passed straight through.
 * - `xs ys zs` columns: transformed through `frame.box_bounds` (including
 *   the triclinic shear terms when a tilt is present).
 * - Neither present (including an `xu yu zu`-only frame -- "unwrapped" is
 *   a materially different physical quantity from a scaled coordinate,
 *   never resolved by this method): returns JSON `null`, not an error and
 *   not an empty array, matching
 *   [`chematic_mol::LammpsDumpFrame::cartesian_positions`]'s own
 *   `Option` semantics exactly.
 *
 * Returns JSON `[[x,y,z],...]` on success, in the same atom order as
 * `frame.rows`. See [`lammps_dump_cartesian_positions_f64`] for a flat
 * `Float64Array` sibling -- note its `null` case becomes an `Err` there
 * instead, a disclosed, real API-shape difference (a typed array has no
 * `null`).
 */
export function lammps_dump_cartesian_positions_json(frame_json: string): string;

/**
 * Parse a single LAMMPS dump/trajectory frame and return it as JSON:
 * `{"timestep":N,"num_atoms":N,
 * "box_bounds":{"lo":[x,y,z],"hi":[x,y,z],"tilt":[xy,xz,yz]|null},
 * "boundary_flags":["pp","pp","pp"],"column_names":[...],
 * "rows":[[...values, one per column_names entry...],...]}`.
 * `box_bounds` is already the resolved TRUE simulation box (the parser
 * applies [`chematic_mol::box_bounds_to_true`] internally before
 * `LammpsDumpFrame` is ever built) -- not the file's raw
 * `xlo_bound`/`xhi_bound`/... values. `rows` is the raw per-atom column
 * data as declared by `column_names`, which may be `x y z`
 * (already-Cartesian), `xs ys zs` (box-scaled), `xu yu zu` (unwrapped), or
 * any other dump-command column -- use
 * [`lammps_dump_cartesian_positions_json`] to resolve real Cartesian
 * positions from whichever convention is present, rather than
 * reimplementing that resolution/transform in JS.
 */
export function lammps_dump_frame_to_json_str(text: string): string;

/**
 * Flattens a LAMMPS dump frame's `rows` (JSON shape
 * [`lammps_dump_frame_to_json_str`] returns) into a single flat
 * `Float64Array`, row-major (atom 0's `column_names.len()` values, then
 * atom 1's, ...). The caller already has `column_names` from
 * [`lammps_dump_frame_to_json_str`] and can compute the row length
 * itself (`column_names.length`); no separate row-length accessor is
 * provided here.
 */
export function lammps_dump_rows_f64(frame_json: string): Float64Array;

/**
 * Parse every frame of a LAMMPS dump/trajectory file and return them as a
 * JSON array (same per-frame shape as [`lammps_dump_frame_to_json_str`]).
 *
 * This reads the whole input, parses it fully, and returns every frame at
 * once -- [`chematic_mol::LammpsDumpReader`]'s per-frame streaming
 * iteration (reading one frame at a time from a `BufRead` without holding
 * the whole trajectory in memory) has no natural equivalent across the
 * JS/WASM boundary in this first pass and is deliberately not exposed
 * here, not silently dropped: a JS caller with a truly large trajectory
 * that needs bounded memory should process it server-side instead.
 */
export function lammps_trajectory_to_json(text: string): string;

/**
 * Return the largest fragment of `mol` (salt/solvent stripping).
 *
 * For single-component molecules returns a copy of the same molecule.
 */
export function largest_fragment(mol: MolHandle): MolHandle;

/**
 * Per-atom Crippen LogP contributions as a JSON array of f64.
 *
 * Index `i` corresponds to atom `i` in `mol.atoms()` order.
 */
export function logp_per_atom_json(mol: MolHandle): string;

/**
 * Explicit checked binary64 Angstrom positions; raw parse/write is independent.
 */
export function lpmd_positions_angstrom_json(text: string): string;

/**
 * MACCS 166-bit structural keys fingerprint as a byte array (21 bytes, LSB-first).
 *
 * Bit `i` (0-indexed) corresponds to MACCS key `i+1`.
 */
export function maccs_bitvec(mol: MolHandle): Uint8Array;

/**
 * Find all SMARTS matches in a molecule given only SMILES strings.
 *
 * Convenience wrapper around `smarts_match_atoms` that accepts raw SMILES
 * instead of a `MolHandle`.  Returns the same JSON format: `[[0,1],[3,4]]`.
 * Returns a JS error on SMILES or SMARTS parse failure.
 */
export function match_smarts_smiles(smiles: string, smarts: string): string;

/**
 * Select `n` maximally-diverse molecules (MaxMin algorithm, ECFP4 Tanimoto).
 *
 * `smiles_json` — a JSON array of SMILES strings, e.g. `["CC","c1ccccc1","CCO"]`.
 * Returns a JSON array of 0-based indices into the input array.
 * Returns a JS error if any SMILES fails to parse (indices would otherwise shift).
 */
export function maxmin_picks_ecfp4_json(smiles_json: string, n: number): string;

/**
 * MCS SMARTS with status, preserving atom and bond query alternatives.
 *
 * Uses the same JSON input and configuration as `mcs_smiles_json_with_config`.
 * `bondCountFirst` (default `true`) maximizes bonds first, then atoms. Set `rdkitView`
 * to search RDKit-parity aromatic and cleanup views, with fallible preparation
 * outside the search timeout; the query describes the prepared graphs.
 * Charge and isotope predicates are preserved. `matchChiralTag` retains
 * absolute tetrahedral orientation with at least three common bonds and
 * chirality presence on smaller frames. Other stereo raises a serialization error.
 */
export function mcs_smarts_json_with_config(smiles_json: string, config_json: string): string;

/**
 * Maximum Common Substructure of a set of molecules, returned as a canonical SMILES string.
 * Uses RDKit `FindMCS` defaults (`CompareOrder` bonds, bond-first).
 *
 * `smiles_json` — a JSON array of at least 2 SMILES strings.
 * Returns the MCS SMILES, or `"null"` when no common substructure was found.
 * Returns a JS error on SMILES parse failure.
 */
export function mcs_smiles_json(smiles_json: string): string;

/**
 * Full `McsConfig` + `McsOutcome`-aware MCS search.
 *
 * `smiles_json` — JSON array of at least 2 SMILES strings.
 * `config_json` — a JSON object with any subset of `McsConfig`'s fields
 * (camelCase keys, all optional; `bondCompare` defaults to `"order"` and
 * `bondCountFirst` to `true`, RDKit `FindMCS` defaults, the rest to
 * `McsConfig::default()`):
 * `matchBonds`, `minAtoms`, `timeoutMs`, `ringMatchesRingOnly`,
 * `completeRingsOnly`, `atomCompare` (`"elements"` | `"any_heavy_atom"` |
 * `"rdkit_any_heavy_atom"` |
 * `"any"` | `"isotopes"`), `bondCompare` (`"order"` | `"order_or_aromatic"` | `"any"`),
 * `bondCountFirst`,
 * `matchChiralTag`, `matchCharge`, `matchIsotope`, `maximizeBonds`,
 * `maxSearchNodes`, and the RDKit FMCS options `threshold` (fraction of
 * inputs that must contain the MCS), `matchValences`, `ringCompare`
 * (`"ignore"` | `"permissive"` | `"strict"`) and `seedSmarts`. With
 * `timeoutMs` and no `maxSearchNodes`, the timeout alone bounds the search
 * (as in RDKit `FindMCS`); otherwise the default node limit applies.
 *
 * Returns a JSON object with `smiles`, `wasTimedOut`, and
 * `wasResourceLimited`. `smiles` is `null` when there is no common
 * substructure; the two status fields distinguish deadline expiry from a
 * configured input/search limit. A returned partial result is not proven
 * optimal when either status is true.
 */
export function mcs_smiles_json_with_config(smiles_json: string, config_json: string): string;

/**
 * MCS with ring-awareness constraints.
 *
 * `smiles_json` — JSON array of at least 2 SMILES strings.
 * `ring_matches_ring_only` — ring atoms may only match ring atoms.
 * `complete_rings_only` — partial ring inclusion is removed from the result.
 * Returns the MCS SMILES, or `"null"` when no common substructure was found.
 */
export function mcs_smiles_json_with_ring_config(smiles_json: string, ring_matches_ring_only: boolean, complete_rings_only: boolean): string;

/**
 * MinHash fingerprint (128 hashes) as JSON.
 *
 * Returns `{"num_hashes":128,"hashes":[u64,...]}`.
 * Use `tanimoto_mhfp_smiles` for direct SMILES-to-SMILES similarity.
 */
export function mhfp_hashes_json(mol: MolHandle): string;

/**
 * Optimize molecular geometry using DREIDING force field.
 *
 * Performs geometry minimization with DREIDING force field parameters.
 * Returns minimized coordinate PDB.
 *
 * # Arguments
 * * `mol` - Molecule to optimize
 *
 * # Returns
 * PDB format string with optimized coordinates
 */
export function minimize_dreiding_json(mol: MolHandle): string;

/**
 * Minimize geometry using MMFF94 steepest descent (Halgren 1996 full parameters).
 * Generates 3D coords internally if needed.
 * Returns JSON: {"energy":E,"rmsd":R,"converged":true,"iterations":N} or {"error":"..."}.
 */
export function minimize_mmff94_json(mol: MolHandle, max_iter: number): string;

/**
 * Minimize geometry using MMFF94 L-BFGS (faster convergence than steepest descent).
 * Returns JSON: {"energy":E,"rmsd":R,"converged":true,"iterations":N} or {"error":"..."}.
 */
export function minimize_mmff94_lbfgs_json(mol: MolHandle, max_iter: number): string;

/**
 * MMFF94 optimization that says whether it worked.
 *
 * Returns `{"status":"...","coords":[...],"energy":E|null,"detail":...,
 * "implicit_hydrogens":bool}` with the statuses of the Python
 * `Mol.minimize_mmff94_report`, or `{"ok":false,...}` for unreadable input.
 */
export function minimize_mmff94_report_json(mol: MolHandle, coords_json: string, max_iterations: number): string;

/**
 * Minimise a molecule's geometry using the Universal Force Field (UFF).
 *
 * `coords_json` — JSON array of `[x,y,z]` arrays (Å), one per atom.
 * `max_iter` — maximum iterations (0 = default 500).
 *
 * Returns JSON: `{"coords":[[x,y,z],...], "energy":float, "iterations":int, "converged":bool, "sound":bool, "worst_bond_length":float, "rejected_unsound_step":bool}`
 * or `{"error":"<msg>"}` on failure. `sound` is all-finite coordinates and
 * no bond stretched past a sane covalent-bond length — independent of
 * `converged`, since steepest descent often reports `converged:false` on
 * geometries that are perfectly fine but simply haven't hit the tight
 * RMS-gradient threshold yet. Check `sound`, not just `converged`, before
 * trusting a result.
 */
export function minimize_uff_json(smiles: string, coords_json: string, max_iter: number): string;

/**
 * Cartesian coordinates from an mmCIF file, in the SAME atom order
 * [`mol_from_mmcif`] returns topology for. Returns JSON `[[x,y,z],...]`
 * (Å).
 */
export function mmcif_coords_json(text: string): string;

/**
 * Parse an mmCIF file and return every `_atom_site` field (occupancy,
 * B-factor, chain/residue bookkeeping, formal charge, model number, ...),
 * the unit cell, space group, and any loop column this reader saw but
 * does not model, as JSON: `{"atoms":[{...}],"cell":{...}|null,
 * "space_group":"..."|null,"unhandled_columns":[...]}`. See
 * [`chematic_mol::MmcifAtomRecord`]'s doc comment for each atom field's
 * exact source column and defaulting rule.
 */
export function mmcif_to_json(text: string): string;

/**
 * Checked legacy MMFF94 charges.
 *
 * Returns `{"charges":[...]}` or a typed `{"error":"unsupported_element",...}`
 * object instead of silently returning zeros for an unparameterized atom.
 */
export function mmff94_charges_checked_json(mol: MolHandle): string;

/**
 * MMFF94 partial charges (BCI table, ±0.1e accuracy) as a JSON array of f64.
 *
 * Uses Bond Charge Increment (BCI) model (Halgren 1996) for 25 common bond types.
 * Returns `[q0, q1, ..., qN]` — one value per heavy atom.
 * Total charge equals the sum of formal charges (charge conserved).
 */
export function mmff94_charges_json(mol: MolHandle): string;

/**
 * Compute MMFF94-style atom-typed partial charges (improved over element-pair BCI).
 * Returns JSON: {"charges":[f64,...]} or {"error":"..."}.
 * Uses atom-type classification (Csp3/Ccarbonyl/Ohydroxyl/Oester/Nar/NarH etc.)
 * for better accuracy (~±0.02e) vs element-pair BCI (~±0.05e).
 */
export function mmff94_charges_typed_json(mol: MolHandle): string;

/**
 * Compute MMFF94 energy breakdown for EXPLICIT, caller-supplied 3D
 * coordinates -- unlike `mmff94_energy_breakdown_json`, this reads the
 * geometry the caller actually has (e.g. from `pdb_coords_json`,
 * `generate_3d_coords_json`, `generate_3d_etkdg_coords_json`, or an
 * externally computed conformer) instead of silently generating a fresh
 * rule-based one, matching the Python binding's
 * `mol.mmff94_energy_breakdown(coords)` contract (issue #90).
 *
 * `coords_json` -- JSON array of `[x,y,z]` arrays (Å), one per heavy atom,
 * in the same atom order as `mol`.
 *
 * Returns JSON `{"bond":B,"angle":A,"stretch_bend":S,"torsion":T,"oop":O,
 * "vdw":V,"electrostatic":E,"total":X}` at full `f64` round-trip precision
 * (not rounded -- this API exists specifically for oracle comparison
 * against the Python binding, where 4-decimal rounding would mask
 * sub-1e-4 discrepancies), or `{"error":"<msg>"}` on malformed JSON, a
 * non-finite coordinate, or a coordinate-count/atom-count mismatch. Never
 * falls back to a generated conformer.
 */
export function mmff94_energy_breakdown_from_coords_json(mol: MolHandle, coords_json: string): string;

/**
 * [`mmff94_energy_breakdown_from_coords_json`] with
 * `ignore_interfrag_interactions`: `true` leaves out van der Waals and
 * electrostatic pairs between disconnected fragments, as RDKit's
 * `MMFFGetMoleculeForceField` does by default.
 */
export function mmff94_energy_breakdown_from_coords_json_with_options(mol: MolHandle, coords_json: string, ignore_interfrag_interactions: boolean): string;

/**
 * Computes energy on an internally generated conformer.
 * `MolHandle` stores topology only; coordinates previously read from PDB/XYZ
 * are not used by this function.
 * Use [`mmff94_energy_breakdown_from_coords_json`] for explicit coordinates.
 *
 * Returns JSON: {"bond":B,"angle":A,"torsion":T,"vdw":V,"elec":E,"total":X} or {"error":"..."}.
 */
export function mmff94_energy_breakdown_json(mol: MolHandle): string;

/**
 * Compute MMFF94 partial charges using numeric atom types (Halgren 1996 eq. 15).
 * Returns JSON: {"charges":[-0.28,0.15,...]} or {"error":"..."}.
 */
export function mmff94_partial_charges_json(mol: MolHandle): string;

/**
 * Find matched molecular pairs in a set of molecules as JSON.
 *
 * `smiles_json` — JSON array of SMILES strings to analyze.
 *
 * Returns a JSON array of matched pairs:
 * ```json
 * [
 *   {
 *     "mol_a": "CC(=O)Oc1ccccc1",
 *     "mol_b": "CC(=O)Nc1ccccc1",
 *     "core": "c1ccccc1[*]",
 *     "fragment_a": "[*]OC(C)=O",
 *     "fragment_b": "[*]NC(C)=O"
 *   }
 * ]
 * ```
 *
 * Each pair represents molecules that share a common core scaffold but differ
 * by exactly one structural fragment at a single BRICS-breakable bond cut.
 *
 * Returns a JS error if any SMILES fails to parse.
 */
export function mmp_pairs_json(smiles_json: string): string;

/**
 * Parse a Tripos MOL2 string and return SMILES.
 *
 * Returns `"error:<msg>"` on failure.
 */
export function mol2_to_smiles(mol2_str: string): string;

/**
 * Parse a MOL V2000 string and return 2D coordinates as a JSON array.
 *
 * Returns `[[x0,y0],[x1,y1],...]` in atom-insertion order.
 * Coordinates are in Ångström as stored in the MOL file.
 */
export function mol_block_coords_json(mol_block: string): string;

/**
 * Serialize a SMILES string directly to a MOL V2000 block with 2D coordinates.
 *
 * Returns a JS error on SMILES parse failure.
 */
export function mol_block_from_smiles(smiles: string): string;

/**
 * Rejected wedge/hash stereocenters for a MOL V2000 block, as JSON.
 *
 * Companion to [`mol_from_sdf_block`]/[`mol_block_coords_json`] -- returns
 * `[{"atom_idx":N,"reason":"..."}]`, empty unless a wedge/hash bond was
 * present at some center and got rejected. See
 * `crates/chematic-py/src/formats.rs`'s `from_mol_block_with_diagnostics`
 * for the reason vocabulary (kept identical across bindings).
 */
export function mol_block_stereo_diagnostics_json(mol_block: string): string;

/**
 * The stereo [`to_mol_block`] does not carry, as JSON:
 * `{"centres": [atom...], "double_bonds": [bond...],
 * "non_tetrahedral_centres": [atom...], "stereo_groups_dropped": bool}`.
 */
export function mol_block_stereo_loss_json(mol: MolHandle): string;

/**
 * Project explicit CCD topology. Unassigned stereo annotations require
 * explicit loss consent; coordinates remain in parse_ccd_json's record.
 */
export function mol_from_ccd(text: string, allow_stereo_loss: boolean): MolHandle;

/**
 * Only the first molecular fragment in the document is returned.
 * Returns a JS error if the document cannot be parsed.
 */
export function mol_from_cdxml(cdxml: string): MolHandle;

/**
 * Read the first CDXML fragment, optionally inferring Bold/Hash stereo.
 * Non-directional displays are heuristic: ambiguous or degenerate drawings
 * remain unassigned. `false` has the same behavior as `mol_from_cdxml`.
 */
export function mol_from_cdxml_with_options(cdxml: string, infer_nondirectional_stereo: boolean): MolHandle;

/**
 * Parse a ChemicalJSON (CJSON) string into a `MolHandle`.
 *
 * Coordinates and CJSON-specific metadata are intentionally not retained by
 * this topology handle; use `convert_common_format` when a serialized CJSON
 * round trip is required.
 */
export function mol_from_cjson(json: string): MolHandle;

/**
 * Parse a CML string into a `MolHandle`.
 *
 * Returns a JS error if the CML is invalid (unknown element, bad bond, etc.).
 */
export function mol_from_cml(cml: string): MolHandle;

/**
 * Parse a structurally valid, non-empty CML string into a `MolHandle`.
 *
 * This opt-in strict boundary rejects missing/empty molecules and malformed
 * XML while `mol_from_cml` retains its historical lenient behavior.
 */
export function mol_from_cml_strict(cml: string): MolHandle;

/**
 * Parse a Gaussian Cube file and return a `MolHandle` (topology only --
 * element list, no bonds; Cube carries no bond table). Use
 * [`cube_grid_json`] to recover coordinates, the scalar field, and the
 * grid geometry.
 */
export function mol_from_cube(text: string): MolHandle;

/**
 * Parse an Extended XYZ (extxyz) frame and return a `MolHandle` (topology +
 * element/position only; use [`extxyz_frame_json`] to recover coordinates,
 * cell, per-atom properties and frame metadata in the SAME atom order).
 *
 * A plain XYZ file (free-form comment, no `Lattice=`/`Properties=`) parses
 * too. Only the first frame of a multi-frame file is read.
 *
 * Returns a JS error on parse failure or if the frame exceeds the WASM
 * atom-count limit. Coordinates, cell entries and R atom data must be finite;
 * nonzero decimals that round to binary64 zero are refused.
 */
export function mol_from_extxyz(text: string): MolHandle;

/**
 * Parse an mmCIF file and return a `MolHandle` (topology only -- element
 * list, no bonds; mmCIF's `_atom_site` category carries no connectivity).
 * Includes every model's atoms if the file has more than one -- use
 * [`mmcif_to_json`] to get each atom's `model_num` for filtering. Use
 * [`mmcif_coords_json`] to recover coordinates in the same atom order.
 */
export function mol_from_mmcif(text: string): MolHandle;

/**
 * Parse chematic's atom-record MolJSON graph dialect, not oxpig MolJSON.
 * Range/type checks, exact bond orders (4 = quadruple), unique keys/IDs and
 * valid nonduplicate bonds are enforced. Throws on invalid input; source
 * metadata and stereochemistry are outside this graph profile.
 */
export function mol_from_moljson(json: string): MolHandle;

/**
 * Parse an ORCA input file (`.inp`) and return a `MolHandle` (topology
 * only -- element list, no bonds; ORCA input carries no bond table).
 * Returns a JS error unless the file's coordinate block is an embedded
 * `* xyz ... *` block -- `xyzfile`/`gzmtfile`/`int` (Z-matrix) blocks
 * carry no atom list to convert, or none is present at all. Use
 * [`orca_input_coords_json`] to recover coordinates + charge +
 * multiplicity in the same atom order, or [`orca_input_to_json`] for the
 * full input (comments/keywords/blocks/any coordinate-block kind).
 */
export function mol_from_orca_input(text: string): MolHandle;

/**
 * Parse a PDB file and return a `MolHandle` (topology only; coordinates are
 * discarded -- use [`pdb_coords_json`] to recover them in the SAME atom
 * order, and [`mmff94_energy_breakdown_from_coords_json`] to score them
 * without chematic regenerating a fresh conformer).
 *
 * Uses CONECT records for connectivity if present; otherwise infers bonds from
 * atom distances (the same heuristic as the internal `pdb_to_molecule` function).
 */
export function mol_from_pdb(pdb: string): MolHandle;

/**
 * Explicit CONECT graph, without distance-based bonding. Only unmodelled,
 * single-location atoms with explicit element fields are accepted.
 */
export function mol_from_pdb_conect(input: string, allow_extended_targets: boolean): MolHandle;

/**
 * Strict PDB parser. Unlike [`mol_from_pdb`], malformed ATOM/HETATM fields
 * return an error instead of producing a partially recovered molecule.
 */
export function mol_from_pdb_strict(pdb: string): MolHandle;

/**
 * Parse an AutoDock PDBQT block into a topology handle.
 *
 * Coordinates and partial charges are discarded; use `pdbqt_atom_data_json`
 * when those arrays are needed. No bonds are inferred. Invalid records
 * return a JS error instead of a partial molecule.
 */
export function mol_from_pdbqt(pdbqt: string): MolHandle;

/**
 * Parse a PQR file and return a `MolHandle` (topology only -- element
 * list inferred per-atom, no bonds; PQR carries no connectivity). Use
 * [`pqr_coords_json`] to recover coordinates in the same atom order.
 */
export function mol_from_pqr(text: string): MolHandle;

/**
 * Parse a QCSchema `qcschema_molecule` JSON document and return a
 * `MolHandle` (topology + `atomic_numbers`-derived isotopes -- no bonds
 * unless the document's optional `connectivity` list is present, in which
 * case those bond orders are mapped onto the nearest
 * [`chematic_core::BondOrder`]). Use [`qcschema_molecule_coords_json`] to
 * recover coordinates (converted Bohr -> Å) plus molecular
 * charge/multiplicity, in the same atom order.
 */
export function mol_from_qcschema_molecule(json: string): MolHandle;

/**
 * Parse a MOL V2000 block and return a `MolHandle`.
 *
 * Returns a JS error string on parse failure.
 */
export function mol_from_sdf_block(block: string): MolHandle;

/**
 * Parse a MOL V3000 block and return a `MolHandle`.
 *
 * Returns a JS error string on parse failure.
 */
export function mol_from_v3000_block(block: string): MolHandle;

/**
 * Parse an XYZ file and return a `MolHandle` (topology only; coordinates are discarded).
 *
 * Returns a JS error on parse failure, nonfinite coordinates or a nonzero
 * decimal coordinate that rounds to binary64 zero. Literal signed zero and
 * finite subnormals remain valid.
 */
export function mol_from_xyz(xyz: string): MolHandle;

/**
 * Return the index that would be assigned to an atom appended to `mol`.
 */
export function mol_next_atom_idx(mol: MolHandle): number;

/**
 * Rejected wedge/hash stereocenters for a MOL V3000 block, as JSON. Same
 * shape as [`mol_block_stereo_diagnostics_json`] but for V3000 input.
 */
export function mol_v3000_stereo_diagnostics_json(block: string): string;

/**
 * Return a new `MolHandle` with one atom appended.
 *
 * The second return value is the new atom's index (as a JS number).
 * Use `with_atom_added_idx` to retrieve the index.
 */
export function mol_with_atom_added(mol: MolHandle, element_symbol: string): MolHandle;

/**
 * Return a new `MolHandle` with the formal charge of atom `idx` changed.
 *
 * Returns a JS error if `idx` is out of range.
 */
export function mol_with_atom_charge(mol: MolHandle, idx: number, charge: number): MolHandle;

/**
 * Return a new `MolHandle` with the element of atom `idx` changed.
 *
 * `element_symbol` — periodic-table symbol, e.g. `"N"`, `"O"`, `"Cl"`.
 * Returns a JS error if `idx` is out of range or the symbol is unknown.
 */
export function mol_with_atom_element(mol: MolHandle, idx: number, element_symbol: string): MolHandle;

/**
 * Return a molecule with atom `idx` changed to `*`, `R`, or `R<n>`.
 */
export function mol_with_atom_pseudo_label(mol: MolHandle, idx: number, label: string): MolHandle;

/**
 * Return a new `MolHandle` with atom `idx` and all its bonds removed.
 *
 * Atom indices above `idx` shift down by 1.  Returns a JS error if `idx`
 * is out of range.
 */
export function mol_with_atom_removed(mol: MolHandle, idx: number): MolHandle;

/**
 * Return a new `MolHandle` with one bond added between `a` and `b`.
 *
 * `order` — 1 = single, 2 = double, 3 = triple.
 * Returns a JS error if the bond already exists or `a == b`.
 */
export function mol_with_bond_added(mol: MolHandle, a: number, b: number, order: number): MolHandle;

/**
 * Return a new `MolHandle` with bond `idx` removed.
 *
 * Atom indices are unchanged; bond indices above `idx` shift down.
 * Returns a JS error if `idx` is out of range.
 */
export function mol_with_bond_removed(mol: MolHandle, idx: number): MolHandle;

export function molden_from_record_json(json: string): string;

export function molden_record_json(text: string): string;

/**
 * Generate a complete molecular report (JSON string) from a SMILES.
 * Returns the JSON representation of a `MoleculeReport` struct.
 *
 * # Example (JS)
 * ```javascript
 * const json = module.molecule_report_json("CC(=O)Oc1ccccc1C(=O)O");
 * const report = JSON.parse(json);
 * console.log(report.canonical_smiles, report.descriptors.tpsa);
 * ```
 */
export function molecule_report_json(smiles: string): string;

/**
 * Write a Molpro XYZ geometry from a JSON array of atoms; no electronic state is inferred.
 */
export function molpro_geometry_from_json(text: string): string;

/**
 * Concrete CDX/CDXML fragment handles, in source fragment order.
 */
export function mols_from_chemdraw_block(data: Uint8Array | number[], format: string, allow_metadata_loss: boolean): MolHandle[];

/**
 * MQN descriptor (42 integer values: Molecular Quantum Numbers).
 */
export function mqn_json(mol: MolHandle): string;

/**
 * Per-atom molar refractivity contributions as a JSON array of f64.
 */
export function mr_per_atom_json(mol: MolHandle): string;

/**
 * Parse an MRC2014 scalar map (modes 0, 1, 2 and 6) into the same grid
 * JSON shape as [`cube_grid_json`]. The caller must choose `header` or
 * `start_indices` for the origin; original header metadata is discarded.
 * Input is limited to `WASM_MAX_INPUT_BYTES` and one million grid points.
 */
export function mrc_grid_json(bytes: Uint8Array | number[], origin_policy: string): string;

/**
 * Murcko scaffold of `mol` — the ring system plus linkers, side-chains removed.
 *
 * Returns a new `MolHandle`.  For acyclic molecules returns an empty molecule.
 */
export function murcko_scaffold(mol: MolHandle): MolHandle;

/**
 * Read an English chemical name (`(2R)-butan-2-ol`, `ethyl
 * 4-aminobenzoate`) into a `MolHandle`, offline.
 *
 * Returns a JS error that says what could not be read and where; an
 * unsupported or ambiguous name is never guessed.
 */
export function name_to_mol(name: string): MolHandle;

/**
 * Canonical tautomer of `mol` by chematic's own rules (`canonical_tautomer`
 * up to 1.4). It keeps stereocenters.
 */
export function native_canonical_tautomer(mol: MolHandle): MolHandle;

/**
 * Charge Parent by chematic's own rules (`charge_parent_json` up to 1.4).
 */
export function native_charge_parent_json(mol: MolHandle): string;

/**
 * Fragment Parent by chematic's own rules (`fragment_parent_json` up to 1.4).
 */
export function native_fragment_parent_json(mol: MolHandle): string;

/**
 * Find the k nearest neighbours of a query SMILES in a list of db SMILES.
 *
 * `db_smiles_json`: JSON array of SMILES strings, e.g. `["CC","c1ccccc1"]`.
 * Returns JSON: `[{"index":0,"tanimoto":0.95},...]` sorted by descending Tanimoto.
 * Returns `"error:<msg>"` on parse failure.
 */
export function nearest_neighbors_json(query_smiles: string, db_smiles_json: string, k: number): string;

/**
 * Neutralize formal charges on `mol` by proton addition/removal.
 *
 * Returns a new `MolHandle` with all formal charges set to zero where possible.
 */
export function neutralize_charges(mol: MolHandle): MolHandle;

/**
 * Parse and re-serialize CXSMILES, preserving supported CX metadata.
 * Returns error if atom count exceeds 10,000.
 */
export function normalize_cxsmiles(s: string): string;

/**
 * Normalize supported wavy pairs; rejects metadata the checked writer cannot preserve.
 * Atom values, coordinates, zero and dative bonds, supported wedges and atom stereo groups are retained.
 * Unknown field classes are rejected; not all known-field payloads are validated.
 */
export function normalize_cxsmiles_wavy_checked(s: string): string;

/**
 * Enhanced-atom-stereo reaction CXSMILES with group indices remapped after
 * component/atom ordering (RDKit #9732). Other CX fields are rejected.
 */
export function normalize_reaction_cxsmiles(text: string, canonical: boolean): string;

/**
 * Parse and re-serialise a reaction SMILES string, returning the normalised form.
 *
 * Useful for validating reaction SMILES and obtaining a canonical representation.
 * Returns a JS error on parse failure.
 */
export function normalize_reaction_smiles(rxn_smiles: string): string;

/**
 * Apply one bounded metadata edit without changing atom ownership or linkage
 * topology. Returns the same tagged envelope as validation.
 */
export function nucleic_acid_apply_json_command(document_json: string, command_json: string): string;

/**
 * Validate and normalize a bounded `chematic.nucleic-acid.v1` document.
 *
 * Returns a stable JSON envelope with either `ok: true` and the normalized
 * document or `ok: false` and a typed error category.
 */
export function nucleic_acid_validate_json(document_json: string): string;

/**
 * JSON union of RDKit isotope masses and NUBASE2020 ground-state lifetimes.
 * Missing fields are null. Lifetime values preserve source qualifiers and units.
 */
export function nuclide_info_json(atomic_number: number): string;

/**
 * Total hydrogen nuclei: explicit nodes plus attached bracket/inferred H.
 * Isotopic, charged, bridging and disconnected H nodes each count once.
 */
export function num_hydrogens(mol: MolHandle): number;

export function nwchem_geometry_from_json(json: string): string;

export function nwchem_geometry_json(text: string): string;

/**
 * Write Open Babel ADF Cartesian input from a JSON molecule record.
 */
export function openbabel_adf_from_json(json: string): string;

/**
 * Parse an OpenDX (APBS scalar-field subset) file and return its full
 * [`chematic_mol::VolumetricGrid`] as JSON (same shape as
 * [`cube_grid_json`]; `atoms` is always empty -- OpenDX has no atom
 * section). No `mol_from_opendx` is provided: an OpenDX grid never carries
 * atoms, so a `MolHandle` from one would always be empty and is not a
 * useful binding.
 */
export function opendx_grid_json(text: string): string;

/**
 * `[nx, ny, nz]` for an OpenDX file's grid, as a `Uint32Array`.
 */
export function opendx_shape_u32(text: string): Uint32Array;

/**
 * Flat `values` from an OpenDX file's grid, as a `Float64Array` -- same
 * data [`opendx_grid_json`]'s `"values"` field carries.
 */
export function opendx_values_f64(text: string): Float64Array;

/**
 * Read ordered Cartesian values and explicit Angstrom/Bohr units; no rescaling.
 * Refuses ambiguous/unsupported unit or coordinate declarations and %coords.
 * Atom extras remain opaque; no external geometry resources are opened.
 */
export function orca_cartesian_geometry_json(text: string): string;

/**
 * Coordinates + charge + multiplicity from an ORCA input file's embedded
 * `* xyz ... *` block, in the SAME atom order [`mol_from_orca_input`]
 * returns topology for. Returns JSON
 * `{"coords":[[x,y,z],...],"charge":0,"multiplicity":1}`, or a JS error
 * under the same conditions as [`mol_from_orca_input`].
 * This legacy view returns only Angstrom input. Bohr, conflicting units and
 * %coords overrides are refused; use [`orca_cartesian_geometry_json`] instead.
 */
export function orca_input_coords_json(text: string): string;

/**
 * Parse an ORCA input file and return every field as JSON:
 * `{"comments":[...],"keywords":[...],
 * "blocks":[{"name":"scf","raw":"...","has_end":true},...],
 * "coords":{"type":"xyz"|"xyzfile"|"gzmtfile"|"internal",...}|null}`.
 * See [`chematic_mol::OrcaInput`]'s doc comment for each field's meaning.
 */
export function orca_input_to_json(text: string): string;

/**
 * Parse an ORCA output file (`.out`/`.log`) and return every extracted
 * field as JSON: `{"charge":N|null,"multiplicity":N|null,
 * "final_energy_hartree":N|null,
 * "trajectory":[{"elements":[...],"coords":[[x,y,z],...]},...],
 * "frequencies_cm1":[...],
 * "termination":{"kind":"normal"|"error"|"incomplete","detail":"..."?},
 * "optimization_convergence":"not_requested"|"converged"|"not_converged"|"unknown"}`.
 * No writer is provided -- an ORCA output file is a job log, not a
 * document this crate constructs.
 */
export function orca_output_to_json(text: string): string;

/**
 * PAINS alerts restricted to RDKit FilterCatalog families: `families` is a
 * string of `A`, `B` and/or `C` (e.g. `"AB"`). Returns JSON
 * `[[name, [atom, ...]], ...]`.
 */
export function pains_matches_in_families_json(mol: MolHandle, families: string): string;

/**
 * PAINS structural alert names matched by `mol` as a JSON array.
 *
 * Returns `[]` when no alerts fire, or e.g. `["ene_six_het_A(483)"]`.
 * Use alongside `pains_passes()` to know *which* alerts triggered.
 */
export function pains_matches_json(mol: MolHandle): string;

/**
 * Read a bounded Open Babel Cartesian ADF template as JSON.
 */
export function parse_adf_input_json(text: string): string;

/**
 * Read an ADF output as JSON: the ATOMS table, optimization steps, bonding and
 * step energies, charge, multiplicity.
 */
export function parse_adf_output_json(text: string): string;

/**
 * Read a Alchemy file as editable JSON (plus `atomic_numbers`).
 */
export function parse_alchemy_json(text: string): string;

/**
 * Read a bounded Ball and Stick record as JSON.
 */
export function parse_ball_stick_json(text: string): string;

/**
 * Read a Biosym CAR file as editable JSON (plus `atomic_numbers`).
 */
export function parse_biosym_car_json(text: string): string;

/**
 * Read a bounded Cacao Cartesian record as JSON.
 */
export function parse_cacao_json(text: string): string;

/**
 * Read a CASTEP .castep output as JSON: every run and ionic step with cell
 * and positions (Å), energies (eV), forces (eV/Å) and stress (GPa).
 */
export function parse_castep_output_json(text: string): string;

/**
 * One CCD template including source IDs, charges, explicit bonds, optional
 * coordinates and unassigned stereo labels. No atom_site bond perception.
 */
export function parse_ccd_json(text: string): string;

/**
 * Read a Chem3D Cartesian file as editable JSON (plus `atomic_numbers`).
 */
export function parse_chem3d_json(text: string): string;

/**
 * Inspect strictly validated CJSON with exact source and opaque field paths.
 */
export function parse_cjson_record_json(text: string): string;

/**
 * Read a one-step CML reaction with atom-ordered 2D and/or 3D coordinates.
 */
export function parse_cml_reaction_geometry_json(text: string): string;

/**
 * Read a one-step CML Reaction with graph-only molecular components.
 */
export function parse_cml_reaction_json(text: string): string;

/**
 * Read a bounded CRK structure as JSON.
 */
export function parse_crk_json(text: string): string;

/**
 * Read a CSSR file as editable JSON (plus `atomic_numbers`).
 */
export function parse_cssr_json(text: string): string;

/**
 * Parse CXSMARTS and return preserved metadata as JSON.
 * Returns error if atom count exceeds 10,000.
 */
export function parse_cxsmarts_json(s: string): string;

/**
 * Parse CXSMILES and return preserved metadata as JSON.
 *
 * Metadata includes atom labels, molfile atom values, properties, radicals,
 * coordinates and supported bond annotations. The `cxsmiles` field uses the
 * legacy writer and does not retain atom values or coordinates. Its wavy bond indices and
 * start atoms are not guaranteed to round-trip; use `wavyBonds` to inspect
 * input and `normalize_cxsmiles_wavy_checked` for supported wavy output.
 * Returns error if atom count exceeds 10,000.
 */
export function parse_cxsmiles_json(s: string): string;

/**
 * Read a bounded Cartesian DALTON input as JSON.
 */
export function parse_dalton_input_json(text: string): string;

/**
 * Read a Gaussian formatted checkpoint as editable JSON
 * `{"title", "job_line", "sections": [{"name", "value": {"<Kind>": ...}}]}`;
 * real numbers stay source decimal strings.
 */
export function parse_fchk_json(text: string): string;

/**
 * Read a bounded Feature record as JSON.
 */
export function parse_feat_json(text: string): string;

/**
 * Parse a bounded FPS fingerprint file into a JSON document.
 */
export function parse_fps_document_json(text: string): string;

/**
 * Read a bounded fract record as editable JSON. All numeric fields are strings
 * retaining nominal precision and optional opaque uncertainty digits.
 */
export function parse_fract_json(text: string): string;

/**
 * Read a GAMESS (US) or Firefly log as JSON: atoms, charge, multiplicity,
 * every geometry-search frame (Å) and every final SCF energy (Hartree).
 */
export function parse_gamess_output_json(text: string): string;

/**
 * Inspect every ordered Cartesian job with UTF-8 byte ranges in the original source.
 * Coordinate units are unchanged; no inferred bonds or external resource reads.
 */
export function parse_gjf_document_json(text: string): string;

/**
 * Read gpr 100 / one coordinate set as editable JSON. Coordinates stay in nm;
 * partial charges and all decimal tokens retain source representation.
 */
export function parse_gpr_json(text: string): string;

/**
 * Read geometry as editable JSON, with all blocks, fixed-width payload and caller-owned length-unit context.
 */
export function parse_gromos96_json(text: string, length_unit: string): string;

/**
 * Inspect the bounded HIN record, including literal aromatic bonds and charges.
 */
export function parse_hin_record_json(text: string): string;

/**
 * Read a bounded Cartesian Jaguar input as JSON.
 */
export function parse_jaguar_input_json(text: string): string;

/**
 * Read a Jaguar log as JSON: input, symmetrized, step and final geometries with
 * SCF energies, LMP2 energies, charge, multiplicity.
 */
export function parse_jaguar_output_json(text: string): string;

/**
 * Read geometry as editable JSON, with raw decimal fields, all frames and column order.
 */
export function parse_lpmd_json(text: string): string;

/**
 * Read a bounded MacroModel record as JSON.
 */
export function parse_macromodel_json(text: string): string;

/**
 * Read an MDFF POSFF/CONTFF geometry record without a companion IONS.POT file.
 */
export function parse_mdff_json(text: string): string;

/**
 * Read MDFF with opaque type labels and an optional IONS.POT companion.
 */
export function parse_mdff_labeled_with_ions_json(text: string, ions?: string | null): string;

/**
 * Read geometry and optional IONS.POT as JSON.
 */
export function parse_mdff_with_ions_json(text: string, ions?: string | null): string;

/**
 * Inspect partial charges, atom types and source retention for MOL2.
 */
export function parse_mol2_record_json(text: string): string;

/**
 * Read a Molpro output as JSON: ATOMIC COORDINATES and optimization geometries,
 * every `!` energy line, charge, multiplicity.
 */
export function parse_molpro_output_json(text: string): string;

/**
 * Read an NWChem log as JSON: every geometry table (Å) with its SCF/DFT
 * energy, total energies, energy-gradient tables, charge, multiplicity.
 */
export function parse_nwchem_output_json(text: string): string;

/**
 * Read a bounded PCModel record as JSON.
 */
export function parse_pcmodel_json(text: string): string;

/**
 * Read a bounded POS crystal basis table with optional primitive vectors.
 */
export function parse_pos_json(text: string): string;

/**
 * Read a bounded Cartesian PQS input as JSON.
 */
export function parse_pqs_json(text: string): string;

/**
 * Read PubChem compound JSON (`PC_Compounds`) as a JSON array: per
 * compound its atoms, bonds, total charge, conformers, source object and
 * `smiles`.
 */
export function parse_pubchem_json_json(text: string): string;

/**
 * Read PubChem XML structural projections as JSON, retaining the source XML.
 */
export function parse_pubchem_xml_json(text: string): string;

/**
 * Read a Quantum ESPRESSO pw.x output as JSON: every configuration of
 * every run with cell (Å), energy (Ry), forces (Ry/bohr), stress (Ry/bohr³).
 */
export function parse_pwscf_output_json(text: string): string;

/**
 * Read one Cartesian Q-Chem job as JSON.
 */
export function parse_qchem_input_json(text: string): string;

/**
 * Read a Q-Chem log as JSON: every Standard Nuclear Orientation frame (Å)
 * with its SCF energy (Hartree), charge and multiplicity.
 */
export function parse_qchem_output_json(text: string): string;

/**
 * Read a SHELX .ins/.res file as JSON: cell, LATT, SYMM, SFAC, FVAR,
 * atoms and Q peaks as coded.
 */
export function parse_shelx_json(text: string): string;

/**
 * Parse a SMILES string into a `MolHandle`.
 *
 * Returns a JS error string on parse failure or if atom count exceeds 10,000.
 */
export function parse_smiles(s: string): MolHandle;

/**
 * Parse a SMILES string, reading `@` and `@@` at a centre with a lone pair as
 * if the lone pair were a hydrogen written in the bracket, like Open Babel,
 * Indigo and CDK.
 *
 * Two kinds of centre come out as the mirror image of `parse_smiles`: one
 * written first (`[S@](=O)(C)CC`), and one with single bonds only and exactly
 * one ring-closure digit (`CC1CC[S@+]1[O-]`).
 */
export function parse_smiles_lone_pair_as_hydrogen(s: string): MolHandle;

/**
 * Parse a SMILES string, reading `@` and `@@` at a centre with a lone pair
 * (three ligands, no hydrogen: S, P, Se, As, N) like RDKit.
 *
 * Same as `parse_smiles`; the name states the choice.
 */
export function parse_smiles_lone_pair_rdkit(s: string): MolHandle;

/**
 * Parse a SMILES string the way RDKit's `Chem.MolFromSmiles` reads it into a
 * `MolHandle`.
 *
 * `parse_smiles` keeps the molecule as written; this removes hydrogens
 * written as atoms, perceives aromaticity and drops stereo marks that encode
 * nothing, so SMARTS matches and canonical SMILES compare with RDKit's.
 */
export function parse_smiles_rdkit(s: string): MolHandle;

/**
 * Read a bounded UniChem XYZ record as editable JSON. Coordinate fields are decimal strings
 * retaining precision and signed zero in Angstrom.
 */
export function parse_unixyz_json(text: string): string;

/**
 * Read geometry as editable JSON, with raw factor/coordinate strings and fixed axes.
 */
export function parse_viewmol_json(text: string): string;

/**
 * Read an XCrySDen XSF/AXSF file as editable JSON; numbers stay source
 * decimal strings.
 */
export function parse_xsf_json(text: string): string;

/**
 * Indexed atoms/charges, bonds, coordinates and source serials for the same
 * explicit CONECT projection. Molecular identity and coordinate order agree.
 */
export function pdb_conect_frame_json(input: string, allow_extended_targets: boolean): string;

/**
 * Extract the atomic coordinates from a PDB block, in the SAME atom order
 * `mol_from_pdb` returns topology for (both read the identical underlying
 * parse via `parse_pdb_molecule_and_coords`, so atom-index correspondence
 * between the two calls is structural, not just conventional -- issue #90).
 *
 * Returns JSON `[[x,y,z],...]` (full `f64` precision, not rounded -- for
 * oracle comparison against the Python binding) or `{"error":"<msg>"}` --
 * including when a coordinate field parsed to a non-finite value (see
 * `coords_all_finite`'s doc comment), rather than emitting invalid JSON.
 */
export function pdb_coords_json(pdb: string): string;

/**
 * Read PDBQT atom data as JSON {atomic_numbers, coords, partial_charges}.
 * Arrays share source ATOM/HETATM order. Coordinates are in Å and partial
 * charges in e; parsed finite binary64 values are not rounded/recalculated.
 * No bonds or formal charges are inferred. Source atom identities, AutoDock
 * types, remarks and torsion trees are not retained. Throws on invalid atoms
 * or WASM size limits. Use mol_from_pdbqt separately for an element-only handle.
 */
export function pdbqt_atom_data_json(pdbqt: string): string;

/**
 * PEOE_VSA descriptors (14 bins) as a JSON array.
 */
export function peoe_vsa_json(mol: MolHandle): string;

/**
 * Fingerprint a serialized `PeriodicStructure`; invalid or oversized input
 * returns a stable JSON error rather than being treated as a retrieval hit.
 */
export function periodic_structure_fingerprint_json(json: string, source: string): string;

/**
 * Detect pharmacophore features for virtual screening and lead optimization.
 * Returns JSON array of features: [{type, atom_idx, neighbor_count}, ...]
 */
export function pharmacophore_features_json(mol: MolHandle): string;

/**
 * Compute 2D pharmacophore fingerprint (2048 bits) as a JSON feature count summary.
 * Returns simplified JSON with feature type counts: {Donor, Acceptor, Aromatic, Hydrophobic, Positive, Negative}
 */
export function pharmacophore_fp_2d_summary(mol: MolHandle): string;

/**
 * Compute 3D pharmacophore fingerprint from generated 3D coordinates.
 * Returns simplified JSON with feature type counts (3D-aware version).
 */
export function pharmacophore_fp_3d_summary(mol: MolHandle): string;

/**
 * Compare schema-1 pharmacophore JSON records, rejecting mismatched 2D/3D
 * dimensions or bit-layout versions. Generator versions are provenance only.
 */
export function pharmacophore_record_tanimoto_json(left: string, right: string): number;

/**
 * Returns a ready-to-use `embed_pipeline_v2_json` config JSON string for the
 * "stereo-safe" configuration (issue #291/#383): `stereoPolicy:
 * "repair_and_verify"`, `enforceChirality: true`, and
 * `expandImplicitHThroughPipeline: true` together -- the exact combination
 * measured to correctly handle ring-fused declared stereocenters (e.g.
 * testosterone, cholesterol) that `enforceChirality` alone cannot repair.
 * Mirrors `PipelineV2Config::stereo_safe`/the Python binding's
 * `PipelineV2Config.stereo_safe(...)` -- prefer this over setting those three
 * fields individually: they only work correctly as a set, and forgetting one
 * silently falls back to a configuration issue #291 measured as unsound for
 * that molecule class. `forceFieldPolicy`/`ringTorsionPolicy` are still
 * required, explicit arguments; everything else takes the same conservative
 * defaults `embed_pipeline_v2_json`'s own documented examples do. The caller
 * may parse and further override individual fields before passing the result
 * to `embed_pipeline_v2_json` (e.g. a different `embedSeed`).
 *
 * Never throws, matching `embed_pipeline_v2_json`'s own convention: an
 * unknown `force_field`/`ring_torsion_policy` string returns the same
 * `{"ok": false, "error": {...}}` shape `embed_pipeline_v2_json` would for an
 * invalid config, tagged `schemaVersion: 1`.
 */
export function pipeline_v2_stereo_safe_config_json(force_field: string, ring_torsion_policy: string): string;

/**
 * Evaluate a caller-supplied classical point-charge potential grid.
 *
 * `request_json` contains `sites` (`position` in Å and `charge_e` in
 * elementary charges), `origin`, `axes` (three step vectors in Å), `shape`
 * and `epsilon_r`. Values are volts, with the third index varying fastest.
 * This is not a quantum electron-density potential. Requires `surface`.
 */
export function point_charge_potential_grid_json(request_json: string): string;

/**
 * Cartesian coordinates from a PQR file, in the SAME atom order
 * [`mol_from_pqr`] returns topology for. Returns JSON `[[x,y,z],...]` (Å).
 */
export function pqr_coords_json(text: string): string;

/**
 * Infer an element from a PQR atom name (see
 * [`chematic_mol::infer_element`]'s doc comment for the heuristic).
 * Returns `undefined` (JS) / `None` if no element could be inferred.
 */
export function pqr_infer_element(group_pdb: string, res_name: string, atom_name: string): string | undefined;

/**
 * Parse a PQR file and return every field (charge, radius, chain,
 * residue, inferred element, ...) as JSON: `{"atoms":[{...}]}`. See
 * [`chematic_mol::PqrAtomRecord`]'s doc comment for each field's meaning.
 */
export function pqr_to_json(text: string): string;

/**
 * First-order 1H splitting for each signal of the 1H shift prediction (JSON).
 *
 * `signals` holds `atoms`, `hydrogens`, `shift`, `multiplicity`,
 * `diastereotopic`, `exchangeable_neighbor` and `couplings` (`atoms`,
 * `hydrogens`, `kind`, `j_min`, `j_max` in Hz); `unsupported` lists atoms
 * without a shift. J ranges are typical rule-based values, not fitted ones.
 */
export function predict_h1_splitting(mol: MolHandle): string;

/**
 * Estimate the `"13C"` or `"1H"` NMR shifts of a molecule (JSON).
 *
 * `predictions` holds one entry per set of equivalent atoms with `atoms`,
 * `nuclei`, `shift` and `uncertainty` in ppm; `unsupported` lists atoms left
 * without a value and why. Model terms were fitted to NMRexp (CC BY 4.0).
 */
export function predict_nmr_shifts(mol: MolHandle, nucleus: string): string;

/**
 * Predict pKa for all ionizable sites in a molecule.
 *
 * Returns a JSON array: `[{"atom_idx":8,"pka":4.0,"type":"acid","group":"carboxylic_acid"},...]`
 *
 * Returns `[]` if no ionizable sites are found, or `{"error":"..."}` on parse failure.
 */
export function predict_pka_json(smiles: string): string;

/**
 * Run deterministic SVG publication preflight for a SMILES string.
 *
 * Returns a JSON `PreflightReport` with stable diagnostic paths and a
 * deterministic input fingerprint. Font metrics are conservative estimates;
 * the final browser/renderer remains authoritative for pixel-level validation.
 * The input is capped at the same 1 MiB/10,000-atom limits as other WASM APIs.
 */
export function preflight_smiles_json(smiles: string, width: number, height: number): string;

/**
 * Perform RDKit-compatible aromaticity/ring preprocessing once.
 *
 * This is the prepared-molecule counterpart to RDKit's sanitized molecule
 * object. Preparation errors remain typed JS errors and are never replaced by
 * a non-compatible fallback fingerprint.
 */
export function prepare_rdkit_ecfp4(mol: MolHandle): PreparedRdkitEcfp4Handle;

/**
 * Checked local CJSON graph/Cartesian/name projection; throws on opaque
 * fields, partial charges or conflicting names. No source chemistry validation.
 */
export function project_cjson_to_cml(text: string): string;

/**
 * Checked CML graph/Cartesian/name profile; refuses unrepresented payload.
 */
export function project_cml_to_cjson(text: string): string;

/**
 * Amino-acid-only mmCIF projection in the same schema as
 * [`protein_from_pdb_json`].
 */
export function protein_from_mmcif_json(text: string): string;

/**
 * Amino-acid-only PDB projection as stable JSON.
 */
export function protein_from_pdb_json(text: string): string;

/**
 * Write Q-Chem input from a JSON record containing Cartesian atoms and REM lines.
 */
export function qchem_input_from_json(json: string): string;

/**
 * Coordinates (Å) plus molecular charge/multiplicity from a QCSchema
 * `qcschema_molecule` document, in the SAME atom order
 * [`mol_from_qcschema_molecule`] returns topology for. Returns JSON
 * `{"coords":[[x,y,z],...],"molecular_charge":0.0,"molecular_multiplicity":1}`.
 */
export function qcschema_molecule_coords_json(json: string): string;

/**
 * Parse a QCSchema `qcschema_input`/`qc_schema_input` JSON document
 * (molecule + driver + model + keywords) and re-emit it, validating and
 * canonicalizing field defaults in the process (e.g. a missing
 * `schema_name`/`schema_version` is filled in). Job-level fields
 * (`driver`, `model`, `keywords`, `protocols`, `extras`) are round-tripped
 * opaquely -- this binding validates/reformats the document; it does not
 * expose a separate JS-facing accessor for each field (out of scope for
 * this first pass, see module docs' "None of these formats carry a bond
 * table" section for the analogous molecule-centric scope choice made
 * elsewhere in this file).
 */
export function qcschema_validate_atomic_input(json: string): string;

/**
 * Like [`qcschema_validate_atomic_input`], for a QCSchema
 * `qcschema_output`/`qc_schema_output` (`AtomicResult`) document.
 */
export function qcschema_validate_atomic_result(json: string): string;

/**
 * The eight QED desirabilities (`QED.ads`) of `properties`.
 */
export function qed_desirabilities(properties: Float64Array | number[]): Float64Array;

/**
 * `QED.properties`: `[MW, ALOGP, HBA, HBD, PSA, ROTB, AROM, ALERTS]`.
 */
export function qed_properties(mol: MolHandle): Float64Array;

/**
 * `QED.qed(mol, w=weights)`; `weights` has 8 entries in property order.
 */
export function qed_weighted(mol: MolHandle, weights: Float64Array | number[]): number;

/**
 * Generate `count` random SMILES from a SMILES string using the given seed.
 * Atoms are permuted based on xorshift64 RNG. Each variant should parse back
 * to the same molecule. Returns a JSON array of SMILES strings.
 *
 * # Arguments
 * - `smiles`: input SMILES string
 * - `count`: number of variants to generate (capped at 100)
 * - `seed`: xorshift64 seed
 *
 * # Example
 * ```javascript
 * const variants = random_smiles_json("CC(C)O", 5, 42);
 * // variants: ["CC(C)O", "C(C)(O)C", ...]
 * ```
 */
export function random_smiles_json(smiles: string, count: number, seed: bigint): string;

/**
 * RDKit atom-pair atom code for one atom.
 *
 * `branch_subtract` is normally 0 for atom-pair diagnostics, 1 for a
 * torsion endpoint, and 2 for an interior torsion atom.
 */
export function rdkit_atom_code(mol: MolHandle, atom_index: number, branch_subtract: number): number;

/**
 * Return packed bits, folded counts and unhashed counts for 2D Atom Pair.
 * The JSON options are optional. Set `countBounds` to null to disable count
 * simulation. Counts are returned as sorted [identifier, count] arrays.
 */
export function rdkit_atom_pair_config_detail_json(mol: MolHandle, options_json: string): string;

/**
 * RDKit `CanonicalRankAtoms(mol, breakTies, includeChirality, includeIsotopes)`.
 */
export function rdkit_canonical_rank_atoms(mol: MolHandle, break_ties: boolean, include_chirality: boolean, include_isotopes: boolean): Uint32Array;

/**
 * RDKit's full 2D descriptor list (`Descriptors.CalcMolDescriptors`,
 * RDKit 2026.09.3) as a JSON object whose keys keep RDKit's order;
 * `null` where RDKit raises.
 */
export function rdkit_descriptor_list_json(mol: MolHandle): string;

/**
 * RDKit-bit-exact ECFP4 (radius=2, 2048 bits, `useChirality=false`, `useBondTypes=true`,
 * RDKit's default atom invariant) as a bit-packed byte vector (256 bytes = 2048 bits).
 *
 * Bit-for-bit identical to
 * `rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048).GetFingerprint(mol)`
 * for every input this preprocessing handles. **Not** the same bits as `ecfp4_bitvec`
 * (that path uses chematic's own FNV-1a hash and is not RDKit-bit-compatible by
 * design -- the two are never silently interchanged).
 *
 * Returns a JS error (its string carrying `RdkitMorganError`'s `Display` text, e.g.
 * `"rdkit-exact ecfp4: aromaticity: ..."`) if RDKit-parity aromaticity preprocessing
 * fails, never a silent fallback to `ecfp4_bitvec`'s Hückel-based engine -- the two
 * engines are not bit-compatible, so a silent substitution would look successful
 * while actually returning the wrong hash. See `docs/rfcs/ecfp4_bitexact_api_rfc.md`.
 */
export function rdkit_ecfp4_bitvec(mol: MolHandle): Uint8Array;

/**
 * Same fingerprint as `rdkit_ecfp4_bitvec`, plus the raw (unfolded) data behind it, as
 * JSON: `{"fingerprint":[u8,...],"sparseCounts":{"rawId":count,...},
 * "rawBitInfo":{"rawId":[[atomIdx,radius],...],...},
 * "foldedBitInfo":{"bit":[[atomIdx,radius],...],...}}`.
 *
 * Returns a JS error on the same preprocessing failures as `rdkit_ecfp4_bitvec`.
 */
export function rdkit_ecfp4_detail_json(mol: MolHandle): string;

/**
 * RDKit-bit-exact Morgan/ECFP fingerprint at a caller-chosen radius/bit-width, as a
 * bit-packed byte vector (`nbits / 8` bytes, LSB-first).
 *
 * `radius` must be 0, 1, 2 (`rdkit_ecfp4_bitvec`'s ECFP4), or 3. `nbits` must be one
 * of 128, 256, 512, 1024, or 2048. Each of these 20 combinations is independently
 * re-verified against a live RDKit oracle (not assumed to generalize from
 * radius=2/2048 bits alone) -- see `validation/ecfp4_rdkit_stable_api_fixtures.json`.
 * An unsupported value returns a JS error rather than being silently coerced to the
 * nearest supported one.
 */
export function rdkit_ecfp_config_bitvec(mol: MolHandle, radius: number, nbits: number): Uint8Array;

/**
 * Chirality-enabled variant of [`rdkit_ecfp_config_bitvec`]. E/Z bond stereo
 * is not included by this API yet.
 */
export function rdkit_ecfp_config_chiral_bitvec(mol: MolHandle, radius: number, nbits: number): Uint8Array;

/**
 * Chirality-enabled variant of [`rdkit_ecfp_config_detail_json`].
 */
export function rdkit_ecfp_config_chiral_detail_json(mol: MolHandle, radius: number, nbits: number): string;

/**
 * Same fingerprint as `rdkit_ecfp_config_bitvec`, plus the raw (unfolded) data -- see
 * `rdkit_ecfp4_detail_json` for the JSON shape (identical, generalized to this
 * function's `radius`/`nbits`).
 */
export function rdkit_ecfp_config_detail_json(mol: MolHandle, radius: number, nbits: number): string;

/**
 * RDKit-compatible `MolFromMol2Block` with molecule and coordinates.
 */
export function rdkit_from_mol2_block(text: string, sanitize: boolean, remove_hs: boolean, cleanup_substructures: boolean): RdkitReadResult;

/**
 * RDKit-compatible `MolFromPDBBlock` with molecule and coordinates.
 */
export function rdkit_from_pdb_block(text: string, sanitize: boolean, remove_hs: boolean, flavor: number, proximity_bonding: boolean): RdkitReadResult;

/**
 * RDKit-compatible `MolFromXYZBlock`; the molecule has atoms but no bonds.
 */
export function rdkit_from_xyz_block(text: string): RdkitReadResult;

/**
 * Return the configured RDKit Layered fingerprint and per-atom counters as JSON.
 * Pass `{}` for defaults. `setOnlyBits` is an optional LSB-first packed byte
 * array, and `atomCounts` optionally seeds the returned u32 counters.
 */
export function rdkit_layered_config_detail_json(mol: MolHandle, options_json: string): string;

/**
 * Find the k nearest neighbours using the RDKit-compatible Morgan/ECFP4
 * profile. This is intentionally separate from [`nearest_neighbors_json`],
 * whose historical contract uses chematic's native ECFP4 profile.
 *
 * Returns JSON with the original database indices and six-decimal Tanimoto
 * scores. Any RDKit-profile preprocessing failure is returned as an error;
 * this API never falls back to the native profile.
 */
export function rdkit_nearest_neighbors_json(query_smiles: string, db_smiles_json: string, k: number): string;

/**
 * Compute the RDKit-compatible Daylight-like path fingerprint as a bit-packed
 * byte vector (256 bytes = 2048 bits). This is the WASM counterpart of the
 * Python `path_fp` operation and is intentionally separate from native
 * `topo_path_bitvec`.
 */
export function rdkit_path_bitvec(mol: MolHandle): Uint8Array;

/**
 * Compute the RDKit-compatible RDKFingerprint as a bit-packed byte vector
 * (256 bytes = 2048 bits). This is separate from both the native
 * `topo_path_bitvec` operation and the RDKit-compatible path operation.
 */
export function rdkit_rdk_bitvec(mol: MolHandle): Uint8Array;

/**
 * RDKit 2026.09.1 RDKFingerprint with `ignoreAtoms`: every branched path
 * containing one of `ignored_atoms` is excluded. Invalid indices return a JS
 * error; an empty list is bit-identical to [`rdkit_rdk_bitvec`].
 */
export function rdkit_rdk_bitvec_ignoring_atoms(mol: MolHandle, ignored_atoms: Uint32Array | number[]): Uint8Array;

/**
 * Packed RDK bits and folded and sparse counts, using input atom indices.
 * A supplied `countBounds` array enables count simulation for the bit vector.
 * Packed bytes are LSB-first and counts are sorted [identifier, count] pairs.
 */
export function rdkit_rdk_config_detail_json(mol: MolHandle, options_json: string): string;

/**
 * RDKit `FindAllSubgraphsOfLengthN` (or `FindUniqueSubgraphsOfLengthN` when
 * `unique`): bond-index lists of the sanitized RDKit model as JSON.
 */
export function rdkit_subgraphs_of_length_json(mol: MolHandle, length: number, use_hs: boolean, unique: boolean, use_bo: boolean): string;

/**
 * Pack a JSON array of atom indices into RDKit's legacy torsion code.
 *
 * The decimal string return type avoids losing precision in JavaScript's
 * `number` type for codes above 2^53.
 */
export function rdkit_topological_torsion_path_code_decimal(mol: MolHandle, path_json: string): string;

/**
 * Compute the opt-in RDKit-compatible hashed topological-torsion fingerprint
 * as a bit-packed byte vector (256 bytes = 2048 bits). This remains separate
 * from the native `torsion_bitvec` operation and its similarity semantics.
 */
export function rdkit_torsion_bitvec(mol: MolHandle): Uint8Array;

/**
 * Return packed bits, folded counts and unhashed Topological Torsion counts.
 * Pass JSON options or `{}` for defaults. A null `countBounds` disables
 * simulation. Sparse identifiers are decimal strings to retain all 64 bits.
 */
export function rdkit_torsion_config_detail_json(mol: MolHandle, options_json: string): string;

/**
 * Validate and deterministically serialize a rich reaction document JSON.
 *
 * This is the versioned JSON boundary for WASM consumers. It preserves IDs,
 * metadata, and provenance, and rejects malformed documents before returning
 * JSON. Use [`edit_reaction_document_json_v1`] for bounded ID-addressed edits.
 */
export function reaction_document_json_v1(document_json: string): string;

/**
 * Convert a rich reaction document to legacy RXN V2000 with structured loss
 * reporting. A lossy projection is never returned as if it were complete.
 */
export function reaction_document_to_rxn_v1(document_json: string): string;

/**
 * Check whether a reaction SMILES matches a reaction SMARTS query.
 *
 * The middle section of the query supports agent alternatives separated by
 * `|`. This source-level API remains bounded and returns a typed JS error for
 * invalid input; the generated Node artifact is updated separately when the
 * wasm-bindgen toolchain is available.
 */
export function reaction_smarts_match(smarts: string, reaction_smiles: string): boolean;

/**
 * Read a four-dimensional DCD without dropping its fourth component. The
 * returned JSON frames contain `positions`, `cell` and `fourth`. The source
 * program defines the meaning and units of the fourth component. Files with
 * both fixed atoms and fourth coordinates are not supported.
 */
export function read_dcd_four_dimensional_json(data: Uint8Array | number[], dcd_cell_angles: string): string;

/**
 * Decode a later frame from a fixed-atom DCD trajectory using positions from
 * its first frame. `reference_positions` is a flat Float64Array in Å, from
 * the same unchanged trajectory. The caller is responsible for matching it
 * to the source; incorrect reference coordinates cannot be detected here.
 */
export function read_fixed_dcd_frame(bytes: Uint8Array | number[], dcd_header: Uint8Array | number[], reference_positions: Float64Array | number[], dcd_cell_angles: string): TrajectoryStreamFrame;

/**
 * Read concatenated GRO text as JSON records with common frames and source text.
 */
export function read_gro_trajectory_json(text: string): string;

/**
 * Every structure of a file as JSON (title, atomic_numbers, positions,
 * cell, charges, energy, properties, residues, and `smiles` of the graph,
 * with bonds perceived for coordinate-only formats).
 */
export function read_structures_json(text: string, input_format: string, file_name: string | null | undefined, all_frames: boolean): string;

/**
 * Every structure as JSON, using a finite bond tolerance in Å.
 */
export function read_structures_json_with_tolerance(text: string, input_format: string, file_name: string | null | undefined, all_frames: boolean, bond_tolerance: number): string;

/**
 * Decode exactly one frame from its bytes (for random access: record
 * `offset` / `byte_length` while streaming once, then read
 * `blob.slice(offset, offset + byte_length)`). DCD needs the file's header
 * bytes from `TrajectoryChunkReader.dcd_header()`.
 */
export function read_trajectory_frame(bytes: Uint8Array | number[], format: string, dcd_header: Uint8Array | number[] | null | undefined, dcd_cell_angles: string): TrajectoryStreamFrame;

/**
 * Read every frame of an XTC, TRR or DCD file; returns a JSON array of
 * frames. `dcd_cell_angles`: `"cosines"` (CHARMM/NAMD, chematic) or
 * `"degrees"`, `"charmm-matrix"`, or heuristic `"auto"`. The heuristic can
 * misclassify an ambiguous positive shape matrix. `"unambiguous"` rejects
 * conflicting numerically valid interpretations. Pass `"auto"` as the
 * format to detect XTC, TRR or DCD from the header.
 */
export function read_trajectory_json(data: Uint8Array | number[], format: string, dcd_cell_angles: string): string;

/**
 * Read frames and report TRR fields omitted by the common representation.
 * The report does not audit XTC/DCD headers or numeric precision.
 */
export function read_trajectory_with_source_losses_json(data: Uint8Array | number[], format: string, dcd_cell_angles: string): string;

/**
 * Read TRR frames as JSON, retaining lambda, virial, pressure and precision.
 * Positions/cell are in Å, velocities in Å/ps and forces in kJ/(mol nm).
 */
export function read_trr_native_json(data: Uint8Array | number[]): string;

/**
 * `Recap.RecapDecompose`: JSON `{nodes:[{smiles,children,parents}], leaves, all_children}`;
 * node 0 is the input, `leaves` is the standard RECAP fragment set.
 */
export function recap_decompose_json(mol: MolHandle, min_fragment_size: number): string;

/**
 * Return a copy of the molecule with all explicit hydrogen atoms removed.
 */
export function remove_hydrogens(mol: MolHandle): MolHandle;

/**
 * Opt-in exact tetrahedral cleanup. Both index and budget must be JS numbers
 * containing integers (bool/string/null are rejected). The kernel caps inputs
 * at 64 atoms/128 bonds and max_visits at 10000000. Errors throw without a result.
 */
export function remove_redundant_tetrahedral_stereo(mol: MolHandle, atom_index: any, max_visits: any): TetrahedralCleanupResult;

/**
 * Single-step retrosynthetic disconnection (issue #91).
 *
 * Thin wrapper around [`chematic_rxn::retro::retro_disconnect`] -- applies
 * the same built-in 60-template SMIRKS library and returns identical
 * disconnections (same templates, same precursor sets, same ordering:
 * fewest precursors first) as the Rust and Python (`Mol.retro_disconnect()`)
 * APIs. This function changes nothing about the underlying algorithm; it
 * only serializes the result to JSON.
 *
 * `max_results` -- cap on returned disconnections (0 = the WASM safety cap).
 *
 * `reaction_class` -- filter to a single reaction class, or `""` for all
 * classes. Valid values: `"AmideBond"`, `"Ester"`, `"Ether"`, `"CNBond"`,
 * `"CCBond"`, `"CSBond"`, `"Other"`. An unrecognized non-empty value is a
 * JS error (not silently ignored).
 *
 * JSON schema: array of
 * `{"template":str,"reaction_class":str,"precursors":[str,...],"sa_scores":[number,...],"max_sa_score":number}`
 * -- same field names as the Python binding's dict output. Returns `[]`
 * when no template matches the molecule (e.g. it has no disconnectable
 * bond the template library recognizes) -- a valid, non-error result,
 * distinct from the `reaction_class` validation error above.
 */
export function retro_disconnect_json(mol: MolHandle, max_results: number, reaction_class: string): string;

/**
 * Label-stable R-group decomposition returned as RDKit-style table columns.
 *
 * `core_smarts` accepts the bounded mapped-core contract used by Rust and
 * Python: terminal mapped wildcards such as `[*:2]`, or mapped core atoms.
 * The returned JSON object contains `Core`, `R1`, `R2`, ... arrays parallel
 * to the input rows. Unmatched rows and absent substituents are `null`.
 * Output fragments retain their mapped attachment wildcard. The legacy
 * [`super::rgroup_decompose_json`] function is unchanged.
 */
export function rgroup_decompose_columns_json(smiles_json: string, core_smarts: string): string;

/**
 * Decompose a set of molecules against a core SMARTS, returning R-group SMILES.
 *
 * `smiles_json` — JSON array of SMILES strings.
 * `core_smarts` — SMARTS pattern with `*` (wildcard) atoms marking R-group
 *   attachment points.  For example `c1ccc(*)cc1` for para-substituted benzene.
 *
 * Returns a JSON array with one entry per input molecule:
 * ```json
 * [
 *   {"matched":true, "r1":"C"},
 *   {"matched":true, "r1":"CC"},
 *   {"matched":false}
 * ]
 * ```
 * R-group keys are `"r1"`, `"r2"`, … in the order the `*` atoms appear in
 * the SMARTS pattern.  A molecule that does not contain the core gets
 * `"matched": false` and no R-group keys.
 *
 * Returns a JS error if the SMARTS fails to parse or any SMILES is invalid.
 */
export function rgroup_decompose_json(smiles_json: string, core_smarts: string): string;

/**
 * Ring family classification and detection as JSON.
 * Returns an array of ring families with their atoms, ring indices, and topology kind.
 */
export function ring_families_json(mol: MolHandle): string;

/**
 * Validate the local CJSON profile and retain the exact UTF-8 source.
 */
export function roundtrip_cjson_record(text: string): string;

/**
 * Exact bounded XML 1.0 CML source retention. Requires one CML-namespace
 * molecule root; rejects nested molecules/DTDs. Chemistry, references and
 * stereo remain opaque, with no interpretation or schema validation promised.
 */
export function roundtrip_cml_source(text: string): string;

/**
 * Retain all explicit Cartesian Link1 jobs as exact source; no job selection.
 * Budgets are cumulative. Opaque sections and external resources are not interpreted.
 */
export function roundtrip_gjf_document(text: string): string;

/**
 * Retain exact single Cartesian GJF source without regenerating job sections.
 * Opaque sections are not interpreted; no external files are opened.
 */
export function roundtrip_gjf_record(text: string): string;

/**
 * Validate a single HIN record and retain exact source text and line endings.
 */
export function roundtrip_hin_record(text: string): string;

/**
 * Validate one MOL2 record and preserve its exact source, including metadata.
 */
export function roundtrip_mol2_record(text: string): string;

/**
 * Validate one V3000 MOL block and return its exact source.
 *
 * Unlike the topology-only [`mol_from_v3000_block`] + [`to_mol_v3000_block`]
 * pair, this retains 3D coordinate tokens, IDs, source ordering and opaque
 * fields including SGROUP and COLLECTION. No normalization or opaque chemistry
 * verification is promised. The typed SGroup view remains available through
 * [`v3000_sgroups_json`].
 */
export function roundtrip_mol_v3000_block(block: string): string;

/**
 * Validate every local-profile SDF record and retain exact UTF-8 source.
 * No partial output on record/limit failure. Opaque metadata/stereo is not
 * interpreted or edited. Bounds: 1 MB input/record, 10000 records/total atoms.
 */
export function roundtrip_sdf_source(text: string): string;

/**
 * Apply a SMIRKS reaction template and return product SMILES as a JSON string.
 *
 * `reactants_smiles`: pipe-separated SMILES, one per reactant slot in the SMIRKS.
 * Returns a JSON array of arrays: `[["product_smi", …], …]`.
 * Returns a JS error on parse failure or arity mismatch.
 * Product-template E/Z is resolved after all reactants are assembled, so an
 * unspecified product double bond does not depend on reactant order.
 */
export function run_reactants(smirks: string, reactants_smiles: string): string;

/**
 * Apply a SMIRKS template with explicit outcome accounting as a JSON string.
 *
 * `reactants_smiles` is pipe-separated, as for [`run_reactants`]. With
 * `rdkit_compat = true`, matching and product stereochemistry follow pinned
 * RDKit 2026.03.6; inputs it cannot reproduce return `typed_unsupported` and
 * a stable reason code (`ambiguous_stereo_bond_order`,
 * `ez_reactant_template_semantics`, `chiral_reactant_template_semantics`)
 * instead of an apparently compatible product. Native semantics and the
 * existing [`run_reactants`] API are unchanged. Product graph/origin/
 * template-map parity remains a separate oracle gate. Source indices and
 * product-template map labels are returned alongside the product SMILES;
 * their atom positions match the canonical SMILES parse order.
 *
 * The JSON fields mirror Python's `run_smirks_checked`: `status`, `reason`,
 * `detail`, `products`, `accepted_matches`, `applied_products`,
 * `valence_rejected_matches`, and `truncated_matches`, plus `profile`,
 * `product_atom_sources`, and `product_template_maps`.
 */
export function run_reactants_checked(smirks: string, reactants_smiles: string, rdkit_compat: boolean): string;

/**
 * Parse an MDL RXN V2000 file into the typed reaction-document JSON
 * contract shared with the Rust and Python bindings.
 */
export function rxn_document_from_rxn(text: string): string;

/**
 * Write typed reaction-document JSON as MDL RXN V2000. Unsupported rich
 * fields return an error instead of being silently discarded.
 */
export function rxn_document_to_rxn(document_json: string): string;

/**
 * Screen a batch of SMILES strings (JSON string output).
 * Returns per-record results including pass/fail with error details.
 * Includes MaxMin diversity picking and Butina clustering by default.
 * The input is limited to 1 MiB, 1,024 records, and 10,000 atoms per parsed
 * molecule.
 *
 * # Example (JS)
 * ```javascript
 * const smilesList = "c1ccccc1\nCC\nCCC";
 * const json = module.screen_smiles_json(smilesList, "\n");
 * const report = JSON.parse(json);
 * console.log(report.records); // Array of ScreeningRecord
 * console.log(report.maxmin_picks); // Diversity-selected indices
 * console.log(report.butina_clusters); // Clustering result
 * ```
 */
export function screen_smiles_json(smiles_batch: string, delimiter: string): string;

/**
 * Serialize multiple molecules with properties to an SDF string.
 *
 * # Arguments
 * * `smiles_json` — JSON array of SMILES strings, e.g. `["CC(=O)O","c1ccccc1"]`
 * * `names_json`  — JSON array of molecule names (same length as `smiles_json`)
 * * `props_json`  — JSON array where each element encodes one molecule's SD data fields
 *   as `"key1\tvalue1\nkey2\tvalue2"` (tab-separated key/value, `\n`-separated pairs;
 *   pass `""` for a molecule with no properties)
 *
 * Returns the SDF string, or a JS error if any SMILES fails to parse or the
 * arrays have mismatched lengths.
 *
 * The `\n` and `\t` sequences in `props_json` are JSON-escaped — they are
 * decoded to the actual characters before SDF formatting.
 */
export function sdf_from_records_json(smiles_json: string, names_json: string, props_json: string): string;

/**
 * Return one deterministic, resumable SDF batch as a JSON manifest.
 *
 * `offset` is the zero-based input record to start at and `batch_size` is
 * bounded by [`crate::WASM_MAX_BATCH_ITEMS`]. Invalid records stay inline as
 * `status: "rejected"` and a parser `error` string; callers can stop requesting later batches to cancel
 * work without a background queue or hidden buffering.
 */
export function sdf_records_batch_json(sdf: string, offset: number, batch_size: number): string;

/**
 * Parse an SDF string and return a JSON array of record objects.
 *
 * Each record has the shape:
 * ```json
 * {"smiles":"CC(=O)O","name":"aspirin","properties":{"MW":"180.2","Activity":"high"},"stereo_diagnostics":[]}
 * ```
 *
 * Invalid records are represented as `null`.  SD data fields are included in
 * `properties`; multi-line values are joined with `\n`. `stereo_diagnostics`
 * is a list of `{"atom_idx":N,"reason":"..."}` objects, one per rejected
 * wedge/hash center (see [`mol_block_stereo_diagnostics_json`] for the
 * reason vocabulary) -- empty unless a wedge/hash bond was present at some
 * center and got rejected.
 */
export function sdf_to_records_json(sdf: string): string;

/**
 * Parse an SDF string and return a JSON array of canonical SMILES strings.
 *
 * Invalid records are represented as `null` in the array.
 */
export function sdf_to_smiles_json(sdf: string): string;

/**
 * Search by a JSON object containing optional `period`, `group`, `block`,
 * `category` and `min_electronegativity`. Returns an array of atomic numbers
 * and symbols in atomic-number order. Missing electronegativity does not
 * match a minimum. Unknown fields and invalid block names are rejected.
 */
export function search_elements_json(query: string): string;

/**
 * Apply an explicit Markush selection command to a semantic model JSON.
 */
export function semantic_apply_json_command(model_json: string, command_json: string): string;

/**
 * Expand a validated semantic model against a base SMILES and return the
 * expanded graph plus source-to-expanded atom mapping.
 */
export function semantic_expand_json(base_smiles: string, model_json: string): string;

/**
 * Expand a validated semantic model with explicit finite atom/repeat budgets.
 */
export function semantic_expand_json_with_limits(base_smiles: string, model_json: string, max_atoms: number, max_repeat_count: number): string;

/**
 * Validate and normalize a typed Markush/polymer semantic model JSON.
 */
export function semantic_model_json(model_json: string): string;

/**
 * Set angle i-j-k in degrees and return updated coordinate JSON.
 *
 * Atoms i and j stay fixed; atom k and its side of the graph rotate
 * together. If both angle bonds belong to a ring the operation is rejected.
 */
export function set_bond_angle_from_coords_json(mol: MolHandle, coords_json: string, i: number, j: number, k: number, angle_deg: number): string;

/**
 * Set bond length i-j in caller-supplied coordinates and return updated JSON.
 *
 * Atom i stays fixed; atom j and its side of the graph move together. Ring
 * bonds are rejected, following RDKit's `SetBondLength` contract.
 */
export function set_bond_length_from_coords_json(mol: MolHandle, coords_json: string, i: number, j: number, length: number): string;

/**
 * Set dihedral i-j-k-l in degrees and return updated coordinate JSON.
 *
 * The central j-k bond must exist and must not belong to a ring.
 */
export function set_dihedral_from_coords_json(mol: MolHandle, coords_json: string, i: number, j: number, k: number, l: number, angle_deg: number): string;

/**
 * Set dihedral angle A—B—C—D and return PDB block with modified coordinates.
 * Rotates the D-side subtree around the B—C bond.
 * Returns a JS error if parsing fails or atom indices are invalid.
 *
 * # Arguments
 * - `smiles`: SMILES string
 * - `a`, `b`, `c`, `d`: atom indices
 * - `angle_deg`: target dihedral angle in degrees
 *
 * # Example
 * ```javascript
 * const pdbBlock = set_dihedral_json("CCCC", 0, 1, 2, 3, 120.0);
 * ```
 */
export function set_dihedral_json(smiles: string, a: number, b: number, c: number, d: number, angle_deg: number): string;

/**
 * 3D shape descriptors as a JSON object.
 *
 * Keys: `pmi1`, `pmi2`, `pmi3`, `npr1`, `npr2`, `asphericity`, `eccentricity`,
 * `radiusOfGyration`, `planeOfBestFit`.  Non-finite values (e.g. single-atom
 * molecules where pmi3 = 0) are serialised as JSON `null`.
 */
export function shape_descriptors_json(mol: MolHandle): string;

/**
 * Decoded asymmetric unit as JSON: names, atomic numbers, fractional and
 * Cartesian (Å) positions, occupancies, lattice.
 */
export function shelx_geometry_json(text: string): string;

/**
 * SlogP_VSA descriptors (12 bins) as a JSON array.
 */
export function slogp_vsa_json(mol: MolHandle): string;

/**
 * Find all substructure matches of a SMARTS pattern in `mol`.
 *
 * Returns JSON array of arrays of atom indices (sorted, 0-based).
 * Example: `[[0,1,2],[3,4,5]]` — two matches.
 * Returns `"[]"` if no match. Returns a JS error on invalid SMARTS.
 * Isotopes in the query are checked, as in RDKit (`[13C]` does not match an
 * unlabelled carbon); use `smarts_match_atoms_with_config` with
 * `{"useIsotopes": false}` to ignore them.
 */
export function smarts_match_atoms(smarts: string, mol: MolHandle): string;

/**
 * Like `smarts_match_atoms` but with explicit chirality matching control.
 *
 * When `use_chirality=true`, SMARTS chirality primitives `[@]` and `[@@]` are
 * matched against the target molecule's stereochemistry, as in `smarts_match_atoms`.
 * When `false`, chirality is ignored (RDKit default).
 */
export function smarts_match_atoms_with_chirality(smarts: string, mol: MolHandle, use_chirality: boolean): string;

/**
 * Match SMARTS with optional `useChirality` (default `true`) and
 * `useIsotopes` (default `true`, as in RDKit) JSON flags.
 * Returns sorted atom indices for each hit. The existing WASM match and visit
 * limits apply. Pass `{}` to use the default settings.
 */
export function smarts_match_atoms_with_config(smarts: string, mol: MolHandle, config_json: string): string;

/**
 * Serialise a JSON array of SMILES to an SDF string.
 *
 * Generates 2D coordinates for each molecule.  Property data can be
 * included by using `sdf_from_records_json` instead.
 */
export function smiles_array_to_sdf(smiles_json: string): string;

/**
 * Convert a SMILES to a minimal Tripos MOL2 string (no 3D coordinates).
 *
 * Optional `atom_bond_adjacent=true` emits ATOM → BOND → UNITY. Some
 * readers (including Open Babel 3.2.1) ignore UNITY charges in this order.
 * Omit it to retain existing bytes. Returns `"error:<msg>"` on parse failure.
 */
export function smiles_to_mol2(smiles: string, atom_bond_adjacent?: boolean | null): string;

/**
 * Generate screened 3D MOL2 from one SMILES and check chematic's read-back.
 * Other MOL2 readers may interpret the output differently.
 */
export function smiles_to_mol2_3d_checked(smiles: string, random_seed: number, max_seeds: number): string;

/**
 * Return JSON with `text`, `format`, and `mol2_rejection` (null on success).
 * Other readers may interpret the output differently.
 */
export function smiles_to_mol2_or_mol_checked(smiles: string, random_seed: number, max_seeds: number): string;

/**
 * Write a molecule to AutoDock PDBQT format.
 *
 * `coords_json` — JSON array of `[x,y,z]` arrays (Å). Pass `"[]"` for zero coords.
 * `charges_json` — JSON array of partial charges. Pass `"[]"` to write zeros.
 * `name` — ligand name for the REMARK header.
 *
 * Returns the PDBQT string, or `"error:<msg>"` on failure.
 */
export function smiles_to_pdbqt(smiles: string, coords_json: string, charges_json: string, name: string): string;

/**
 * Write rigid PDBQT or throw for malformed/unrepresentable input. Coordinates
 * are JSON [x,y,z] arrays in Å; charges are JSON numbers in e. Both arrays must
 * contain exactly one value per graph atom, including explicit H. No defaults,
 * charge calculation, atom removal or ligand torsion preparation are applied.
 * AutoDock types retain the legacy heuristic, with unknown `X` types rejected.
 * Isotopes are refused; smiles_to_pdbqt_isotope_projection records their omission.
 */
export function smiles_to_pdbqt_checked(smiles: string, coords_json: string, charges_json: string, name: string): string;

/**
 * Explicit isotope projection. Returns JSON {pdbqt, isotopes_omitted} with
 * zero-based source_atom_index, one-based pdbqt_serial, atomic_number and
 * mass_number for each label omitted from PDBQT. Retains all explicit atoms,
 * without H merging, charge recalculation or ligand torsion preparation.
 */
export function smiles_to_pdbqt_isotope_projection(smiles: string, coords_json: string, charges_json: string, name: string): string;

/**
 * Render a highlighted SVG from a SMILES string in one call.
 *
 * `atoms` — 0-based atom indices to highlight (Uint32Array in JS).
 * `bonds` — 0-based bond indices to highlight (Uint32Array in JS).
 * `color` — CSS color for highlights (e.g. `"#ef4444"`), applied to atom circles
 * and to the underlay drawn beneath highlighted bonds. Highlighted bonds keep
 * their double/triple/wedge depiction. Empty string uses the defaults (yellow
 * atoms, orange `#FF8C00` bonds).
 *
 * Returns a JS error on SMILES parse failure.
 */
export function smiles_to_svg_highlighted(smiles: string, atoms: Uint32Array | number[], bonds: Uint32Array | number[], color: string): string;

/**
 * SMR_VSA descriptors (10 bins) as a JSON array.
 */
export function smr_vsa_json(mol: MolHandle): string;

/**
 * Smallest Set of Smallest Rings (SSSR) as a JSON array of atom-index arrays.
 *
 * Example return value for naphthalene:
 * `[[0,1,2,3,4,5],[5,6,7,8,9,4]]`
 */
export function sssr_rings_json(mol: MolHandle): string;

/**
 * Standard IUPAC InChI (`InChI=1S/...`) from SMILES, computed by the bundled
 * IUPAC InChI library 1.07.5 (the same output as the native builds, unlike
 * the non-standard [`inchi_from_smiles`]). Throws on a parse error or when
 * the library refuses the molecule. Needs the `standard-inchi` feature (on
 * in the published npm package).
 */
export function standard_inchi_from_smiles(smiles: string): string;

/**
 * Standard IUPAC InChIKey (`XXXXXXXXXXXXXX-XXXXXXXXSA-N`) from SMILES; see
 * [`standard_inchi_from_smiles`].
 */
export function standard_inchikey_from_smiles(smiles: string): string;

/**
 * Standardize a SMILES string and return the canonical SMILES of the result.
 *
 * Same as Python `Mol.standardize()` and Rust `standardize` with the default
 * options: keeps every fragment, neutralizes charges, removes explicit
 * hydrogens and picks the canonical tautomer. For other choices use
 * `standardize_smiles_report_json`; up to 1.4 this function kept the largest
 * fragment and neutralized it, which are its first two flags.
 * Returns `"error:<msg>"` on parse failure.
 */
export function standardize_smiles(smiles: string): string;

/**
 * Standardize a SMILES string and return result SMILES plus an audit report as JSON.
 *
 * Boolean flags map directly to `StandardizeOptions`.
 * Returns `"error:<msg>"` on parse or serialization failure.
 */
export function standardize_smiles_report_json(smiles: string, largest_fragment_only: boolean, neutralize_charges: boolean, remove_explicit_h: boolean, canonical_tautomer: boolean): string;

export function start(): void;

/**
 * Compute the stereo Parent and return a status-shaped JSON result.
 */
export function stereo_parent_json(mol: MolHandle): string;

/**
 * Analyze a rich reaction document's explicit atom/isotope inventory and
 * formal charges. The returned JSON includes evidence scope, per-step
 * diagnostics, and a status that does not imply chemical completeness.
 * Returns `error:<msg>` when the document or a component is invalid.
 */
export function stoichiometry_report_json(document_json: string): string;

/**
 * Compute the composed Super Parent with explicit resource limits.
 */
export function super_parent_json(mol: MolHandle, max_transforms: number, max_tautomers: number, timeout_ms?: bigint | null): string;

/**
 * Compute the composed Super Parent and expose every ordered stage.
 */
export function super_parent_report_json(mol: MolHandle, max_transforms: number, max_tautomers: number, timeout_ms?: bigint | null): string;

/**
 * Area, vertex normals, and signed volume when consistently edge-closed.
 * Does not establish self-intersection freedom or correct shell nesting.
 */
export function surface_mesh_metrics_json(mesh_json: string): string;

/**
 * Tanimoto similarity between two molecules using AtomPair fingerprints.
 */
export function tanimoto_atom_pair(a: MolHandle, b: MolHandle): number;

/**
 * Tanimoto similarity between two molecules using ECFP4 fingerprints.
 */
export function tanimoto_ecfp4(a: MolHandle, b: MolHandle): number;

/**
 * Tanimoto similarity between `a` and `b` using ECFP6 fingerprints.
 */
export function tanimoto_ecfp6(a: MolHandle, b: MolHandle): number;

/**
 * Tanimoto similarity between two molecules using FCFP4 fingerprints (pharmacophore-based).
 */
export function tanimoto_fcfp4(a: MolHandle, b: MolHandle): number;

/**
 * Tanimoto similarity between `a` and `b` using FCFP6 (radius-3 pharmacophore) fingerprints.
 */
export function tanimoto_fcfp6(a: MolHandle, b: MolHandle): number;

/**
 * Tanimoto similarity between `a` and `b` using MACCS 166-bit fingerprints.
 */
export function tanimoto_maccs(a: MolHandle, b: MolHandle): number;

/**
 * Tanimoto-like similarity between two SMILES via MHFP (MinHash Jaccard approximation).
 */
export function tanimoto_mhfp_smiles(smi1: string, smi2: string): number;

/**
 * Compute ECFP4 Tanimoto similarity from one query SMILES to all db SMILES (dense output).
 *
 * `db_smiles_json`: JSON array of SMILES strings (max 1024 via WASM_MAX_BATCH_ITEMS).
 *
 * Returns a flat JSON array of f32 scores, one per db entry, e.g. `[0.12,0.0,0.85]`.
 * No zero-filtering: the length always equals the number of db entries.
 * Returns `"error:<msg>"` on parse failure or oversized input.
 */
export function tanimoto_row_json(query_smi: string, db_smiles_json: string): string;

/**
 * Tanimoto similarity between two molecules given only SMILES strings (ECFP4).
 *
 * Returns a JS error on parse failure.
 */
export function tanimoto_smiles(smiles1: string, smiles2: string): number;

/**
 * Tanimoto similarity between two molecules using topological path fingerprints.
 */
export function tanimoto_topo_path(a: MolHandle, b: MolHandle): number;

/**
 * Tanimoto similarity between two molecules using Topological Torsion fingerprints.
 */
export function tanimoto_torsion(a: MolHandle, b: MolHandle): number;

/**
 * Compute the tautomer parent with explicit resource limits.
 * Returns `{"smiles":"...","status":"completed"}` (or a structured
 * error) so callers can distinguish a definite result from a budget-limited
 * one.
 */
export function tautomer_parent_json(mol: MolHandle, max_transforms: number, max_tautomers: number, timeout_ms?: bigint | null): string;

/**
 * Write an edited record, refusing unsupported keys rather than dropping them.
 */
export function tinker_xyz_from_record_json(json: string): string;

/**
 * Read one Tinker XYZ frame. Names/types and declared adjacency remain opaque.
 */
export function tinker_xyz_record_json(text: string): string;

/**
 * Serialise a `MolHandle` to a CML string with 2D coordinates.
 *
 * Coordinates are generated using the same 2D layout engine as `to_mol_block`.
 */
export function to_cml(mol: MolHandle): string;

/**
 * Write a molecule + coordinates as an Extended XYZ (extxyz) frame.
 *
 * `coords_json`: `[[x,y,z],...]` (Å), same order and length as `mol`'s
 * atoms.
 *
 * `options_json`: an optional JSON object,
 * `{"lattice":[9 numbers]|null,"properties":{"name":[[...]],...},"info":{"key":"value",...}}`
 * -- pass `"{}"` for a plain (non-extended) frame. Only real-valued
 * per-atom `properties` columns are supported from this binding (matches
 * the Python `to_extxyz` binding's scope); build a
 * `chematic_mol::XyzProperty` directly from Rust for integer/string/logical
 * columns.
 *
 * Returns a JS error if `coords_json`/`options_json` are malformed, if
 * `coords_json`'s length doesn't match `mol`'s atom count, or if a
 * `properties` column's row count doesn't match it. Options must be an object
 * with only lattice/properties/info; duplicate keys and malformed values fail.
 * Nonfinite values, ambiguous/reserved names and invalid frame data fail before
 * output. Bare empty info values require explicit typed metadata encoding.
 * Molecular bonds, formal charges, isotope and stereo are not projected.
 */
export function to_extxyz_json(mol: MolHandle, coords_json: string, options_json: string): string;

/**
 * Serialize a molecule to a MOL V2000 block with 2D coordinates.
 *
 * Atom positions are computed via the same layout engine used for SVG depiction
 * and converted to Ångström units (`1.5 Å` per bond).
 *
 * A molecule with stereo gets the MOL writer's stereo layout (E/Z set by
 * the geometry, one checked wedge per centre); a centre or E/Z bond that
 * layout cannot express is lost silently here. Use [`to_mol_block_strict`]
 * to get an error instead, or [`mol_block_stereo_loss_json`] for the list.
 */
export function to_mol_block(mol: MolHandle): string;

/**
 * [`to_mol_block`] that fails, naming the lost centres and bonds, when the
 * block would not carry all of the molecule's stereo.
 */
export function to_mol_block_strict(mol: MolHandle): string;

/**
 * Serialise a `MolHandle` to MOL V3000 format with 2D coordinates.
 */
export function to_mol_v3000_block(mol: MolHandle): string;

/**
 * Serialise a `MolHandle` to a MolJSON string (pretty-printed).
 *
 * Atom IDs are assigned as `"a1"`, `"a2"`, … in molecule atom order.
 * The `hydrogens` field reflects computed implicit H count.
 */
export function to_moljson(mol: MolHandle): string;

/**
 * Serialize a `MolHandle` + coordinates (Å) + molecular charge/multiplicity
 * as a QCSchema `qcschema_molecule` JSON document (coordinates converted
 * to Bohr).
 *
 * `coords_json`: `[[x,y,z],...]` (Å), same order and length as `mol`'s
 * atoms.
 */
export function to_qcschema_molecule_json(mol: MolHandle, coords_json: string, charge: number, multiplicity: bigint): string;

/**
 * Serialize a molecule to XYZ format.
 *
 * 3D coordinates are generated via distance-geometry placement.
 */
export function to_xyz(mol: MolHandle): string;

/**
 * Compute the native topological path fingerprint as a bit-packed byte vector
 * (256 bytes = 2048 bits), using the default [`chematic_fp::TopoPathConfig`].
 * This is the native `topo_path` operation, not the RDKit-compatible path
 * fingerprint exposed by the separate `path_fp` Python method.
 */
export function topo_path_bitvec(mol: MolHandle): Uint8Array;

/**
 * Torsion fingerprint as a bit-packed byte vector (256 bytes = 2048 bits).
 */
export function torsion_bitvec(mol: MolHandle): Uint8Array;

/**
 * Scan the MMFF94 torsion energy for a bonded i-j-k-l atom sequence.
 *
 * Coordinates are generated internally; `MolHandle` stores molecular
 * topology rather than a caller-owned conformer. Returns a JSON array of
 * `{"angle": degrees, "energy": kcal_per_mol}` points, or
 * `{"error":"..."}` for invalid scan parameters or force-field failures.
 */
export function torsion_scan_json(mol: MolHandle, atom_i: number, atom_j: number, atom_k: number, atom_l: number, steps: number): string;

/**
 * Proper-rotation RMSD; both fitting and scoring use the selected indices.
 */
export function trajectory_aligned_rmsd(reference_json: string, mobile_json: string, selection_json: string): number;

/**
 * Map PDB ATOM/HETATM source rows to explicit trajectory indices.
 * Both row arguments are JSON arrays of zero-based indices. The caller must
 * verify that the supplied row mapping matches the trajectory atom order.
 */
export function trajectory_pdb_selection_json(pdb: string, selected_rows_json: string, frame_to_row_json: string, allow_metadata_loss: boolean): string;

export function v3000_sgroups_json(block: string): string;

/**
 * Validate a vendor-neutral NMR spectrum JSON document without parsing a
 * vendor-specific raw file or predicting peaks.
 */
export function validate_nmr_spectrum_json(json: string): string;

/**
 * Explicit checked binary64 Angstrom positions; raw parse/write is independent.
 */
export function viewmol_positions_angstrom_json(text: string): string;

/**
 * Virtual screen a query SMILES against a database of SMILES using ECFP4 Tanimoto.
 *
 * `db_smiles_json`: JSON array of SMILES strings (max 1024 via WASM_MAX_BATCH_ITEMS).
 * `k`: number of top hits to return; clamped to db size if larger.
 *
 * Returns JSON: `{"results":[{"rank":1,"score":0.85,"smiles":"CCO","idx":42},...]}`.
 * Returns `"error:<msg>"` on any parse failure or oversized input.
 */
export function virtual_screen_ecfp4_json(query_smi: string, db_smiles_json: string, k: number): string;

/**
 * Current WebAssembly linear-memory allocation in bytes.
 *
 * This is an allocation boundary, not a resident-set or live-object estimate:
 * freed Rust allocations may remain in the linear-memory reservation. It exists
 * so browser benchmark harnesses can report that dimension explicitly instead
 * of inferring it from JavaScript heap snapshots.
 */
export function wasm_linear_memory_bytes(): number;

/**
 * Compute WHIM descriptors (Weighted Holistic Invariant Molecular) from 3D coordinates.
 * Returns JSON array of 22 values: 11 unit-weight descriptors followed by 11 mass-weight
 * descriptors. Each 11-element block is [λ₁, λ₂, λ₃, ν₁, ν₂, ν₃, T, A, V, K, D].
 */
export function whim_descriptors_json(mol: MolHandle): string;

/**
 * Compute combined WHIM + GETAWAY descriptors (**41** values total) as JSON array.
 *
 * Returns WHIM[0..21] (22 values) followed by GETAWAY[0..18] (19 values) = 41 total.
 * Useful for ML pipelines requiring both shape and topologic features.
 */
export function whim_getaway_combined_json(mol: MolHandle): string;

/**
 * Write a bounded Open Babel Cartesian ADF template from JSON.
 */
export function write_adf_input_json(text: string): string;

/**
 * Write a record from `parse_alchemy_json`.
 */
export function write_alchemy_from_json(json: string): string;

/**
 * Write a bounded Ball and Stick record from JSON.
 */
export function write_ball_stick_json(text: string): string;

/**
 * Write a record from `parse_biosym_car_json`.
 */
export function write_biosym_car_from_json(json: string): string;

/**
 * Write a bounded Cacao Cartesian record from JSON.
 */
export function write_cacao_json(text: string): string;

/**
 * Write a record from `parse_chem3d_json`.
 */
export function write_chem3d_from_json(json: string): string;

/**
 * Write a graph-only CML reaction with direct molecule list children.
 */
export function write_cml_reaction_direct_json(text: string): string;

/**
 * Write a rich CML reaction with direct molecule list children.
 */
export function write_cml_reaction_geometry_direct_json(text: string): string;

/**
 * Write a one-step CML reaction with atom-ordered 2D and/or 3D coordinates.
 */
export function write_cml_reaction_geometry_json(text: string): string;

/**
 * Write a graph-only one-step CML Reaction.
 */
export function write_cml_reaction_json(text: string): string;

/**
 * Write a bounded CRK structure from JSON.
 */
export function write_crk_json(text: string): string;

/**
 * Write a record from `parse_cssr_json`.
 */
export function write_cssr_from_json(json: string): string;

/**
 * Write a grid (in the JSON shape [`cube_grid_json`] returns) as a
 * Gaussian Cube file.
 */
export function write_cube_json(grid_json: string): string;

/**
 * Write a bounded Cartesian DALTON input from JSON.
 */
export function write_dalton_input_json(text: string): string;

/**
 * Write a record from `parse_fchk_json` in Gaussian's layout.
 */
export function write_fchk_from_json(json: string): string;

/**
 * Write a bounded Feature record from JSON.
 */
export function write_feat_json(text: string): string;

/**
 * Validate and write an FPS fingerprint document from JSON.
 */
export function write_fps_document_json(json: string): string;

/**
 * Serialize validated edited fields; duplicate/unknown JSON keys refuse.
 */
export function write_fract_from_json(json: string): string;

/**
 * Write current fields. Duplicate/unknown keys and unsupported semantics refuse.
 */
export function write_gpr_from_json(json: string): string;

/**
 * Write JSON GRO records, preserving source labels and titles.
 */
export function write_gro_trajectory(records_json: string, precision: number): string;

/**
 * Write current fields without rescaling; unknown or duplicate keys refuse.
 */
export function write_gromos96_from_json(text: string): string;

/**
 * Write a bounded Cartesian Jaguar input from JSON.
 */
export function write_jaguar_input_json(text: string): string;

/**
 * Write a LAMMPS data file from the JSON shape [`lammps_data_to_json`]
 * returns.
 */
export function write_lammps_data_json(json: string): string;

/**
 * Write a single LAMMPS dump frame from the JSON shape
 * [`lammps_dump_frame_to_json_str`] returns.
 */
export function write_lammps_dump_frame_json(json: string): string;

/**
 * Write a LAMMPS trajectory (N frames concatenated back to back, matching
 * [`chematic_mol::write_lammps_trajectory`]) from a JSON array of frames
 * in the shape [`lammps_dump_frame_to_json_str`] returns.
 */
export function write_lammps_trajectory_json(json: string): string;

/**
 * Write current fields without rescaling; unknown or duplicate keys refuse.
 */
export function write_lpmd_from_json(text: string): string;

/**
 * Write a bounded MacroModel record from JSON.
 */
export function write_macromodel_json(text: string): string;

/**
 * Write an MDFF POSFF/CONTFF geometry record without a companion IONS.POT file.
 */
export function write_mdff_json(text: string): string;

/**
 * Write labeled MDFF geometry and its optional companion from JSON.
 */
export function write_mdff_labeled_with_ions_json(text: string): string;

/**
 * Write geometry and optional IONS.POT from a JSON record.
 */
export function write_mdff_with_ions_json(text: string): string;

/**
 * Write an mmCIF file from atom records in the JSON shape
 * [`mmcif_to_json`]'s `"atoms"` array uses (a full record per atom, not
 * just element+coordinates -- mmCIF has no equivalent of "build from a
 * bare `MolHandle`", since occupancy/B-factor/chain/residue fields have no
 * source in a plain [`MolHandle`]).
 *
 * `cell_json`: `"null"` or `{"a":...,"b":...,"c":...,"alpha":...,"beta":...,"gamma":...}`.
 * `space_group`: pass `""` for none.
 * Finite numeric fields retain their binary64 values without fixed decimal
 * rounding. This does not retain original spelling or uncertainty suffixes.
 */
export function write_mmcif_json(records_json: string, cell_json: string, space_group: string, data_block_name: string): string;

/**
 * Write a grid as an OpenDX file. Fails closed for a
 * [`chematic_mol::GridUnits::Bohr`]-tagged grid (OpenDX has no unit tag of
 * its own and is universally read back as Ångström -- see
 * `chematic_mol::opendx`'s module docs) and for a grid carrying any atoms
 * (OpenDX has no atom section). Use [`write_opendx_lossy_json`] to opt
 * into an explicit Bohr->Ångström conversion instead of failing.
 */
export function write_opendx_json(grid_json: string): string;

/**
 * Like [`write_opendx_json`], but a [`chematic_mol::GridUnits::Bohr`] grid
 * has its `origin`/`axes` explicitly converted to Ångström rather than
 * rejected (`values` -- the scalar-field samples themselves -- are never
 * rescaled; see `write_opendx_lossy`'s doc comment). Still fails for a
 * grid carrying any atoms.
 */
export function write_opendx_lossy_json(grid_json: string): string;

/**
 * Write an ORCA input file from the JSON shape [`orca_input_to_json`]
 * returns.
 */
export function write_orca_input_json(json: string): string;

/**
 * Write represented ORCA input fields with exact finite Cartesian values.
 * Requires explicit fields, rejects unknown/duplicate JSON fields, unit
 * conflicts, %coords and any metadata that would change on structured reparse.
 * Accepts either kind or type coordinate tags, never both. No job validation.
 */
export function write_orca_input_json_checked(input_json: string): string;

/**
 * Write a bounded PCModel record from JSON.
 */
export function write_pcmodel_json(text: string): string;

/**
 * Write a PQR file from atom records in the JSON shape [`pqr_to_json`]'s
 * `"atoms"` array uses. Each atom's `chain_id` independently controls
 * whether that line is written with or without the (optional) chain
 * column.
 */
export function write_pqr_json(records_json: string): string;

/**
 * Write explicit PQR atom records without numeric rounding or bond inference.
 * Strict JSON array: no duplicate/unknown fields, missing required values or
 * incompatible elements. Non-atom source metadata is not represented.
 */
export function write_pqr_json_checked(records_json: string): string;

/**
 * Write a bounded Cartesian PQS input from JSON.
 */
export function write_pqs_json(text: string): string;

/**
 * Write PubChem compound records from JSON, retaining source metadata.
 */
export function write_pubchem_json_json(text: string): string;

/**
 * Apply coordinate edits to the preserved PubChem XML source.
 */
export function write_pubchem_xml_json(text: string): string;

/**
 * Non-canonical SMILES for `mol`.
 *
 * Unlike `canonical_smiles`, the output depends on the internal atom ordering
 * and is not normalised.  Useful when round-trip fidelity (preserving atom
 * order) matters more than a canonical form.
 */
export function write_smiles(mol: MolHandle): string;

/**
 * Write a JSON array of frames as XTC, TRR or DCD bytes. Velocities or
 * forces in XTC/DCD are refused; TRR needs `step` and `time_ps`. Other
 * settings (XTC precision 1000/nm, single-precision TRR, lambda 0, DCD
 * first step 0, stride 1, 1 fs) are the library defaults.
 */
export function write_trajectory(frames_json: string, format: string): Uint8Array;

/**
 * Write native TRR frames from JSON, using each frame's precision.
 */
export function write_trr_native(frames_json: string): Uint8Array;

/**
 * Serialize validated edited fields; duplicate/unknown JSON keys refuse.
 */
export function write_unixyz_from_json(json: string): string;

/**
 * Write current fields without rescaling; unknown or duplicate keys refuse.
 */
export function write_viewmol_from_json(text: string): string;

/**
 * Write a record from `parse_xsf_json`.
 */
export function write_xsf_from_json(json: string): string;

/**
 * XLogP3 partition coefficient (alternative to Crippen LogP).
 * Returns JSON: `{"xlogp3": float}`.
 */
export function xlogp3_json(mol: MolHandle): string;

/**
 * Per-atom XLogP3 contributions.
 * Returns JSON array of floats (one per heavy atom).
 */
export function xlogp3_per_atom_json(mol: MolHandle): string;

/**
 * One frame's numbers as JSON
 * `{"atomic_numbers", "positions", "cell", "forces"}` (Å).
 */
export function xsf_frame_geometry_json(text: string, frame: number): string;

/**
 * Extract one indexed XSF/AXSF 3D grid into the Cube grid JSON shape.
 * Structures, animation and labels remain in the XSF document, not the grid.
 */
export function xsf_grid_json(text: string, grid_index: number): string;

/**
 * Return one deterministic, resumable plain-XYZ batch as a JSON manifest.
 * Stopping before requesting the next offset is the cancellation boundary.
 */
export function xyz_frames_batch_json(text: string, offset: number, batch_size: number): string;

export type InitInput = RequestInfo | URL | Response | BufferSource | WebAssembly.Module;

export interface InitOutput {
    readonly memory: WebAssembly.Memory;
    readonly __wbg_annotatedmolhandle_free: (a: number, b: number) => void;
    readonly __wbg_conformerhandle_free: (a: number, b: number) => void;
    readonly __wbg_depictoptions_free: (a: number, b: number) => void;
    readonly __wbg_mhfplshhandle_free: (a: number, b: number) => void;
    readonly __wbg_molhandle_free: (a: number, b: number) => void;
    readonly __wbg_pharmacophorefingerprintindex_free: (a: number, b: number) => void;
    readonly __wbg_preparedrdkitecfp4handle_free: (a: number, b: number) => void;
    readonly __wbg_rdkitreadresult_free: (a: number, b: number) => void;
    readonly __wbg_rdkitsearchindex_free: (a: number, b: number) => void;
    readonly __wbg_smilesbatchstreamhandle_free: (a: number, b: number) => void;
    readonly __wbg_tetrahedralcleanupresult_free: (a: number, b: number) => void;
    readonly __wbg_trajectoryatomselection_free: (a: number, b: number) => void;
    readonly __wbg_trajectorychunkreader_free: (a: number, b: number) => void;
    readonly __wbg_trajectoryrmsf_free: (a: number, b: number) => void;
    readonly __wbg_trajectorystreamframe_free: (a: number, b: number) => void;
    readonly add_hydrogens: (a: number) => number;
    readonly admet_profile_json: (a: number, b: number) => [number, number];
    readonly annotatedmolhandle_add_conformer: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly annotatedmolhandle_add_sgroup_json: (a: number, b: number, c: number) => [number, number, number];
    readonly annotatedmolhandle_atom_count: (a: number) => number;
    readonly annotatedmolhandle_atom_properties_json: (a: number, b: number) => [number, number, number, number];
    readonly annotatedmolhandle_bond_count: (a: number) => number;
    readonly annotatedmolhandle_bond_properties_json: (a: number, b: number) => [number, number, number, number];
    readonly annotatedmolhandle_conformers_json: (a: number) => [number, number];
    readonly annotatedmolhandle_extract_atoms: (a: number, b: number, c: number) => [number, number, number];
    readonly annotatedmolhandle_from_cdxml: (a: number, b: number) => [number, number, number, number];
    readonly annotatedmolhandle_from_fasta: (a: number, b: number, c: number) => [number, number, number, number];
    readonly annotatedmolhandle_from_molblock: (a: number, b: number, c: number) => [number, number, number];
    readonly annotatedmolhandle_from_sdf: (a: number, b: number) => [number, number, number, number];
    readonly annotatedmolhandle_from_sequence: (a: number, b: number, c: number) => [number, number, number];
    readonly annotatedmolhandle_insert_molecule: (a: number, b: number) => [number, number, number];
    readonly annotatedmolhandle_last_edit_json: (a: number) => [number, number];
    readonly annotatedmolhandle_molecule: (a: number) => number;
    readonly annotatedmolhandle_new: (a: number, b: number) => number;
    readonly annotatedmolhandle_properties_json: (a: number) => [number, number];
    readonly annotatedmolhandle_property: (a: number, b: number, c: number) => [number, number];
    readonly annotatedmolhandle_remove_atoms: (a: number, b: number, c: number) => [number, number, number];
    readonly annotatedmolhandle_remove_bonds: (a: number, b: number, c: number) => [number, number, number];
    readonly annotatedmolhandle_renumber_atoms: (a: number, b: number, c: number) => [number, number, number];
    readonly annotatedmolhandle_replace_atom_element: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly annotatedmolhandle_set_atom_property: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number];
    readonly annotatedmolhandle_set_bond_property: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number];
    readonly annotatedmolhandle_set_property: (a: number, b: number, c: number, d: number, e: number) => void;
    readonly annotatedmolhandle_sgroup_index_fields_json: (a: number, b: number) => [number, number];
    readonly annotatedmolhandle_sgroups_json: (a: number) => [number, number];
    readonly annotatedmolhandle_sources_json: (a: number) => [number, number];
    readonly annotatedmolhandle_to_cdxml_json: (a: number) => [number, number];
    readonly annotatedmolhandle_to_fasta_json: (a: number) => [number, number, number, number];
    readonly annotatedmolhandle_to_molblock_json: (a: number, b: number) => [number, number, number, number];
    readonly annotatedmolhandle_to_sequence: (a: number) => [number, number];
    readonly approximate_inchi_from_smiles: (a: number, b: number) => [number, number];
    readonly approximate_inchikey_from_smiles: (a: number, b: number) => [number, number];
    readonly approximate_sa_score: (a: number) => number;
    readonly atom_pair_bitvec: (a: number) => [number, number];
    readonly autocorr_2d_json: (a: number) => [number, number];
    readonly autocorr_3d_json: (a: number) => [number, number];
    readonly balance_check_json: (a: number, b: number) => [number, number];
    readonly batch_report_html: (a: number, b: number) => [number, number];
    readonly bgf_from_record_json: (a: number, b: number) => [number, number, number, number];
    readonly bgf_record_json: (a: number, b: number) => [number, number, number, number];
    readonly boiled_egg_json: (a: number, b: number) => [number, number];
    readonly break_brics_bonds: (a: number) => [number, number, number];
    readonly brenk_matches_json: (a: number) => [number, number];
    readonly brenk_report_json: (a: number, b: number) => [number, number, number, number];
    readonly brics_decompose_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly brics_fragment_count: (a: number) => number;
    readonly brics_fragments_json: (a: number) => [number, number];
    readonly butina_cluster_ecfp4_json: (a: number, b: number, c: number) => [number, number, number, number];
    readonly canonical_tautomer: (a: number) => number;
    readonly canonical_tautomer_with_blocked_atoms_json: (a: number, b: number, c: number) => [number, number];
    readonly canonicalize_conformer_from_coords_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number, number];
    readonly canonicalize_smiles_batch_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly cdxml_document_from_json_v1: (a: number, b: number) => [number, number, number, number];
    readonly cdxml_document_json: (a: number, b: number) => [number, number, number, number];
    readonly cdxml_document_json_v1: (a: number, b: number) => [number, number, number, number];
    readonly cdxml_document_projection_json_v1: (a: number, b: number) => [number, number, number, number];
    readonly cdxml_to_smiles_json: (a: number, b: number) => [number, number, number, number];
    readonly cdxml_to_smiles_json_with_options: (a: number, b: number, c: number) => [number, number, number, number];
    readonly charge_parent_json: (a: number) => [number, number];
    readonly chematic_version: () => [number, number];
    readonly chemdraw_block_report_json: (a: number, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly cip_assignments_accurate_json: (a: number) => [number, number];
    readonly cip_assignments_json: (a: number) => [number, number];
    readonly cip_assignments_legacy_json: (a: number) => [number, number];
    readonly cip_unresolved_json: (a: number) => [number, number];
    readonly cleanup_mol: (a: number) => [number, number, number];
    readonly compare_molecules_batch_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly compare_molecules_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly compare_smarts_rewrite_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number, number];
    readonly compute_canonical_transform_from_coords_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number, number];
    readonly conformer_ensemble_json: (a: number, b: number, c: number) => [number, number];
    readonly conformerhandle_add_generated_conformer: (a: number) => number;
    readonly conformerhandle_add_minimized_conformer: (a: number) => number;
    readonly conformerhandle_cluster_conformers_json: (a: number, b: number) => [number, number];
    readonly conformerhandle_conformer_count: (a: number) => number;
    readonly conformerhandle_conformer_rmsd: (a: number, b: number, c: number) => number;
    readonly conformerhandle_conformer_rmsd_no_align: (a: number, b: number, c: number) => number;
    readonly conformerhandle_get_conformer_pdb: (a: number, b: number) => [number, number];
    readonly conformerhandle_mol: (a: number) => number;
    readonly conformerhandle_new: (a: number, b: number) => [number, number, number];
    readonly conformerhandle_remove_conformer: (a: number, b: number) => number;
    readonly conversion_formats_json: () => [number, number];
    readonly convert_checked_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number, j: number, k: number, l: number) => [number, number, number, number];
    readonly convert_common_format: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly convert_formats: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number, j: number) => [number, number, number, number];
    readonly convert_formats_with_tolerance: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number, j: number, k: number) => [number, number, number, number];
    readonly convert_pdb_with_explicit_connectivity: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly convert_to_mol2_checked_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number, j: number, k: number) => [number, number, number, number];
    readonly convert_to_mol2_with_report_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number, number];
    readonly convert_with_report_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number, number];
    readonly cpk_color: (a: number, b: number) => [number, number];
    readonly cube_grid_json: (a: number, b: number) => [number, number, number, number];
    readonly cube_isosurface_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly cube_sample_points_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly cube_shape_u32: (a: number, b: number) => [number, number, number];
    readonly cube_tetrahedral_isosurface_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly cube_values_f64: (a: number, b: number) => [number, number, number];
    readonly delphi_phi_grid_json: (a: number, b: number) => [number, number, number, number];
    readonly depict_data_json: (a: number) => [number, number];
    readonly depict_data_with_coords_json: (a: number, b: number, c: number) => [number, number];
    readonly depict_reaction_svg: (a: number, b: number) => [number, number, number, number];
    readonly depict_reaction_svg_with_options: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly depict_svg_grid: (a: number, b: number, c: number) => [number, number];
    readonly depict_svg_grid_highlighted: (a: number, b: number, c: number, d: number, e: number) => [number, number];
    readonly depictoptions_clear_label_colors: (a: number) => void;
    readonly depictoptions_new: () => number;
    readonly depictoptions_set_atom_color: (a: number, b: number, c: number, d: number) => void;
    readonly depictoptions_set_atom_ids: (a: number, b: number) => void;
    readonly depictoptions_set_atom_label_color: (a: number, b: number, c: number, d: number) => void;
    readonly depictoptions_set_background: (a: number, b: number, c: number) => void;
    readonly depictoptions_set_dark: (a: number, b: number) => void;
    readonly depictoptions_set_element_label_color: (a: number, b: number, c: number, d: number) => void;
    readonly depictoptions_set_height: (a: number, b: number) => void;
    readonly depictoptions_set_highlight_atoms: (a: number, b: number, c: number) => void;
    readonly depictoptions_set_highlight_bonds: (a: number, b: number, c: number) => void;
    readonly depictoptions_set_highlight_color: (a: number, b: number, c: number) => void;
    readonly depictoptions_set_kekulize: (a: number, b: number) => void;
    readonly depictoptions_set_padding: (a: number, b: number) => void;
    readonly depictoptions_set_show_atom_indices: (a: number, b: number) => void;
    readonly depictoptions_set_width: (a: number, b: number) => void;
    readonly depictoptions_use_accessible_label_palette: (a: number, b: number, c: number) => number;
    readonly detect_conversion_format: (a: number, b: number, c: number, d: number) => [number, number];
    readonly detect_functional_groups: (a: number) => [number, number];
    readonly dice_ecfp4: (a: number, b: number) => number;
    readonly dice_ecfp6: (a: number, b: number) => number;
    readonly dice_maccs: (a: number, b: number) => number;
    readonly diff_molecules_json: (a: number, b: number) => [number, number];
    readonly dlpoly_config_from_record_json: (a: number, b: number) => [number, number, number, number];
    readonly dlpoly_config_record_json: (a: number, b: number) => [number, number, number, number];
    readonly dlpoly_history_from_json: (a: number, b: number) => [number, number, number, number];
    readonly dlpoly_history_json: (a: number, b: number) => [number, number, number, number];
    readonly ecfp4_bitvec: (a: number) => [number, number];
    readonly ecfp4_bitvec_with_chirality: (a: number, b: number) => [number, number];
    readonly ecfp6_bitvec: (a: number) => [number, number];
    readonly ecfp6_bitvec_with_chirality: (a: number, b: number) => [number, number];
    readonly ecfp_bitvec_custom: (a: number, b: number, c: number, d: number) => [number, number];
    readonly edit_cdxml_document_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly edit_cdxml_document_json_v1: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly edit_reaction_document_json_v1: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly eem_charges_json: (a: number, b: number, c: number) => [number, number];
    readonly element_info_json: (a: number, b: number) => [number, number];
    readonly embed_ensemble_v2_json: (a: number, b: number, c: number) => [number, number];
    readonly embed_pipeline_v2_json: (a: number, b: number, c: number) => [number, number];
    readonly embed_smiles_batch_v2_json: (a: number, b: number, c: number, d: number, e: number) => [number, number];
    readonly embed_smiles_checked_json: (a: number, b: number, c: number, d: number, e: number) => [number, number];
    readonly enumerate_library_2way: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly enumerate_stereo_isomers_json: (a: number) => [number, number, number, number];
    readonly enumerate_tautomers_json: (a: number) => [number, number];
    readonly erg_vec_json: (a: number) => [number, number];
    readonly estate_indices_json: (a: number) => [number, number];
    readonly evaluated_nuclide_mass_json: (a: number, b: number) => [number, number, number, number];
    readonly explain_rdkit_atom_code_json: (a: number) => [number, number];
    readonly explain_rdkit_topological_torsion_code_json: (a: number, b: number, c: number) => [number, number, number, number];
    readonly explain_substructure_json: (a: number, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly explain_substructure_svg: (a: number, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly extxyz_frame_json: (a: number, b: number) => [number, number, number, number];
    readonly extxyz_frames_batch_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly fcfp4_bitvec: (a: number) => [number, number];
    readonly fcfp6_bitvec: (a: number) => [number, number];
    readonly fchk_geometry_json: (a: number, b: number) => [number, number, number, number];
    readonly find_brics_bonds_json: (a: number) => [number, number];
    readonly find_reaction_center_json: (a: number, b: number) => [number, number];
    readonly fragment_parent_json: (a: number) => [number, number];
    readonly gasteiger_charges_checked_json: (a: number) => [number, number];
    readonly gasteiger_charges_json: (a: number) => [number, number];
    readonly generate_3d_coords_json: (a: number) => [number, number];
    readonly generate_3d_dreiding_coords_json: (a: number) => [number, number];
    readonly generate_3d_etkdg_coords_json: (a: number) => [number, number];
    readonly generate_3d_etkdg_minimized_pdb: (a: number) => [number, number];
    readonly generate_3d_etkdg_pdb: (a: number) => [number, number];
    readonly generate_3d_etkdg_report_json: (a: number) => [number, number];
    readonly generate_3d_from_smiles: (a: number, b: number) => [number, number, number, number];
    readonly generate_3d_minimized_pdb: (a: number) => [number, number];
    readonly generate_3d_optimized_pdb: (a: number, b: number) => [number, number, number, number];
    readonly generate_3d_pdb: (a: number) => [number, number];
    readonly generic_murcko_scaffold: (a: number) => number;
    readonly get_atom_info: (a: number, b: number) => [number, number];
    readonly get_bond_angle_from_coords_json: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly get_bond_between: (a: number, b: number, c: number) => [number, number];
    readonly get_bond_info: (a: number, b: number) => [number, number];
    readonly get_bond_length_from_coords_json: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly get_bond_length_json: (a: number, b: number, c: number, d: number) => number;
    readonly get_descriptors_json: (a: number) => [number, number];
    readonly get_dihedral_from_coords_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number];
    readonly get_dihedral_json: (a: number, b: number, c: number, d: number, e: number, f: number) => any;
    readonly get_rdkit_descriptors_json: (a: number) => [number, number];
    readonly getaway_descriptors_json: (a: number) => [number, number];
    readonly gromos96_geometry_angstrom_json: (a: number, b: number) => [number, number, number, number];
    readonly hdf_json: (a: number, b: number, c: number, d: bigint) => [number, number];
    readonly identify_functional_groups: (a: number) => [number, number];
    readonly inchi_from_smiles: (a: number, b: number) => [number, number];
    readonly inchikey_from_smiles: (a: number, b: number) => [number, number];
    readonly invert_stereocenter_at: (a: number, b: number) => [number, number, number];
    readonly is_valid_smiles: (a: number, b: number) => number;
    readonly isotope_catalog_json: (a: number) => [number, number, number, number];
    readonly isotope_parent_json: (a: number) => [number, number];
    readonly kekulize_mol2_record: (a: number, b: number) => [number, number, number, number];
    readonly labute_asa_per_atom_json: (a: number) => [number, number];
    readonly lammps_data_to_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly lammps_dump_cartesian_positions_f64: (a: number, b: number) => [number, number, number];
    readonly lammps_dump_cartesian_positions_json: (a: number, b: number) => [number, number, number, number];
    readonly lammps_dump_frame_to_json_str: (a: number, b: number) => [number, number, number, number];
    readonly lammps_dump_rows_f64: (a: number, b: number) => [number, number, number];
    readonly lammps_trajectory_to_json: (a: number, b: number) => [number, number, number, number];
    readonly largest_fragment: (a: number) => number;
    readonly logp_per_atom_json: (a: number) => [number, number];
    readonly lpmd_positions_angstrom_json: (a: number, b: number) => [number, number, number, number];
    readonly maccs_bitvec: (a: number) => [number, number];
    readonly match_smarts_smiles: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly maxmin_picks_ecfp4_json: (a: number, b: number, c: number) => [number, number, number, number];
    readonly mcs_smarts_json_with_config: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly mcs_smiles_json: (a: number, b: number) => [number, number, number, number];
    readonly mcs_smiles_json_with_config: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly mcs_smiles_json_with_ring_config: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly mhfp_hashes_json: (a: number) => [number, number];
    readonly mhfplshhandle_add_smiles: (a: number, b: number, c: number) => [number, number, number];
    readonly mhfplshhandle_is_empty: (a: number) => number;
    readonly mhfplshhandle_len: (a: number) => number;
    readonly mhfplshhandle_new: (a: number) => number;
    readonly mhfplshhandle_query_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly minimize_dreiding_json: (a: number) => [number, number];
    readonly minimize_mmff94_json: (a: number, b: number) => [number, number];
    readonly minimize_mmff94_lbfgs_json: (a: number, b: number) => [number, number];
    readonly minimize_mmff94_report_json: (a: number, b: number, c: number, d: number) => [number, number];
    readonly minimize_uff_json: (a: number, b: number, c: number, d: number, e: number) => [number, number];
    readonly mmcif_coords_json: (a: number, b: number) => [number, number, number, number];
    readonly mmcif_to_json: (a: number, b: number) => [number, number, number, number];
    readonly mmff94_charges_checked_json: (a: number) => [number, number];
    readonly mmff94_charges_json: (a: number) => [number, number];
    readonly mmff94_charges_typed_json: (a: number) => [number, number];
    readonly mmff94_energy_breakdown_from_coords_json: (a: number, b: number, c: number) => [number, number];
    readonly mmff94_energy_breakdown_from_coords_json_with_options: (a: number, b: number, c: number, d: number) => [number, number];
    readonly mmff94_energy_breakdown_json: (a: number) => [number, number];
    readonly mmff94_partial_charges_json: (a: number) => [number, number];
    readonly mmp_pairs_json: (a: number, b: number) => [number, number, number, number];
    readonly mol2_to_smiles: (a: number, b: number) => [number, number];
    readonly mol_block_coords_json: (a: number, b: number) => [number, number, number, number];
    readonly mol_block_from_smiles: (a: number, b: number) => [number, number, number, number];
    readonly mol_block_stereo_diagnostics_json: (a: number, b: number) => [number, number, number, number];
    readonly mol_block_stereo_loss_json: (a: number) => [number, number];
    readonly mol_from_ccd: (a: number, b: number, c: number) => [number, number, number];
    readonly mol_from_cdxml: (a: number, b: number) => [number, number, number];
    readonly mol_from_cdxml_with_options: (a: number, b: number, c: number) => [number, number, number];
    readonly mol_from_cjson: (a: number, b: number) => [number, number, number];
    readonly mol_from_cml: (a: number, b: number) => [number, number, number];
    readonly mol_from_cml_strict: (a: number, b: number) => [number, number, number];
    readonly mol_from_cube: (a: number, b: number) => [number, number, number];
    readonly mol_from_extxyz: (a: number, b: number) => [number, number, number];
    readonly mol_from_mmcif: (a: number, b: number) => [number, number, number];
    readonly mol_from_moljson: (a: number, b: number) => [number, number, number];
    readonly mol_from_orca_input: (a: number, b: number) => [number, number, number];
    readonly mol_from_pdb: (a: number, b: number) => number;
    readonly mol_from_pdb_conect: (a: number, b: number, c: number) => [number, number, number];
    readonly mol_from_pdb_strict: (a: number, b: number) => [number, number, number];
    readonly mol_from_pdbqt: (a: number, b: number) => [number, number, number];
    readonly mol_from_pqr: (a: number, b: number) => [number, number, number];
    readonly mol_from_qcschema_molecule: (a: number, b: number) => [number, number, number];
    readonly mol_from_sdf_block: (a: number, b: number) => [number, number, number];
    readonly mol_from_v3000_block: (a: number, b: number) => [number, number, number];
    readonly mol_from_xyz: (a: number, b: number) => [number, number, number];
    readonly mol_next_atom_idx: (a: number) => number;
    readonly mol_v3000_stereo_diagnostics_json: (a: number, b: number) => [number, number, number, number];
    readonly mol_with_atom_added: (a: number, b: number, c: number) => [number, number, number];
    readonly mol_with_atom_charge: (a: number, b: number, c: number) => [number, number, number];
    readonly mol_with_atom_element: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly mol_with_atom_pseudo_label: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly mol_with_atom_removed: (a: number, b: number) => [number, number, number];
    readonly mol_with_bond_added: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly mol_with_bond_removed: (a: number, b: number) => [number, number, number];
    readonly molden_from_record_json: (a: number, b: number) => [number, number, number, number];
    readonly molden_record_json: (a: number, b: number) => [number, number, number, number];
    readonly molecule_report_json: (a: number, b: number) => [number, number, number, number];
    readonly molhandle_approximate_inchi: (a: number) => [number, number];
    readonly molhandle_approximate_inchikey: (a: number) => [number, number];
    readonly molhandle_aromatic_ring_count: (a: number) => number;
    readonly molhandle_assign_cip_json: (a: number) => [number, number];
    readonly molhandle_atom_count: (a: number) => number;
    readonly molhandle_atom_pseudo_labels_json: (a: number) => [number, number];
    readonly molhandle_bbb_passes: (a: number) => number;
    readonly molhandle_bbb_score: (a: number) => number;
    readonly molhandle_bertz_ct: (a: number) => number;
    readonly molhandle_bond_count: (a: number) => number;
    readonly molhandle_brenk_passes: (a: number) => number;
    readonly molhandle_caco2_permeability: (a: number) => number;
    readonly molhandle_canonical_smiles: (a: number) => [number, number];
    readonly molhandle_chi0: (a: number) => number;
    readonly molhandle_chi0v: (a: number) => number;
    readonly molhandle_chi1: (a: number) => number;
    readonly molhandle_chi1v: (a: number) => number;
    readonly molhandle_chi2: (a: number) => number;
    readonly molhandle_chi2v: (a: number) => number;
    readonly molhandle_chi3: (a: number) => number;
    readonly molhandle_chi3v: (a: number) => number;
    readonly molhandle_chi4: (a: number) => number;
    readonly molhandle_chi4v: (a: number) => number;
    readonly molhandle_compact_conformer_ensemble_json: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly molhandle_compact_conformer_ensemble_with_fill_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number, number];
    readonly molhandle_cyp3a4_inhibition_risk: (a: number) => number;
    readonly molhandle_depict_png: (a: number) => [number, number];
    readonly molhandle_depict_svg: (a: number) => [number, number];
    readonly molhandle_depict_svg_opts: (a: number, b: number) => [number, number];
    readonly molhandle_egan_passes: (a: number) => number;
    readonly molhandle_etdg_v4_sequential_json: (a: number, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly molhandle_etdg_v4_sequential_with_options_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number, number];
    readonly molhandle_etkdg_embed_corrected_checked_json: (a: number, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly molhandle_etkdg_embed_corrected_json: (a: number, b: number, c: number) => [number, number, number, number];
    readonly molhandle_etkdg_embed_corrected_relaxed_ring_nitrogen_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly molhandle_etkdg_embed_corrected_retry_json: (a: number, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly molhandle_etkdg_embed_corrected_version_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly molhandle_etkdg_mmff_torsion_search_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number, number];
    readonly molhandle_etkdg_v4_aio_embed_fused_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly molhandle_etkdg_v4_aio_embed_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly molhandle_etkdg_v4_aio_embed_seeds_json: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly molhandle_etkdg_v4_aio_embed_seeds_mmff_checked_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number, number];
    readonly molhandle_etkdg_v4_aio_embed_seeds_mmff_continued_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number) => [number, number, number, number];
    readonly molhandle_exact_mass: (a: number) => number;
    readonly molhandle_formal_charge_sum: (a: number) => number;
    readonly molhandle_formula: (a: number) => [number, number];
    readonly molhandle_formula_with_isotopes: (a: number) => [number, number];
    readonly molhandle_fsp3: (a: number) => number;
    readonly molhandle_ghose_passes: (a: number) => number;
    readonly molhandle_hba_count: (a: number) => number;
    readonly molhandle_hbd_count: (a: number) => number;
    readonly molhandle_heavy_atom_count: (a: number) => number;
    readonly molhandle_herg_risk_score: (a: number) => number;
    readonly molhandle_isotope_distribution_approximate_json: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly molhandle_isotope_distribution_approximate_nubase2020_json: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly molhandle_isotope_distribution_json: (a: number, b: number) => [number, number, number, number];
    readonly molhandle_isotope_distribution_nubase2020_json: (a: number, b: number) => [number, number, number, number];
    readonly molhandle_iupac_name: (a: number) => [number, number];
    readonly molhandle_iupac_name_stereo: (a: number) => [number, number];
    readonly molhandle_kappa1: (a: number) => number;
    readonly molhandle_kappa2: (a: number) => number;
    readonly molhandle_kappa3: (a: number) => number;
    readonly molhandle_labute_asa: (a: number) => number;
    readonly molhandle_lipinski_passes: (a: number) => number;
    readonly molhandle_logd_at_ph: (a: number, b: number) => number;
    readonly molhandle_logd_profile_json: (a: number, b: number, c: number, d: number) => [number, number];
    readonly molhandle_logp_crippen: (a: number) => number;
    readonly molhandle_max_estate: (a: number) => number;
    readonly molhandle_min_estate: (a: number) => number;
    readonly molhandle_molar_refractivity: (a: number) => number;
    readonly molhandle_molecular_weight: (a: number) => number;
    readonly molhandle_morgan_fp_counts_json: (a: number, b: number) => [number, number];
    readonly molhandle_num_aliphatic_heterocycles: (a: number) => number;
    readonly molhandle_num_aliphatic_rings: (a: number) => number;
    readonly molhandle_num_aromatic_heterocycles: (a: number) => number;
    readonly molhandle_num_bridgehead_atoms: (a: number) => number;
    readonly molhandle_num_heteroatoms: (a: number) => number;
    readonly molhandle_num_rings: (a: number) => number;
    readonly molhandle_num_saturated_heterocycles: (a: number) => number;
    readonly molhandle_num_saturated_rings: (a: number) => number;
    readonly molhandle_num_spiro_atoms: (a: number) => number;
    readonly molhandle_num_stereocenters: (a: number) => number;
    readonly molhandle_num_unspecified_stereocenters: (a: number) => number;
    readonly molhandle_optimize_embedded_mmff_checked_report_json: (a: number, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly molhandle_pains_passes: (a: number) => number;
    readonly molhandle_pharmacophore_record_2d_json: (a: number, b: any) => [number, number, number, number];
    readonly molhandle_pharmacophore_record_3d_json: (a: number, b: number, c: number, d: any) => [number, number, number, number];
    readonly molhandle_pka_acid_value: (a: number) => number;
    readonly molhandle_pka_base_value: (a: number) => number;
    readonly molhandle_pose_accuracy_conformers_json: (a: number, b: number) => [number, number, number, number];
    readonly molhandle_potential_stereocenter_indices: (a: number) => [number, number];
    readonly molhandle_qed: (a: number) => number;
    readonly molhandle_randic_index: (a: number) => number;
    readonly molhandle_rdkit_align_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number, j: number, k: number) => [number, number, number, number];
    readonly molhandle_rdkit_all_conformer_best_rms_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number, number];
    readonly molhandle_rdkit_all_conformer_best_rms_to_reference_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number, j: number) => [number, number, number, number];
    readonly molhandle_rdkit_best_alignment_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number) => [number, number, number, number];
    readonly molhandle_rdkit_best_rms: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number) => [number, number, number];
    readonly molhandle_rdkit_bounds_matrix_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly molhandle_rdkit_bounds_matrix_with_constraints_json: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly molhandle_rdkit_calc_rms: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number) => [number, number, number];
    readonly molhandle_rdkit_chiral_centers_json: (a: number, b: number) => [number, number, number, number];
    readonly molhandle_rdkit_constrained_embed_json: (a: number, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly molhandle_rdkit_cx_smarts: (a: number) => [number, number, number, number];
    readonly molhandle_rdkit_distance_matrix_3d_checked_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly molhandle_rdkit_embed_json: (a: number, b: number, c: number) => [number, number, number, number];
    readonly molhandle_rdkit_embed_multiple_confs_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number, number];
    readonly molhandle_rdkit_embed_with_constraints_and_version_json: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly molhandle_rdkit_embed_with_constraints_json: (a: number, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly molhandle_rdkit_embed_with_coord_map_json: (a: number, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly molhandle_rdkit_embed_with_torsion_options_json: (a: number, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly molhandle_rdkit_force_field_optimize_json: (a: number, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly molhandle_rdkit_mmff_energy: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly molhandle_rdkit_mmff_optimize_json: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly molhandle_rdkit_mol_hash: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly molhandle_rdkit_morgan_bit_info_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly molhandle_rdkit_murcko_scaffold: (a: number) => [number, number, number, number];
    readonly molhandle_rdkit_parsed: (a: number) => [number, number, number];
    readonly molhandle_rdkit_pdb_block: (a: number, b: number, c: number) => [number, number, number, number];
    readonly molhandle_rdkit_prune_conformers_by_rms_json: (a: number, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly molhandle_rdkit_smarts: (a: number, b: number, c: number) => [number, number, number, number];
    readonly molhandle_rdkit_smiles: (a: number) => [number, number, number, number];
    readonly molhandle_rdkit_stereoisomer_count: (a: number) => [number, number, number, number];
    readonly molhandle_rdkit_stereoisomer_smiles_json: (a: number, b: number) => [number, number, number, number];
    readonly molhandle_rdkit_uff_optimize_report_json: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly molhandle_reos_passes: (a: number) => number;
    readonly molhandle_ring_count: (a: number) => number;
    readonly molhandle_rotatable_bond_count: (a: number) => number;
    readonly molhandle_select_energy_ranked_diverse_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number, number];
    readonly molhandle_smiles_rooted_checked_json: (a: number, b: number) => [number, number, number, number];
    readonly molhandle_sum_estate: (a: number) => number;
    readonly molhandle_to_inchi: (a: number) => [number, number];
    readonly molhandle_to_inchikey: (a: number) => [number, number];
    readonly molhandle_to_standard_inchi: (a: number) => [number, number, number, number];
    readonly molhandle_to_standard_inchikey: (a: number) => [number, number, number, number];
    readonly molhandle_tpsa: (a: number) => number;
    readonly molhandle_tpsa_including_s_and_p: (a: number) => number;
    readonly molhandle_uff_terminal_angle_rescue_json: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly molhandle_veber_passes: (a: number) => number;
    readonly molhandle_wiener_index: (a: number) => number;
    readonly molhandle_zagreb_index_m1: (a: number) => number;
    readonly molpro_geometry_from_json: (a: number, b: number) => [number, number, number, number];
    readonly mols_from_chemdraw_block: (a: number, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly mqn_json: (a: number) => [number, number];
    readonly mr_per_atom_json: (a: number) => [number, number];
    readonly mrc_grid_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly murcko_scaffold: (a: number) => number;
    readonly name_to_mol: (a: number, b: number) => [number, number, number];
    readonly native_canonical_tautomer: (a: number) => number;
    readonly native_charge_parent_json: (a: number) => [number, number];
    readonly native_fragment_parent_json: (a: number) => [number, number];
    readonly nearest_neighbors_json: (a: number, b: number, c: number, d: number, e: number) => [number, number];
    readonly neutralize_charges: (a: number) => number;
    readonly normalize_cxsmiles: (a: number, b: number) => [number, number, number, number];
    readonly normalize_cxsmiles_wavy_checked: (a: number, b: number) => [number, number, number, number];
    readonly normalize_reaction_cxsmiles: (a: number, b: number, c: number) => [number, number, number, number];
    readonly normalize_reaction_smiles: (a: number, b: number) => [number, number, number, number];
    readonly nucleic_acid_apply_json_command: (a: number, b: number, c: number, d: number) => [number, number];
    readonly nucleic_acid_validate_json: (a: number, b: number) => [number, number];
    readonly nuclide_info_json: (a: number) => [number, number, number, number];
    readonly num_hydrogens: (a: number) => number;
    readonly nwchem_geometry_from_json: (a: number, b: number) => [number, number, number, number];
    readonly nwchem_geometry_json: (a: number, b: number) => [number, number, number, number];
    readonly openbabel_adf_from_json: (a: number, b: number) => [number, number, number, number];
    readonly opendx_grid_json: (a: number, b: number) => [number, number, number, number];
    readonly opendx_shape_u32: (a: number, b: number) => [number, number, number];
    readonly opendx_values_f64: (a: number, b: number) => [number, number, number];
    readonly orca_cartesian_geometry_json: (a: number, b: number) => [number, number, number, number];
    readonly orca_input_coords_json: (a: number, b: number) => [number, number, number, number];
    readonly orca_input_to_json: (a: number, b: number) => [number, number, number, number];
    readonly orca_output_to_json: (a: number, b: number) => [number, number, number, number];
    readonly pains_matches_in_families_json: (a: number, b: number, c: number) => [number, number, number, number];
    readonly pains_matches_json: (a: number) => [number, number];
    readonly parse_adf_input_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_adf_output_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_alchemy_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_ball_stick_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_biosym_car_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_cacao_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_castep_output_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_ccd_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_chem3d_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_cjson_record_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_cml_reaction_geometry_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_cml_reaction_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_crk_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_cssr_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_cxsmarts_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_cxsmiles_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_dalton_input_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_fchk_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_feat_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_fps_document_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_fract_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_gamess_output_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_gjf_document_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_gpr_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_gromos96_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly parse_hin_record_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_jaguar_input_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_jaguar_output_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_lpmd_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_macromodel_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_mdff_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_mdff_labeled_with_ions_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly parse_mdff_with_ions_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly parse_mol2_record_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_molpro_output_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_nwchem_output_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_pcmodel_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_pos_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_pqs_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_pubchem_json_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_pubchem_xml_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_pwscf_output_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_qchem_input_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_qchem_output_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_shelx_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_smiles: (a: number, b: number) => [number, number, number];
    readonly parse_smiles_lone_pair_as_hydrogen: (a: number, b: number) => [number, number, number];
    readonly parse_smiles_lone_pair_rdkit: (a: number, b: number) => [number, number, number];
    readonly parse_smiles_rdkit: (a: number, b: number) => [number, number, number];
    readonly parse_unixyz_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_viewmol_json: (a: number, b: number) => [number, number, number, number];
    readonly parse_xsf_json: (a: number, b: number) => [number, number, number, number];
    readonly pdb_conect_frame_json: (a: number, b: number, c: number) => [number, number, number, number];
    readonly pdb_coords_json: (a: number, b: number) => [number, number];
    readonly pdbqt_atom_data_json: (a: number, b: number) => [number, number, number, number];
    readonly peoe_vsa_json: (a: number) => [number, number];
    readonly periodic_structure_fingerprint_json: (a: number, b: number, c: number, d: number) => [number, number];
    readonly pharmacophore_features_json: (a: number) => [number, number];
    readonly pharmacophore_fp_2d_summary: (a: number) => [number, number];
    readonly pharmacophore_fp_3d_summary: (a: number) => [number, number];
    readonly pharmacophore_record_tanimoto_json: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly pharmacophorefingerprintindex_add: (a: number, b: number, c: number) => [number, number, number];
    readonly pharmacophorefingerprintindex_extend_json: (a: number, b: number, c: number) => [number, number];
    readonly pharmacophorefingerprintindex_is_empty: (a: number) => number;
    readonly pharmacophorefingerprintindex_len: (a: number) => number;
    readonly pharmacophorefingerprintindex_new: (a: number, b: number, c: any) => [number, number, number];
    readonly pharmacophorefingerprintindex_search_json: (a: number, b: number, c: number, d: any, e: any) => [number, number, number, number];
    readonly pipeline_v2_stereo_safe_config_json: (a: number, b: number, c: number, d: number) => [number, number];
    readonly point_charge_potential_grid_json: (a: number, b: number) => [number, number, number, number];
    readonly pqr_coords_json: (a: number, b: number) => [number, number, number, number];
    readonly pqr_infer_element: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number];
    readonly pqr_to_json: (a: number, b: number) => [number, number, number, number];
    readonly predict_h1_splitting: (a: number) => [number, number, number, number];
    readonly predict_nmr_shifts: (a: number, b: number, c: number) => [number, number, number, number];
    readonly predict_pka_json: (a: number, b: number) => [number, number];
    readonly preflight_smiles_json: (a: number, b: number, c: number, d: number) => [number, number];
    readonly prepare_rdkit_ecfp4: (a: number) => [number, number, number];
    readonly preparedrdkitecfp4handle_bitvec: (a: number) => [number, number];
    readonly project_cjson_to_cml: (a: number, b: number) => [number, number, number, number];
    readonly project_cml_to_cjson: (a: number, b: number) => [number, number, number, number];
    readonly protein_from_mmcif_json: (a: number, b: number) => [number, number, number, number];
    readonly protein_from_pdb_json: (a: number, b: number) => [number, number, number, number];
    readonly qchem_input_from_json: (a: number, b: number) => [number, number, number, number];
    readonly qcschema_molecule_coords_json: (a: number, b: number) => [number, number, number, number];
    readonly qcschema_validate_atomic_input: (a: number, b: number) => [number, number, number, number];
    readonly qcschema_validate_atomic_result: (a: number, b: number) => [number, number, number, number];
    readonly qed_desirabilities: (a: number, b: number) => [number, number, number, number];
    readonly qed_properties: (a: number) => [number, number];
    readonly qed_weighted: (a: number, b: number, c: number) => [number, number, number];
    readonly random_smiles_json: (a: number, b: number, c: number, d: bigint) => [number, number, number, number];
    readonly rdkit_atom_code: (a: number, b: number, c: number) => [number, number, number];
    readonly rdkit_atom_pair_config_detail_json: (a: number, b: number, c: number) => [number, number, number, number];
    readonly rdkit_canonical_rank_atoms: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly rdkit_descriptor_list_json: (a: number) => [number, number];
    readonly rdkit_ecfp4_bitvec: (a: number) => [number, number, number, number];
    readonly rdkit_ecfp4_detail_json: (a: number) => [number, number, number, number];
    readonly rdkit_ecfp_config_bitvec: (a: number, b: number, c: number) => [number, number, number, number];
    readonly rdkit_ecfp_config_chiral_bitvec: (a: number, b: number, c: number) => [number, number, number, number];
    readonly rdkit_ecfp_config_chiral_detail_json: (a: number, b: number, c: number) => [number, number, number, number];
    readonly rdkit_ecfp_config_detail_json: (a: number, b: number, c: number) => [number, number, number, number];
    readonly rdkit_from_mol2_block: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly rdkit_from_pdb_block: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly rdkit_from_xyz_block: (a: number, b: number) => [number, number, number];
    readonly rdkit_layered_config_detail_json: (a: number, b: number, c: number) => [number, number, number, number];
    readonly rdkit_nearest_neighbors_json: (a: number, b: number, c: number, d: number, e: number) => [number, number];
    readonly rdkit_path_bitvec: (a: number) => [number, number];
    readonly rdkit_rdk_bitvec: (a: number) => [number, number];
    readonly rdkit_rdk_bitvec_ignoring_atoms: (a: number, b: number, c: number) => [number, number, number, number];
    readonly rdkit_rdk_config_detail_json: (a: number, b: number, c: number) => [number, number, number, number];
    readonly rdkit_subgraphs_of_length_json: (a: number, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly rdkit_topological_torsion_path_code_decimal: (a: number, b: number, c: number) => [number, number, number, number];
    readonly rdkit_torsion_bitvec: (a: number) => [number, number];
    readonly rdkit_torsion_config_detail_json: (a: number, b: number, c: number) => [number, number, number, number];
    readonly rdkitreadresult_coords_json: (a: number) => [number, number, number, number];
    readonly rdkitreadresult_molecule: (a: number) => number;
    readonly rdkitreadresult_smiles: (a: number) => [number, number];
    readonly rdkitsearchindex_is_empty: (a: number) => number;
    readonly rdkitsearchindex_len: (a: number) => number;
    readonly rdkitsearchindex_new: (a: number, b: number) => [number, number, number];
    readonly rdkitsearchindex_search_json: (a: number, b: number, c: number, d: number) => [number, number];
    readonly rdkitsearchindex_search_json_precise: (a: number, b: number, c: number, d: number) => [number, number];
    readonly rdkitsearchindex_search_json_threshold_precise: (a: number, b: number, c: number, d: number, e: number) => [number, number];
    readonly reaction_document_json_v1: (a: number, b: number) => [number, number, number, number];
    readonly reaction_document_to_rxn_v1: (a: number, b: number) => [number, number, number, number];
    readonly reaction_smarts_match: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly read_dcd_four_dimensional_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly read_fixed_dcd_frame: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number];
    readonly read_gro_trajectory_json: (a: number, b: number) => [number, number, number, number];
    readonly read_structures_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number, number];
    readonly read_structures_json_with_tolerance: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number, number];
    readonly read_trajectory_frame: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number];
    readonly read_trajectory_json: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly read_trajectory_with_source_losses_json: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly read_trr_native_json: (a: number, b: number) => [number, number, number, number];
    readonly recap_decompose_json: (a: number, b: number) => [number, number, number, number];
    readonly remove_hydrogens: (a: number) => number;
    readonly remove_redundant_tetrahedral_stereo: (a: number, b: any, c: any) => [number, number, number];
    readonly retro_disconnect_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly rgroup_decompose_columns_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly rgroup_decompose_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly ring_families_json: (a: number) => [number, number, number, number];
    readonly roundtrip_cjson_record: (a: number, b: number) => [number, number, number, number];
    readonly roundtrip_cml_source: (a: number, b: number) => [number, number, number, number];
    readonly roundtrip_gjf_document: (a: number, b: number) => [number, number, number, number];
    readonly roundtrip_gjf_record: (a: number, b: number) => [number, number, number, number];
    readonly roundtrip_hin_record: (a: number, b: number) => [number, number, number, number];
    readonly roundtrip_mol2_record: (a: number, b: number) => [number, number, number, number];
    readonly roundtrip_mol_v3000_block: (a: number, b: number) => [number, number, number, number];
    readonly roundtrip_sdf_source: (a: number, b: number) => [number, number, number, number];
    readonly run_reactants: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly run_reactants_checked: (a: number, b: number, c: number, d: number, e: number) => [number, number];
    readonly rxn_document_from_rxn: (a: number, b: number) => [number, number, number, number];
    readonly rxn_document_to_rxn: (a: number, b: number) => [number, number, number, number];
    readonly screen_smiles_json: (a: number, b: number, c: number, d: number) => [number, number];
    readonly sdf_from_records_json: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly sdf_records_batch_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly sdf_to_records_json: (a: number, b: number) => [number, number];
    readonly sdf_to_smiles_json: (a: number, b: number) => [number, number];
    readonly search_elements_json: (a: number, b: number) => [number, number, number, number];
    readonly semantic_apply_json_command: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly semantic_expand_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly semantic_expand_json_with_limits: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly semantic_model_json: (a: number, b: number) => [number, number, number, number];
    readonly set_bond_angle_from_coords_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number, number];
    readonly set_bond_length_from_coords_json: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly set_dihedral_from_coords_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number, number];
    readonly set_dihedral_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number, number];
    readonly shape_descriptors_json: (a: number) => [number, number];
    readonly shelx_geometry_json: (a: number, b: number) => [number, number, number, number];
    readonly slogp_vsa_json: (a: number) => [number, number];
    readonly smarts_match_atoms: (a: number, b: number, c: number) => [number, number, number, number];
    readonly smarts_match_atoms_with_chirality: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly smarts_match_atoms_with_config: (a: number, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly smiles_array_to_sdf: (a: number, b: number) => [number, number, number, number];
    readonly smiles_to_mol2: (a: number, b: number, c: number) => [number, number];
    readonly smiles_to_mol2_3d_checked: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly smiles_to_mol2_or_mol_checked: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly smiles_to_pdbqt: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number];
    readonly smiles_to_pdbqt_checked: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number, number];
    readonly smiles_to_pdbqt_isotope_projection: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number, number];
    readonly smiles_to_svg_highlighted: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number, number];
    readonly smilesbatchstreamhandle_finish_json: (a: number) => [number, number, number, number];
    readonly smilesbatchstreamhandle_new: () => number;
    readonly smilesbatchstreamhandle_observe: (a: number, b: number, c: number) => [number, number, number];
    readonly smilesbatchstreamhandle_process_next_json: (a: number) => [number, number, number, number];
    readonly smilesbatchstreamhandle_stop_json: (a: number, b: number, c: number) => [number, number, number, number];
    readonly smr_vsa_json: (a: number) => [number, number];
    readonly sssr_rings_json: (a: number) => [number, number];
    readonly standard_inchi_from_smiles: (a: number, b: number) => [number, number, number, number];
    readonly standard_inchikey_from_smiles: (a: number, b: number) => [number, number, number, number];
    readonly standardize_smiles: (a: number, b: number) => [number, number];
    readonly standardize_smiles_report_json: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number];
    readonly start: () => void;
    readonly stereo_parent_json: (a: number) => [number, number];
    readonly stoichiometry_report_json: (a: number, b: number) => [number, number];
    readonly super_parent_json: (a: number, b: number, c: number, d: number, e: bigint) => [number, number];
    readonly super_parent_report_json: (a: number, b: number, c: number, d: number, e: bigint) => [number, number];
    readonly surface_mesh_metrics_json: (a: number, b: number) => [number, number, number, number];
    readonly tanimoto_atom_pair: (a: number, b: number) => number;
    readonly tanimoto_ecfp4: (a: number, b: number) => number;
    readonly tanimoto_ecfp6: (a: number, b: number) => number;
    readonly tanimoto_fcfp4: (a: number, b: number) => number;
    readonly tanimoto_fcfp6: (a: number, b: number) => number;
    readonly tanimoto_maccs: (a: number, b: number) => number;
    readonly tanimoto_mhfp_smiles: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly tanimoto_row_json: (a: number, b: number, c: number, d: number) => [number, number];
    readonly tanimoto_smiles: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly tanimoto_topo_path: (a: number, b: number) => number;
    readonly tanimoto_torsion: (a: number, b: number) => number;
    readonly tautomer_parent_json: (a: number, b: number, c: number, d: number, e: bigint) => [number, number];
    readonly tetrahedralcleanupresult_atom_index: (a: number) => number;
    readonly tetrahedralcleanupresult_molecule: (a: number) => number;
    readonly tetrahedralcleanupresult_removed: (a: number) => number;
    readonly tetrahedralcleanupresult_report_json: (a: number) => [number, number];
    readonly tetrahedralcleanupresult_search_visits: (a: number) => number;
    readonly tinker_xyz_from_record_json: (a: number, b: number) => [number, number, number, number];
    readonly tinker_xyz_record_json: (a: number, b: number) => [number, number, number, number];
    readonly to_cml: (a: number) => [number, number];
    readonly to_extxyz_json: (a: number, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly to_mol_block: (a: number) => [number, number];
    readonly to_mol_block_strict: (a: number) => [number, number, number, number];
    readonly to_mol_v3000_block: (a: number) => [number, number];
    readonly to_moljson: (a: number) => [number, number];
    readonly to_qcschema_molecule_json: (a: number, b: number, c: number, d: number, e: bigint) => [number, number, number, number];
    readonly to_xyz: (a: number) => [number, number];
    readonly topo_path_bitvec: (a: number) => [number, number];
    readonly torsion_bitvec: (a: number) => [number, number];
    readonly torsion_scan_json: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number];
    readonly trajectory_aligned_rmsd: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly trajectory_pdb_selection_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number, number];
    readonly trajectoryatomselection_new: (a: number, b: number, c: number) => [number, number, number];
    readonly trajectoryatomselection_project: (a: number, b: number) => [number, number, number];
    readonly trajectorychunkreader_dcd_header: (a: number) => [number, number];
    readonly trajectorychunkreader_finish: (a: number) => [number, number, number];
    readonly trajectorychunkreader_frames_read: (a: number) => number;
    readonly trajectorychunkreader_new: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly trajectorychunkreader_next_frame: (a: number) => number;
    readonly trajectorychunkreader_push: (a: number, b: number, c: number) => [number, number, number];
    readonly trajectoryrmsf_frame_count: (a: number) => bigint;
    readonly trajectoryrmsf_new: (a: number) => [number, number, number];
    readonly trajectoryrmsf_push: (a: number, b: number, c: number) => [number, number];
    readonly trajectoryrmsf_rmsf_json: (a: number) => [number, number, number, number];
    readonly trajectorystreamframe_atom_count: (a: number) => number;
    readonly trajectorystreamframe_byte_length: (a: number) => number;
    readonly trajectorystreamframe_cell: (a: number) => [number, number];
    readonly trajectorystreamframe_forces: (a: number) => [number, number];
    readonly trajectorystreamframe_offset: (a: number) => number;
    readonly trajectorystreamframe_positions: (a: number) => [number, number];
    readonly trajectorystreamframe_step: (a: number) => [number, number];
    readonly trajectorystreamframe_time_ps: (a: number) => [number, number];
    readonly trajectorystreamframe_velocities: (a: number) => [number, number];
    readonly v3000_sgroups_json: (a: number, b: number) => [number, number, number, number];
    readonly validate_nmr_spectrum_json: (a: number, b: number) => [number, number];
    readonly viewmol_positions_angstrom_json: (a: number, b: number) => [number, number, number, number];
    readonly virtual_screen_ecfp4_json: (a: number, b: number, c: number, d: number, e: number) => [number, number];
    readonly wasm_linear_memory_bytes: () => number;
    readonly whim_descriptors_json: (a: number) => [number, number];
    readonly whim_getaway_combined_json: (a: number) => [number, number];
    readonly write_adf_input_json: (a: number, b: number) => [number, number, number, number];
    readonly write_alchemy_from_json: (a: number, b: number) => [number, number, number, number];
    readonly write_ball_stick_json: (a: number, b: number) => [number, number, number, number];
    readonly write_biosym_car_from_json: (a: number, b: number) => [number, number, number, number];
    readonly write_cacao_json: (a: number, b: number) => [number, number, number, number];
    readonly write_chem3d_from_json: (a: number, b: number) => [number, number, number, number];
    readonly write_cml_reaction_direct_json: (a: number, b: number) => [number, number, number, number];
    readonly write_cml_reaction_geometry_direct_json: (a: number, b: number) => [number, number, number, number];
    readonly write_cml_reaction_geometry_json: (a: number, b: number) => [number, number, number, number];
    readonly write_cml_reaction_json: (a: number, b: number) => [number, number, number, number];
    readonly write_crk_json: (a: number, b: number) => [number, number, number, number];
    readonly write_cssr_from_json: (a: number, b: number) => [number, number, number, number];
    readonly write_cube_json: (a: number, b: number) => [number, number, number, number];
    readonly write_dalton_input_json: (a: number, b: number) => [number, number, number, number];
    readonly write_fchk_from_json: (a: number, b: number) => [number, number, number, number];
    readonly write_feat_json: (a: number, b: number) => [number, number, number, number];
    readonly write_fps_document_json: (a: number, b: number) => [number, number, number, number];
    readonly write_fract_from_json: (a: number, b: number) => [number, number, number, number];
    readonly write_gpr_from_json: (a: number, b: number) => [number, number, number, number];
    readonly write_gro_trajectory: (a: number, b: number, c: number) => [number, number, number, number];
    readonly write_gromos96_from_json: (a: number, b: number) => [number, number, number, number];
    readonly write_jaguar_input_json: (a: number, b: number) => [number, number, number, number];
    readonly write_lammps_data_json: (a: number, b: number) => [number, number, number, number];
    readonly write_lammps_dump_frame_json: (a: number, b: number) => [number, number, number, number];
    readonly write_lammps_trajectory_json: (a: number, b: number) => [number, number, number, number];
    readonly write_lpmd_from_json: (a: number, b: number) => [number, number, number, number];
    readonly write_macromodel_json: (a: number, b: number) => [number, number, number, number];
    readonly write_mdff_json: (a: number, b: number) => [number, number, number, number];
    readonly write_mdff_labeled_with_ions_json: (a: number, b: number) => [number, number, number, number];
    readonly write_mdff_with_ions_json: (a: number, b: number) => [number, number, number, number];
    readonly write_mmcif_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number, number];
    readonly write_opendx_json: (a: number, b: number) => [number, number, number, number];
    readonly write_opendx_lossy_json: (a: number, b: number) => [number, number, number, number];
    readonly write_orca_input_json: (a: number, b: number) => [number, number, number, number];
    readonly write_orca_input_json_checked: (a: number, b: number) => [number, number, number, number];
    readonly write_pcmodel_json: (a: number, b: number) => [number, number, number, number];
    readonly write_pqr_json: (a: number, b: number) => [number, number, number, number];
    readonly write_pqr_json_checked: (a: number, b: number) => [number, number, number, number];
    readonly write_pqs_json: (a: number, b: number) => [number, number, number, number];
    readonly write_pubchem_json_json: (a: number, b: number) => [number, number, number, number];
    readonly write_pubchem_xml_json: (a: number, b: number) => [number, number, number, number];
    readonly write_smiles: (a: number) => [number, number];
    readonly write_trajectory: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly write_trr_native: (a: number, b: number) => [number, number, number, number];
    readonly write_unixyz_from_json: (a: number, b: number) => [number, number, number, number];
    readonly write_viewmol_from_json: (a: number, b: number) => [number, number, number, number];
    readonly write_xsf_from_json: (a: number, b: number) => [number, number, number, number];
    readonly xlogp3_json: (a: number) => [number, number];
    readonly xlogp3_per_atom_json: (a: number) => [number, number];
    readonly xsf_frame_geometry_json: (a: number, b: number, c: number) => [number, number, number, number];
    readonly xsf_grid_json: (a: number, b: number, c: number) => [number, number, number, number];
    readonly xyz_frames_batch_json: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly chematic_wasm_acos: (a: number) => number;
    readonly chematic_wasm_asin: (a: number) => number;
    readonly chematic_wasm_atan: (a: number) => number;
    readonly chematic_wasm_atan2: (a: number, b: number) => number;
    readonly chematic_wasm_calloc: (a: number, b: number) => number;
    readonly chematic_wasm_ceil: (a: number) => number;
    readonly chematic_wasm_clock: () => number;
    readonly chematic_wasm_cos: (a: number) => number;
    readonly chematic_wasm_exp: (a: number) => number;
    readonly chematic_wasm_fabs: (a: number) => number;
    readonly chematic_wasm_floor: (a: number) => number;
    readonly chematic_wasm_fmod: (a: number, b: number) => number;
    readonly chematic_wasm_format_double: (a: number, b: number, c: number, d: number, e: number, f: number) => number;
    readonly chematic_wasm_free: (a: number) => void;
    readonly chematic_wasm_log: (a: number) => number;
    readonly chematic_wasm_log10: (a: number) => number;
    readonly chematic_wasm_malloc: (a: number) => number;
    readonly chematic_wasm_pow: (a: number, b: number) => number;
    readonly chematic_wasm_realloc: (a: number, b: number) => number;
    readonly chematic_wasm_round: (a: number) => number;
    readonly chematic_wasm_sin: (a: number) => number;
    readonly chematic_wasm_sqrt: (a: number) => number;
    readonly chematic_wasm_strtod: (a: number, b: number) => number;
    readonly chematic_wasm_tan: (a: number) => number;
    readonly chematic_wasm_trunc: (a: number) => number;
    readonly __wbindgen_malloc: (a: number, b: number) => number;
    readonly __wbindgen_realloc: (a: number, b: number, c: number, d: number) => number;
    readonly __wbindgen_free: (a: number, b: number, c: number) => void;
    readonly __externref_table_alloc: () => number;
    readonly __wbindgen_externrefs: WebAssembly.Table;
    readonly __externref_table_dealloc: (a: number) => void;
    readonly __externref_drop_slice: (a: number, b: number) => void;
    readonly __wbindgen_start: () => void;
}

export type SyncInitInput = BufferSource | WebAssembly.Module;

/**
 * Instantiates the given `module`, which can either be bytes or
 * a precompiled `WebAssembly.Module`.
 *
 * @param {{ module: SyncInitInput }} module - Passing `SyncInitInput` directly is deprecated.
 *
 * @returns {InitOutput}
 */
export function initSync(module: { module: SyncInitInput } | SyncInitInput): InitOutput;

/**
 * If `module_or_path` is {RequestInfo} or {URL}, makes a request and
 * for everything else, calls `WebAssembly.instantiate` directly.
 *
 * @param {{ module_or_path: InitInput | Promise<InitInput> }} module_or_path - Passing `InitInput` directly is deprecated.
 *
 * @returns {Promise<InitOutput>}
 */
export default function __wbg_init (module_or_path?: { module_or_path: InitInput | Promise<InitInput> } | InitInput | Promise<InitInput>): Promise<InitOutput>;
