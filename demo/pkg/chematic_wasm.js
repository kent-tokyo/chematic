/* @ts-self-types="./chematic_wasm.d.ts" */

/**
 * A molecule with properties, conformers, S-groups and source indices that
 * survive every graph edit (including identity renumbering, where RDKit
 * drops molecule properties and S-groups).
 */
export class AnnotatedMolHandle {
    static __wrap(ptr) {
        const obj = Object.create(AnnotatedMolHandle.prototype);
        obj.__wbg_ptr = ptr;
        AnnotatedMolHandleFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        AnnotatedMolHandleFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_annotatedmolhandle_free(ptr, 0);
    }
    /**
     * Add a conformer from flat `[x0, y0, z0, x1, ...]` coordinates.
     * Returns its index.
     * @param {Float64Array | number[]} xyz
     * @param {boolean} is_3d
     * @returns {number}
     */
    add_conformer(xyz, is_3d) {
        const val2 = +is_3d;
        const ptr0 = passArrayF64ToWasm0(xyz, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.annotatedmolhandle_add_conformer(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0] >>> 0;
    }
    /**
     * Add an S-group from `{"kind", "atoms", "bonds", "parent", "fields"}`
     * (`fields` is `[[key, value], ...]`; a parent must be an earlier
     * S-group). Returns its index.
     * @param {string} sgroup
     * @returns {number}
     */
    add_sgroup_json(sgroup) {
        const ptr0 = passStringToWasm0(sgroup, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.annotatedmolhandle_add_sgroup_json(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0] >>> 0;
    }
    /**
     * @returns {number}
     */
    atom_count() {
        const ret = wasm.annotatedmolhandle_atom_count(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @param {number} idx
     * @returns {string}
     */
    atom_properties_json(idx) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.annotatedmolhandle_atom_properties_json(this.__wbg_ptr, idx);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * @returns {number}
     */
    bond_count() {
        const ret = wasm.annotatedmolhandle_bond_count(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @param {number} idx
     * @returns {string}
     */
    bond_properties_json(idx) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.annotatedmolhandle_bond_properties_json(this.__wbg_ptr, idx);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Conformers as `[{"is_3d": bool, "points": [[x, y, z], ...]}, ...]`.
     * @returns {string}
     */
    conformers_json() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.annotatedmolhandle_conformers_json(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * Induced sub-graph on `atoms`, in that order.
     * @param {Uint32Array | number[]} atoms
     * @returns {AnnotatedMolHandle}
     */
    extract_atoms(atoms) {
        const ptr0 = passArray32ToWasm0(atoms, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.annotatedmolhandle_extract_atoms(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return AnnotatedMolHandle.__wrap(ret[0]);
    }
    /**
     * Read every CDXML molecule; abbreviations become `SUP` S-groups.
     * @param {string} text
     * @returns {AnnotatedMolHandle[]}
     */
    static from_cdxml(text) {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.annotatedmolhandle_from_cdxml(ptr0, len0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayJsValueFromWasm0(ret[0], ret[1]);
        wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
        return v2;
    }
    /**
     * Read every FASTA record; the header text becomes `_Name`.
     * @param {string} text
     * @param {number} flavor
     * @returns {AnnotatedMolHandle[]}
     */
    static from_fasta(text, flavor) {
        const val2 = +flavor;
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.annotatedmolhandle_from_fasta(ptr0, len0, val2);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v3 = getArrayJsValueFromWasm0(ret[0], ret[1]);
        wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
        return v3;
    }
    /**
     * Read one MOL block (V2000 or V3000) with S-groups, coordinates and
     * header.
     * @param {string} text
     * @param {number} input
     * @returns {AnnotatedMolHandle}
     */
    static from_molblock(text, input) {
        const val2 = +input;
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.annotatedmolhandle_from_molblock(ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return AnnotatedMolHandle.__wrap(ret[0]);
    }
    /**
     * Read every SD record; data items become molecule properties.
     * @param {string} text
     * @returns {AnnotatedMolHandle[]}
     */
    static from_sdf(text) {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.annotatedmolhandle_from_sdf(ptr0, len0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayJsValueFromWasm0(ret[0], ret[1]);
        wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
        return v2;
    }
    /**
     * Build the all-atom molecule for a one-letter sequence (RDKit
     * `MolFromSequence` flavors 0-9); atoms carry `pdb:*` properties.
     * @param {string} sequence
     * @param {number} flavor
     * @returns {AnnotatedMolHandle}
     */
    static from_sequence(sequence, flavor) {
        const val2 = +flavor;
        const ptr0 = passStringToWasm0(sequence, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.annotatedmolhandle_from_sequence(ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return AnnotatedMolHandle.__wrap(ret[0]);
    }
    /**
     * Append `other` as a disjoint fragment. `last_edit_json()` maps
     * `other`'s indices.
     * @param {AnnotatedMolHandle} other
     * @returns {AnnotatedMolHandle}
     */
    insert_molecule(other) {
        _assertClass(other, AnnotatedMolHandle);
        const ret = wasm.annotatedmolhandle_insert_molecule(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return AnnotatedMolHandle.__wrap(ret[0]);
    }
    /**
     * Index maps of the edit that produced this handle:
     * `{"atom_map": [new | null, ...], "bond_map": [...], "dropped_sgroups": [...]}`,
     * or `null` for a handle not produced by an edit.
     * @returns {string}
     */
    last_edit_json() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.annotatedmolhandle_last_edit_json(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * The graph as an ordinary molecule handle.
     * @returns {MolHandle}
     */
    molecule() {
        const ret = wasm.annotatedmolhandle_molecule(this.__wbg_ptr);
        return MolHandle.__wrap(ret);
    }
    /**
     * Wrap a molecule. Every atom and bond gets the source `[input, index]`.
     * @param {MolHandle} mol
     * @param {number} input
     */
    constructor(mol, input) {
        _assertClass(mol, MolHandle);
        const ret = wasm.annotatedmolhandle_new(mol.__wbg_ptr, input);
        this.__wbg_ptr = ret;
        AnnotatedMolHandleFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * Molecule properties as `[[key, value], ...]` in insertion order.
     * @returns {string}
     */
    properties_json() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.annotatedmolhandle_properties_json(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * @param {string} key
     * @returns {string | undefined}
     */
    property(key) {
        const ptr0 = passStringToWasm0(key, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.annotatedmolhandle_property(this.__wbg_ptr, ptr0, len0);
        let v2;
        if (ret[0] !== 0) {
            v2 = getStringFromWasm0(ret[0], ret[1]);
            wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
        }
        return v2;
    }
    /**
     * Remove atoms and the bonds touching them.
     * @param {Uint32Array | number[]} atoms
     * @returns {AnnotatedMolHandle}
     */
    remove_atoms(atoms) {
        const ptr0 = passArray32ToWasm0(atoms, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.annotatedmolhandle_remove_atoms(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return AnnotatedMolHandle.__wrap(ret[0]);
    }
    /**
     * Remove bonds; atoms are untouched.
     * @param {Uint32Array | number[]} bonds
     * @returns {AnnotatedMolHandle}
     */
    remove_bonds(bonds) {
        const ptr0 = passArray32ToWasm0(bonds, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.annotatedmolhandle_remove_bonds(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return AnnotatedMolHandle.__wrap(ret[0]);
    }
    /**
     * Reorder atoms with `order[new] = old`.
     * @param {Uint32Array | number[]} order
     * @returns {AnnotatedMolHandle}
     */
    renumber_atoms(order) {
        const ptr0 = passArray32ToWasm0(order, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.annotatedmolhandle_renumber_atoms(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return AnnotatedMolHandle.__wrap(ret[0]);
    }
    /**
     * Change atom `idx`'s element, keeping its index and every annotation.
     * @param {number} idx
     * @param {string} symbol
     * @returns {AnnotatedMolHandle}
     */
    replace_atom_element(idx, symbol) {
        const val2 = +idx;
        const ptr0 = passStringToWasm0(symbol, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.annotatedmolhandle_replace_atom_element(this.__wbg_ptr, val2, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return AnnotatedMolHandle.__wrap(ret[0]);
    }
    /**
     * @param {number} idx
     * @param {string} key
     * @param {string} value
     */
    set_atom_property(idx, key, value) {
        const val3 = +idx;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(key, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(value, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.annotatedmolhandle_set_atom_property(this.__wbg_ptr, val3, ptr0, len0, ptr1, len1);
        if (ret[1]) {
            throw takeFromExternrefTable0(ret[0]);
        }
    }
    /**
     * @param {number} idx
     * @param {string} key
     * @param {string} value
     */
    set_bond_property(idx, key, value) {
        const val3 = +idx;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(key, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(value, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.annotatedmolhandle_set_bond_property(this.__wbg_ptr, val3, ptr0, len0, ptr1, len1);
        if (ret[1]) {
            throw takeFromExternrefTable0(ret[0]);
        }
    }
    /**
     * @param {string} key
     * @param {string} value
     */
    set_property(key, value) {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(key, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(value, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        wasm.annotatedmolhandle_set_property(this.__wbg_ptr, ptr0, len0, ptr1, len1);
    }
    /**
     * Index-bearing fields of S-group `sgroup` as JSON
     * `[{"key", "atoms", "bonds", "text"}]` (`null` for a removed atom).
     * @param {number} sgroup
     * @returns {string}
     */
    sgroup_index_fields_json(sgroup) {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.annotatedmolhandle_sgroup_index_fields_json(this.__wbg_ptr, sgroup);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * S-groups in the same shape `add_sgroup_json` accepts.
     * @returns {string}
     */
    sgroups_json() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.annotatedmolhandle_sgroups_json(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * `{"atoms": [[input, index] | null, ...], "bonds": [...]}`.
     * @returns {string}
     */
    sources_json() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.annotatedmolhandle_sources_json(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * Write a CDXML document: JSON `{"text", "omitted"}`.
     * @returns {string}
     */
    to_cdxml_json() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.annotatedmolhandle_to_cdxml_json(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * Write one FASTA record: JSON `{"text", "omitted"}`.
     * @returns {string}
     */
    to_fasta_json() {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.annotatedmolhandle_to_fasta_json(this.__wbg_ptr);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Write a MOL block: JSON `{"text", "omitted"}`.
     * @param {boolean} v3000
     * @returns {string}
     */
    to_molblock_json(v3000) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.annotatedmolhandle_to_molblock_json(this.__wbg_ptr, v3000);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * One-letter sequence from the residue labels (RDKit `MolToSequence`).
     * @returns {string}
     */
    to_sequence() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.annotatedmolhandle_to_sequence(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
}
if (Symbol.dispose) AnnotatedMolHandle.prototype[Symbol.dispose] = AnnotatedMolHandle.prototype.free;

/**
 * A conformer ensemble: one molecule geometry with multiple 3D coordinate sets.
 *
 * Create with `new(smiles)`, then add conformers with `add_generated_conformer`
 * or `add_minimized_conformer`.  Retrieve coordinates as PDB strings via
 * `get_conformer_pdb(idx)`.  Compare conformers with `conformer_rmsd`.
 */
export class ConformerHandle {
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        ConformerHandleFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_conformerhandle_free(ptr, 0);
    }
    /**
     * Generate a new 3D conformer using distance-geometry and add it to the ensemble.
     *
     * Returns the index of the newly added conformer.
     * @returns {number}
     */
    add_generated_conformer() {
        const ret = wasm.conformerhandle_add_generated_conformer(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Generate a new 3D conformer, run force-field minimization, and add it.
     *
     * Returns the index of the newly added conformer.
     * @returns {number}
     */
    add_minimized_conformer() {
        const ret = wasm.conformerhandle_add_minimized_conformer(this.__wbg_ptr);
        return ret >>> 0;
    }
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
     * @param {number} rms_threshold
     * @returns {string}
     */
    cluster_conformers_json(rms_threshold) {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.conformerhandle_cluster_conformers_json(this.__wbg_ptr, rms_threshold);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * Number of conformers currently stored.
     * @returns {number}
     */
    conformer_count() {
        const ret = wasm.conformerhandle_conformer_count(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Kabsch-aligned RMSD (Å) between conformers `a` and `b`.
     *
     * Returns `NaN` if either index is out of range.
     * @param {number} a
     * @param {number} b
     * @returns {number}
     */
    conformer_rmsd(a, b) {
        const ret = wasm.conformerhandle_conformer_rmsd(this.__wbg_ptr, a, b);
        return ret;
    }
    /**
     * Un-aligned (translation + rotation NOT removed) RMSD (Å) between conformers `a` and `b`.
     *
     * Returns `NaN` if either index is out of range.
     * @param {number} a
     * @param {number} b
     * @returns {number}
     */
    conformer_rmsd_no_align(a, b) {
        const ret = wasm.conformerhandle_conformer_rmsd_no_align(this.__wbg_ptr, a, b);
        return ret;
    }
    /**
     * Return conformer `idx` as a PDB string, or `null` if `idx` is out of range.
     * @param {number} idx
     * @returns {string | undefined}
     */
    get_conformer_pdb(idx) {
        const ret = wasm.conformerhandle_get_conformer_pdb(this.__wbg_ptr, idx);
        let v1;
        if (ret[0] !== 0) {
            v1 = getStringFromWasm0(ret[0], ret[1]);
            wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
        }
        return v1;
    }
    /**
     * The ensemble's molecule as a `MolHandle`.
     * @returns {MolHandle}
     */
    mol() {
        const ret = wasm.conformerhandle_mol(this.__wbg_ptr);
        return MolHandle.__wrap(ret);
    }
    /**
     * Create a new empty ensemble for the molecule given by `smiles`.
     *
     * Returns a JS error on SMILES parse failure.
     * @param {string} smiles
     */
    constructor(smiles) {
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.conformerhandle_new(ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        ConformerHandleFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * Remove conformer `idx` and return `true`, or `false` if `idx` is out of range.
     * @param {number} idx
     * @returns {boolean}
     */
    remove_conformer(idx) {
        const ret = wasm.conformerhandle_remove_conformer(this.__wbg_ptr, idx);
        return ret !== 0;
    }
}
if (Symbol.dispose) ConformerHandle.prototype[Symbol.dispose] = ConformerHandle.prototype.free;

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
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        DepictOptionsFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_depictoptions_free(ptr, 0);
    }
    /**
     * Remove all element and per-atom label color overrides.
     */
    clear_label_colors() {
        wasm.depictoptions_clear_label_colors(this.__wbg_ptr);
    }
    constructor() {
        const ret = wasm.depictoptions_new();
        this.__wbg_ptr = ret;
        DepictOptionsFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * Set a per-atom color override (CSS color string).  Calling multiple times
     * for the same `idx` uses the last value.  The atom is highlighted even if
     * not in `set_highlight_atoms`.
     * @param {number} idx
     * @param {string} color
     */
    set_atom_color(idx, color) {
        const val2 = +idx;
        const ptr0 = passStringToWasm0(color, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        wasm.depictoptions_set_atom_color(this.__wbg_ptr, val2, ptr0, len0);
    }
    /**
     * @param {boolean} v
     */
    set_atom_ids(v) {
        wasm.depictoptions_set_atom_ids(this.__wbg_ptr, v);
    }
    /**
     * Set the label text color of one atom (CSS color). Takes precedence over
     * `set_element_label_color` and the default palette; unlike
     * `set_atom_color` it does not highlight the atom. Last call wins.
     * @param {number} idx
     * @param {string} color
     */
    set_atom_label_color(idx, color) {
        const val2 = +idx;
        const ptr0 = passStringToWasm0(color, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        wasm.depictoptions_set_atom_label_color(this.__wbg_ptr, val2, ptr0, len0);
    }
    /**
     * @param {string} bg
     */
    set_background(bg) {
        const ptr0 = passStringToWasm0(bg, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        wasm.depictoptions_set_background(this.__wbg_ptr, ptr0, len0);
    }
    /**
     * @param {boolean} dark
     */
    set_dark(dark) {
        wasm.depictoptions_set_dark(this.__wbg_ptr, dark);
    }
    /**
     * Set the atom-label text color for every atom of `atomic_number`
     * (CSS color). Only the label fill changes: no highlight is added and
     * bond/highlight colors are untouched. Overridden by `set_atom_label_color`.
     * @param {number} atomic_number
     * @param {string} color
     */
    set_element_label_color(atomic_number, color) {
        const val2 = +atomic_number;
        const ptr0 = passStringToWasm0(color, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        wasm.depictoptions_set_element_label_color(this.__wbg_ptr, val2, ptr0, len0);
    }
    /**
     * @param {number} h
     */
    set_height(h) {
        wasm.depictoptions_set_height(this.__wbg_ptr, h);
    }
    /**
     * @param {Uint32Array | number[]} atoms
     */
    set_highlight_atoms(atoms) {
        const ptr0 = passArray32ToWasm0(atoms, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        wasm.depictoptions_set_highlight_atoms(this.__wbg_ptr, ptr0, len0);
    }
    /**
     * @param {Uint32Array | number[]} bonds
     */
    set_highlight_bonds(bonds) {
        const ptr0 = passArray32ToWasm0(bonds, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        wasm.depictoptions_set_highlight_bonds(this.__wbg_ptr, ptr0, len0);
    }
    /**
     * @param {string} color
     */
    set_highlight_color(color) {
        const ptr0 = passStringToWasm0(color, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        wasm.depictoptions_set_highlight_color(this.__wbg_ptr, ptr0, len0);
    }
    /**
     * @param {boolean} v
     */
    set_kekulize(v) {
        wasm.depictoptions_set_kekulize(this.__wbg_ptr, v);
    }
    /**
     * @param {number} p
     */
    set_padding(p) {
        wasm.depictoptions_set_padding(this.__wbg_ptr, p);
    }
    /**
     * @param {boolean} v
     */
    set_show_atom_indices(v) {
        wasm.depictoptions_set_show_atom_indices(this.__wbg_ptr, v);
    }
    /**
     * @param {number} w
     */
    set_width(w) {
        wasm.depictoptions_set_width(this.__wbg_ptr, w);
    }
    /**
     * Apply an accessible label palette preset: `"light"` (checked at
     * >= 4.5:1 on `#FFFFFF`) or `"dark"` (checked on `#0E2231`). Replaces
     * any element label colors set before; per-atom label colors still win.
     * Returns `false` (and changes nothing) for any other name. Contrast on
     * other backgrounds is the caller's responsibility.
     * @param {string} theme
     * @returns {boolean}
     */
    use_accessible_label_palette(theme) {
        const ptr0 = passStringToWasm0(theme, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.depictoptions_use_accessible_label_palette(this.__wbg_ptr, ptr0, len0);
        return ret !== 0;
    }
}
if (Symbol.dispose) DepictOptions.prototype[Symbol.dispose] = DepictOptions.prototype.free;

export class MhfpLshHandle {
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        MhfpLshHandleFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_mhfplshhandle_free(ptr, 0);
    }
    /**
     * Add a molecule by SMILES; returns its 0-based index in the index.
     * @param {string} smiles
     * @returns {number}
     */
    add_smiles(smiles) {
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.mhfplshhandle_add_smiles(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0] >>> 0;
    }
    /**
     * True if the index contains no molecules.
     * @returns {boolean}
     */
    is_empty() {
        const ret = wasm.mhfplshhandle_is_empty(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * Number of molecules in the index.
     * @returns {number}
     */
    len() {
        const ret = wasm.mhfplshhandle_len(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Create a new LSH index for MHFP fingerprints with `num_hashes` hash lanes.
     * Default band decomposition: 16 bands × (num_hashes / 16) rows.
     * `num_hashes` must be a multiple of 16 (e.g. 128).
     * @param {number} num_hashes
     */
    constructor(num_hashes) {
        const ret = wasm.mhfplshhandle_new(num_hashes);
        this.__wbg_ptr = ret;
        MhfpLshHandleFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * Query by SMILES for all entries with similarity ≥ threshold.
     *
     * Returns a JSON array `[{"index":N,"similarity":0.xxx},...]` sorted by
     * descending similarity.  Empty array `[]` when nothing qualifies.
     * @param {string} query_smiles
     * @param {number} threshold
     * @returns {string}
     */
    query_json(query_smiles, threshold) {
        let deferred4_0;
        let deferred4_1;
        try {
            const val2 = +threshold;
            const ptr0 = passStringToWasm0(query_smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            const len0 = WASM_VECTOR_LEN;
            const ret = wasm.mhfplshhandle_query_json(this.__wbg_ptr, ptr0, len0, val2);
            var ptr3 = ret[0];
            var len3 = ret[1];
            if (ret[3]) {
                ptr3 = 0; len3 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred4_0 = ptr3;
            deferred4_1 = len3;
            return getStringFromWasm0(ptr3, len3);
        } finally {
            wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
        }
    }
}
if (Symbol.dispose) MhfpLshHandle.prototype[Symbol.dispose] = MhfpLshHandle.prototype.free;

/**
 * A handle to a parsed molecule.  Owns the molecule behind an `Rc` so that
 * it can be cheaply cloned on the JS side without copying atom/bond data.
 */
export class MolHandle {
    static __wrap(ptr) {
        const obj = Object.create(MolHandle.prototype);
        obj.__wbg_ptr = ptr;
        MolHandleFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        MolHandleFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_molhandle_free(ptr, 0);
    }
    /**
     * Non-standard InChI-like string (pure-Rust, starts with `InChI=1/`); not
     * IUPAC standard InChI.
     * @returns {string}
     */
    approximate_inchi() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.molhandle_approximate_inchi(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * Non-standard InChIKey-shaped identifier (second block ends in `NA`); not
     * a standard IUPAC InChIKey.
     * @returns {string}
     */
    approximate_inchikey() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.molhandle_approximate_inchikey(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * Number of aromatic rings (all ring atoms aromatic).
     * @returns {number}
     */
    aromatic_ring_count() {
        const ret = wasm.molhandle_aromatic_ring_count(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Assign CIP (R/S/E/Z) stereocenters and return JSON.
     *
     * Format: `{"centers":[{"atom":0,"code":"R"},{"atom":3,"code":"E"}]}`
     * @returns {string}
     */
    assign_cip_json() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.molhandle_assign_cip_json(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * Number of heavy atoms (explicit atoms in the graph; does not count implicit H).
     * @returns {number}
     */
    atom_count() {
        const ret = wasm.molhandle_atom_count(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Index-aligned pseudoatom labels as stable JSON.
     *
     * Real atoms are `null`; wildcard entries are objects with `kind`,
     * `label`, and nullable `r_group_number` fields. A drawn element list has
     * kind `element_list` and a label such as `[C,N]` or `[!C,N]`; the `G`
     * label has kind `any_group`.
     * @returns {string}
     */
    atom_pseudo_labels_json() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.molhandle_atom_pseudo_labels_json(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * Returns true when TPSA < 90 Å², MW < 400, HBD ≤ 3.
     * @returns {boolean}
     */
    bbb_passes() {
        const ret = wasm.molhandle_bbb_passes(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * Clark (2000) blood-brain barrier logBB score.
     * logBB > −1.0 = likely CNS penetrant.
     * @returns {number}
     */
    bbb_score() {
        const ret = wasm.molhandle_bbb_score(this.__wbg_ptr);
        return ret;
    }
    /**
     * Bertz complexity index (BertzCT).
     * @returns {number}
     */
    bertz_ct() {
        const ret = wasm.molhandle_bertz_ct(this.__wbg_ptr);
        return ret;
    }
    /**
     * Number of bonds.
     * @returns {number}
     */
    bond_count() {
        const ret = wasm.molhandle_bond_count(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Returns `true` if the molecule has no Brenk structural alerts.
     *
     * This uses the same conservative core contract as the Rust, Python, and
     * MCP bindings: an alert-search budget exhaustion is not reported as a
     * clean pass.
     * @returns {boolean}
     */
    brenk_passes() {
        const ret = wasm.molhandle_brenk_passes(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * Palm (1997) Caco-2 intestinal permeability (logPCaco2).
     * > −5.5 = high permeability.
     * @returns {number}
     */
    caco2_permeability() {
        const ret = wasm.molhandle_caco2_permeability(this.__wbg_ptr);
        return ret;
    }
    /**
     * Canonical SMILES string.
     * @returns {string}
     */
    canonical_smiles() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.molhandle_canonical_smiles(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * Kier–Hall χ0 molecular connectivity index.
     * @returns {number}
     */
    chi0() {
        const ret = wasm.molhandle_chi0(this.__wbg_ptr);
        return ret;
    }
    /**
     * Kier–Hall χ0v valence-weighted connectivity index.
     * @returns {number}
     */
    chi0v() {
        const ret = wasm.molhandle_chi0v(this.__wbg_ptr);
        return ret;
    }
    /**
     * Kier–Hall χ1 molecular connectivity index.
     * @returns {number}
     */
    chi1() {
        const ret = wasm.molhandle_chi1(this.__wbg_ptr);
        return ret;
    }
    /**
     * Kier–Hall χ1v valence-weighted connectivity index.
     * @returns {number}
     */
    chi1v() {
        const ret = wasm.molhandle_chi1v(this.__wbg_ptr);
        return ret;
    }
    /**
     * Kier–Hall χ2 molecular connectivity index.
     * @returns {number}
     */
    chi2() {
        const ret = wasm.molhandle_chi2(this.__wbg_ptr);
        return ret;
    }
    /**
     * Kier–Hall χ2v valence-weighted connectivity index.
     * @returns {number}
     */
    chi2v() {
        const ret = wasm.molhandle_chi2v(this.__wbg_ptr);
        return ret;
    }
    /**
     * Kier–Hall χ3 molecular connectivity index.
     * @returns {number}
     */
    chi3() {
        const ret = wasm.molhandle_chi3(this.__wbg_ptr);
        return ret;
    }
    /**
     * Kier–Hall χ3v valence-weighted connectivity index.
     * @returns {number}
     */
    chi3v() {
        const ret = wasm.molhandle_chi3v(this.__wbg_ptr);
        return ret;
    }
    /**
     * Kier–Hall χ4 molecular connectivity index.
     * @returns {number}
     */
    chi4() {
        const ret = wasm.molhandle_chi4(this.__wbg_ptr);
        return ret;
    }
    /**
     * Kier–Hall χ4v valence-weighted connectivity index.
     * @returns {number}
     */
    chi4v() {
        const ret = wasm.molhandle_chi4v(this.__wbg_ptr);
        return ret;
    }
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
     * @param {number} max_conformers
     * @param {number} candidates
     * @param {number} rms_threshold
     * @param {number} random_seed
     * @param {number} max_iters
     * @returns {string}
     */
    compact_conformer_ensemble_json(max_conformers, candidates, rms_threshold, random_seed, max_iters) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_compact_conformer_ensemble_json(this.__wbg_ptr, max_conformers, candidates, rms_threshold, random_seed, max_iters);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Keep the ordinary compact result as a prefix, then fill spare slots
     * using `fill_rms_threshold` against all retained conformers. The JSON
     * field `primaryCount` identifies the prefix; the suffix only meets the
     * smaller threshold. This does not certify stereochemistry or pose quality.
     * @param {number} max_conformers
     * @param {number} candidates
     * @param {number} rms_threshold
     * @param {number} fill_rms_threshold
     * @param {number} random_seed
     * @param {number} max_iters
     * @returns {string}
     */
    compact_conformer_ensemble_with_fill_json(max_conformers, candidates, rms_threshold, fill_rms_threshold, random_seed, max_iters) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_compact_conformer_ensemble_with_fill_json(this.__wbg_ptr, max_conformers, candidates, rms_threshold, fill_rms_threshold, random_seed, max_iters);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * CYP3A4 metabolic inhibition risk score (0.0–1.0).
     * @returns {number}
     */
    cyp3a4_inhibition_risk() {
        const ret = wasm.molhandle_cyp3a4_inhibition_risk(this.__wbg_ptr);
        return ret;
    }
    /**
     * 2D PNG depiction — not available in the WASM build (PNG stack disabled to reduce bundle size).
     * Use `depict_svg()` in browser contexts; rasterize client-side if needed.
     * @returns {Uint8Array}
     */
    depict_png() {
        const ret = wasm.molhandle_depict_png(this.__wbg_ptr);
        var v1 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
        return v1;
    }
    /**
     * 2D SVG depiction of the molecule (CPK coloring).
     * @returns {string}
     */
    depict_svg() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.molhandle_depict_svg(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * 2D SVG depiction with style options.
     * @param {DepictOptions} opts
     * @returns {string}
     */
    depict_svg_opts(opts) {
        let deferred1_0;
        let deferred1_1;
        try {
            _assertClass(opts, DepictOptions);
            const ret = wasm.molhandle_depict_svg_opts(this.__wbg_ptr, opts.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * Returns `true` if the molecule passes Egan's absorption criteria
     * (TPSA ≤ 131.6 Å² and LogP ≤ 5.88).
     * @returns {boolean}
     */
    egan_passes() {
        const ret = wasm.molhandle_egan_passes(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * Sequential Gaussian ETDG (ETversion 4) without basic knowledge.
     * This is not the all-in-one ETKDGv4 preset. Call on an explicit-H
     * molecule; at most 512 atoms are accepted.
     * @param {number} random_seed
     * @param {number} max_iterations
     * @param {boolean} use_small_ring_torsions
     * @param {boolean} use_macrocycle_torsions
     * @returns {string}
     */
    etdg_v4_sequential_json(random_seed, max_iterations, use_small_ring_torsions, use_macrocycle_torsions) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_etdg_v4_sequential_json(this.__wbg_ptr, random_seed, max_iterations, use_small_ring_torsions, use_macrocycle_torsions);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Sequential version-4 Gaussian embedding with independent experimental
     * torsion and basic-knowledge options. This is not all-in-one ETKDGv4.
     * @param {number} random_seed
     * @param {number} max_iterations
     * @param {boolean} use_exp_torsion_angle_prefs
     * @param {boolean} use_basic_knowledge
     * @param {boolean} use_small_ring_torsions
     * @param {boolean} use_macrocycle_torsions
     * @returns {string}
     */
    etdg_v4_sequential_with_options_json(random_seed, max_iterations, use_exp_torsion_angle_prefs, use_basic_knowledge, use_small_ring_torsions, use_macrocycle_torsions) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_etdg_v4_sequential_with_options_json(this.__wbg_ptr, random_seed, max_iterations, use_exp_torsion_angle_prefs, use_basic_knowledge, use_small_ring_torsions, use_macrocycle_torsions);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Bounded corrected-gradient embedding with heuristic bond, heavy-contact
     * and declared-stereo screens. JSON contains coordinates/seed or null
     * and separate rejection counts. This is not a chemical-quality proof.
     * @param {number} random_seed
     * @param {number} max_iterations
     * @param {number} et_version
     * @param {number} max_seeds
     * @returns {string}
     */
    etkdg_embed_corrected_checked_json(random_seed, max_iterations, et_version, max_seeds) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_etkdg_embed_corrected_checked_json(this.__wbg_ptr, random_seed, max_iterations, et_version, max_seeds);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Seeded ETKDGv3 coordinates using the exact sixth-order torsion
     * gradient tracked by RDKit issue #8715. At most 512 atoms are accepted.
     * RDKit 2026.09.2 and later include the same mathematical fix. Rounding
     * can make results differ from `rdkit_embed_json` even without a
     * sixth-order term.
     * Near-collinear inversion terms use a numerically stable gradient.
     * @param {number} random_seed
     * @param {number} max_iterations
     * @returns {string}
     */
    etkdg_embed_corrected_json(random_seed, max_iterations) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_etkdg_embed_corrected_json(this.__wbg_ptr, random_seed, max_iterations);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Experimental corrected embedding with widened fused beta-lactam
     * nitrogen bounds. Requires one component; not a geometry guarantee.
     * @param {number} random_seed
     * @param {number} max_iterations
     * @param {number} et_version
     * @returns {string}
     */
    etkdg_embed_corrected_relaxed_ring_nitrogen_json(random_seed, max_iterations, et_version) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_etkdg_embed_corrected_relaxed_ring_nitrogen_json(this.__wbg_ptr, random_seed, max_iterations, et_version);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Bounded corrected-gradient retries. Returns JSON `null` on exhaustion,
     * otherwise `{coords, seed, attempts}`. Each seed may consume a complete
     * embedding budget; returned coordinates need not match the first seed.
     * @param {number} random_seed
     * @param {number} max_iterations
     * @param {number} et_version
     * @param {number} max_seeds
     * @returns {string}
     */
    etkdg_embed_corrected_retry_json(random_seed, max_iterations, et_version, max_seeds) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_etkdg_embed_corrected_retry_json(this.__wbg_ptr, random_seed, max_iterations, et_version, max_seeds);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Corrected cosine and near-collinear inversion gradients. Version 4
     * uses sequential Gaussian torsions, not the all-in-one preset.
     * @param {number} random_seed
     * @param {number} max_iterations
     * @param {number} et_version
     * @returns {string}
     */
    etkdg_embed_corrected_version_json(random_seed, max_iterations, et_version) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_etkdg_embed_corrected_version_json(this.__wbg_ptr, random_seed, max_iterations, et_version);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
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
     * @param {number} num_confs
     * @param {number} candidate_confs
     * @param {number} random_seed
     * @param {number} max_iterations
     * @param {number} max_mmff_iters
     * @param {number | null} [gradient_tolerance]
     * @returns {string}
     */
    etkdg_mmff_torsion_search_json(num_confs, candidate_confs, random_seed, max_iterations, max_mmff_iters, gradient_tolerance) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_etkdg_mmff_torsion_search_json(this.__wbg_ptr, num_confs, candidate_confs, random_seed, max_iterations, max_mmff_iters, !isLikeNone(gradient_tolerance), isLikeNone(gradient_tolerance) ? 0 : gradient_tolerance);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Experimental v4 with fused distance interpolation. It can produce
     * different conformers from `etkdg_v4_aio_embed_json`; the pinned native
     * RDKit macOS arm64 wheel uses fused interpolation. Other platforms and
     * general conformer quality remain unverified. One explicit-H fragment,
     * at most 512 atoms, and one conformer are supported.
     * @param {number} random_seed
     * @param {number} max_iterations
     * @param {boolean} corrected_gradient
     * @returns {string}
     */
    etkdg_v4_aio_embed_fused_json(random_seed, max_iterations, corrected_gradient) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_etkdg_v4_aio_embed_fused_json(this.__wbg_ptr, random_seed, max_iterations, corrected_gradient);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Experimental seeded ETKDGv4 all-in-one coordinates as JSON. Call on
     * an explicit-hydrogen, single-fragment molecule (at most 512 atoms).
     * Coordinates and success may vary by platform. This does not support
     * coordinate maps, internal constraints or multiple conformers.
     * @param {number} random_seed
     * @param {number} max_iterations
     * @param {boolean} corrected_gradient
     * @returns {string}
     */
    etkdg_v4_aio_embed_json(random_seed, max_iterations, corrected_gradient) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_etkdg_v4_aio_embed_json(this.__wbg_ptr, random_seed, max_iterations, corrected_gradient);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * JSON array of results in seed order. Each entry is coordinates or null
     * when that seed exhausts its attempts. At most 64 nonnegative i32 seeds
     * and 512 atoms are supported; no ranking or RMS pruning is performed.
     * @param {string} seeds_json
     * @param {number} max_iterations
     * @param {boolean} corrected_gradient
     * @param {boolean} fused_distances
     * @returns {string}
     */
    etkdg_v4_aio_embed_seeds_json(seeds_json, max_iterations, corrected_gradient, fused_distances) {
        let deferred6_0;
        let deferred6_1;
        try {
            const val2 = +max_iterations;
            const val3 = +corrected_gradient;
            const val4 = +fused_distances;
            const ptr0 = passStringToWasm0(seeds_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            const len0 = WASM_VECTOR_LEN;
            const ret = wasm.molhandle_etkdg_v4_aio_embed_seeds_json(this.__wbg_ptr, ptr0, len0, val2, val3, val4);
            var ptr5 = ret[0];
            var len5 = ret[1];
            if (ret[3]) {
                ptr5 = 0; len5 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred6_0 = ptr5;
            deferred6_1 = len5;
            return getStringFromWasm0(ptr5, len5);
        } finally {
            wasm.__wbindgen_free(deferred6_0, deferred6_1, 1);
        }
    }
    /**
     * Generate and stereo-check MMFF94-optimized explicit-seed conformers.
     * `best_index` selects a converged finite-energy entry or is null. At
     * most 64 seeds, 512 atoms, and 10,000 MMFF iterations are supported.
     * Enhanced, allene and other unsupported stereochemistry is rejected.
     * @param {string} seeds_json
     * @param {number} max_iterations
     * @param {number} max_mmff_iters
     * @param {number} repair_mmff_iters
     * @param {boolean} corrected_gradient
     * @param {boolean} fused_distances
     * @returns {string}
     */
    etkdg_v4_aio_embed_seeds_mmff_checked_json(seeds_json, max_iterations, max_mmff_iters, repair_mmff_iters, corrected_gradient, fused_distances) {
        let deferred8_0;
        let deferred8_1;
        try {
            const val2 = +max_iterations;
            const val3 = +max_mmff_iters;
            const val4 = +repair_mmff_iters;
            const val5 = +corrected_gradient;
            const val6 = +fused_distances;
            const ptr0 = passStringToWasm0(seeds_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            const len0 = WASM_VECTOR_LEN;
            const ret = wasm.molhandle_etkdg_v4_aio_embed_seeds_mmff_checked_json(this.__wbg_ptr, ptr0, len0, val2, val3, val4, val5, val6);
            var ptr7 = ret[0];
            var len7 = ret[1];
            if (ret[3]) {
                ptr7 = 0; len7 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred8_0 = ptr7;
            deferred8_1 = len7;
            return getStringFromWasm0(ptr7, len7);
        } finally {
            wasm.__wbindgen_free(deferred8_0, deferred8_1, 1);
        }
    }
    /**
     * Embed and optimize, then continue only unfinished MMFF minima from their
     * saved coordinates. Returns initial/final reports and attempted/accepted
     * seed indices. No embedding is repeated. Each iteration budget is capped
     * at 10,000; no experimental-pose guarantee is implied.
     * @param {string} seeds_json
     * @param {number} max_iterations
     * @param {number} max_mmff_iters
     * @param {number} continuation_mmff_iters
     * @param {number} repair_mmff_iters
     * @param {boolean} corrected_gradient
     * @param {boolean} fused_distances
     * @returns {string}
     */
    etkdg_v4_aio_embed_seeds_mmff_continued_json(seeds_json, max_iterations, max_mmff_iters, continuation_mmff_iters, repair_mmff_iters, corrected_gradient, fused_distances) {
        let deferred9_0;
        let deferred9_1;
        try {
            const val2 = +max_iterations;
            const val3 = +max_mmff_iters;
            const val4 = +continuation_mmff_iters;
            const val5 = +repair_mmff_iters;
            const val6 = +corrected_gradient;
            const val7 = +fused_distances;
            const ptr0 = passStringToWasm0(seeds_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            const len0 = WASM_VECTOR_LEN;
            const ret = wasm.molhandle_etkdg_v4_aio_embed_seeds_mmff_continued_json(this.__wbg_ptr, ptr0, len0, val2, val3, val4, val5, val6, val7);
            var ptr8 = ret[0];
            var len8 = ret[1];
            if (ret[3]) {
                ptr8 = 0; len8 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred9_0 = ptr8;
            deferred9_1 = len8;
            return getStringFromWasm0(ptr8, len8);
        } finally {
            wasm.__wbindgen_free(deferred9_0, deferred9_1, 1);
        }
    }
    /**
     * Monoisotopic (exact) mass.
     * @returns {number}
     */
    exact_mass() {
        const ret = wasm.molhandle_exact_mass(this.__wbg_ptr);
        return ret;
    }
    /**
     * Sum of formal charges.
     * @returns {number}
     */
    formal_charge_sum() {
        const ret = wasm.molhandle_formal_charge_sum(this.__wbg_ptr);
        return ret;
    }
    /**
     * Molecular formula string (Hill notation: C first, H second, then alphabetical).
     * @returns {string}
     */
    formula() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.molhandle_formula(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * Total formula with explicit isotope labels, hydrogens and net charge.
     * D/T use [2H]/[3H]; maps/stereo and isotope locations are not encoded.
     * @returns {string}
     */
    formula_with_isotopes() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.molhandle_formula_with_isotopes(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * Fraction of sp3 carbons (Fsp3).
     * @returns {number}
     */
    fsp3() {
        const ret = wasm.molhandle_fsp3(this.__wbg_ptr);
        return ret;
    }
    /**
     * Returns `true` if the molecule passes Ghose's drug-likeness filter
     * (MW 160–480, LogP −0.4–5.6, HeavyAtoms 20–70, MR 40–130).
     * @returns {boolean}
     */
    ghose_passes() {
        const ret = wasm.molhandle_ghose_passes(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * Number of hydrogen bond acceptors (Lipinski: all N and O atoms).
     * @returns {number}
     */
    hba_count() {
        const ret = wasm.molhandle_hba_count(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Number of hydrogen bond donors (N-H or O-H groups).
     * @returns {number}
     */
    hbd_count() {
        const ret = wasm.molhandle_hbd_count(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Number of non-hydrogen heavy atoms.
     * @returns {number}
     */
    heavy_atom_count() {
        const ret = wasm.molhandle_heavy_atom_count(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * hERG cardiac toxicity risk score (0.0–1.0).
     * @returns {number}
     */
    herg_risk_score() {
        const ret = wasm.molhandle_herg_risk_score(this.__wbg_ptr);
        return ret;
    }
    /**
     * Approximate neutral isotope distribution as JSON. Coordinates are not
     * involved; `bin_width_da` and the three limits have the same meaning as
     * the Rust API. Probability accounting is an estimate, not a certified
     * per-peak bound. Browser work is capped at 10,000 retained peaks,
     * 100,000 intermediate products and 5,000,000 interactions.
     * @param {number} bin_width_da
     * @param {number} max_discarded_probability
     * @param {number} max_peaks
     * @param {number} max_intermediate_peaks
     * @param {number} max_interactions
     * @returns {string}
     */
    isotope_distribution_approximate_json(bin_width_da, max_discarded_probability, max_peaks, max_intermediate_peaks, max_interactions) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_isotope_distribution_approximate_json(this.__wbg_ptr, bin_width_da, max_discarded_probability, max_peaks, max_intermediate_peaks, max_interactions);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Bounded approximate isotope peaks using NUBASE2020 masses.
     * @param {number} bin_width_da
     * @param {number} max_discarded_probability
     * @param {number} max_peaks
     * @param {number} max_intermediate_peaks
     * @param {number} max_interactions
     * @returns {string}
     */
    isotope_distribution_approximate_nubase2020_json(bin_width_da, max_discarded_probability, max_peaks, max_intermediate_peaks, max_interactions) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_isotope_distribution_approximate_nubase2020_json(this.__wbg_ptr, bin_width_da, max_discarded_probability, max_peaks, max_intermediate_peaks, max_interactions);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Neutral isotope distribution as JSON without fixed-decimal rounding.
     *
     * Returns `[{"mass":100.0,"abundance":0.9},...]` sorted by mass.
     * `resolution` is the peak-merging threshold in Da. Output exceeding
     * the WASM byte limit is rejected.
     * @param {number} resolution
     * @returns {string}
     */
    isotope_distribution_json(resolution) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_isotope_distribution_json(this.__wbg_ptr, resolution);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Neutral isotope peaks using NUBASE2020 masses and RDKit abundances.
     * Each JSON object has `mass` (u) and normalized `abundance` fields.
     * @param {number} resolution
     * @returns {string}
     */
    isotope_distribution_nubase2020_json(resolution) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_isotope_distribution_nubase2020_json(this.__wbg_ptr, resolution);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Generate IUPAC systematic name for the molecule.
     *
     * Returns the name string on success, or an empty string when the
     * structure is outside the supported naming scope (complex polycyclics,
     * multi-functional groups, etc.).
     * @returns {string}
     */
    iupac_name() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.molhandle_iupac_name(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * IUPAC name with CIP stereo descriptors: `(R)-butan-2-ol`,
     * `(E)-but-2-ene`, `(2R,3S)-3-methylpentan-2-ol`.
     *
     * Returns an empty string when the structure is outside the naming
     * scope or a stereo descriptor cannot be given a locant.
     * @returns {string}
     */
    iupac_name_stereo() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.molhandle_iupac_name_stereo(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * Hall–Kier κ1 shape index.
     * @returns {number}
     */
    kappa1() {
        const ret = wasm.molhandle_kappa1(this.__wbg_ptr);
        return ret;
    }
    /**
     * Hall–Kier κ2 shape index.
     * @returns {number}
     */
    kappa2() {
        const ret = wasm.molhandle_kappa2(this.__wbg_ptr);
        return ret;
    }
    /**
     * Hall–Kier κ3 shape index.
     * @returns {number}
     */
    kappa3() {
        const ret = wasm.molhandle_kappa3(this.__wbg_ptr);
        return ret;
    }
    /**
     * Labute approximate surface area (Å²).
     * @returns {number}
     */
    labute_asa() {
        const ret = wasm.molhandle_labute_asa(this.__wbg_ptr);
        return ret;
    }
    /**
     * Returns `true` if the molecule satisfies Lipinski's Rule of Five.
     * @returns {boolean}
     */
    lipinski_passes() {
        const ret = wasm.molhandle_lipinski_passes(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * LogD (distribution coefficient) at a specific pH.
     *
     * Accounts for ionization state: neutral molecules return LogP unchanged,
     * ionizable molecules are adjusted by log(neutral_fraction).
     * @param {number} ph
     * @returns {number}
     */
    logd_at_ph(ph) {
        const ret = wasm.molhandle_logd_at_ph(this.__wbg_ptr, ph);
        return ret;
    }
    /**
     * LogD profile across a pH range as JSON.
     *
     * Returns `[{"ph":0.0,"logd":2.5}, ...]` with `steps` evenly-spaced pH points.
     * @param {number} ph_start
     * @param {number} ph_end
     * @param {number} steps
     * @returns {string}
     */
    logd_profile_json(ph_start, ph_end, steps) {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.molhandle_logd_profile_json(this.__wbg_ptr, ph_start, ph_end, steps);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * Crippen–Wildman octanol/water partition coefficient (LogP).
     * @returns {number}
     */
    logp_crippen() {
        const ret = wasm.molhandle_logp_crippen(this.__wbg_ptr);
        return ret;
    }
    /**
     * Maximum EState index across all heavy atoms.
     * @returns {number}
     */
    max_estate() {
        const ret = wasm.molhandle_max_estate(this.__wbg_ptr);
        return ret;
    }
    /**
     * Minimum EState index across all heavy atoms.
     * @returns {number}
     */
    min_estate() {
        const ret = wasm.molhandle_min_estate(this.__wbg_ptr);
        return ret;
    }
    /**
     * Wildman–Crippen molar refractivity (MR).
     * @returns {number}
     */
    molar_refractivity() {
        const ret = wasm.molhandle_molar_refractivity(this.__wbg_ptr);
        return ret;
    }
    /**
     * Average molecular weight (Da).
     * @returns {number}
     */
    molecular_weight() {
        const ret = wasm.molhandle_molecular_weight(this.__wbg_ptr);
        return ret;
    }
    /**
     * Morgan count fingerprint as a JSON object string (`{"<hash>": count, …}`).
     *
     * `radius` controls the ECFP radius (2 = ECFP4-equivalent).
     * @param {number} radius
     * @returns {string}
     */
    morgan_fp_counts_json(radius) {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.molhandle_morgan_fp_counts_json(this.__wbg_ptr, radius);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * Number of non-aromatic rings containing at least one heteroatom.
     * @returns {number}
     */
    num_aliphatic_heterocycles() {
        const ret = wasm.molhandle_num_aliphatic_heterocycles(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Count of aliphatic (non-aromatic) rings in the SSSR.
     * @returns {number}
     */
    num_aliphatic_rings() {
        const ret = wasm.molhandle_num_aliphatic_rings(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Number of aromatic rings containing at least one heteroatom (N, O, S, …).
     * @returns {number}
     */
    num_aromatic_heterocycles() {
        const ret = wasm.molhandle_num_aromatic_heterocycles(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Number of bridgehead atoms (shared by ≥2 rings with ≥3 ring bonds).
     * @returns {number}
     */
    num_bridgehead_atoms() {
        const ret = wasm.molhandle_num_bridgehead_atoms(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Number of heteroatoms (non-C, non-H heavy atoms).
     * @returns {number}
     */
    num_heteroatoms() {
        const ret = wasm.molhandle_num_heteroatoms(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Number of rings using RDKit's symmetrized-SSSR semantics.
     * @returns {number}
     */
    num_rings() {
        const ret = wasm.molhandle_num_rings(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Number of fully saturated rings containing at least one heteroatom.
     * @returns {number}
     */
    num_saturated_heterocycles() {
        const ret = wasm.molhandle_num_saturated_heterocycles(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Count of fully saturated rings in the SSSR.
     * @returns {number}
     */
    num_saturated_rings() {
        const ret = wasm.molhandle_num_saturated_rings(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Number of spiro atoms (sole shared atom between exactly 2 rings).
     * @returns {number}
     */
    num_spiro_atoms() {
        const ret = wasm.molhandle_num_spiro_atoms(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Number of assigned stereocenters (R/S).
     * @returns {number}
     */
    num_stereocenters() {
        const ret = wasm.molhandle_num_stereocenters(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Count of tetrahedral stereocenters with unspecified configuration.
     * @returns {number}
     */
    num_unspecified_stereocenters() {
        const ret = wasm.molhandle_num_unspecified_stereocenters(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * MMFF minimization with tetrahedral/E-Z checks of atom-ordered conformers.
     * Enhanced, allene and other non-tetrahedral stereo are rejected.
     * Returns named outcomes; an output is not necessarily a converged minimum.
     * @param {string} conformers_json
     * @param {number} max_mmff_iters
     * @param {number} repair_mmff_iters
     * @returns {string}
     */
    optimize_embedded_mmff_checked_report_json(conformers_json, max_mmff_iters, repair_mmff_iters) {
        let deferred5_0;
        let deferred5_1;
        try {
            const val2 = +max_mmff_iters;
            const val3 = +repair_mmff_iters;
            const ptr0 = passStringToWasm0(conformers_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            const len0 = WASM_VECTOR_LEN;
            const ret = wasm.molhandle_optimize_embedded_mmff_checked_report_json(this.__wbg_ptr, ptr0, len0, val2, val3);
            var ptr4 = ret[0];
            var len4 = ret[1];
            if (ret[3]) {
                ptr4 = 0; len4 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred5_0 = ptr4;
            deferred5_1 = len4;
            return getStringFromWasm0(ptr4, len4);
        } finally {
            wasm.__wbindgen_free(deferred5_0, deferred5_1, 1);
        }
    }
    /**
     * Returns `true` if the molecule has no PAINS structural alerts.
     * @returns {boolean}
     */
    pains_passes() {
        const ret = wasm.molhandle_pains_passes(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * Generate a schema-1 versioned 2D pharmacophore fingerprint record.
     * The layout is explicit: use 1 for legacy fingerprints or 2 for the
     * current layout. JSON is compatible with Python's record `to_dict()`.
     * @param {number} layout_version
     * @returns {string}
     */
    pharmacophore_record_2d_json(layout_version) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_pharmacophore_record_2d_json(this.__wbg_ptr, layout_version);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Generate a schema-1 versioned 3D pharmacophore record from finite
     * coordinates in zero-based molecule atom order. The layout is explicit.
     * @param {string} coords_json
     * @param {number} layout_version
     * @returns {string}
     */
    pharmacophore_record_3d_json(coords_json, layout_version) {
        let deferred3_0;
        let deferred3_1;
        try {
            const ptr0 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            const len0 = WASM_VECTOR_LEN;
            const ret = wasm.molhandle_pharmacophore_record_3d_json(this.__wbg_ptr, ptr0, len0, layout_version);
            var ptr2 = ret[0];
            var len2 = ret[1];
            if (ret[3]) {
                ptr2 = 0; len2 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred3_0 = ptr2;
            deferred3_1 = len2;
            return getStringFromWasm0(ptr2, len2);
        } finally {
            wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
        }
    }
    /**
     * Most acidic pKa in the molecule, or NaN if no acidic site.
     * @returns {number}
     */
    pka_acid_value() {
        const ret = wasm.molhandle_pka_acid_value(this.__wbg_ptr);
        return ret;
    }
    /**
     * Most basic pKa in the molecule, or NaN if no basic site.
     * @returns {number}
     */
    pka_base_value() {
        const ret = wasm.molhandle_pka_base_value(this.__wbg_ptr);
        return ret;
    }
    /**
     * Preset for poses close to crystal structures: 50 ETKDGv3 candidates,
     * MMFF94 with a distance-dependent dielectric (ε = 4), at most 10
     * conformers 1 Å apart. Same JSON as `compact_conformer_ensemble_json`.
     * Opt-in; the other functions keep RDKit-compatible defaults.
     * @param {number} random_seed
     * @returns {string}
     */
    pose_accuracy_conformers_json(random_seed) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_pose_accuracy_conformers_json(this.__wbg_ptr, random_seed);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Atom indices of potential tetrahedral stereocenters.
     * @returns {Uint32Array}
     */
    potential_stereocenter_indices() {
        const ret = wasm.molhandle_potential_stereocenter_indices(this.__wbg_ptr);
        var v1 = getArrayU32FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
        return v1;
    }
    /**
     * Quantitative Estimate of Drug-likeness (QED); range [0, 1].
     * @returns {number}
     */
    qed() {
        const ret = wasm.molhandle_qed(this.__wbg_ptr);
        return ret;
    }
    /**
     * Randić connectivity index (χ₀).
     *
     * χ₀ = Σ 1/√(d_i × d_j) over all bonds, where d is heavy-atom degree.
     * @returns {number}
     */
    randic_index() {
        const ret = wasm.molhandle_randic_index(this.__wbg_ptr);
        return ret;
    }
    /**
     * RDKit `AlignMol` result JSON. Coordinates and optional atom map and
     * weights use zero-based molecule atom order.
     * @param {string} probe_coords_json
     * @param {string} reference_coords_json
     * @param {string | null | undefined} atom_map_json
     * @param {string | null | undefined} weights_json
     * @param {boolean} reflect
     * @param {number} max_iterations
     * @returns {string}
     */
    rdkit_align_json(probe_coords_json, reference_coords_json, atom_map_json, weights_json, reflect, max_iterations) {
        let deferred8_0;
        let deferred8_1;
        try {
            const val5 = +reflect;
            const val6 = +max_iterations;
            let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3;
            try {
                ptr0 = passStringToWasm0(probe_coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
                len0 = WASM_VECTOR_LEN;
                ptr1 = passStringToWasm0(reference_coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
                len1 = WASM_VECTOR_LEN;
                ptr2 = isLikeNone(atom_map_json) ? 0 : passStringToWasm0(atom_map_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
                len2 = WASM_VECTOR_LEN;
                ptr3 = isLikeNone(weights_json) ? 0 : passStringToWasm0(weights_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
                len3 = WASM_VECTOR_LEN;
            } catch (e) {
                if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 1, 1); }
                if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
                if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
                if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
                throw e;
            }
            const ret = wasm.molhandle_rdkit_align_json(this.__wbg_ptr, ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3, val5, val6);
            var ptr7 = ret[0];
            var len7 = ret[1];
            if (ret[3]) {
                ptr7 = 0; len7 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred8_0 = ptr7;
            deferred8_1 = len7;
            return getStringFromWasm0(ptr7, len7);
        } finally {
            wasm.__wbindgen_free(deferred8_0, deferred8_1, 1);
        }
    }
    /**
     * RDKit `GetAllConformerBestRMS` as a JSON number array in
     * `(1,0), (2,0), (2,1), ...` order. Atom mappings are computed once for
     * the entire batch.
     * @param {string} conformers_json
     * @param {number} max_matches
     * @param {boolean} symmetrize
     * @param {string | null} [weights_json]
     * @returns {string}
     */
    rdkit_all_conformer_best_rms_json(conformers_json, max_matches, symmetrize, weights_json) {
        let deferred6_0;
        let deferred6_1;
        try {
            const val3 = +max_matches;
            const val4 = +symmetrize;
            let ptr0, len0, ptr1, len1;
            try {
                ptr0 = passStringToWasm0(conformers_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
                len0 = WASM_VECTOR_LEN;
                ptr1 = isLikeNone(weights_json) ? 0 : passStringToWasm0(weights_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
                len1 = WASM_VECTOR_LEN;
            } catch (e) {
                if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
                if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
                throw e;
            }
            const ret = wasm.molhandle_rdkit_all_conformer_best_rms_json(this.__wbg_ptr, ptr0, len0, val3, val4, ptr1, len1);
            var ptr5 = ret[0];
            var len5 = ret[1];
            if (ret[3]) {
                ptr5 = 0; len5 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred6_0 = ptr5;
            deferred6_1 = len5;
            return getStringFromWasm0(ptr5, len5);
        } finally {
            wasm.__wbindgen_free(deferred6_0, deferred6_1, 1);
        }
    }
    /**
     * RDKit 2026.09.1 `GetAllConformerBestRMSToRef` as a JSON number array
     * in reference-major order. Atom mappings are computed once for the
     * entire Cartesian product.
     * @param {MolHandle} reference
     * @param {string} probe_conformers_json
     * @param {string} reference_conformers_json
     * @param {number} max_matches
     * @param {boolean} symmetrize
     * @param {string | null} [weights_json]
     * @returns {string}
     */
    rdkit_all_conformer_best_rms_to_reference_json(reference, probe_conformers_json, reference_conformers_json, max_matches, symmetrize, weights_json) {
        let deferred7_0;
        let deferred7_1;
        try {
            _assertClass(reference, MolHandle);
            const val4 = +max_matches;
            const val5 = +symmetrize;
            let ptr0, len0, ptr1, len1, ptr2, len2;
            try {
                ptr0 = passStringToWasm0(probe_conformers_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
                len0 = WASM_VECTOR_LEN;
                ptr1 = passStringToWasm0(reference_conformers_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
                len1 = WASM_VECTOR_LEN;
                ptr2 = isLikeNone(weights_json) ? 0 : passStringToWasm0(weights_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
                len2 = WASM_VECTOR_LEN;
            } catch (e) {
                if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
                if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
                if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
                throw e;
            }
            const ret = wasm.molhandle_rdkit_all_conformer_best_rms_to_reference_json(this.__wbg_ptr, reference.__wbg_ptr, ptr0, len0, ptr1, len1, val4, val5, ptr2, len2);
            var ptr6 = ret[0];
            var len6 = ret[1];
            if (ret[3]) {
                ptr6 = 0; len6 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred7_0 = ptr6;
            deferred7_1 = len6;
            return getStringFromWasm0(ptr6, len6);
        } finally {
            wasm.__wbindgen_free(deferred7_0, deferred7_1, 1);
        }
    }
    /**
     * RDKit `GetBestAlignmentTransform` as JSON, bounded by `max_matches`.
     * @param {string} probe_coords_json
     * @param {string} reference_coords_json
     * @param {number} max_matches
     * @param {boolean} symmetrize
     * @param {string | null} [weights_json]
     * @returns {string}
     */
    rdkit_best_alignment_json(probe_coords_json, reference_coords_json, max_matches, symmetrize, weights_json) {
        let deferred7_0;
        let deferred7_1;
        try {
            const val4 = +max_matches;
            const val5 = +symmetrize;
            let ptr0, len0, ptr1, len1, ptr2, len2;
            try {
                ptr0 = passStringToWasm0(probe_coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
                len0 = WASM_VECTOR_LEN;
                ptr1 = passStringToWasm0(reference_coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
                len1 = WASM_VECTOR_LEN;
                ptr2 = isLikeNone(weights_json) ? 0 : passStringToWasm0(weights_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
                len2 = WASM_VECTOR_LEN;
            } catch (e) {
                if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
                if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
                if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
                throw e;
            }
            const ret = wasm.molhandle_rdkit_best_alignment_json(this.__wbg_ptr, ptr0, len0, ptr1, len1, val4, val5, ptr2, len2);
            var ptr6 = ret[0];
            var len6 = ret[1];
            if (ret[3]) {
                ptr6 = 0; len6 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred7_0 = ptr6;
            deferred7_1 = len6;
            return getStringFromWasm0(ptr6, len6);
        } finally {
            wasm.__wbindgen_free(deferred7_0, deferred7_1, 1);
        }
    }
    /**
     * RDKit `GetBestRMS`, bounded by `max_matches <= 1_000_000`.
     * @param {string} probe_coords_json
     * @param {string} reference_coords_json
     * @param {number} max_matches
     * @param {boolean} symmetrize
     * @param {string | null} [weights_json]
     * @returns {number}
     */
    rdkit_best_rms(probe_coords_json, reference_coords_json, max_matches, symmetrize, weights_json) {
        const val4 = +max_matches;
        const val5 = +symmetrize;
        let ptr0, len0, ptr1, len1, ptr2, len2;
        try {
            ptr0 = passStringToWasm0(probe_coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(reference_coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = isLikeNone(weights_json) ? 0 : passStringToWasm0(weights_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.molhandle_rdkit_best_rms(this.__wbg_ptr, ptr0, len0, ptr1, len1, val4, val5, ptr2, len2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * RDKit distance-geometry bounds matrix JSON. Row and column `i`
     * refer to zero-based molecule atom `i`; upper bounds are above the
     * diagonal and lower bounds below it. At most 512 atoms are accepted.
     * @param {boolean} set15bounds
     * @param {boolean} do_triangle_smoothing
     * @param {boolean} use_macrocycle_14_config
     * @returns {string}
     */
    rdkit_bounds_matrix_json(set15bounds, do_triangle_smoothing, use_macrocycle_14_config) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_rdkit_bounds_matrix_json(this.__wbg_ptr, set15bounds, do_triangle_smoothing, use_macrocycle_14_config);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Distance-geometry bounds with user bond-length, angle and torsion
     * constraints injected before triangle smoothing.
     *
     * `constraintsJson` contains optional camelCase arrays `bondLengths`,
     * `bondAngles`, and `torsions`; atom indices are zero based. Lengths use
     * angstrom and angles use degrees.
     * @param {string} constraints_json
     * @param {boolean} set15bounds
     * @param {boolean} do_triangle_smoothing
     * @param {boolean} use_macrocycle_14_config
     * @returns {string}
     */
    rdkit_bounds_matrix_with_constraints_json(constraints_json, set15bounds, do_triangle_smoothing, use_macrocycle_14_config) {
        let deferred6_0;
        let deferred6_1;
        try {
            const val2 = +set15bounds;
            const val3 = +do_triangle_smoothing;
            const val4 = +use_macrocycle_14_config;
            const ptr0 = passStringToWasm0(constraints_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            const len0 = WASM_VECTOR_LEN;
            const ret = wasm.molhandle_rdkit_bounds_matrix_with_constraints_json(this.__wbg_ptr, ptr0, len0, val2, val3, val4);
            var ptr5 = ret[0];
            var len5 = ret[1];
            if (ret[3]) {
                ptr5 = 0; len5 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred6_0 = ptr5;
            deferred6_1 = len5;
            return getStringFromWasm0(ptr5, len5);
        } finally {
            wasm.__wbindgen_free(deferred6_0, deferred6_1, 1);
        }
    }
    /**
     * RDKit `CalcRMS`, bounded by `max_matches <= 1_000_000`.
     * @param {string} probe_coords_json
     * @param {string} reference_coords_json
     * @param {number} max_matches
     * @param {boolean} symmetrize
     * @param {string | null} [weights_json]
     * @returns {number}
     */
    rdkit_calc_rms(probe_coords_json, reference_coords_json, max_matches, symmetrize, weights_json) {
        const val4 = +max_matches;
        const val5 = +symmetrize;
        let ptr0, len0, ptr1, len1, ptr2, len2;
        try {
            ptr0 = passStringToWasm0(probe_coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(reference_coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = isLikeNone(weights_json) ? 0 : passStringToWasm0(weights_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.molhandle_rdkit_calc_rms(this.__wbg_ptr, ptr0, len0, ptr1, len1, val4, val5, ptr2, len2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * Chiral centres as `[[atomIndex,"R"|"S"|"?"], ...]` JSON.
     * @param {boolean} include_unassigned
     * @returns {string}
     */
    rdkit_chiral_centers_json(include_unassigned) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_rdkit_chiral_centers_json(this.__wbg_ptr, include_unassigned);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * `AllChem.ConstrainedEmbed(mh, core, useTethers, randomseed=…)` with
     * the core given as `coord_map_json` (`[[atom, [x, y, z]], ...]`).
     * Returns `{"coordinates": [...], "rms": EmbedRMS}`. Refuses molecules
     * with atoms that lack UFF parameters.
     * @param {string} coord_map_json
     * @param {number} random_seed
     * @param {boolean} use_tethers
     * @returns {string}
     */
    rdkit_constrained_embed_json(coord_map_json, random_seed, use_tethers) {
        let deferred5_0;
        let deferred5_1;
        try {
            const val2 = +random_seed;
            const val3 = +use_tethers;
            const ptr0 = passStringToWasm0(coord_map_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            const len0 = WASM_VECTOR_LEN;
            const ret = wasm.molhandle_rdkit_constrained_embed_json(this.__wbg_ptr, ptr0, len0, val2, val3);
            var ptr4 = ret[0];
            var len4 = ret[1];
            if (ret[3]) {
                ptr4 = 0; len4 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred5_0 = ptr4;
            deferred5_1 = len4;
            return getStringFromWasm0(ptr4, len4);
        } finally {
            wasm.__wbindgen_free(deferred5_0, deferred5_1, 1);
        }
    }
    /**
     * RDKit-compatible CXSMARTS.
     * @returns {string}
     */
    rdkit_cx_smarts() {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_rdkit_cx_smarts(this.__wbg_ptr);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Checked 3D matrix in prepared RDKit atom order. JSON has one [x,y,z]
     * row per prepared atom; malformed/nonfinite/unrepresentable input refuses.
     * @param {string} coords_json
     * @param {boolean} use_atom_wts
     * @returns {string}
     */
    rdkit_distance_matrix_3d_checked_json(coords_json, use_atom_wts) {
        let deferred4_0;
        let deferred4_1;
        try {
            const val2 = +use_atom_wts;
            const ptr0 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            const len0 = WASM_VECTOR_LEN;
            const ret = wasm.molhandle_rdkit_distance_matrix_3d_checked_json(this.__wbg_ptr, ptr0, len0, val2);
            var ptr3 = ret[0];
            var len3 = ret[1];
            if (ret[3]) {
                ptr3 = 0; len3 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred4_0 = ptr3;
            deferred4_1 = len3;
            return getStringFromWasm0(ptr3, len3);
        } finally {
            wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
        }
    }
    /**
     * Seeded RDKit ETKDGv3 coordinates as JSON. Call on an
     * explicit-hydrogen molecule. At most 512 atoms are accepted.
     * @param {number} random_seed
     * @param {number} max_iterations
     * @returns {string}
     */
    rdkit_embed_json(random_seed, max_iterations) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_rdkit_embed_json(this.__wbg_ptr, random_seed, max_iterations);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * `AllChem.EmbedMultipleConfs(mh, numConfs, randomSeed=…,
     * pruneRmsThresh=…, coordMap=…)`: seeded ETKDGv3 conformers as JSON
     * (failed attempts omitted). `prune_rms_thresh <= 0` keeps all;
     * otherwise conformers within that heavy-atom RMSD of an earlier kept
     * one are dropped, with symmetry-aware matching when `use_symmetry`.
     * `coord_map_json` (`[[atom, [x, y, z]], ...]`) is optional. At most 256
     * conformers.
     * @param {number} num_confs
     * @param {number} random_seed
     * @param {number} prune_rms_thresh
     * @param {boolean} use_symmetry
     * @param {string | null} [coord_map_json]
     * @returns {string}
     */
    rdkit_embed_multiple_confs_json(num_confs, random_seed, prune_rms_thresh, use_symmetry, coord_map_json) {
        let deferred7_0;
        let deferred7_1;
        try {
            const val2 = +num_confs;
            const val3 = +random_seed;
            const val4 = +prune_rms_thresh;
            const val5 = +use_symmetry;
            var ptr0 = isLikeNone(coord_map_json) ? 0 : passStringToWasm0(coord_map_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            var len0 = WASM_VECTOR_LEN;
            const ret = wasm.molhandle_rdkit_embed_multiple_confs_json(this.__wbg_ptr, val2, val3, val4, val5, ptr0, len0);
            var ptr6 = ret[0];
            var len6 = ret[1];
            if (ret[3]) {
                ptr6 = 0; len6 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred7_0 = ptr6;
            deferred7_1 = len6;
            return getStringFromWasm0(ptr6, len6);
        } finally {
            wasm.__wbindgen_free(deferred7_0, deferred7_1, 1);
        }
    }
    /**
     * Like `rdkit_embed_with_constraints_json`, selecting ETversion 1, 2,
     * or sequential Gaussian version 4. The constraints are soft bounds,
     * not guaranteed final distances.
     * @param {string} constraints_json
     * @param {number} random_seed
     * @param {number} max_iterations
     * @param {number} et_version
     * @returns {string}
     */
    rdkit_embed_with_constraints_and_version_json(constraints_json, random_seed, max_iterations, et_version) {
        let deferred6_0;
        let deferred6_1;
        try {
            const val2 = +random_seed;
            const val3 = +max_iterations;
            const val4 = +et_version;
            const ptr0 = passStringToWasm0(constraints_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            const len0 = WASM_VECTOR_LEN;
            const ret = wasm.molhandle_rdkit_embed_with_constraints_and_version_json(this.__wbg_ptr, ptr0, len0, val2, val3, val4);
            var ptr5 = ret[0];
            var len5 = ret[1];
            if (ret[3]) {
                ptr5 = 0; len5 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred6_0 = ptr5;
            deferred6_1 = len5;
            return getStringFromWasm0(ptr5, len5);
        } finally {
            wasm.__wbindgen_free(deferred6_0, deferred6_1, 1);
        }
    }
    /**
     * Seeded ETKDG embedding using constraints injected before triangle
     * smoothing. Returns one `[x,y,z]` row per atom as JSON.
     * @param {string} constraints_json
     * @param {number} random_seed
     * @param {number} max_iterations
     * @returns {string}
     */
    rdkit_embed_with_constraints_json(constraints_json, random_seed, max_iterations) {
        let deferred5_0;
        let deferred5_1;
        try {
            const val2 = +random_seed;
            const val3 = +max_iterations;
            const ptr0 = passStringToWasm0(constraints_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            const len0 = WASM_VECTOR_LEN;
            const ret = wasm.molhandle_rdkit_embed_with_constraints_json(this.__wbg_ptr, ptr0, len0, val2, val3);
            var ptr4 = ret[0];
            var len4 = ret[1];
            if (ret[3]) {
                ptr4 = 0; len4 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred5_0 = ptr4;
            deferred5_1 = len4;
            return getStringFromWasm0(ptr4, len4);
        } finally {
            wasm.__wbindgen_free(deferred5_0, deferred5_1, 1);
        }
    }
    /**
     * `AllChem.EmbedMolecule(mh, coordMap=…, randomSeed=…)`: seeded ETKDGv3
     * coordinates in which the mapped atoms keep their pairwise distances.
     * `coord_map_json` is `[[atom, [x, y, z]], ...]`. The result is not
     * superimposed on the map (see `rdkit_constrained_embed_json`). Call on
     * an explicit-hydrogen, single-fragment molecule (at most 512 atoms).
     * @param {string} coord_map_json
     * @param {number} random_seed
     * @param {number} max_iterations
     * @returns {string}
     */
    rdkit_embed_with_coord_map_json(coord_map_json, random_seed, max_iterations) {
        let deferred5_0;
        let deferred5_1;
        try {
            const val2 = +random_seed;
            const val3 = +max_iterations;
            const ptr0 = passStringToWasm0(coord_map_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            const len0 = WASM_VECTOR_LEN;
            const ret = wasm.molhandle_rdkit_embed_with_coord_map_json(this.__wbg_ptr, ptr0, len0, val2, val3);
            var ptr4 = ret[0];
            var len4 = ret[1];
            if (ret[3]) {
                ptr4 = 0; len4 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred5_0 = ptr4;
            deferred5_1 = len4;
            return getStringFromWasm0(ptr4, len4);
        } finally {
            wasm.__wbindgen_free(deferred5_0, deferred5_1, 1);
        }
    }
    /**
     * Seeded coordinates with independent experimental-torsion and basic
     * knowledge switches. Set (true, false) for plain ETDG. Call on an
     * explicit-hydrogen molecule. At most 512 atoms are accepted.
     * @param {number} random_seed
     * @param {number} max_iterations
     * @param {boolean} use_exp_torsion_angle_prefs
     * @param {boolean} use_basic_knowledge
     * @returns {string}
     */
    rdkit_embed_with_torsion_options_json(random_seed, max_iterations, use_exp_torsion_angle_prefs, use_basic_knowledge) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_rdkit_embed_with_torsion_options_json(this.__wbg_ptr, random_seed, max_iterations, use_exp_torsion_angle_prefs, use_basic_knowledge);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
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
     * @param {string} coords_json
     * @param {string} spec_json
     * @returns {string}
     */
    rdkit_force_field_optimize_json(coords_json, spec_json) {
        let deferred4_0;
        let deferred4_1;
        try {
            let ptr0, len0, ptr1, len1;
            try {
                ptr0 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
                len0 = WASM_VECTOR_LEN;
                ptr1 = passStringToWasm0(spec_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
                len1 = WASM_VECTOR_LEN;
            } catch (e) {
                if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
                if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
                throw e;
            }
            const ret = wasm.molhandle_rdkit_force_field_optimize_json(this.__wbg_ptr, ptr0, len0, ptr1, len1);
            var ptr3 = ret[0];
            var len3 = ret[1];
            if (ret[3]) {
                ptr3 = 0; len3 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred4_0 = ptr3;
            deferred4_1 = len3;
            return getStringFromWasm0(ptr3, len3);
        } finally {
            wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
        }
    }
    /**
     * RDKit-compatible MMFF94 energy (`nonBondedThresh = 100`,
     * `ignoreInterfragInteractions = true`) at `coords_json`, a JSON array of
     * `[x, y, z]` in atom order. `variant` is `"MMFF94"` or `"MMFF94s"`.
     * @param {string} coords_json
     * @param {string} variant
     * @returns {number}
     */
    rdkit_mmff_energy(coords_json, variant) {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(variant, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.molhandle_rdkit_mmff_energy(this.__wbg_ptr, ptr0, len0, ptr1, len1);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * RDKit-compatible `MMFFOptimizeMolecule(maxIters = max_iters)` from
     * `coords_json`; returns JSON `{status, energy, coordinates}` with
     * RDKit's status (0 converged, 1 more iterations needed).
     * @param {string} coords_json
     * @param {number} max_iters
     * @param {string} variant
     * @returns {string}
     */
    rdkit_mmff_optimize_json(coords_json, max_iters, variant) {
        let deferred5_0;
        let deferred5_1;
        try {
            const val3 = +max_iters;
            let ptr0, len0, ptr1, len1;
            try {
                ptr0 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
                len0 = WASM_VECTOR_LEN;
                ptr1 = passStringToWasm0(variant, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
                len1 = WASM_VECTOR_LEN;
            } catch (e) {
                if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
                if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
                throw e;
            }
            const ret = wasm.molhandle_rdkit_mmff_optimize_json(this.__wbg_ptr, ptr0, len0, val3, ptr1, len1);
            var ptr4 = ret[0];
            var len4 = ret[1];
            if (ret[3]) {
                ptr4 = 0; len4 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred5_0 = ptr4;
            deferred5_1 = len4;
            return getStringFromWasm0(ptr4, len4);
        } finally {
            wasm.__wbindgen_free(deferred5_0, deferred5_1, 1);
        }
    }
    /**
     * RDKit MolHash by case-insensitive function name.
     * @param {string} _function
     * @param {boolean} use_cx_smiles
     * @returns {string}
     */
    rdkit_mol_hash(_function, use_cx_smiles) {
        let deferred4_0;
        let deferred4_1;
        try {
            const val2 = +use_cx_smiles;
            const ptr0 = passStringToWasm0(_function, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            const len0 = WASM_VECTOR_LEN;
            const ret = wasm.molhandle_rdkit_mol_hash(this.__wbg_ptr, ptr0, len0, val2);
            var ptr3 = ret[0];
            var len3 = ret[1];
            if (ret[3]) {
                ptr3 = 0; len3 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred4_0 = ptr3;
            deferred4_1 = len3;
            return getStringFromWasm0(ptr3, len3);
        } finally {
            wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
        }
    }
    /**
     * RDKit Morgan folded bitInfo as `{bit:[[atomIndex,radius],...]}` JSON.
     * @param {number} radius
     * @param {number} n_bits
     * @param {boolean} include_chirality
     * @returns {string}
     */
    rdkit_morgan_bit_info_json(radius, n_bits, include_chirality) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_rdkit_morgan_bit_info_json(this.__wbg_ptr, radius, n_bits, include_chirality);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * RDKit-compatible Murcko scaffold SMILES.
     * @returns {string}
     */
    rdkit_murcko_scaffold() {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_rdkit_murcko_scaffold(this.__wbg_ptr);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Copy the molecule with RDKit's SMILES reader conventions, including
     * its stereo tags and hydrogen suppression. Throws when conversion
     * cannot represent the input.
     * @returns {MolHandle}
     */
    rdkit_parsed() {
        const ret = wasm.molhandle_rdkit_parsed(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return MolHandle.__wrap(ret[0]);
    }
    /**
     * RDKit-compatible PDB block. Optional coordinates are a JSON array in
     * zero-based molecule atom order; omit them to write zero coordinates.
     * @param {string | null} [coords_json]
     * @returns {string}
     */
    rdkit_pdb_block(coords_json) {
        let deferred3_0;
        let deferred3_1;
        try {
            var ptr0 = isLikeNone(coords_json) ? 0 : passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            var len0 = WASM_VECTOR_LEN;
            const ret = wasm.molhandle_rdkit_pdb_block(this.__wbg_ptr, ptr0, len0);
            var ptr2 = ret[0];
            var len2 = ret[1];
            if (ret[3]) {
                ptr2 = 0; len2 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred3_0 = ptr2;
            deferred3_1 = len2;
            return getStringFromWasm0(ptr2, len2);
        } finally {
            wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
        }
    }
    /**
     * Indices of the conformers RDKit keeps for `pruneRmsThresh =
     * threshold` (heavy-atom RMSD, in input order), as JSON. Each
     * conformer has one `[x, y, z]` row per atom. At most 256 conformers.
     * @param {string} conformers_json
     * @param {number} threshold
     * @param {boolean} use_symmetry
     * @returns {string}
     */
    rdkit_prune_conformers_by_rms_json(conformers_json, threshold, use_symmetry) {
        let deferred5_0;
        let deferred5_1;
        try {
            const val2 = +threshold;
            const val3 = +use_symmetry;
            const ptr0 = passStringToWasm0(conformers_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            const len0 = WASM_VECTOR_LEN;
            const ret = wasm.molhandle_rdkit_prune_conformers_by_rms_json(this.__wbg_ptr, ptr0, len0, val2, val3);
            var ptr4 = ret[0];
            var len4 = ret[1];
            if (ret[3]) {
                ptr4 = 0; len4 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred5_0 = ptr4;
            deferred5_1 = len4;
            return getStringFromWasm0(ptr4, len4);
        } finally {
            wasm.__wbindgen_free(deferred5_0, deferred5_1, 1);
        }
    }
    /**
     * RDKit-compatible SMARTS in input atom order.
     * @param {boolean} isomeric
     * @param {number | null} [rooted_at_atom]
     * @returns {string}
     */
    rdkit_smarts(isomeric, rooted_at_atom) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_rdkit_smarts(this.__wbg_ptr, isomeric, isLikeNone(rooted_at_atom) ? Number.MAX_SAFE_INTEGER : (rooted_at_atom) >>> 0);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Canonical SMILES exactly as RDKit 2026.03.1 writes it
     * (`Chem.MolToSmiles(Chem.MolFromSmiles(s))` for a molecule parsed
     * from the SMILES `s`). Throws instead of returning a string for
     * inputs the RDKit port does not model or that RDKit's sanitization
     * rejects; `canonical_smiles` is unchanged.
     * @returns {string}
     */
    rdkit_smiles() {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_rdkit_smiles(this.__wbg_ptr);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Number of default RDKit stereoisomers as a decimal string (u128-safe).
     * @returns {string}
     */
    rdkit_stereoisomer_count() {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_rdkit_stereoisomer_count(this.__wbg_ptr);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Sorted RDKit stereoisomer SMILES JSON. `max_isomers` is required and
     * must be between 1 and 4096 so browser work remains bounded.
     * @param {number} max_isomers
     * @returns {string}
     */
    rdkit_stereoisomer_smiles_json(max_isomers) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_rdkit_stereoisomer_smiles_json(this.__wbg_ptr, max_isomers);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Optimize explicit-H UFF and report both cached and returned-position energy.
     * `status == 0` is not a certificate of a small final gradient or a minimum.
     * The gradient is raw kcal/mol/Å, evaluated in the initial-coordinate field.
     * Accepts at most 512 atoms, 10,000 iterations and 100,000 JSON bytes.
     * @param {string} coords_json
     * @param {number} max_iters
     * @param {number} vdw_thresh
     * @param {boolean} ignore_interfrag_interactions
     * @returns {string}
     */
    rdkit_uff_optimize_report_json(coords_json, max_iters, vdw_thresh, ignore_interfrag_interactions) {
        let deferred6_0;
        let deferred6_1;
        try {
            const val2 = +max_iters;
            const val3 = +vdw_thresh;
            const val4 = +ignore_interfrag_interactions;
            const ptr0 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            const len0 = WASM_VECTOR_LEN;
            const ret = wasm.molhandle_rdkit_uff_optimize_report_json(this.__wbg_ptr, ptr0, len0, val2, val3, val4);
            var ptr5 = ret[0];
            var len5 = ret[1];
            if (ret[3]) {
                ptr5 = 0; len5 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred6_0 = ptr5;
            deferred6_1 = len5;
            return getStringFromWasm0(ptr5, len5);
        } finally {
            wasm.__wbindgen_free(deferred6_0, deferred6_1, 1);
        }
    }
    /**
     * Returns `true` if the molecule passes the REOS (Rapid Elimination Of Swill) filter.
     * @returns {boolean}
     */
    reos_passes() {
        const ret = wasm.molhandle_reos_passes(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * Total number of rings (SSSR count).
     * @returns {number}
     */
    ring_count() {
        const ret = wasm.molhandle_ring_count(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Number of rotatable bonds.
     * @returns {number}
     */
    rotatable_bond_count() {
        const ret = wasm.molhandle_rotatable_bond_count(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Return input indices in ascending-energy order, pruning aligned RMS
     * duplicates. The caller must supply stereo-checked, converged conformers
     * and comparable energies. At most 64 conformers are accepted.
     * @param {string} conformers_json
     * @param {string} energies_json
     * @param {number} max_conformers
     * @param {number} rmsd_threshold
     * @param {boolean} use_symmetry
     * @returns {string}
     */
    select_energy_ranked_diverse_json(conformers_json, energies_json, max_conformers, rmsd_threshold, use_symmetry) {
        let deferred7_0;
        let deferred7_1;
        try {
            const val3 = +max_conformers;
            const val4 = +rmsd_threshold;
            const val5 = +use_symmetry;
            let ptr0, len0, ptr1, len1;
            try {
                ptr0 = passStringToWasm0(conformers_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
                len0 = WASM_VECTOR_LEN;
                ptr1 = passStringToWasm0(energies_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
                len1 = WASM_VECTOR_LEN;
            } catch (e) {
                if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
                if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
                throw e;
            }
            const ret = wasm.molhandle_select_energy_ranked_diverse_json(this.__wbg_ptr, ptr0, len0, ptr1, len1, val3, val4, val5);
            var ptr6 = ret[0];
            var len6 = ret[1];
            if (ret[3]) {
                ptr6 = 0; len6 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred7_0 = ptr6;
            deferred7_1 = len6;
            return getStringFromWasm0(ptr6, len6);
        } finally {
            wasm.__wbindgen_free(deferred7_0, deferred7_1, 1);
        }
    }
    /**
     * Checked rooted SMILES as {smiles, atom_order}; order maps parsed to original indices.
     * Limited to 256 atoms and verified ordinary tetrahedral frames; see the Rust API.
     * @param {number} rooted_at_atom
     * @returns {string}
     */
    smiles_rooted_checked_json(rooted_at_atom) {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_smiles_rooted_checked_json(this.__wbg_ptr, rooted_at_atom);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Sum of EState indices over all heavy atoms.
     * @returns {number}
     */
    sum_estate() {
        const ret = wasm.molhandle_sum_estate(this.__wbg_ptr);
        return ret;
    }
    /**
     * @deprecated Not standard InChI. Use `to_standard_inchi`, or
     * `approximate_inchi` for the same value under its new name.
     * @returns {string}
     */
    to_inchi() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.molhandle_to_inchi(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * @deprecated Not a standard InChIKey. Use `to_standard_inchikey`, or
     * `approximate_inchikey` for the same value under its new name.
     * @returns {string}
     */
    to_inchikey() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.molhandle_to_inchikey(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * Standard IUPAC InChI (`InChI=1S/...`) from the bundled IUPAC InChI
     * library 1.07.5, the same output as the native builds. Throws when the
     * library refuses the molecule. Needs the `standard-inchi` feature (on in
     * the published npm package).
     * @returns {string}
     */
    to_standard_inchi() {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_to_standard_inchi(this.__wbg_ptr);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Standard IUPAC InChIKey (`XXXXXXXXXXXXXX-XXXXXXXXSA-N`) of
     * [`Self::to_standard_inchi`]. Throws when the library refuses the molecule.
     * @returns {string}
     */
    to_standard_inchikey() {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.molhandle_to_standard_inchikey(this.__wbg_ptr);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Topological polar surface area (Å²): the N and O contributions, like
     * RDKit's default.
     * @returns {number}
     */
    tpsa() {
        const ret = wasm.molhandle_tpsa(this.__wbg_ptr);
        return ret;
    }
    /**
     * TPSA (Å²) with the S and P contributions as well (RDKit's
     * `includeSandP=True`). Up to 1.4 this was `tpsa`.
     * @returns {number}
     */
    tpsa_including_s_and_p() {
        const ret = wasm.molhandle_tpsa_including_s_and_p(this.__wbg_ptr);
        return ret;
    }
    /**
     * Experimentally retry short-angle UFF stalls using terminal heavy-atom moves.
     * Screened declared stereo and geometry are bounded diagnostics; unspecified
     * stereo and physical conformer quality are not certified.
     * @param {string} coords_json
     * @param {number} max_iters
     * @param {number} gradient_tolerance
     * @param {number} max_trials
     * @returns {string}
     */
    uff_terminal_angle_rescue_json(coords_json, max_iters, gradient_tolerance, max_trials) {
        let deferred6_0;
        let deferred6_1;
        try {
            const val2 = +max_iters;
            const val3 = +gradient_tolerance;
            const val4 = +max_trials;
            const ptr0 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            const len0 = WASM_VECTOR_LEN;
            const ret = wasm.molhandle_uff_terminal_angle_rescue_json(this.__wbg_ptr, ptr0, len0, val2, val3, val4);
            var ptr5 = ret[0];
            var len5 = ret[1];
            if (ret[3]) {
                ptr5 = 0; len5 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred6_0 = ptr5;
            deferred6_1 = len5;
            return getStringFromWasm0(ptr5, len5);
        } finally {
            wasm.__wbindgen_free(deferred6_0, deferred6_1, 1);
        }
    }
    /**
     * Returns `true` if the molecule passes Veber's oral bioavailability criteria
     * (TPSA ≤ 140 Å² and rotatable bonds ≤ 10).
     * @returns {boolean}
     */
    veber_passes() {
        const ret = wasm.molhandle_veber_passes(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * Wiener topological index (sum of all pairwise shortest-path distances).
     * @returns {number}
     */
    wiener_index() {
        const ret = wasm.molhandle_wiener_index(this.__wbg_ptr);
        return ret;
    }
    /**
     * Zagreb index M1: Σ d_i² over all heavy atoms.
     * @returns {number}
     */
    zagreb_index_m1() {
        const ret = wasm.molhandle_zagreb_index_m1(this.__wbg_ptr);
        return ret >>> 0;
    }
}
if (Symbol.dispose) MolHandle.prototype[Symbol.dispose] = MolHandle.prototype.free;

/**
 * Exact in-memory pharmacophore index with a fixed dimension and layout.
 * Record metadata is caller-supplied and is not authenticated. The index
 * retains up to 1,024 records and does not store molecule identifiers.
 */
export class PharmacophoreFingerprintIndex {
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        PharmacophoreFingerprintIndexFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_pharmacophorefingerprintindex_free(ptr, 0);
    }
    /**
     * Append a schema-1 JSON record and return its zero-based insertion index.
     * @param {string} record_json
     * @returns {number}
     */
    add(record_json) {
        const ptr0 = passStringToWasm0(record_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.pharmacophorefingerprintindex_add(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0] >>> 0;
    }
    /**
     * Append a JSON array of schema-1 records atomically.
     * @param {string} records_json
     */
    extend_json(records_json) {
        const ptr0 = passStringToWasm0(records_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.pharmacophorefingerprintindex_extend_json(this.__wbg_ptr, ptr0, len0);
        if (ret[1]) {
            throw takeFromExternrefTable0(ret[0]);
        }
    }
    /**
     * Whether the index contains no records.
     * @returns {boolean}
     */
    is_empty() {
        const ret = wasm.pharmacophorefingerprintindex_is_empty(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * Number of records currently in the index.
     * @returns {number}
     */
    len() {
        const ret = wasm.pharmacophorefingerprintindex_len(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Create an empty index for `2d` or `3d` records and layout 1 or 2.
     * @param {string} dimension
     * @param {number} layout_version
     */
    constructor(dimension, layout_version) {
        const ptr0 = passStringToWasm0(dimension, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.pharmacophorefingerprintindex_new(ptr0, len0, layout_version);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        PharmacophoreFingerprintIndexFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * Search with an inclusive threshold; returns JSON `[index, score]` rows
     * sorted by descending score and then ascending insertion index. Two
     * all-zero fingerprints score 1.0, matching chematic's byte API.
     * @param {string} query_json
     * @param {number} k
     * @param {number} threshold
     * @returns {string}
     */
    search_json(query_json, k, threshold) {
        let deferred3_0;
        let deferred3_1;
        try {
            const ptr0 = passStringToWasm0(query_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            const len0 = WASM_VECTOR_LEN;
            const ret = wasm.pharmacophorefingerprintindex_search_json(this.__wbg_ptr, ptr0, len0, k, threshold);
            var ptr2 = ret[0];
            var len2 = ret[1];
            if (ret[3]) {
                ptr2 = 0; len2 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred3_0 = ptr2;
            deferred3_1 = len2;
            return getStringFromWasm0(ptr2, len2);
        } finally {
            wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
        }
    }
}
if (Symbol.dispose) PharmacophoreFingerprintIndex.prototype[Symbol.dispose] = PharmacophoreFingerprintIndex.prototype.free;

/**
 * Immutable RDKit-compatible ECFP4 preprocessing cache.
 *
 * Create it with [`prepare_rdkit_ecfp4`], then call [`bitvec`](Self::bitvec)
 * repeatedly without repeating aromaticity and ring perception.
 */
export class PreparedRdkitEcfp4Handle {
    static __wrap(ptr) {
        const obj = Object.create(PreparedRdkitEcfp4Handle.prototype);
        obj.__wbg_ptr = ptr;
        PreparedRdkitEcfp4HandleFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        PreparedRdkitEcfp4HandleFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_preparedrdkitecfp4handle_free(ptr, 0);
    }
    /**
     * Compute the cached radius-2, 2048-bit fingerprint as 256 packed bytes.
     * @returns {Uint8Array}
     */
    bitvec() {
        const ret = wasm.preparedrdkitecfp4handle_bitvec(this.__wbg_ptr);
        var v1 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
        return v1;
    }
}
if (Symbol.dispose) PreparedRdkitEcfp4Handle.prototype[Symbol.dispose] = PreparedRdkitEcfp4Handle.prototype.free;

/**
 * Result of an RDKit-compatible PDB, XYZ, or MOL2 reader.
 *
 * `coords_json()` is a JSON array with one `[x,y,z]` row per zero-based
 * molecule atom. `smiles` is empty for XYZ and unsanitized readers.
 */
export class RdkitReadResult {
    static __wrap(ptr) {
        const obj = Object.create(RdkitReadResult.prototype);
        obj.__wbg_ptr = ptr;
        RdkitReadResultFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        RdkitReadResultFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_rdkitreadresult_free(ptr, 0);
    }
    /**
     * Coordinates as JSON, in zero-based molecule atom order.
     * @returns {string}
     */
    coords_json() {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.rdkitreadresult_coords_json(this.__wbg_ptr);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * A cloned handle to the parsed molecule.
     * @returns {MolHandle}
     */
    molecule() {
        const ret = wasm.rdkitreadresult_molecule(this.__wbg_ptr);
        return MolHandle.__wrap(ret);
    }
    /**
     * RDKit canonical SMILES when the reader sanitized the molecule.
     * @returns {string}
     */
    get smiles() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.rdkitreadresult_smiles(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
}
if (Symbol.dispose) RdkitReadResult.prototype[Symbol.dispose] = RdkitReadResult.prototype.free;

/**
 * Reusable prepared index for the RDKit-compatible Morgan profile.
 *
 * Build one index per input chunk (the WASM batch limit is 1,024 molecules),
 * then call [`RdkitSearchIndex::search_json`] for multiple queries without
 * reparsing or refingerprinting the database.
 */
export class RdkitSearchIndex {
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        RdkitSearchIndexFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_rdkitsearchindex_free(ptr, 0);
    }
    /**
     * Whether the prepared index contains no molecules.
     * @returns {boolean}
     */
    is_empty() {
        const ret = wasm.rdkitsearchindex_is_empty(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * Number of molecules in this chunk.
     * @returns {number}
     */
    len() {
        const ret = wasm.rdkitsearchindex_len(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Build an index from a JSON array of SMILES strings.
     * @param {string} db_smiles_json
     */
    constructor(db_smiles_json) {
        const ptr0 = passStringToWasm0(db_smiles_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.rdkitsearchindex_new(ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        RdkitSearchIndexFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * Search the prepared index with a query SMILES.
     * @param {string} query_smiles
     * @param {number} k
     * @returns {string}
     */
    search_json(query_smiles, k) {
        let deferred3_0;
        let deferred3_1;
        try {
            const val2 = +k;
            const ptr0 = passStringToWasm0(query_smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            const len0 = WASM_VECTOR_LEN;
            const ret = wasm.rdkitsearchindex_search_json(this.__wbg_ptr, ptr0, len0, val2);
            deferred3_0 = ret[0];
            deferred3_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
        }
    }
    /**
     * Search without the historical six-decimal JSON score truncation.
     *
     * This opt-in endpoint is for exact parity measurements. Callers that
     * need the stable historical wire format should continue using
     * RdkitSearchIndex::search_json.
     * @param {string} query_smiles
     * @param {number} k
     * @returns {string}
     */
    search_json_precise(query_smiles, k) {
        let deferred3_0;
        let deferred3_1;
        try {
            const val2 = +k;
            const ptr0 = passStringToWasm0(query_smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            const len0 = WASM_VECTOR_LEN;
            const ret = wasm.rdkitsearchindex_search_json_precise(this.__wbg_ptr, ptr0, len0, val2);
            deferred3_0 = ret[0];
            deferred3_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
        }
    }
    /**
     * Search with an inclusive Tanimoto threshold and precise JSON scores.
     * A threshold of `0.0` includes zero-score candidates.
     * @param {string} query_smiles
     * @param {number} threshold
     * @param {number} k
     * @returns {string}
     */
    search_json_threshold_precise(query_smiles, threshold, k) {
        let deferred4_0;
        let deferred4_1;
        try {
            const val2 = +threshold;
            const val3 = +k;
            const ptr0 = passStringToWasm0(query_smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            const len0 = WASM_VECTOR_LEN;
            const ret = wasm.rdkitsearchindex_search_json_threshold_precise(this.__wbg_ptr, ptr0, len0, val2, val3);
            deferred4_0 = ret[0];
            deferred4_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
        }
    }
}
if (Symbol.dispose) RdkitSearchIndex.prototype[Symbol.dispose] = RdkitSearchIndex.prototype.free;

/**
 * Stateful, bounded adapter for an unknown-length SMILES source.
 *
 * Callers distinguish observation from processing: this lets a Worker report
 * rows already read but not yet processed when it is cancelled.  `finish_json`
 * is the only normal EOF path; `stop_json` reports an unknown unread suffix
 * and never fabricates skipped or successful rows.
 */
export class SmilesBatchStreamHandle {
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        SmilesBatchStreamHandleFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_smilesbatchstreamhandle_free(ptr, 0);
    }
    /**
     * Mark EOF and process every observed pending row into a complete manifest.
     * @returns {string}
     */
    finish_json() {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.smilesbatchstreamhandle_finish_json(this.__wbg_ptr);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Start an unknown-length batch.  A handle is terminal after `finish_json`
     * or `stop_json` and cannot be reused for a second source.
     */
    constructor() {
        const ret = wasm.smilesbatchstreamhandle_new();
        this.__wbg_ptr = ret;
        SmilesBatchStreamHandleFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * Register one row observed from the source without processing it yet.
     * @param {string} smiles
     * @returns {number}
     */
    observe(smiles) {
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.smilesbatchstreamhandle_observe(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0] >>> 0;
    }
    /**
     * Process one previously observed row, returning `null` when none remain.
     * @returns {string}
     */
    process_next_json() {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.smilesbatchstreamhandle_process_next_json(this.__wbg_ptr);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * Stop before EOF with a typed reason and an explicitly unknown unread suffix.
     * @param {string} terminal_reason
     * @returns {string}
     */
    stop_json(terminal_reason) {
        let deferred3_0;
        let deferred3_1;
        try {
            const ptr0 = passStringToWasm0(terminal_reason, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            const len0 = WASM_VECTOR_LEN;
            const ret = wasm.smilesbatchstreamhandle_stop_json(this.__wbg_ptr, ptr0, len0);
            var ptr2 = ret[0];
            var len2 = ret[1];
            if (ret[3]) {
                ptr2 = 0; len2 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred3_0 = ptr2;
            deferred3_1 = len2;
            return getStringFromWasm0(ptr2, len2);
        } finally {
            wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
        }
    }
}
if (Symbol.dispose) SmilesBatchStreamHandle.prototype[Symbol.dispose] = SmilesBatchStreamHandle.prototype.free;

/**
 * One proof result. The witness maps original atoms to a copy with only the
 * selected tetrahedral declaration inverted; it fixes that selected atom.
 */
export class TetrahedralCleanupResult {
    static __wrap(ptr) {
        const obj = Object.create(TetrahedralCleanupResult.prototype);
        obj.__wbg_ptr = ptr;
        TetrahedralCleanupResultFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        TetrahedralCleanupResultFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_tetrahedralcleanupresult_free(ptr, 0);
    }
    /**
     * @returns {number}
     */
    get atom_index() {
        const ret = wasm.tetrahedralcleanupresult_atom_index(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Independent molecule; all source labels and other configurations remain.
     * @returns {MolHandle}
     */
    get molecule() {
        const ret = wasm.tetrahedralcleanupresult_molecule(this.__wbg_ptr);
        return MolHandle.__wrap(ret);
    }
    /**
     * @returns {boolean}
     */
    get removed() {
        const ret = wasm.tetrahedralcleanupresult_removed(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {string}
     */
    report_json() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.tetrahedralcleanupresult_report_json(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * @returns {number}
     */
    get search_visits() {
        const ret = wasm.tetrahedralcleanupresult_search_visits(this.__wbg_ptr);
        return ret >>> 0;
    }
}
if (Symbol.dispose) TetrahedralCleanupResult.prototype[Symbol.dispose] = TetrahedralCleanupResult.prototype.free;

/**
 * Ordered zero-based indices for extracting atoms from streamed frames.
 * The caller must verify atom correspondence and unwrap periodic motion if
 * needed. Input frames must all have `atom_count` atoms in the same order.
 */
export class TrajectoryAtomSelection {
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        TrajectoryAtomSelectionFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_trajectoryatomselection_free(ptr, 0);
    }
    /**
     * @param {number} atom_count
     * @param {Uint32Array | number[]} indices
     */
    constructor(atom_count, indices) {
        const val2 = +atom_count;
        const ptr0 = passArray32ToWasm0(indices, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.trajectoryatomselection_new(val2, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        TrajectoryAtomSelectionFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * Project coordinates, velocities and forces in the requested order.
     * Cell, time and step are retained. The returned offset and byte length
     * still refer to the original, unprojected frame in the source file.
     * @param {TrajectoryStreamFrame} source
     * @returns {TrajectoryStreamFrame}
     */
    project(source) {
        _assertClass(source, TrajectoryStreamFrame);
        const ret = wasm.trajectoryatomselection_project(this.__wbg_ptr, source.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return TrajectoryStreamFrame.__wrap(ret[0]);
    }
}
if (Symbol.dispose) TrajectoryAtomSelection.prototype[Symbol.dispose] = TrajectoryAtomSelection.prototype.free;

/**
 * Decode XTC, TRR or DCD frames from chunks pushed in file order. Call
 * `push` per chunk, take frames with `next_frame` until it returns
 * `undefined`, and call `finish` after the last chunk (it refuses a file
 * that ends inside a frame). The file size is not limited.
 * `dcd_cell_angles`: `"cosines"`, `"degrees"`, `"charmm-matrix"`, `"auto"`,
 * or `"unambiguous"` to reject conflicting valid interpretations.
 */
export class TrajectoryChunkReader {
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        TrajectoryChunkReaderFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_trajectorychunkreader_free(ptr, 0);
    }
    /**
     * DCD header bytes once read (pass to [`read_trajectory_frame`]).
     * @returns {Uint8Array | undefined}
     */
    dcd_header() {
        const ret = wasm.trajectorychunkreader_dcd_header(this.__wbg_ptr);
        let v1;
        if (ret[0] !== 0) {
            v1 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
            wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
        }
        return v1;
    }
    /**
     * End of input; returns the number of frames waiting.
     * @returns {number}
     */
    finish() {
        const ret = wasm.trajectorychunkreader_finish(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0] >>> 0;
    }
    /**
     * Frames decoded so far (including those still waiting).
     * @returns {number}
     */
    get frames_read() {
        const ret = wasm.trajectorychunkreader_frames_read(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @param {string} format
     * @param {string} dcd_cell_angles
     */
    constructor(format, dcd_cell_angles) {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(format, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(dcd_cell_angles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.trajectorychunkreader_new(ptr0, len0, ptr1, len1);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        TrajectoryChunkReaderFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * The oldest waiting frame, or `undefined`.
     * @returns {TrajectoryStreamFrame | undefined}
     */
    next_frame() {
        const ret = wasm.trajectorychunkreader_next_frame(this.__wbg_ptr);
        return ret === 0 ? undefined : TrajectoryStreamFrame.__wrap(ret);
    }
    /**
     * Add the next chunk; returns the number of frames waiting.
     * @param {Uint8Array | number[]} chunk
     * @returns {number}
     */
    push(chunk) {
        const ptr0 = passArray8ToWasm0(chunk, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.trajectorychunkreader_push(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0] >>> 0;
    }
}
if (Symbol.dispose) TrajectoryChunkReader.prototype[Symbol.dispose] = TrajectoryChunkReader.prototype.free;

/**
 * Online population RMSF. Align and unwrap frames before pushing.
 */
export class TrajectoryRmsf {
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        TrajectoryRmsfFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_trajectoryrmsf_free(ptr, 0);
    }
    /**
     * Number of accepted frames, represented as JavaScript BigInt.
     * @returns {bigint}
     */
    frame_count() {
        const ret = wasm.trajectoryrmsf_frame_count(this.__wbg_ptr);
        return BigInt.asUintN(64, ret);
    }
    /**
     * Construct an accumulator for 1..=10,000 atoms.
     * @param {number} atom_count
     */
    constructor(atom_count) {
        const ret = wasm.trajectoryrmsf_new(atom_count);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        TrajectoryRmsfFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * Add one frame encoded as a JSON array of [x, y, z] arrays.
     * @param {string} positions_json
     */
    push(positions_json) {
        const ptr0 = passStringToWasm0(positions_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.trajectoryrmsf_push(this.__wbg_ptr, ptr0, len0);
        if (ret[1]) {
            throw takeFromExternrefTable0(ret[0]);
        }
    }
    /**
     * Population RMSF as a JSON array, in the coordinate input units.
     * @returns {string}
     */
    rmsf_json() {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.trajectoryrmsf_rmsf_json(this.__wbg_ptr);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
}
if (Symbol.dispose) TrajectoryRmsf.prototype[Symbol.dispose] = TrajectoryRmsf.prototype.free;

/**
 * One decoded frame and its byte span in the source.
 */
export class TrajectoryStreamFrame {
    static __wrap(ptr) {
        const obj = Object.create(TrajectoryStreamFrame.prototype);
        obj.__wbg_ptr = ptr;
        TrajectoryStreamFrameFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        TrajectoryStreamFrameFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_trajectorystreamframe_free(ptr, 0);
    }
    /**
     * @returns {number}
     */
    get atom_count() {
        const ret = wasm.trajectorystreamframe_atom_count(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Bytes the frame occupies; `offset` and `byte_length` locate it for
     * [`read_trajectory_frame`].
     * @returns {number}
     */
    get byte_length() {
        const ret = wasm.trajectorystreamframe_byte_length(this.__wbg_ptr);
        return ret;
    }
    /**
     * Cell vectors a, b, c as 9 numbers (Å), or `undefined`.
     * @returns {Float64Array | undefined}
     */
    cell() {
        const ret = wasm.trajectorystreamframe_cell(this.__wbg_ptr);
        let v1;
        if (ret[0] !== 0) {
            v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
            wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        }
        return v1;
    }
    /**
     * Forces (kJ/(mol Å)), or `undefined`.
     * @returns {Float64Array | undefined}
     */
    forces() {
        const ret = wasm.trajectorystreamframe_forces(this.__wbg_ptr);
        let v1;
        if (ret[0] !== 0) {
            v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
            wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        }
        return v1;
    }
    /**
     * Byte offset of the frame in the source.
     * @returns {number}
     */
    get offset() {
        const ret = wasm.trajectorystreamframe_offset(this.__wbg_ptr);
        return ret;
    }
    /**
     * Positions as `[x0, y0, z0, x1, ...]` (Å).
     * @returns {Float64Array}
     */
    positions() {
        const ret = wasm.trajectorystreamframe_positions(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {number | undefined}
     */
    get step() {
        const ret = wasm.trajectorystreamframe_step(this.__wbg_ptr);
        return ret[0] === 0 ? undefined : ret[1];
    }
    /**
     * @returns {number | undefined}
     */
    get time_ps() {
        const ret = wasm.trajectorystreamframe_time_ps(this.__wbg_ptr);
        return ret[0] === 0 ? undefined : ret[1];
    }
    /**
     * Velocities (Å/ps), or `undefined` when the format has none.
     * @returns {Float64Array | undefined}
     */
    velocities() {
        const ret = wasm.trajectorystreamframe_velocities(this.__wbg_ptr);
        let v1;
        if (ret[0] !== 0) {
            v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
            wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        }
        return v1;
    }
}
if (Symbol.dispose) TrajectoryStreamFrame.prototype[Symbol.dispose] = TrajectoryStreamFrame.prototype.free;

/**
 * Return a copy of the molecule with all implicit hydrogens converted to explicit H atoms.
 * @param {MolHandle} mol
 * @returns {MolHandle}
 */
export function add_hydrogens(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.add_hydrogens(mol.__wbg_ptr);
    return MolHandle.__wrap(ret);
}

/**
 * Compute a full ADMET property profile for a molecule.
 *
 * Returns a JSON object with fields:
 * `bbb_score`, `bbb_passes`, `caco2`, `herg_risk`, `cyp3a4_risk`,
 * `pka_acid` (null if absent), `pka_base` (null if absent),
 * `esol`, `logd74`, `mw`, `logp`, `tpsa`, `hbd`, `hba`, `rotatable_bonds`
 *
 * Returns `{"error":"..."}` on parse failure.
 * @param {string} smiles
 * @returns {string}
 */
export function admet_profile_json(smiles) {
    let deferred2_0;
    let deferred2_1;
    try {
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.admet_profile_json(ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Non-standard InChI-like string from SMILES (pure-Rust, starts with
 * `InChI=1/`). It is not IUPAC standard InChI and does not match standard
 * InChI strings or keys. Use `standard_inchi_from_smiles` from a build with
 * the `standard-inchi` feature for standard InChI.
 *
 * Returns `"error:<msg>"` on parse failure.
 * @param {string} smiles
 * @returns {string}
 */
export function approximate_inchi_from_smiles(smiles) {
    let deferred2_0;
    let deferred2_1;
    try {
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.approximate_inchi_from_smiles(ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Non-standard InChIKey-shaped identifier from SMILES (27 characters, second
 * block ends in `NA`). It is not a standard IUPAC InChIKey and must not be
 * compared with one. Use `standard_inchikey_from_smiles` from a build with
 * the `standard-inchi` feature for database lookup.
 *
 * Returns `"error:<msg>"` on parse failure.
 * @param {string} smiles
 * @returns {string}
 */
export function approximate_inchikey_from_smiles(smiles) {
    let deferred2_0;
    let deferred2_1;
    try {
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.approximate_inchikey_from_smiles(ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * chematic's approximate Synthetic Accessibility Score (1 = easy, 10 = hard).
 * It is not RDKit's SA score and the values are not comparable. `sa_score`
 * was removed in 1.4.0: the 2.9 MB table behind RDKit's value is not in WASM.
 * @param {MolHandle} mol
 * @returns {number}
 */
export function approximate_sa_score(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.approximate_sa_score(mol.__wbg_ptr);
    return ret;
}

/**
 * AtomPair fingerprint as a bit-packed byte vector (256 bytes = 2048 bits).
 * @param {MolHandle} mol
 * @returns {Uint8Array}
 */
export function atom_pair_bitvec(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.atom_pair_bitvec(mol.__wbg_ptr);
    var v1 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
    return v1;
}

/**
 * AutoCorr2D descriptor (7 values: topological distance lags 1-7).
 * @param {MolHandle} mol
 * @returns {string}
 */
export function autocorr_2d_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.autocorr_2d_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * AutoCorr3D descriptor (8 values: Euclidean distance bins 1-8 Å).
 * Requires 3D coordinates (generated automatically).
 * @param {MolHandle} mol
 * @returns {string}
 */
export function autocorr_3d_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.autocorr_3d_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Check whether a reaction SMILES is atom-balanced.
 *
 * Returns JSON: `{ "balanced": true|false, "diff": ["C: 1 reactant vs 2 product", ...] }`
 * Returns `"error:<msg>"` on parse failure.
 * @param {string} reaction_smiles
 * @returns {string}
 */
export function balance_check_json(reaction_smiles) {
    let deferred2_0;
    let deferred2_1;
    try {
        const ptr0 = passStringToWasm0(reaction_smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.balance_check_json(ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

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
 * @param {string} smiles_lines
 * @returns {string}
 */
export function batch_report_html(smiles_lines) {
    let deferred2_0;
    let deferred2_1;
    try {
        const ptr0 = passStringToWasm0(smiles_lines, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.batch_report_html(ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * @param {string} json
 * @returns {string}
 */
export function bgf_from_record_json(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.bgf_from_record_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * @param {string} text
 * @returns {string}
 */
export function bgf_record_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.bgf_record_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Predict GI absorption and BBB penetration using the BOILED-Egg method
 * (Daina & Zoete 2016).
 *
 * Returns JSON: `{"gi_absorbed":bool,"bbb_penetrant":bool,"logp":f64,"tpsa":f64}`
 * @param {string} smiles
 * @returns {string}
 */
export function boiled_egg_json(smiles) {
    let deferred2_0;
    let deferred2_1;
    try {
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.boiled_egg_json(ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * `BRICS.BreakBRICSBonds(mol)`: every BRICS bond cut and capped with `[n*]`.
 * @param {MolHandle} mol
 * @returns {MolHandle}
 */
export function break_brics_bonds(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.break_brics_bonds(mol.__wbg_ptr);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Brenk structural-alert identifiers matched by `mol` as a JSON array.
 *
 * Returns `[]` when no alerts fire. Identifiers and ordering are identical to
 * the Rust, Python, and MCP bindings.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function brenk_matches_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.brenk_matches_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Parse `smiles` and return a complete Brenk report as JSON.
 *
 * The stable result shape is `{"passes":boolean,"alerts":string[]}`.
 * Invalid or oversized SMILES throw the same ordinary JavaScript input error
 * as `parse_smiles`; this function never converts invalid input into a clean
 * report.
 * @param {string} smiles
 * @returns {string}
 */
export function brenk_report_json(smiles) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.brenk_report_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * `BRICS.BRICSDecompose`: sorted fragment SMILES as a JSON array.
 * @param {MolHandle} mol
 * @param {number} min_fragment_size
 * @param {boolean} keep_non_leaf_nodes
 * @param {boolean} single_pass
 * @returns {string}
 */
export function brics_decompose_json(mol, min_fragment_size, keep_non_leaf_nodes, single_pass) {
    let deferred2_0;
    let deferred2_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.brics_decompose_json(mol.__wbg_ptr, min_fragment_size, keep_non_leaf_nodes, single_pass);
        var ptr1 = ret[0];
        var len1 = ret[1];
        if (ret[3]) {
            ptr1 = 0; len1 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred2_0 = ptr1;
        deferred2_1 = len1;
        return getStringFromWasm0(ptr1, len1);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Number of BRICS fragments produced by fragmenting the molecule.
 *
 * Returns 1 if no BRICS-breakable bonds exist (whole molecule is one fragment).
 * @param {MolHandle} mol
 * @returns {number}
 */
export function brics_fragment_count(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.brics_fragment_count(mol.__wbg_ptr);
    return ret >>> 0;
}

/**
 * BRICS fragment SMILES as a JSON array.
 *
 * Applies the BRICS fragmentation rules and returns the canonical SMILES of
 * every resulting fragment.  Returns `[]` for molecules with no BRICS-breakable
 * bonds (e.g. benzene).
 *
 * The count of fragments equals `brics_fragment_count`.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function brics_fragments_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.brics_fragments_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Cluster molecules by structural similarity (Butina algorithm, ECFP4 Tanimoto).
 *
 * `smiles_json` — a JSON array of SMILES strings.
 * `cutoff` — Tanimoto similarity threshold (0.0–1.0); molecules within this
 *   distance of a cluster centre are assigned to that cluster.
 * Returns a JSON array of clusters, each cluster being an array of 0-based input indices.
 * Returns a JS error if any SMILES fails to parse.
 * @param {string} smiles_json
 * @param {number} cutoff
 * @returns {string}
 */
export function butina_cluster_ecfp4_json(smiles_json, cutoff) {
    let deferred4_0;
    let deferred4_1;
    try {
        const val2 = +cutoff;
        const ptr0 = passStringToWasm0(smiles_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.butina_cluster_ecfp4_json(ptr0, len0, val2);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * RDKit's canonical tautomer of `mol` (`TautomerEnumerator.Canonicalize`) as
 * a new `MolHandle` with the same atom order.
 * @param {MolHandle} mol
 * @returns {MolHandle}
 */
export function canonical_tautomer(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.canonical_tautomer(mol.__wbg_ptr);
    return MolHandle.__wrap(ret);
}

/**
 * Compute the canonical tautomer with specific atoms blocked from H-transfer.
 *
 * `blocked_atom_indices_json`: JSON array of 0-based atom indices, e.g. `[0, 3]`.
 * Any tautomer move whose donor, bridge, or acceptor is in the blocked set is suppressed.
 *
 * Returns canonical SMILES of the result, or `{"error":"..."}` on failure.
 * Out-of-range indices are silently ignored (no effect).
 * @param {MolHandle} mol
 * @param {string} blocked_atom_indices_json
 * @returns {string}
 */
export function canonical_tautomer_with_blocked_atoms_json(mol, blocked_atom_indices_json) {
    let deferred2_0;
    let deferred2_1;
    try {
        _assertClass(mol, MolHandle);
        const ptr0 = passStringToWasm0(blocked_atom_indices_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.canonical_tautomer_with_blocked_atoms_json(mol.__wbg_ptr, ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Return caller coordinates centered and aligned to their principal axes.
 * @param {MolHandle} mol
 * @param {string} coords_json
 * @param {string | null | undefined} center_json
 * @param {boolean} normalize_covar
 * @param {boolean} ignore_hs
 * @returns {string}
 */
export function canonicalize_conformer_from_coords_json(mol, coords_json, center_json, normalize_covar, ignore_hs) {
    let deferred6_0;
    let deferred6_1;
    try {
        _assertClass(mol, MolHandle);
        const val3 = +normalize_covar;
        const val4 = +ignore_hs;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = isLikeNone(center_json) ? 0 : passStringToWasm0(center_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.canonicalize_conformer_from_coords_json(mol.__wbg_ptr, ptr0, len0, ptr1, len1, val3, val4);
        var ptr5 = ret[0];
        var len5 = ret[1];
        if (ret[3]) {
            ptr5 = 0; len5 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred6_0 = ptr5;
        deferred6_1 = len5;
        return getStringFromWasm0(ptr5, len5);
    } finally {
        wasm.__wbindgen_free(deferred6_0, deferred6_1, 1);
    }
}

/**
 * Canonicalize a bounded delimiter-separated SMILES batch.
 *
 * Each result retains its input index and original text. Invalid records are
 * returned inline with `status: "rejected"`; later records are still
 * processed in deterministic input order. The manifest includes explicit
 * outcome accounting so callers do not infer full success from a zero error
 * list while inputs were skipped elsewhere.
 * @param {string} smiles_batch
 * @param {string} delimiter
 * @returns {string}
 */
export function canonicalize_smiles_batch_json(smiles_batch, delimiter) {
    let deferred4_0;
    let deferred4_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(smiles_batch, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(delimiter, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.canonicalize_smiles_batch_json(ptr0, len0, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Validate a versioned CDXML JSON envelope and serialize its exact source.
 * @param {string} document_json
 * @returns {string}
 */
export function cdxml_document_from_json_v1(document_json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(document_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.cdxml_document_from_json_v1(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Parse a CDXML document while preserving page and presentation objects.
 * The returned JSON contains an opaque `raw_xml` for each object so unknown
 * ChemDraw extensions are never silently discarded.
 * @param {string} cdxml
 * @returns {string}
 */
export function cdxml_document_json(cdxml) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(cdxml, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.cdxml_document_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Return a loss-preserving, versioned JSON envelope for a CDXML document.
 *
 * `source` is retained for exact re-serialization; `document` is the stable
 * structural summary used by editors. Unknown objects remain in the summary
 * and are listed under `document.diagnostics`.
 * @param {string} cdxml
 * @returns {string}
 */
export function cdxml_document_json_v1(cdxml) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(cdxml, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.cdxml_document_json_v1(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Project a CDXML document to its first molecular fragment only when no
 * presentation data would be lost. Unknown/presentation objects are reported
 * as an explicit lossy conversion instead of being silently dropped.
 * @param {string} cdxml
 * @returns {string}
 */
export function cdxml_document_projection_json_v1(cdxml) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(cdxml, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.cdxml_document_projection_json_v1(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Parse all molecular fragments from a CDXML string.
 *
 * Returns a JSON array of SMILES strings, one per fragment:
 * `["CC","c1ccccc1"]`
 *
 * Stereochemistry (wedge/dash bonds) is read from the `Display` attribute
 * of bond elements.
 * @param {string} cdxml
 * @returns {string}
 */
export function cdxml_to_smiles_json(cdxml) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(cdxml, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.cdxml_to_smiles_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read all CDXML fragments with optional Bold/Hash stereo inference.
 * Retains the existing input/atom/fragment limits and JSON result shape.
 * @param {string} cdxml
 * @param {boolean} infer_nondirectional_stereo
 * @returns {string}
 */
export function cdxml_to_smiles_json_with_options(cdxml, infer_nondirectional_stereo) {
    let deferred4_0;
    let deferred4_1;
    try {
        const val2 = +infer_nondirectional_stereo;
        const ptr0 = passStringToWasm0(cdxml, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.cdxml_to_smiles_json_with_options(ptr0, len0, val2);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Compute RDKit's charge Parent and return a status-shaped JSON result.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function charge_parent_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.charge_parent_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * The `chematic-wasm` crate version (matches the workspace release version).
 *
 * Lets callers (e.g. the browser playground demo) display the running
 * version without hardcoding it — `demo/index.html` previously had a
 * static version string that silently went stale across releases.
 * @returns {string}
 */
export function chematic_version() {
    let deferred1_0;
    let deferred1_1;
    try {
        const ret = wasm.chematic_version();
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Exact source bytes, projected XML, fragment coordinates and CDX omission tags.
 * CDXML uses the existing graph projection; omissions lists CDX tags only.
 * @param {Uint8Array | number[]} data
 * @param {string} format
 * @param {boolean} allow_metadata_loss
 * @returns {string}
 */
export function chemdraw_block_report_json(data, format, allow_metadata_loss) {
    let deferred5_0;
    let deferred5_1;
    try {
        const val3 = +allow_metadata_loss;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArray8ToWasm0(data, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(format, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.chemdraw_block_report_json(ptr0, len0, ptr1, len1, val3);
        var ptr4 = ret[0];
        var len4 = ret[1];
        if (ret[3]) {
            ptr4 = 0; len4 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred5_0 = ptr4;
        deferred5_1 = len4;
        return getStringFromWasm0(ptr4, len4);
    } finally {
        wasm.__wbindgen_free(deferred5_0, deferred5_1, 1);
    }
}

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
 * @param {MolHandle} mol
 * @returns {string}
 */
export function cip_assignments_accurate_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.cip_assignments_accurate_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * CIP stereo assignments as a JSON array of `{atomIdx, cipCode}` objects.
 * From 1.4.0 this is the accurate engine's output, equal to
 * [`cip_assignments_accurate_json`] (before, the old fast labels, now
 * [`cip_assignments_legacy_json`]).
 *
 * `cipCode` is one of `"R"`, `"S"`, `"E"`, or `"Z"`.
 * Returns `[]` for molecules with no specified stereocenters.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function cip_assignments_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.cip_assignments_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * The old fast CIP labels, as a JSON array of `{atomIdx, cipCode}` objects.
 * They disagree with RDKit's `rdCIPLabeler` on ring centres; for reproducing
 * pre-1.4.0 output only.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function cip_assignments_legacy_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.cip_assignments_legacy_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Atoms the accurate CIP engine could not resolve a tetrahedral R/S for, as a JSON
 * array of `{atomIdx, reason}` objects. `reason` is `"tied"` (a genuine CIP-rule tie,
 * not a missing rule), `"budgetExceeded"`, or `"oracleUnstable"`. Always `[]` for the legacy engine (see
 * [`cip_assignments_json`]) -- it never reports "I don't know". Returns `"null"` on
 * an internal engine error.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function cip_unresolved_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.cip_unresolved_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Apply Cleanup and return a new molecule with all fragments retained.
 * @param {MolHandle} mol
 * @returns {MolHandle}
 */
export function cleanup_mol(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.cleanup_mol(mol.__wbg_ptr);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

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
 * @param {string} smiles_batch
 * @param {string} delimiter
 * @returns {string}
 */
export function compare_molecules_batch_json(smiles_batch, delimiter) {
    let deferred4_0;
    let deferred4_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(smiles_batch, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(delimiter, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.compare_molecules_batch_json(ptr0, len0, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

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
 * @param {string} smiles1
 * @param {string} smiles2
 * @returns {string}
 */
export function compare_molecules_json(smiles1, smiles2) {
    let deferred4_0;
    let deferred4_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(smiles1, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(smiles2, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.compare_molecules_json(ptr0, len0, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Which molecules a SMARTS rewrite gains and loses, as JSON (the document
 * of Python `compare_smarts_rewrite(...).to_json()` plus `unreadable`, the
 * line numbers of SMILES that did not parse).
 *
 * `smiles` holds one molecule per line (a title may follow the SMILES;
 * blank lines and `#` comments are skipped). `config_json` takes the
 * options of [`explain_substructure_json`] and `examples` (explained
 * molecules per direction, default 1, at most 16).
 * @param {string} old_smarts
 * @param {string} new_smarts
 * @param {string} smiles
 * @param {string} config_json
 * @returns {string}
 */
export function compare_smarts_rewrite_json(old_smarts, new_smarts, smiles, config_json) {
    let deferred6_0;
    let deferred6_1;
    try {
        let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3;
        try {
            ptr0 = passStringToWasm0(old_smarts, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(new_smarts, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = passStringToWasm0(config_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len3 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 1, 1); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.compare_smarts_rewrite_json(ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3);
        var ptr5 = ret[0];
        var len5 = ret[1];
        if (ret[3]) {
            ptr5 = 0; len5 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred6_0 = ptr5;
        deferred6_1 = len5;
        return getStringFromWasm0(ptr5, len5);
    } finally {
        wasm.__wbindgen_free(deferred6_0, deferred6_1, 1);
    }
}

/**
 * Compute an RDKit-style principal-axis transform from caller coordinates.
 *
 * Returns a row-major 4x4 JSON matrix. `center_json`, when supplied, must be
 * `[x,y,z]`; otherwise the selected-atom centroid is used.
 * @param {MolHandle} mol
 * @param {string} coords_json
 * @param {string | null | undefined} center_json
 * @param {boolean} normalize_covar
 * @param {boolean} ignore_hs
 * @returns {string}
 */
export function compute_canonical_transform_from_coords_json(mol, coords_json, center_json, normalize_covar, ignore_hs) {
    let deferred6_0;
    let deferred6_1;
    try {
        _assertClass(mol, MolHandle);
        const val3 = +normalize_covar;
        const val4 = +ignore_hs;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = isLikeNone(center_json) ? 0 : passStringToWasm0(center_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.compute_canonical_transform_from_coords_json(mol.__wbg_ptr, ptr0, len0, ptr1, len1, val3, val4);
        var ptr5 = ret[0];
        var len5 = ret[1];
        if (ret[3]) {
            ptr5 = 0; len5 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred6_0 = ptr5;
        deferred6_1 = len5;
        return getStringFromWasm0(ptr5, len5);
    } finally {
        wasm.__wbindgen_free(deferred6_0, deferred6_1, 1);
    }
}

/**
 * Generate multiple conformers with RMSD-based pruning.
 * Returns JSON: `{"conformers": [[[x,y,z],...], ...], "count": int}`.
 * @param {MolHandle} mol
 * @param {number} n
 * @param {number} rmsd_threshold
 * @returns {string}
 */
export function conformer_ensemble_json(mol, n, rmsd_threshold) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.conformer_ensemble_json(mol.__wbg_ptr, n, rmsd_threshold);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Registered conversion formats as JSON: [{id, aliases, description, read, write}].
 * @returns {string}
 */
export function conversion_formats_json() {
    let deferred1_0;
    let deferred1_1;
    try {
        const ret = wasm.conversion_formats_json();
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Convert and check every record (write alone, read back, compare). JSON
 * with `accepted`, `rejected`, `output` (accepted records concatenated)
 * and `records` (`index`, `title`, `accepted`, `output`, `diff`, `fields`,
 * `error`). `policy`: `strict`, `allow_loss` or `report_only`, with optional
 * `+title`, `+properties`, `+coordinates`, `+cell`, `+formal_charges`,
 * `+partial_charges`, `+charge`, `+multiplicity`, `+energy`, `+residues`
 * and/or `+dimensionality` requirements. CDX output is unavailable (binary).
 * @param {string} text
 * @param {string} input_format
 * @param {string} output_format
 * @param {string} policy
 * @param {string | null | undefined} file_name
 * @param {boolean} all_frames
 * @param {boolean} perceive_bonds
 * @returns {string}
 */
export function convert_checked_json(text, input_format, output_format, policy, file_name, all_frames, perceive_bonds) {
    let deferred9_0;
    let deferred9_1;
    try {
        const val6 = +all_frames;
        const val7 = +perceive_bonds;
        let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3, ptr4, len4;
        try {
            ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(input_format, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passStringToWasm0(output_format, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = passStringToWasm0(policy, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len3 = WASM_VECTOR_LEN;
            ptr4 = isLikeNone(file_name) ? 0 : passStringToWasm0(file_name, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len4 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr4) { wasm.__wbindgen_free(ptr4, len4 * 1, 1); }
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 1, 1); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.convert_checked_json(ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3, ptr4, len4, val6, val7);
        var ptr8 = ret[0];
        var len8 = ret[1];
        if (ret[3]) {
            ptr8 = 0; len8 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred9_0 = ptr8;
        deferred9_1 = len8;
        return getStringFromWasm0(ptr8, len8);
    } finally {
        wasm.__wbindgen_free(deferred9_0, deferred9_1, 1);
    }
}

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
 * @param {string} text
 * @param {string} input_format
 * @param {string} output_format
 * @returns {string}
 */
export function convert_common_format(text, input_format, output_format) {
    let deferred5_0;
    let deferred5_1;
    try {
        let ptr0, len0, ptr1, len1, ptr2, len2;
        try {
            ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(input_format, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passStringToWasm0(output_format, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.convert_common_format(ptr0, len0, ptr1, len1, ptr2, len2);
        var ptr4 = ret[0];
        var len4 = ret[1];
        if (ret[3]) {
            ptr4 = 0; len4 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred5_0 = ptr4;
        deferred5_1 = len4;
        return getStringFromWasm0(ptr4, len4);
    } finally {
        wasm.__wbindgen_free(deferred5_0, deferred5_1, 1);
    }
}

/**
 * Convert text between registered formats with the default bond tolerance.
 * @param {string} text
 * @param {string} input_format
 * @param {string} output_format
 * @param {string | null | undefined} file_name
 * @param {boolean} all_frames
 * @param {boolean} perceive_bonds
 * @returns {string}
 */
export function convert_formats(text, input_format, output_format, file_name, all_frames, perceive_bonds) {
    let deferred8_0;
    let deferred8_1;
    try {
        const val5 = +all_frames;
        const val6 = +perceive_bonds;
        let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3;
        try {
            ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(input_format, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passStringToWasm0(output_format, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = isLikeNone(file_name) ? 0 : passStringToWasm0(file_name, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len3 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 1, 1); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.convert_formats(ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3, val5, val6);
        var ptr7 = ret[0];
        var len7 = ret[1];
        if (ret[3]) {
            ptr7 = 0; len7 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred8_0 = ptr7;
        deferred8_1 = len7;
        return getStringFromWasm0(ptr7, len7);
    } finally {
        wasm.__wbindgen_free(deferred8_0, deferred8_1, 1);
    }
}

/**
 * Convert formats with a caller-specified finite bond tolerance in Å.
 * @param {string} text
 * @param {string} input_format
 * @param {string} output_format
 * @param {string | null | undefined} file_name
 * @param {boolean} all_frames
 * @param {boolean} perceive_bonds
 * @param {number} bond_tolerance
 * @returns {string}
 */
export function convert_formats_with_tolerance(text, input_format, output_format, file_name, all_frames, perceive_bonds, bond_tolerance) {
    let deferred9_0;
    let deferred9_1;
    try {
        const val5 = +all_frames;
        const val6 = +perceive_bonds;
        const val7 = +bond_tolerance;
        let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3;
        try {
            ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(input_format, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passStringToWasm0(output_format, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = isLikeNone(file_name) ? 0 : passStringToWasm0(file_name, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len3 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 1, 1); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.convert_formats_with_tolerance(ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3, val5, val6, val7);
        var ptr8 = ret[0];
        var len8 = ret[1];
        if (ret[3]) {
            ptr8 = 0; len8 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred9_0 = ptr8;
        deferred9_1 = len8;
        return getStringFromWasm0(ptr8, len8);
    } finally {
        wasm.__wbindgen_free(deferred9_0, deferred9_1, 1);
    }
}

/**
 * Convert a single-model PDB using only explicitly listed CONECT bonds.
 * Unlisted pairs stay unbonded; alternate locations and models are refused.
 * @param {string} text
 * @param {string} output_format
 * @returns {string}
 */
export function convert_pdb_with_explicit_connectivity(text, output_format) {
    let deferred4_0;
    let deferred4_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(output_format, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.convert_pdb_with_explicit_connectivity(ptr0, len0, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Convert to MOL2, reading every record back before returning it. Returns
 * JSON with `text` (null unless every record is MOL2), per-record `records`
 * (`format`, `method`, `text`, `expected_identity`, `plain_mol2_identity`,
 * `plain_mol2_preserved`, `reason`) and counts. A record that cannot be
 * written as checked MOL2 becomes V2000 MOL when `allow_mol_fallback`.
 * @param {string} text
 * @param {string} input_format
 * @param {string | null | undefined} file_name
 * @param {boolean} all_frames
 * @param {boolean} perceive_bonds
 * @param {number} random_seed
 * @param {number} max_seeds
 * @param {boolean} allow_mol_fallback
 * @returns {string}
 */
export function convert_to_mol2_checked_json(text, input_format, file_name, all_frames, perceive_bonds, random_seed, max_seeds, allow_mol_fallback) {
    let deferred10_0;
    let deferred10_1;
    try {
        const val4 = +all_frames;
        const val5 = +perceive_bonds;
        const val6 = +random_seed;
        const val7 = +max_seeds;
        const val8 = +allow_mol_fallback;
        let ptr0, len0, ptr1, len1, ptr2, len2;
        try {
            ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(input_format, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = isLikeNone(file_name) ? 0 : passStringToWasm0(file_name, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.convert_to_mol2_checked_json(ptr0, len0, ptr1, len1, ptr2, len2, val4, val5, val6, val7, val8);
        var ptr9 = ret[0];
        var len9 = ret[1];
        if (ret[3]) {
            ptr9 = 0; len9 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred10_0 = ptr9;
        deferred10_1 = len9;
        return getStringFromWasm0(ptr9, len9);
    } finally {
        wasm.__wbindgen_free(deferred10_0, deferred10_1, 1);
    }
}

/**
 * Return MOL2 text and selected source-graph losses and stereo risks as JSON.
 * This is not an exhaustive loss report. Indices refer to source graphs.
 * @param {string} text
 * @param {string} input_format
 * @param {string | null | undefined} file_name
 * @param {boolean} all_frames
 * @param {boolean} perceive_bonds
 * @returns {string}
 */
export function convert_to_mol2_with_report_json(text, input_format, file_name, all_frames, perceive_bonds) {
    let deferred7_0;
    let deferred7_1;
    try {
        const val4 = +all_frames;
        const val5 = +perceive_bonds;
        let ptr0, len0, ptr1, len1, ptr2, len2;
        try {
            ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(input_format, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = isLikeNone(file_name) ? 0 : passStringToWasm0(file_name, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.convert_to_mol2_with_report_json(ptr0, len0, ptr1, len1, ptr2, len2, val4, val5);
        var ptr6 = ret[0];
        var len6 = ret[1];
        if (ret[3]) {
            ptr6 = 0; len6 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred7_0 = ptr6;
        deferred7_1 = len6;
        return getStringFromWasm0(ptr6, len6);
    } finally {
        wasm.__wbindgen_free(deferred7_0, deferred7_1, 1);
    }
}

/**
 * Checked MOL2/CJSON/CML conversion using the shared report schema.
 * @param {string} text
 * @param {string} input_format
 * @param {string} output_format
 * @param {string} policy
 * @returns {string}
 */
export function convert_with_report_json(text, input_format, output_format, policy) {
    let deferred6_0;
    let deferred6_1;
    try {
        let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3;
        try {
            ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(input_format, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passStringToWasm0(output_format, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = passStringToWasm0(policy, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len3 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 1, 1); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.convert_with_report_json(ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3);
        var ptr5 = ret[0];
        var len5 = ret[1];
        if (ret[3]) {
            ptr5 = 0; len5 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred6_0 = ptr5;
        deferred6_1 = len5;
        return getStringFromWasm0(ptr5, len5);
    } finally {
        wasm.__wbindgen_free(deferred6_0, deferred6_1, 1);
    }
}

/**
 * Return the CPK color (CSS hex string) for the given element symbol.
 *
 * Returns `"#000000"` (black) for carbon and unknown elements.
 * @param {string} element_symbol
 * @returns {string}
 */
export function cpk_color(element_symbol) {
    let deferred2_0;
    let deferred2_1;
    try {
        const ptr0 = passStringToWasm0(element_symbol, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.cpk_color(ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Parse a Gaussian Cube file and return its full [`chematic_mol::VolumetricGrid`]
 * as JSON: `{"origin":[x,y,z],"axes":[[..],[..],[..]],"shape":[nx,ny,nz],
 * "values":[...flat, row-major third-axis-fastest...],
 * "atoms":[{"element":"C","charge":6.0,"position":[x,y,z]}],
 * "units":"bohr"|"angstrom"}`. See module docs for the perf tradeoff of a
 * full `values` JSON round trip on a large grid.
 * @param {string} text
 * @returns {string}
 */
export function cube_grid_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.cube_grid_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Extract an isosurface directly from bounded Cube input. Output positions
 * retain the grid's units and triangle indices are zero-based.
 * @param {string} text
 * @param {number} level
 * @param {number} max_triangles
 * @returns {string}
 */
export function cube_isosurface_json(text, level, max_triangles) {
    let deferred5_0;
    let deferred5_1;
    try {
        const val2 = +level;
        const val3 = +max_triangles;
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.cube_isosurface_json(ptr0, len0, val2, val3);
        var ptr4 = ret[0];
        var len4 = ret[1];
        if (ret[3]) {
            ptr4 = 0; len4 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred5_0 = ptr4;
        deferred5_1 = len4;
        return getStringFromWasm0(ptr4, len4);
    } finally {
        wasm.__wbindgen_free(deferred5_0, deferred5_1, 1);
    }
}

/**
 * Sample Cube values at JSON-encoded Cartesian points, in the Cube grid's
 * units. Useful for assigning another scalar field to surface vertices.
 * @param {string} text
 * @param {string} points_json
 * @returns {string}
 */
export function cube_sample_points_json(text, points_json) {
    let deferred4_0;
    let deferred4_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(points_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.cube_sample_points_json(ptr0, len0, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * `[nx, ny, nz]` for a Gaussian Cube file's grid, as a `Uint32Array`.
 * @param {string} text
 * @returns {Uint32Array}
 */
export function cube_shape_u32(text) {
    const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.cube_shape_u32(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return takeFromExternrefTable0(ret[0]);
}

/**
 * Extract a piecewise-linear tetrahedral surface for grids with ambiguous cells.
 * @param {string} text
 * @param {number} level
 * @param {number} max_triangles
 * @returns {string}
 */
export function cube_tetrahedral_isosurface_json(text, level, max_triangles) {
    let deferred5_0;
    let deferred5_1;
    try {
        const val2 = +level;
        const val3 = +max_triangles;
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.cube_tetrahedral_isosurface_json(ptr0, len0, val2, val3);
        var ptr4 = ret[0];
        var len4 = ret[1];
        if (ret[3]) {
            ptr4 = 0; len4 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred5_0 = ptr4;
        deferred5_1 = len4;
        return getStringFromWasm0(ptr4, len4);
    } finally {
        wasm.__wbindgen_free(deferred5_0, deferred5_1, 1);
    }
}

/**
 * Flat `values` from a Gaussian Cube file's grid, as a `Float64Array` --
 * same data [`cube_grid_json`]'s `"values"` field carries (row-major,
 * third-axis-fastest order -- see `chematic_mol::volumetric`'s module
 * docs for the exact index formula), as a real typed array instead of a
 * JSON number array.
 * @param {string} text
 * @returns {Float64Array}
 */
export function cube_values_f64(text) {
    const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.cube_values_f64(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return takeFromExternrefTable0(ret[0]);
}

/**
 * Read a bounded DelPhi/GRASP binary PHI map as volumetric-grid JSON.
 * The original labels and scalar quantity are not represented by the grid.
 * @param {Uint8Array | number[]} bytes
 * @returns {string}
 */
export function delphi_phi_grid_json(bytes) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passArray8ToWasm0(bytes, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.delphi_phi_grid_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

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
 * @param {MolHandle} mol
 * @returns {string}
 */
export function depict_data_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.depict_data_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Compute structured depiction data using caller-supplied 2D coordinates.
 *
 * `coords_json` — JSON array of `[x, y]` pairs, one per atom in order.
 *
 * Returns the same JSON format as `depict_data_json`.
 * @param {MolHandle} mol
 * @param {string} coords_json
 * @returns {string}
 */
export function depict_data_with_coords_json(mol, coords_json) {
    let deferred2_0;
    let deferred2_1;
    try {
        _assertClass(mol, MolHandle);
        const ptr0 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.depict_data_with_coords_json(mol.__wbg_ptr, ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Render a reaction SMILES string (e.g. `"CC(=O)O.CCO>>CC(=O)OCC.O"`) as a
 * single SVG showing reactants → products with `+` separators.
 *
 * Returns a self-contained SVG string.  Returns a JS error on invalid input.
 * @param {string} rxn_smiles
 * @returns {string}
 */
export function depict_reaction_svg(rxn_smiles) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(rxn_smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.depict_reaction_svg(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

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
 * @param {string} rxn_smiles
 * @param {string} options_json
 * @returns {string}
 */
export function depict_reaction_svg_with_options(rxn_smiles, options_json) {
    let deferred4_0;
    let deferred4_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(rxn_smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(options_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.depict_reaction_svg_with_options(ptr0, len0, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Render a grid SVG from newline-separated SMILES (one per line).
 *
 * Lines that fail to parse are silently skipped.
 * `cols` controls the number of columns (each cell is 200×200 px).
 * The input is limited to 1 MiB, 1,024 non-empty records, and 10,000 atoms
 * per successfully parsed molecule. Limit violations return an empty SVG
 * containing an error title.
 * @param {string} smiles_block
 * @param {number} cols
 * @returns {string}
 */
export function depict_svg_grid(smiles_block, cols) {
    let deferred3_0;
    let deferred3_1;
    try {
        const val2 = +cols;
        const ptr0 = passStringToWasm0(smiles_block, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.depict_svg_grid(ptr0, len0, val2);
        deferred3_0 = ret[0];
        deferred3_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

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
 * @param {string} smiles_block
 * @param {number} cols
 * @param {string} match_smarts
 * @returns {string}
 */
export function depict_svg_grid_highlighted(smiles_block, cols, match_smarts) {
    let deferred4_0;
    let deferred4_1;
    try {
        const val3 = +cols;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(smiles_block, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(match_smarts, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.depict_svg_grid_highlighted(ptr0, len0, val3, ptr1, len1);
        deferred4_0 = ret[0];
        deferred4_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Format ID detected from a file name and/or content, or undefined.
 * @param {string | null | undefined} file_name
 * @param {string} text
 * @returns {string | undefined}
 */
export function detect_conversion_format(file_name, text) {
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = isLikeNone(file_name) ? 0 : passStringToWasm0(file_name, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
        throw e;
    }
    const ret = wasm.detect_conversion_format(ptr0, len0, ptr1, len1);
    let v3;
    if (ret[0] !== 0) {
        v3 = getStringFromWasm0(ret[0], ret[1]);
        wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
    }
    return v3;
}

/**
 * Detect named functional groups in `mol`.
 *
 * Returns a JSON array of `{"name":"hydroxyl","atoms":[3]}` objects.
 * Multiple matches of the same group (e.g. two hydroxyl groups) each appear
 * as a separate entry.  Overlapping groups (carboxylic acid → "carboxyl" +
 * "hydroxyl" + "carbonyl") are all returned.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function detect_functional_groups(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.detect_functional_groups(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Dice similarity between `a` and `b` using ECFP4 fingerprints.
 * @param {MolHandle} a
 * @param {MolHandle} b
 * @returns {number}
 */
export function dice_ecfp4(a, b) {
    _assertClass(a, MolHandle);
    _assertClass(b, MolHandle);
    const ret = wasm.dice_ecfp4(a.__wbg_ptr, b.__wbg_ptr);
    return ret;
}

/**
 * Dice similarity between `a` and `b` using ECFP6 fingerprints.
 * @param {MolHandle} a
 * @param {MolHandle} b
 * @returns {number}
 */
export function dice_ecfp6(a, b) {
    _assertClass(a, MolHandle);
    _assertClass(b, MolHandle);
    const ret = wasm.dice_ecfp6(a.__wbg_ptr, b.__wbg_ptr);
    return ret;
}

/**
 * Dice similarity between `a` and `b` using MACCS 166-bit fingerprints.
 * @param {MolHandle} a
 * @param {MolHandle} b
 * @returns {number}
 */
export function dice_maccs(a, b) {
    _assertClass(a, MolHandle);
    _assertClass(b, MolHandle);
    const ret = wasm.dice_maccs(a.__wbg_ptr, b.__wbg_ptr);
    return ret;
}

/**
 * Compare two molecules aspect by aspect: JSON with `same`, `worst`,
 * `source_smiles`, `target_smiles` and `aspects` (`aspect`, `status`,
 * `detail`, `source_atoms`), as Python `diff_molecules`.
 * @param {MolHandle} source
 * @param {MolHandle} target
 * @returns {string}
 */
export function diff_molecules_json(source, target) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(source, MolHandle);
        _assertClass(target, MolHandle);
        const ret = wasm.diff_molecules_json(source.__wbg_ptr, target.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * @param {string} json
 * @returns {string}
 */
export function dlpoly_config_from_record_json(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.dlpoly_config_from_record_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * @param {string} text
 * @returns {string}
 */
export function dlpoly_config_record_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.dlpoly_config_record_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * @param {string} json
 * @returns {string}
 */
export function dlpoly_history_from_json(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.dlpoly_history_from_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * @param {string} text
 * @returns {string}
 */
export function dlpoly_history_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.dlpoly_history_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Compute the ECFP4 fingerprint as a bit-packed byte vector (256 bytes = 2048 bits).
 * @param {MolHandle} mol
 * @returns {Uint8Array}
 */
export function ecfp4_bitvec(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.ecfp4_bitvec(mol.__wbg_ptr);
    var v1 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
    return v1;
}

/**
 * Like `ecfp4_bitvec` but with explicit chirality control.
 *
 * When `use_chirality=true`, tetrahedral stereochemistry is included in the
 * initial atom hash, making enantiomers have different fingerprints.
 * When `false` (default), chirality is ignored.
 * @param {MolHandle} mol
 * @param {boolean} use_chirality
 * @returns {Uint8Array}
 */
export function ecfp4_bitvec_with_chirality(mol, use_chirality) {
    _assertClass(mol, MolHandle);
    const ret = wasm.ecfp4_bitvec_with_chirality(mol.__wbg_ptr, use_chirality);
    var v1 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
    return v1;
}

/**
 * ECFP6 (radius-3) fingerprint as a bit-packed byte vector (256 bytes = 2048 bits).
 * @param {MolHandle} mol
 * @returns {Uint8Array}
 */
export function ecfp6_bitvec(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.ecfp6_bitvec(mol.__wbg_ptr);
    var v1 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
    return v1;
}

/**
 * Like `ecfp6_bitvec` but with explicit chirality control.
 *
 * When `use_chirality=true`, tetrahedral stereochemistry is included in the
 * initial atom hash, making enantiomers have different fingerprints.
 * When `false` (default), chirality is ignored.
 * @param {MolHandle} mol
 * @param {boolean} use_chirality
 * @returns {Uint8Array}
 */
export function ecfp6_bitvec_with_chirality(mol, use_chirality) {
    _assertClass(mol, MolHandle);
    const ret = wasm.ecfp6_bitvec_with_chirality(mol.__wbg_ptr, use_chirality);
    var v1 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
    return v1;
}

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
 * @param {MolHandle} mol
 * @param {number} radius
 * @param {number} nbits
 * @param {boolean} use_chirality
 * @returns {Uint8Array}
 */
export function ecfp_bitvec_custom(mol, radius, nbits, use_chirality) {
    _assertClass(mol, MolHandle);
    const ret = wasm.ecfp_bitvec_custom(mol.__wbg_ptr, radius, nbits, use_chirality);
    var v1 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
    return v1;
}

/**
 * Apply a loss-preserving page/presentation edit to a CDXML document.
 * `edit_json` is a `CdxmlEdit` command object; unknown presentation XML is
 * retained and the result is reparsed before it is returned.
 * @param {string} cdxml
 * @param {string} edit_json
 * @returns {string}
 */
export function edit_cdxml_document_json(cdxml, edit_json) {
    let deferred4_0;
    let deferred4_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(cdxml, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(edit_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.edit_cdxml_document_json(ptr0, len0, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Apply a bounded CDXML edit to a versioned JSON envelope and return the
 * updated envelope. The source is reparsed after editing, so paths and
 * diagnostics cannot drift from the returned document summary.
 * @param {string} document_json
 * @param {string} edit_json
 * @returns {string}
 */
export function edit_cdxml_document_json_v1(document_json, edit_json) {
    let deferred4_0;
    let deferred4_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(document_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(edit_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.edit_cdxml_document_json_v1(ptr0, len0, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Apply a bounded, stable-ID reaction-document edit and return canonical JSON.
 * @param {string} document_json
 * @param {string} edit_json
 * @returns {string}
 */
export function edit_reaction_document_json_v1(document_json, edit_json) {
    let deferred4_0;
    let deferred4_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(document_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(edit_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.edit_reaction_document_json_v1(ptr0, len0, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * EEM partial charges from caller-supplied 3D coordinates.
 *
 * Returns `{"charges":[...]}`. Unlike RDKit 2026.09.1 and earlier (issue
 * #9688), ionic charges sum to the molecule's formal charge rather than its
 * negation. Errors are returned as `{"error":"..."}`.
 * @param {MolHandle} mol
 * @param {string} coords_json
 * @returns {string}
 */
export function eem_charges_json(mol, coords_json) {
    let deferred2_0;
    let deferred2_1;
    try {
        _assertClass(mol, MolHandle);
        const ptr0 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.eem_charges_json(mol.__wbg_ptr, ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Look up an element by English name or symbol, ignoring ASCII case.
 * Returns a JSON object or `null` when the name is unknown. Numeric fields
 * are `null` when unavailable. Atomic radii are van der Waals radii in pm;
 * density is in g/cm³ at 0 °C and 1 atm. Group-style valence and
 * outer-shell electron counts use different conventions; the former is
 * not a prediction of the electrons in a particular chemical bond.
 * @param {string} query
 * @returns {string}
 */
export function element_info_json(query) {
    let deferred2_0;
    let deferred2_1;
    try {
        const ptr0 = passStringToWasm0(query, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.element_info_json(ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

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
 * @param {MolHandle} mol
 * @param {string} config_json
 * @returns {string}
 */
export function embed_ensemble_v2_json(mol, config_json) {
    let deferred2_0;
    let deferred2_1;
    try {
        _assertClass(mol, MolHandle);
        const ptr0 = passStringToWasm0(config_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.embed_ensemble_v2_json(mol.__wbg_ptr, ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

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
 * @param {MolHandle} mol
 * @param {string} config_json
 * @returns {string}
 */
export function embed_pipeline_v2_json(mol, config_json) {
    let deferred2_0;
    let deferred2_1;
    try {
        _assertClass(mol, MolHandle);
        const ptr0 = passStringToWasm0(config_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.embed_pipeline_v2_json(mol.__wbg_ptr, ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Generate ensembles from a JSON array of SMILES using one WASM worker.
 * Uses the same explicit configuration and per-attempt result format as
 * `embed_ensemble_v2_json`. Every input has an independent result or error;
 * coordinates and atom symbols share the output molecule's atom order.
 * @param {string} smiles_json
 * @param {string} config_json
 * @param {boolean} add_hydrogens
 * @returns {string}
 */
export function embed_smiles_batch_v2_json(smiles_json, config_json, add_hydrogens) {
    let deferred4_0;
    let deferred4_1;
    try {
        const val3 = +add_hydrogens;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(smiles_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(config_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.embed_smiles_batch_v2_json(ptr0, len0, ptr1, len1, val3);
        deferred4_0 = ret[0];
        deferred4_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Checked 3D coordinates from SMILES: hydrogens added, ETKDG, MMFF94, then
 * bond-length, overlap and stereo checks.
 *
 * Returns JSON. `{"ok":true,"elements":[...],"coords":[[x,y,z],...],
 * "parsed_atom_count":N,"mmff_energy":E}` (all hydrogens explicit), or
 * `{"ok":false,"reason":"...","message":"..."}` with the reasons of the
 * Python `embed_smiles_checked` plus `"too_large"`.
 * @param {string} smiles
 * @param {number} num_confs
 * @param {number} max_iterations
 * @param {number} random_seed
 * @returns {string}
 */
export function embed_smiles_checked_json(smiles, num_confs, max_iterations, random_seed) {
    let deferred5_0;
    let deferred5_1;
    try {
        const val2 = +num_confs;
        const val3 = +max_iterations;
        const val4 = +random_seed;
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.embed_smiles_checked_json(ptr0, len0, val2, val3, val4);
        deferred5_0 = ret[0];
        deferred5_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred5_0, deferred5_1, 1);
    }
}

/**
 * Enumerate a combinatorial library from a SMIRKS template and two fragment sets.
 *
 * Generates all products by combining every scaffold with every building block.
 * Input format: `scaffolds_smiles` and `building_blocks_smiles` are pipe-delimited
 * SMILES strings (e.g., `"c1ccccc1|Cc1ccccc1"`).
 *
 * Returns JSON array of product SMILES strings.
 * Example: `enumerate_library_2way("[C:1][Cl].[C:2][NH2]>>[C:1]N[C:2]", "c1ccccc1|Cc1ccccc1", "NCc1ccccc1|NCC")`
 * @param {string} template
 * @param {string} scaffolds_smiles
 * @param {string} building_blocks_smiles
 * @returns {string}
 */
export function enumerate_library_2way(template, scaffolds_smiles, building_blocks_smiles) {
    let deferred5_0;
    let deferred5_1;
    try {
        let ptr0, len0, ptr1, len1, ptr2, len2;
        try {
            ptr0 = passStringToWasm0(template, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(scaffolds_smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passStringToWasm0(building_blocks_smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.enumerate_library_2way(ptr0, len0, ptr1, len1, ptr2, len2);
        var ptr4 = ret[0];
        var len4 = ret[1];
        if (ret[3]) {
            ptr4 = 0; len4 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred5_0 = ptr4;
        deferred5_1 = len4;
        return getStringFromWasm0(ptr4, len4);
    } finally {
        wasm.__wbindgen_free(deferred5_0, deferred5_1, 1);
    }
}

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
 * @param {MolHandle} mol
 * @returns {string}
 */
export function enumerate_stereo_isomers_json(mol) {
    let deferred2_0;
    let deferred2_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.enumerate_stereo_isomers_json(mol.__wbg_ptr);
        var ptr1 = ret[0];
        var len1 = ret[1];
        if (ret[3]) {
            ptr1 = 0; len1 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred2_0 = ptr1;
        deferred2_1 = len1;
        return getStringFromWasm0(ptr1, len1);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * All enumerated tautomers of `mol` as a JSON array of canonical SMILES strings.
 *
 * Example return value: `["Oc1cccc2ccccc12","O=C1C=CC=Cc2ccccc21"]`
 * @param {MolHandle} mol
 * @returns {string}
 */
export function enumerate_tautomers_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.enumerate_tautomers_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Compute ERG-style 315-element float histogram fingerprint.
 * Returns JSON: {"len":315,"values":[f64,...]} or {"error":"..."}.
 * Format: 21 pharmacophore-feature-pair × 15 distance bins with Gaussian fuzzing.
 * See `chematic_fp::erg_vec` for details.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function erg_vec_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.erg_vec_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Per-atom EState values as a JSON array of f64.
 *
 * Indices match `mol.atoms()` order.  Hydrogen atoms get 0.0.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function estate_indices_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.estate_indices_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Return a NUBASE2020 ground-state mass as JSON, or JSON null when absent.
 * @param {number} atomic_number
 * @param {number} mass_number
 * @returns {string}
 */
export function evaluated_nuclide_mass_json(atomic_number, mass_number) {
    let deferred2_0;
    let deferred2_1;
    try {
        const ret = wasm.evaluated_nuclide_mass_json(atomic_number, mass_number);
        var ptr1 = ret[0];
        var len1 = ret[1];
        if (ret[3]) {
            ptr1 = 0; len1 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred2_0 = ptr1;
        deferred2_1 = len1;
        return getStringFromWasm0(ptr1, len1);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Decode an RDKit atom code as stable JSON.
 *
 * Returns `{"symbol":"C","branchCount":3,"piElectronCount":1}`.
 * @param {number} code
 * @returns {string}
 */
export function explain_rdkit_atom_code_json(code) {
    let deferred1_0;
    let deferred1_1;
    try {
        const ret = wasm.explain_rdkit_atom_code_json(code);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Decode a decimal legacy RDKit torsion code as stable JSON.
 * @param {string} code_decimal
 * @param {number} size
 * @returns {string}
 */
export function explain_rdkit_topological_torsion_code_json(code_decimal, size) {
    let deferred4_0;
    let deferred4_1;
    try {
        const val2 = +size;
        const ptr0 = passStringToWasm0(code_decimal, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.explain_rdkit_topological_torsion_code_json(ptr0, len0, val2);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Explain why `smarts` does or does not match `mol`, as JSON (the same
 * document as Python `Mol.explain_substructure(...).to_json()` and the CLI
 * `substructure --explain` `explanation` object).
 *
 * `config_json` takes `useChirality`, `useIsotopes`,
 * `maxRelaxedConditions` (1-3), `maxAttempts` (at most 4096) and
 * `visitBudget` (at most 1,000,000 per search); pass `"{}"` for defaults.
 * @param {string} smarts
 * @param {MolHandle} mol
 * @param {string} config_json
 * @returns {string}
 */
export function explain_substructure_json(smarts, mol, config_json) {
    let deferred4_0;
    let deferred4_1;
    try {
        _assertClass(mol, MolHandle);
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(smarts, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(config_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.explain_substructure_json(ptr0, len0, mol.__wbg_ptr, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * SVG of `mol` for [`explain_substructure_json`]: atoms and bonds where a
 * dropped condition failed are red, the rest of the embedding green, with
 * atom indices shown.
 * @param {string} smarts
 * @param {MolHandle} mol
 * @param {string} config_json
 * @returns {string}
 */
export function explain_substructure_svg(smarts, mol, config_json) {
    let deferred4_0;
    let deferred4_1;
    try {
        _assertClass(mol, MolHandle);
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(smarts, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(config_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.explain_substructure_svg(ptr0, len0, mol.__wbg_ptr, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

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
 * @param {string} text
 * @returns {string}
 */
export function extxyz_frame_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.extxyz_frame_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Return one deterministic, resumable Extended-XYZ batch as a JSON manifest.
 * Stopping before requesting the next offset is the cancellation boundary.
 * @param {string} text
 * @param {number} offset
 * @param {number} batch_size
 * @returns {string}
 */
export function extxyz_frames_batch_json(text, offset, batch_size) {
    let deferred5_0;
    let deferred5_1;
    try {
        const val2 = +offset;
        const val3 = +batch_size;
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.extxyz_frames_batch_json(ptr0, len0, val2, val3);
        var ptr4 = ret[0];
        var len4 = ret[1];
        if (ret[3]) {
            ptr4 = 0; len4 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred5_0 = ptr4;
        deferred5_1 = len4;
        return getStringFromWasm0(ptr4, len4);
    } finally {
        wasm.__wbindgen_free(deferred5_0, deferred5_1, 1);
    }
}

/**
 * FCFP4 (pharmacophore, radius-2) fingerprint as a bit-packed byte vector (256 bytes).
 * @param {MolHandle} mol
 * @returns {Uint8Array}
 */
export function fcfp4_bitvec(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.fcfp4_bitvec(mol.__wbg_ptr);
    var v1 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
    return v1;
}

/**
 * FCFP6 (pharmacophore, radius-3) fingerprint as a bit-packed byte vector (256 bytes).
 * @param {MolHandle} mol
 * @returns {Uint8Array}
 */
export function fcfp6_bitvec(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.fcfp6_bitvec(mol.__wbg_ptr);
    var v1 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
    return v1;
}

/**
 * Atomic numbers and Angstrom positions of a formatted checkpoint as JSON
 * `{"atomic_numbers": [...], "positions": [[x, y, z], ...]}`.
 * @param {string} text
 * @returns {string}
 */
export function fchk_geometry_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.fchk_geometry_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * `BRICS.FindBRICSBonds`: JSON `[[a, b, "label_a", "label_b"], ...]` in RDKit's order.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function find_brics_bonds_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.find_brics_bonds_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Analyze a reaction SMILES and return the reaction center as JSON.
 *
 * JSON schema: `{ broken: [[a1,a2],...], formed: [[a1,a2],...], changed: [a,...] }`
 * where atom indices are 0-based within the first reactant molecule.
 * Returns an error string prefixed with `"error:"` on failure.
 * @param {string} reaction_smiles
 * @returns {string}
 */
export function find_reaction_center_json(reaction_smiles) {
    let deferred2_0;
    let deferred2_1;
    try {
        const ptr0 = passStringToWasm0(reaction_smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.find_reaction_center_json(ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Compute RDKit's fragment Parent and return a status-shaped JSON result.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function fragment_parent_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.fragment_parent_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Strict Gasteiger charges in atom order, refusing missing parameters or
 * non-finite values instead of using the permissive zero-parameter fallback.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function gasteiger_charges_checked_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.gasteiger_charges_checked_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Gasteiger-Marsili PEOE partial charges as a JSON array of f64.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function gasteiger_charges_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.gasteiger_charges_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Generate 3D coordinates as raw JSON array [[x,y,z], ...].
 *
 * RDKit-compatible ETKDG (seed 42), the same as `generate_3d_etkdg_coords_json`:
 * the coordinates have the stereo of the molecule. DREIDING-minimised
 * coordinates are returned when embedding fails.
 *
 * Unlike `generate_3d_pdb`, this returns coordinates that can be passed
 * to descriptor functions like `whim_descriptors_json` or `shape_descriptors_json`.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function generate_3d_coords_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.generate_3d_coords_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Rough 3D coordinates from rule-based placement and DREIDING minimization
 * (`generate_3d_coords_json` up to 1.4). Faster, but the stereo may be wrong.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function generate_3d_dreiding_coords_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.generate_3d_dreiding_coords_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Generate 3D coordinates using ETKDG as raw JSON array [[x,y,z], ...].
 * @param {MolHandle} mol
 * @returns {string}
 */
export function generate_3d_etkdg_coords_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.generate_3d_etkdg_coords_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Generate 3D coordinates using ETKDG and minimize with DREIDING force field.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function generate_3d_etkdg_minimized_pdb(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.generate_3d_etkdg_minimized_pdb(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Generate 3D coordinates with RDKit-compatible ETKDG (seed 42) and return a PDB block.
 * Falls back to DREIDING-minimised coordinates when embedding fails.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function generate_3d_etkdg_pdb(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.generate_3d_etkdg_pdb(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * `generate_3d_etkdg_coords_json` with the method used:
 * `{"coords":[...],"method":"etkdg"|"dreiding","etkdg_error":...}`.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function generate_3d_etkdg_report_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.generate_3d_etkdg_report_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Generate 3D coordinates from SMILES (raw distance geometry, no minimization).
 * Returns PDB format string with atoms positioned in 3D space.
 *
 * # Example (JS)
 * ```javascript
 * const pdbStr = module.generate_3d_from_smiles("c1ccccc1");
 * console.log(pdbStr);  // PDB file content
 * ```
 * @param {string} smiles
 * @returns {string}
 */
export function generate_3d_from_smiles(smiles) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.generate_3d_from_smiles(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Generate energy-minimized 3D coordinates and return a PDB string.
 *
 * Runs distance-geometry placement followed by gradient-descent force-field
 * minimization. Faster than `generate_3d_pdb`, but the stereo may be wrong;
 * the force field is approximate (not MMFF94/UFF).
 * @param {MolHandle} mol
 * @returns {string}
 */
export function generate_3d_minimized_pdb(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.generate_3d_minimized_pdb(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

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
 * @param {string} smiles
 * @returns {string}
 */
export function generate_3d_optimized_pdb(smiles) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.generate_3d_optimized_pdb(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Generate 3D coordinates for the molecule and return a PDB string.
 *
 * RDKit-compatible ETKDG (seed 42), the same as `generate_3d_etkdg_pdb`: the
 * coordinates have the stereo of the molecule. DREIDING-minimised coordinates
 * are returned when embedding fails.
 * Returns heavy-atom PDB (HETATM records, no explicit H).
 * @param {MolHandle} mol
 * @returns {string}
 */
export function generate_3d_pdb(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.generate_3d_pdb(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Generic (atom-type-erased) Murcko scaffold of `mol`.
 *
 * All atoms become carbon and all bonds become single bonds, giving the pure
 * graph topology of the scaffold.
 * @param {MolHandle} mol
 * @returns {MolHandle}
 */
export function generic_murcko_scaffold(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.generic_murcko_scaffold(mol.__wbg_ptr);
    return MolHandle.__wrap(ret);
}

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
 * @param {MolHandle} mol
 * @param {number} idx
 * @returns {string}
 */
export function get_atom_info(mol, idx) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.get_atom_info(mol.__wbg_ptr, idx);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Measure angle i-j-k in degrees from caller-supplied coordinates.
 * @param {MolHandle} mol
 * @param {string} coords_json
 * @param {number} i
 * @param {number} j
 * @param {number} k
 * @returns {number}
 */
export function get_bond_angle_from_coords_json(mol, coords_json, i, j, k) {
    _assertClass(mol, MolHandle);
    const val2 = +i;
    const val3 = +j;
    const val4 = +k;
    const ptr0 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.get_bond_angle_from_coords_json(mol.__wbg_ptr, ptr0, len0, val2, val3, val4);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return ret[0];
}

/**
 * Return bond information as a JSON object, looked up by the two bonded atom indices.
 *
 * Useful when you know the atom indices from SMARTS matching or `data-atom-idx` SVG
 * attributes but not the bond index.  Returns `"null"` if no bond exists between them.
 *
 * Fields: same as `get_bond_info` plus `bondIdx` (u32).
 * @param {MolHandle} mol
 * @param {number} atom1
 * @param {number} atom2
 * @returns {string}
 */
export function get_bond_between(mol, atom1, atom2) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.get_bond_between(mol.__wbg_ptr, atom1, atom2);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Return bond information as a JSON object, looked up by bond index.
 *
 * `idx` is the 0-based bond index (order matches `mol.bonds()` iteration).
 * Returns `"null"` if `idx` is out of range.
 *
 * Fields: `bondOrder` (1.0/1.5/2.0/3.0), `isAromatic` (bool),
 * `isInRing` (bool), `atomFrom` (u32), `atomTo` (u32).
 * @param {MolHandle} mol
 * @param {number} idx
 * @returns {string}
 */
export function get_bond_info(mol, idx) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.get_bond_info(mol.__wbg_ptr, idx);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Measure a bond length from caller-supplied coordinates.
 *
 * `coords_json` is `[[x,y,z], ...]` in molecule atom order. Unlike the
 * legacy SMILES convenience function, this does not generate a new
 * conformer, so callers can measure an imported or previously edited one.
 * @param {MolHandle} mol
 * @param {string} coords_json
 * @param {number} i
 * @param {number} j
 * @returns {number}
 */
export function get_bond_length_from_coords_json(mol, coords_json, i, j) {
    _assertClass(mol, MolHandle);
    const val2 = +i;
    const val3 = +j;
    const ptr0 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.get_bond_length_from_coords_json(mol.__wbg_ptr, ptr0, len0, val2, val3);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return ret[0];
}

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
 * @param {string} smiles
 * @param {number} a
 * @param {number} b
 * @returns {number}
 */
export function get_bond_length_json(smiles, a, b) {
    const val2 = +a;
    const val3 = +b;
    const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.get_bond_length_json(ptr0, len0, val2, val3);
    return ret;
}

/**
 * All scalar molecular descriptors as a single JSON object.
 *
 * Keys use camelCase and match the individual `MolHandle` method names.
 * Drug-likeness rule outcomes are included as boolean fields.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function get_descriptors_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.get_descriptors_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Measure dihedral i-j-k-l in degrees from caller-supplied coordinates.
 * @param {MolHandle} mol
 * @param {string} coords_json
 * @param {number} i
 * @param {number} j
 * @param {number} k
 * @param {number} l
 * @returns {number}
 */
export function get_dihedral_from_coords_json(mol, coords_json, i, j, k, l) {
    _assertClass(mol, MolHandle);
    const val2 = +i;
    const val3 = +j;
    const val4 = +k;
    const val5 = +l;
    const ptr0 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.get_dihedral_from_coords_json(mol.__wbg_ptr, ptr0, len0, val2, val3, val4, val5);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return ret[0];
}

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
 * @param {string} smiles
 * @param {number} a
 * @param {number} b
 * @param {number} c
 * @param {number} d
 * @returns {any}
 */
export function get_dihedral_json(smiles, a, b, c, d) {
    const val2 = +a;
    const val3 = +b;
    const val4 = +c;
    const val5 = +d;
    const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.get_dihedral_json(ptr0, len0, val2, val3, val4, val5);
    return ret;
}

/**
 * RDKit-compatibility descriptor profile as JSON.
 *
 * This is deliberately separate from [`get_descriptors_json`]: the latter is
 * the historical native profile, while this profile uses the opt-in RDKit
 * molecular-weight, HBA, and aromatic-ring implementations.  Keeping the
 * boundary explicit prevents a compatibility correction from silently
 * changing the browser's native descriptor contract.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function get_rdkit_descriptors_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.get_rdkit_descriptors_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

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
 * @param {MolHandle} mol
 * @returns {string}
 */
export function getaway_descriptors_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.getaway_descriptors_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Explicit checked binary64 Angstrom positions; raw parse/write is independent.
 * @param {string} text
 * @returns {string}
 */
export function gromos96_geometry_angstrom_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.gromos96_geometry_angstrom_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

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
 * @param {MolHandle} mol
 * @param {number} dim
 * @param {number} radius
 * @param {bigint} seed
 * @returns {string}
 */
export function hdf_json(mol, dim, radius, seed) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.hdf_json(mol.__wbg_ptr, dim, radius, seed);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Identify functional groups. Returns a JSON array of objects:
 * `[{"atoms":[0,2,3],"type":"C,N,O"}, …]`
 * @param {MolHandle} mol
 * @returns {string}
 */
export function identify_functional_groups(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.identify_functional_groups(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * @deprecated Not standard InChI. Use `standard_inchi_from_smiles` for database
 * lookup, or `approximate_inchi_from_smiles` for the same value under its new name.
 * @param {string} smiles
 * @returns {string}
 */
export function inchi_from_smiles(smiles) {
    let deferred2_0;
    let deferred2_1;
    try {
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.inchi_from_smiles(ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * @deprecated Not standard InChI. Use `standard_inchikey_from_smiles` for database
 * lookup, or `approximate_inchikey_from_smiles` for the same value under its new name.
 * @param {string} smiles
 * @returns {string}
 */
export function inchikey_from_smiles(smiles) {
    let deferred2_0;
    let deferred2_1;
    try {
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.inchikey_from_smiles(ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Invert a tetrahedral stereocenter and synchronize incident U/D wedge bonds.
 *
 * Recorded chirality is inverted even without a wedge; when a wedge/hash is
 * present its depiction marker is inverted too.
 * Returns error if atom_idx is invalid.
 * @param {MolHandle} mol
 * @param {number} atom_idx
 * @returns {MolHandle}
 */
export function invert_stereocenter_at(mol, atom_idx) {
    _assertClass(mol, MolHandle);
    const ret = wasm.invert_stereocenter_at(mol.__wbg_ptr, atom_idx);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Returns `true` if the SMILES string can be parsed without error.
 * @param {string} s
 * @returns {boolean}
 */
export function is_valid_smiles(s) {
    const ptr0 = passStringToWasm0(s, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.is_valid_smiles(ptr0, len0);
    return ret !== 0;
}

/**
 * Return a JSON array of `[mass_number, mass_da, natural_abundance]` tuples.
 * Abundance is a fraction or null if no positive value is reported. Null does
 * not imply instability. Half-lives and stability are not included.
 * @param {number} atomic_number
 * @returns {string}
 */
export function isotope_catalog_json(atomic_number) {
    let deferred2_0;
    let deferred2_1;
    try {
        const ret = wasm.isotope_catalog_json(atomic_number);
        var ptr1 = ret[0];
        var len1 = ret[1];
        if (ret[3]) {
            ptr1 = 0; len1 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred2_0 = ptr1;
        deferred2_1 = len1;
        return getStringFromWasm0(ptr1, len1);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Compute the isotope Parent and return a status-shaped JSON result.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function isotope_parent_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.isotope_parent_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Replace only ar bond tokens in a bounded neutral aromatic MOL2 record.
 * Retains atom types and every other source byte; errors throw, no partial text.
 * @param {string} text
 * @returns {string}
 */
export function kekulize_mol2_record(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.kekulize_mol2_record(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Per-atom Labute approximate surface area contributions as a JSON array of f64.
 *
 * Non-finite values (single-atom molecules etc.) are emitted as JSON `null`.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function labute_asa_per_atom_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.labute_asa_per_atom_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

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
 * @param {string} text
 * @param {string} atom_style
 * @returns {string}
 */
export function lammps_data_to_json(text, atom_style) {
    let deferred4_0;
    let deferred4_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(atom_style, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.lammps_data_to_json(ptr0, len0, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Like [`lammps_dump_cartesian_positions_json`], but returns a flat
 * `Float64Array` (`[x0,y0,z0,x1,y1,z1,...]`, 3 values per atom) instead
 * of a JSON `[[x,y,z],...]` array.
 *
 * **Behavioral difference from the JSON sibling**: when the frame has no
 * recognized coordinate columns, [`lammps_dump_cartesian_positions_json`]
 * returns JSON `null`; a `Float64Array` has no `null`, so this function
 * returns `Err` instead, with a message naming the columns it looked for.
 * @param {string} frame_json
 * @returns {Float64Array}
 */
export function lammps_dump_cartesian_positions_f64(frame_json) {
    const ptr0 = passStringToWasm0(frame_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.lammps_dump_cartesian_positions_f64(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return takeFromExternrefTable0(ret[0]);
}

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
 * @param {string} frame_json
 * @returns {string}
 */
export function lammps_dump_cartesian_positions_json(frame_json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(frame_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.lammps_dump_cartesian_positions_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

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
 * @param {string} text
 * @returns {string}
 */
export function lammps_dump_frame_to_json_str(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.lammps_dump_frame_to_json_str(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Flattens a LAMMPS dump frame's `rows` (JSON shape
 * [`lammps_dump_frame_to_json_str`] returns) into a single flat
 * `Float64Array`, row-major (atom 0's `column_names.len()` values, then
 * atom 1's, ...). The caller already has `column_names` from
 * [`lammps_dump_frame_to_json_str`] and can compute the row length
 * itself (`column_names.length`); no separate row-length accessor is
 * provided here.
 * @param {string} frame_json
 * @returns {Float64Array}
 */
export function lammps_dump_rows_f64(frame_json) {
    const ptr0 = passStringToWasm0(frame_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.lammps_dump_rows_f64(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return takeFromExternrefTable0(ret[0]);
}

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
 * @param {string} text
 * @returns {string}
 */
export function lammps_trajectory_to_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.lammps_trajectory_to_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Return the largest fragment of `mol` (salt/solvent stripping).
 *
 * For single-component molecules returns a copy of the same molecule.
 * @param {MolHandle} mol
 * @returns {MolHandle}
 */
export function largest_fragment(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.largest_fragment(mol.__wbg_ptr);
    return MolHandle.__wrap(ret);
}

/**
 * Per-atom Crippen LogP contributions as a JSON array of f64.
 *
 * Index `i` corresponds to atom `i` in `mol.atoms()` order.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function logp_per_atom_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.logp_per_atom_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Explicit checked binary64 Angstrom positions; raw parse/write is independent.
 * @param {string} text
 * @returns {string}
 */
export function lpmd_positions_angstrom_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.lpmd_positions_angstrom_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * MACCS 166-bit structural keys fingerprint as a byte array (21 bytes, LSB-first).
 *
 * Bit `i` (0-indexed) corresponds to MACCS key `i+1`.
 * @param {MolHandle} mol
 * @returns {Uint8Array}
 */
export function maccs_bitvec(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.maccs_bitvec(mol.__wbg_ptr);
    var v1 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
    return v1;
}

/**
 * Find all SMARTS matches in a molecule given only SMILES strings.
 *
 * Convenience wrapper around `smarts_match_atoms` that accepts raw SMILES
 * instead of a `MolHandle`.  Returns the same JSON format: `[[0,1],[3,4]]`.
 * Returns a JS error on SMILES or SMARTS parse failure.
 * @param {string} smiles
 * @param {string} smarts
 * @returns {string}
 */
export function match_smarts_smiles(smiles, smarts) {
    let deferred4_0;
    let deferred4_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(smarts, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.match_smarts_smiles(ptr0, len0, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Select `n` maximally-diverse molecules (MaxMin algorithm, ECFP4 Tanimoto).
 *
 * `smiles_json` — a JSON array of SMILES strings, e.g. `["CC","c1ccccc1","CCO"]`.
 * Returns a JSON array of 0-based indices into the input array.
 * Returns a JS error if any SMILES fails to parse (indices would otherwise shift).
 * @param {string} smiles_json
 * @param {number} n
 * @returns {string}
 */
export function maxmin_picks_ecfp4_json(smiles_json, n) {
    let deferred4_0;
    let deferred4_1;
    try {
        const val2 = +n;
        const ptr0 = passStringToWasm0(smiles_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.maxmin_picks_ecfp4_json(ptr0, len0, val2);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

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
 * @param {string} smiles_json
 * @param {string} config_json
 * @returns {string}
 */
export function mcs_smarts_json_with_config(smiles_json, config_json) {
    let deferred4_0;
    let deferred4_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(smiles_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(config_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.mcs_smarts_json_with_config(ptr0, len0, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Maximum Common Substructure of a set of molecules, returned as a canonical SMILES string.
 * Uses RDKit `FindMCS` defaults (`CompareOrder` bonds, bond-first).
 *
 * `smiles_json` — a JSON array of at least 2 SMILES strings.
 * Returns the MCS SMILES, or `"null"` when no common substructure was found.
 * Returns a JS error on SMILES parse failure.
 * @param {string} smiles_json
 * @returns {string}
 */
export function mcs_smiles_json(smiles_json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(smiles_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.mcs_smiles_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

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
 * @param {string} smiles_json
 * @param {string} config_json
 * @returns {string}
 */
export function mcs_smiles_json_with_config(smiles_json, config_json) {
    let deferred4_0;
    let deferred4_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(smiles_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(config_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.mcs_smiles_json_with_config(ptr0, len0, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * MCS with ring-awareness constraints.
 *
 * `smiles_json` — JSON array of at least 2 SMILES strings.
 * `ring_matches_ring_only` — ring atoms may only match ring atoms.
 * `complete_rings_only` — partial ring inclusion is removed from the result.
 * Returns the MCS SMILES, or `"null"` when no common substructure was found.
 * @param {string} smiles_json
 * @param {boolean} ring_matches_ring_only
 * @param {boolean} complete_rings_only
 * @returns {string}
 */
export function mcs_smiles_json_with_ring_config(smiles_json, ring_matches_ring_only, complete_rings_only) {
    let deferred5_0;
    let deferred5_1;
    try {
        const val2 = +ring_matches_ring_only;
        const val3 = +complete_rings_only;
        const ptr0 = passStringToWasm0(smiles_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.mcs_smiles_json_with_ring_config(ptr0, len0, val2, val3);
        var ptr4 = ret[0];
        var len4 = ret[1];
        if (ret[3]) {
            ptr4 = 0; len4 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred5_0 = ptr4;
        deferred5_1 = len4;
        return getStringFromWasm0(ptr4, len4);
    } finally {
        wasm.__wbindgen_free(deferred5_0, deferred5_1, 1);
    }
}

/**
 * MinHash fingerprint (128 hashes) as JSON.
 *
 * Returns `{"num_hashes":128,"hashes":[u64,...]}`.
 * Use `tanimoto_mhfp_smiles` for direct SMILES-to-SMILES similarity.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function mhfp_hashes_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.mhfp_hashes_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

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
 * @param {MolHandle} mol
 * @returns {string}
 */
export function minimize_dreiding_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.minimize_dreiding_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Minimize geometry using MMFF94 steepest descent (Halgren 1996 full parameters).
 * Generates 3D coords internally if needed.
 * Returns JSON: {"energy":E,"rmsd":R,"converged":true,"iterations":N} or {"error":"..."}.
 * @param {MolHandle} mol
 * @param {number} max_iter
 * @returns {string}
 */
export function minimize_mmff94_json(mol, max_iter) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.minimize_mmff94_json(mol.__wbg_ptr, max_iter);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Minimize geometry using MMFF94 L-BFGS (faster convergence than steepest descent).
 * Returns JSON: {"energy":E,"rmsd":R,"converged":true,"iterations":N} or {"error":"..."}.
 * @param {MolHandle} mol
 * @param {number} max_iter
 * @returns {string}
 */
export function minimize_mmff94_lbfgs_json(mol, max_iter) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.minimize_mmff94_lbfgs_json(mol.__wbg_ptr, max_iter);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * MMFF94 optimization that says whether it worked.
 *
 * Returns `{"status":"...","coords":[...],"energy":E|null,"detail":...,
 * "implicit_hydrogens":bool}` with the statuses of the Python
 * `Mol.minimize_mmff94_report`, or `{"ok":false,...}` for unreadable input.
 * @param {MolHandle} mol
 * @param {string} coords_json
 * @param {number} max_iterations
 * @returns {string}
 */
export function minimize_mmff94_report_json(mol, coords_json, max_iterations) {
    let deferred3_0;
    let deferred3_1;
    try {
        _assertClass(mol, MolHandle);
        const val2 = +max_iterations;
        const ptr0 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.minimize_mmff94_report_json(mol.__wbg_ptr, ptr0, len0, val2);
        deferred3_0 = ret[0];
        deferred3_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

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
 * @param {string} smiles
 * @param {string} coords_json
 * @param {number} max_iter
 * @returns {string}
 */
export function minimize_uff_json(smiles, coords_json, max_iter) {
    let deferred4_0;
    let deferred4_1;
    try {
        const val3 = +max_iter;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.minimize_uff_json(ptr0, len0, ptr1, len1, val3);
        deferred4_0 = ret[0];
        deferred4_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Cartesian coordinates from an mmCIF file, in the SAME atom order
 * [`mol_from_mmcif`] returns topology for. Returns JSON `[[x,y,z],...]`
 * (Å).
 * @param {string} text
 * @returns {string}
 */
export function mmcif_coords_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.mmcif_coords_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Parse an mmCIF file and return every `_atom_site` field (occupancy,
 * B-factor, chain/residue bookkeeping, formal charge, model number, ...),
 * the unit cell, space group, and any loop column this reader saw but
 * does not model, as JSON: `{"atoms":[{...}],"cell":{...}|null,
 * "space_group":"..."|null,"unhandled_columns":[...]}`. See
 * [`chematic_mol::MmcifAtomRecord`]'s doc comment for each atom field's
 * exact source column and defaulting rule.
 * @param {string} text
 * @returns {string}
 */
export function mmcif_to_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.mmcif_to_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Checked legacy MMFF94 charges.
 *
 * Returns `{"charges":[...]}` or a typed `{"error":"unsupported_element",...}`
 * object instead of silently returning zeros for an unparameterized atom.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function mmff94_charges_checked_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.mmff94_charges_checked_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * MMFF94 partial charges (BCI table, ±0.1e accuracy) as a JSON array of f64.
 *
 * Uses Bond Charge Increment (BCI) model (Halgren 1996) for 25 common bond types.
 * Returns `[q0, q1, ..., qN]` — one value per heavy atom.
 * Total charge equals the sum of formal charges (charge conserved).
 * @param {MolHandle} mol
 * @returns {string}
 */
export function mmff94_charges_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.mmff94_charges_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Compute MMFF94-style atom-typed partial charges (improved over element-pair BCI).
 * Returns JSON: {"charges":[f64,...]} or {"error":"..."}.
 * Uses atom-type classification (Csp3/Ccarbonyl/Ohydroxyl/Oester/Nar/NarH etc.)
 * for better accuracy (~±0.02e) vs element-pair BCI (~±0.05e).
 * @param {MolHandle} mol
 * @returns {string}
 */
export function mmff94_charges_typed_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.mmff94_charges_typed_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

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
 * @param {MolHandle} mol
 * @param {string} coords_json
 * @returns {string}
 */
export function mmff94_energy_breakdown_from_coords_json(mol, coords_json) {
    let deferred2_0;
    let deferred2_1;
    try {
        _assertClass(mol, MolHandle);
        const ptr0 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.mmff94_energy_breakdown_from_coords_json(mol.__wbg_ptr, ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * [`mmff94_energy_breakdown_from_coords_json`] with
 * `ignore_interfrag_interactions`: `true` leaves out van der Waals and
 * electrostatic pairs between disconnected fragments, as RDKit's
 * `MMFFGetMoleculeForceField` does by default.
 * @param {MolHandle} mol
 * @param {string} coords_json
 * @param {boolean} ignore_interfrag_interactions
 * @returns {string}
 */
export function mmff94_energy_breakdown_from_coords_json_with_options(mol, coords_json, ignore_interfrag_interactions) {
    let deferred3_0;
    let deferred3_1;
    try {
        _assertClass(mol, MolHandle);
        const val2 = +ignore_interfrag_interactions;
        const ptr0 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.mmff94_energy_breakdown_from_coords_json_with_options(mol.__wbg_ptr, ptr0, len0, val2);
        deferred3_0 = ret[0];
        deferred3_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Computes energy on an internally generated conformer.
 * `MolHandle` stores topology only; coordinates previously read from PDB/XYZ
 * are not used by this function.
 * Use [`mmff94_energy_breakdown_from_coords_json`] for explicit coordinates.
 *
 * Returns JSON: {"bond":B,"angle":A,"torsion":T,"vdw":V,"elec":E,"total":X} or {"error":"..."}.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function mmff94_energy_breakdown_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.mmff94_energy_breakdown_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Compute MMFF94 partial charges using numeric atom types (Halgren 1996 eq. 15).
 * Returns JSON: {"charges":[-0.28,0.15,...]} or {"error":"..."}.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function mmff94_partial_charges_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.mmff94_partial_charges_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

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
 * @param {string} smiles_json
 * @returns {string}
 */
export function mmp_pairs_json(smiles_json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(smiles_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.mmp_pairs_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Parse a Tripos MOL2 string and return SMILES.
 *
 * Returns `"error:<msg>"` on failure.
 * @param {string} mol2_str
 * @returns {string}
 */
export function mol2_to_smiles(mol2_str) {
    let deferred2_0;
    let deferred2_1;
    try {
        const ptr0 = passStringToWasm0(mol2_str, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.mol2_to_smiles(ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Parse a MOL V2000 string and return 2D coordinates as a JSON array.
 *
 * Returns `[[x0,y0],[x1,y1],...]` in atom-insertion order.
 * Coordinates are in Ångström as stored in the MOL file.
 * @param {string} mol_block
 * @returns {string}
 */
export function mol_block_coords_json(mol_block) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(mol_block, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.mol_block_coords_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Serialize a SMILES string directly to a MOL V2000 block with 2D coordinates.
 *
 * Returns a JS error on SMILES parse failure.
 * @param {string} smiles
 * @returns {string}
 */
export function mol_block_from_smiles(smiles) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.mol_block_from_smiles(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Rejected wedge/hash stereocenters for a MOL V2000 block, as JSON.
 *
 * Companion to [`mol_from_sdf_block`]/[`mol_block_coords_json`] -- returns
 * `[{"atom_idx":N,"reason":"..."}]`, empty unless a wedge/hash bond was
 * present at some center and got rejected. See
 * `crates/chematic-py/src/formats.rs`'s `from_mol_block_with_diagnostics`
 * for the reason vocabulary (kept identical across bindings).
 * @param {string} mol_block
 * @returns {string}
 */
export function mol_block_stereo_diagnostics_json(mol_block) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(mol_block, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.mol_block_stereo_diagnostics_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * The stereo [`to_mol_block`] does not carry, as JSON:
 * `{"centres": [atom...], "double_bonds": [bond...],
 * "non_tetrahedral_centres": [atom...], "stereo_groups_dropped": bool}`.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function mol_block_stereo_loss_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.mol_block_stereo_loss_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Project explicit CCD topology. Unassigned stereo annotations require
 * explicit loss consent; coordinates remain in parse_ccd_json's record.
 * @param {string} text
 * @param {boolean} allow_stereo_loss
 * @returns {MolHandle}
 */
export function mol_from_ccd(text, allow_stereo_loss) {
    const val2 = +allow_stereo_loss;
    const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.mol_from_ccd(ptr0, len0, val2);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Only the first molecular fragment in the document is returned.
 * Returns a JS error if the document cannot be parsed.
 * @param {string} cdxml
 * @returns {MolHandle}
 */
export function mol_from_cdxml(cdxml) {
    const ptr0 = passStringToWasm0(cdxml, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.mol_from_cdxml(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Read the first CDXML fragment, optionally inferring Bold/Hash stereo.
 * Non-directional displays are heuristic: ambiguous or degenerate drawings
 * remain unassigned. `false` has the same behavior as `mol_from_cdxml`.
 * @param {string} cdxml
 * @param {boolean} infer_nondirectional_stereo
 * @returns {MolHandle}
 */
export function mol_from_cdxml_with_options(cdxml, infer_nondirectional_stereo) {
    const val2 = +infer_nondirectional_stereo;
    const ptr0 = passStringToWasm0(cdxml, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.mol_from_cdxml_with_options(ptr0, len0, val2);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Parse a ChemicalJSON (CJSON) string into a `MolHandle`.
 *
 * Coordinates and CJSON-specific metadata are intentionally not retained by
 * this topology handle; use `convert_common_format` when a serialized CJSON
 * round trip is required.
 * @param {string} json
 * @returns {MolHandle}
 */
export function mol_from_cjson(json) {
    const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.mol_from_cjson(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Parse a CML string into a `MolHandle`.
 *
 * Returns a JS error if the CML is invalid (unknown element, bad bond, etc.).
 * @param {string} cml
 * @returns {MolHandle}
 */
export function mol_from_cml(cml) {
    const ptr0 = passStringToWasm0(cml, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.mol_from_cml(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Parse a structurally valid, non-empty CML string into a `MolHandle`.
 *
 * This opt-in strict boundary rejects missing/empty molecules and malformed
 * XML while `mol_from_cml` retains its historical lenient behavior.
 * @param {string} cml
 * @returns {MolHandle}
 */
export function mol_from_cml_strict(cml) {
    const ptr0 = passStringToWasm0(cml, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.mol_from_cml_strict(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Parse a Gaussian Cube file and return a `MolHandle` (topology only --
 * element list, no bonds; Cube carries no bond table). Use
 * [`cube_grid_json`] to recover coordinates, the scalar field, and the
 * grid geometry.
 * @param {string} text
 * @returns {MolHandle}
 */
export function mol_from_cube(text) {
    const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.mol_from_cube(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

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
 * @param {string} text
 * @returns {MolHandle}
 */
export function mol_from_extxyz(text) {
    const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.mol_from_extxyz(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Parse an mmCIF file and return a `MolHandle` (topology only -- element
 * list, no bonds; mmCIF's `_atom_site` category carries no connectivity).
 * Includes every model's atoms if the file has more than one -- use
 * [`mmcif_to_json`] to get each atom's `model_num` for filtering. Use
 * [`mmcif_coords_json`] to recover coordinates in the same atom order.
 * @param {string} text
 * @returns {MolHandle}
 */
export function mol_from_mmcif(text) {
    const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.mol_from_mmcif(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Parse chematic's atom-record MolJSON graph dialect, not oxpig MolJSON.
 * Range/type checks, exact bond orders (4 = quadruple), unique keys/IDs and
 * valid nonduplicate bonds are enforced. Throws on invalid input; source
 * metadata and stereochemistry are outside this graph profile.
 * @param {string} json
 * @returns {MolHandle}
 */
export function mol_from_moljson(json) {
    const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.mol_from_moljson(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Parse an ORCA input file (`.inp`) and return a `MolHandle` (topology
 * only -- element list, no bonds; ORCA input carries no bond table).
 * Returns a JS error unless the file's coordinate block is an embedded
 * `* xyz ... *` block -- `xyzfile`/`gzmtfile`/`int` (Z-matrix) blocks
 * carry no atom list to convert, or none is present at all. Use
 * [`orca_input_coords_json`] to recover coordinates + charge +
 * multiplicity in the same atom order, or [`orca_input_to_json`] for the
 * full input (comments/keywords/blocks/any coordinate-block kind).
 * @param {string} text
 * @returns {MolHandle}
 */
export function mol_from_orca_input(text) {
    const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.mol_from_orca_input(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Parse a PDB file and return a `MolHandle` (topology only; coordinates are
 * discarded -- use [`pdb_coords_json`] to recover them in the SAME atom
 * order, and [`mmff94_energy_breakdown_from_coords_json`] to score them
 * without chematic regenerating a fresh conformer).
 *
 * Uses CONECT records for connectivity if present; otherwise infers bonds from
 * atom distances (the same heuristic as the internal `pdb_to_molecule` function).
 * @param {string} pdb
 * @returns {MolHandle}
 */
export function mol_from_pdb(pdb) {
    const ptr0 = passStringToWasm0(pdb, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.mol_from_pdb(ptr0, len0);
    return MolHandle.__wrap(ret);
}

/**
 * Explicit CONECT graph, without distance-based bonding. Only unmodelled,
 * single-location atoms with explicit element fields are accepted.
 * @param {string} input
 * @param {boolean} allow_extended_targets
 * @returns {MolHandle}
 */
export function mol_from_pdb_conect(input, allow_extended_targets) {
    const val2 = +allow_extended_targets;
    const ptr0 = passStringToWasm0(input, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.mol_from_pdb_conect(ptr0, len0, val2);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Strict PDB parser. Unlike [`mol_from_pdb`], malformed ATOM/HETATM fields
 * return an error instead of producing a partially recovered molecule.
 * @param {string} pdb
 * @returns {MolHandle}
 */
export function mol_from_pdb_strict(pdb) {
    const ptr0 = passStringToWasm0(pdb, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.mol_from_pdb_strict(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Parse an AutoDock PDBQT block into a topology handle.
 *
 * Coordinates and partial charges are discarded; use `pdbqt_atom_data_json`
 * when those arrays are needed. No bonds are inferred. Invalid records
 * return a JS error instead of a partial molecule.
 * @param {string} pdbqt
 * @returns {MolHandle}
 */
export function mol_from_pdbqt(pdbqt) {
    const ptr0 = passStringToWasm0(pdbqt, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.mol_from_pdbqt(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Parse a PQR file and return a `MolHandle` (topology only -- element
 * list inferred per-atom, no bonds; PQR carries no connectivity). Use
 * [`pqr_coords_json`] to recover coordinates in the same atom order.
 * @param {string} text
 * @returns {MolHandle}
 */
export function mol_from_pqr(text) {
    const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.mol_from_pqr(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Parse a QCSchema `qcschema_molecule` JSON document and return a
 * `MolHandle` (topology + `atomic_numbers`-derived isotopes -- no bonds
 * unless the document's optional `connectivity` list is present, in which
 * case those bond orders are mapped onto the nearest
 * [`chematic_core::BondOrder`]). Use [`qcschema_molecule_coords_json`] to
 * recover coordinates (converted Bohr -> Å) plus molecular
 * charge/multiplicity, in the same atom order.
 * @param {string} json
 * @returns {MolHandle}
 */
export function mol_from_qcschema_molecule(json) {
    const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.mol_from_qcschema_molecule(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Parse a MOL V2000 block and return a `MolHandle`.
 *
 * Returns a JS error string on parse failure.
 * @param {string} block
 * @returns {MolHandle}
 */
export function mol_from_sdf_block(block) {
    const ptr0 = passStringToWasm0(block, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.mol_from_sdf_block(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Parse a MOL V3000 block and return a `MolHandle`.
 *
 * Returns a JS error string on parse failure.
 * @param {string} block
 * @returns {MolHandle}
 */
export function mol_from_v3000_block(block) {
    const ptr0 = passStringToWasm0(block, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.mol_from_v3000_block(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Parse an XYZ file and return a `MolHandle` (topology only; coordinates are discarded).
 *
 * Returns a JS error on parse failure, nonfinite coordinates or a nonzero
 * decimal coordinate that rounds to binary64 zero. Literal signed zero and
 * finite subnormals remain valid.
 * @param {string} xyz
 * @returns {MolHandle}
 */
export function mol_from_xyz(xyz) {
    const ptr0 = passStringToWasm0(xyz, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.mol_from_xyz(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Return the index that would be assigned to an atom appended to `mol`.
 * @param {MolHandle} mol
 * @returns {number}
 */
export function mol_next_atom_idx(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.mol_next_atom_idx(mol.__wbg_ptr);
    return ret >>> 0;
}

/**
 * Rejected wedge/hash stereocenters for a MOL V3000 block, as JSON. Same
 * shape as [`mol_block_stereo_diagnostics_json`] but for V3000 input.
 * @param {string} block
 * @returns {string}
 */
export function mol_v3000_stereo_diagnostics_json(block) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(block, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.mol_v3000_stereo_diagnostics_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Return a new `MolHandle` with one atom appended.
 *
 * The second return value is the new atom's index (as a JS number).
 * Use `with_atom_added_idx` to retrieve the index.
 * @param {MolHandle} mol
 * @param {string} element_symbol
 * @returns {MolHandle}
 */
export function mol_with_atom_added(mol, element_symbol) {
    _assertClass(mol, MolHandle);
    const ptr0 = passStringToWasm0(element_symbol, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.mol_with_atom_added(mol.__wbg_ptr, ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Return a new `MolHandle` with the formal charge of atom `idx` changed.
 *
 * Returns a JS error if `idx` is out of range.
 * @param {MolHandle} mol
 * @param {number} idx
 * @param {number} charge
 * @returns {MolHandle}
 */
export function mol_with_atom_charge(mol, idx, charge) {
    _assertClass(mol, MolHandle);
    const ret = wasm.mol_with_atom_charge(mol.__wbg_ptr, idx, charge);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Return a new `MolHandle` with the element of atom `idx` changed.
 *
 * `element_symbol` — periodic-table symbol, e.g. `"N"`, `"O"`, `"Cl"`.
 * Returns a JS error if `idx` is out of range or the symbol is unknown.
 * @param {MolHandle} mol
 * @param {number} idx
 * @param {string} element_symbol
 * @returns {MolHandle}
 */
export function mol_with_atom_element(mol, idx, element_symbol) {
    _assertClass(mol, MolHandle);
    const val2 = +idx;
    const ptr0 = passStringToWasm0(element_symbol, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.mol_with_atom_element(mol.__wbg_ptr, val2, ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Return a molecule with atom `idx` changed to `*`, `R`, or `R<n>`.
 * @param {MolHandle} mol
 * @param {number} idx
 * @param {string} label
 * @returns {MolHandle}
 */
export function mol_with_atom_pseudo_label(mol, idx, label) {
    _assertClass(mol, MolHandle);
    const val2 = +idx;
    const ptr0 = passStringToWasm0(label, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.mol_with_atom_pseudo_label(mol.__wbg_ptr, val2, ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Return a new `MolHandle` with atom `idx` and all its bonds removed.
 *
 * Atom indices above `idx` shift down by 1.  Returns a JS error if `idx`
 * is out of range.
 * @param {MolHandle} mol
 * @param {number} idx
 * @returns {MolHandle}
 */
export function mol_with_atom_removed(mol, idx) {
    _assertClass(mol, MolHandle);
    const ret = wasm.mol_with_atom_removed(mol.__wbg_ptr, idx);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Return a new `MolHandle` with one bond added between `a` and `b`.
 *
 * `order` — 1 = single, 2 = double, 3 = triple.
 * Returns a JS error if the bond already exists or `a == b`.
 * @param {MolHandle} mol
 * @param {number} a
 * @param {number} b
 * @param {number} order
 * @returns {MolHandle}
 */
export function mol_with_bond_added(mol, a, b, order) {
    _assertClass(mol, MolHandle);
    const ret = wasm.mol_with_bond_added(mol.__wbg_ptr, a, b, order);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Return a new `MolHandle` with bond `idx` removed.
 *
 * Atom indices are unchanged; bond indices above `idx` shift down.
 * Returns a JS error if `idx` is out of range.
 * @param {MolHandle} mol
 * @param {number} idx
 * @returns {MolHandle}
 */
export function mol_with_bond_removed(mol, idx) {
    _assertClass(mol, MolHandle);
    const ret = wasm.mol_with_bond_removed(mol.__wbg_ptr, idx);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * @param {string} json
 * @returns {string}
 */
export function molden_from_record_json(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.molden_from_record_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * @param {string} text
 * @returns {string}
 */
export function molden_record_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.molden_record_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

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
 * @param {string} smiles
 * @returns {string}
 */
export function molecule_report_json(smiles) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.molecule_report_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a Molpro XYZ geometry from a JSON array of atoms; no electronic state is inferred.
 * @param {string} text
 * @returns {string}
 */
export function molpro_geometry_from_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.molpro_geometry_from_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Concrete CDX/CDXML fragment handles, in source fragment order.
 * @param {Uint8Array | number[]} data
 * @param {string} format
 * @param {boolean} allow_metadata_loss
 * @returns {MolHandle[]}
 */
export function mols_from_chemdraw_block(data, format, allow_metadata_loss) {
    const val3 = +allow_metadata_loss;
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArray8ToWasm0(data, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passStringToWasm0(format, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
        throw e;
    }
    const ret = wasm.mols_from_chemdraw_block(ptr0, len0, ptr1, len1, val3);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v4 = getArrayJsValueFromWasm0(ret[0], ret[1]);
    wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
    return v4;
}

/**
 * MQN descriptor (42 integer values: Molecular Quantum Numbers).
 * @param {MolHandle} mol
 * @returns {string}
 */
export function mqn_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.mqn_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Per-atom molar refractivity contributions as a JSON array of f64.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function mr_per_atom_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.mr_per_atom_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Parse an MRC2014 scalar map (modes 0, 1, 2 and 6) into the same grid
 * JSON shape as [`cube_grid_json`]. The caller must choose `header` or
 * `start_indices` for the origin; original header metadata is discarded.
 * Input is limited to `WASM_MAX_INPUT_BYTES` and one million grid points.
 * @param {Uint8Array | number[]} bytes
 * @param {string} origin_policy
 * @returns {string}
 */
export function mrc_grid_json(bytes, origin_policy) {
    let deferred4_0;
    let deferred4_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArray8ToWasm0(bytes, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(origin_policy, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.mrc_grid_json(ptr0, len0, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Murcko scaffold of `mol` — the ring system plus linkers, side-chains removed.
 *
 * Returns a new `MolHandle`.  For acyclic molecules returns an empty molecule.
 * @param {MolHandle} mol
 * @returns {MolHandle}
 */
export function murcko_scaffold(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.murcko_scaffold(mol.__wbg_ptr);
    return MolHandle.__wrap(ret);
}

/**
 * Read an English chemical name (`(2R)-butan-2-ol`, `ethyl
 * 4-aminobenzoate`) into a `MolHandle`, offline.
 *
 * Returns a JS error that says what could not be read and where; an
 * unsupported or ambiguous name is never guessed.
 * @param {string} name
 * @returns {MolHandle}
 */
export function name_to_mol(name) {
    const ptr0 = passStringToWasm0(name, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.name_to_mol(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Canonical tautomer of `mol` by chematic's own rules (`canonical_tautomer`
 * up to 1.4). It keeps stereocenters.
 * @param {MolHandle} mol
 * @returns {MolHandle}
 */
export function native_canonical_tautomer(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.native_canonical_tautomer(mol.__wbg_ptr);
    return MolHandle.__wrap(ret);
}

/**
 * Charge Parent by chematic's own rules (`charge_parent_json` up to 1.4).
 * @param {MolHandle} mol
 * @returns {string}
 */
export function native_charge_parent_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.native_charge_parent_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Fragment Parent by chematic's own rules (`fragment_parent_json` up to 1.4).
 * @param {MolHandle} mol
 * @returns {string}
 */
export function native_fragment_parent_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.native_fragment_parent_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Find the k nearest neighbours of a query SMILES in a list of db SMILES.
 *
 * `db_smiles_json`: JSON array of SMILES strings, e.g. `["CC","c1ccccc1"]`.
 * Returns JSON: `[{"index":0,"tanimoto":0.95},...]` sorted by descending Tanimoto.
 * Returns `"error:<msg>"` on parse failure.
 * @param {string} query_smiles
 * @param {string} db_smiles_json
 * @param {number} k
 * @returns {string}
 */
export function nearest_neighbors_json(query_smiles, db_smiles_json, k) {
    let deferred4_0;
    let deferred4_1;
    try {
        const val3 = +k;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(query_smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(db_smiles_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.nearest_neighbors_json(ptr0, len0, ptr1, len1, val3);
        deferred4_0 = ret[0];
        deferred4_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Neutralize formal charges on `mol` by proton addition/removal.
 *
 * Returns a new `MolHandle` with all formal charges set to zero where possible.
 * @param {MolHandle} mol
 * @returns {MolHandle}
 */
export function neutralize_charges(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.neutralize_charges(mol.__wbg_ptr);
    return MolHandle.__wrap(ret);
}

/**
 * Parse and re-serialize CXSMILES, preserving supported CX metadata.
 * Returns error if atom count exceeds 10,000.
 * @param {string} s
 * @returns {string}
 */
export function normalize_cxsmiles(s) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(s, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.normalize_cxsmiles(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Normalize supported wavy pairs; rejects metadata the checked writer cannot preserve.
 * Atom values, coordinates, zero and dative bonds, supported wedges and atom stereo groups are retained.
 * Unknown field classes are rejected; not all known-field payloads are validated.
 * @param {string} s
 * @returns {string}
 */
export function normalize_cxsmiles_wavy_checked(s) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(s, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.normalize_cxsmiles_wavy_checked(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Enhanced-atom-stereo reaction CXSMILES with group indices remapped after
 * component/atom ordering (RDKit #9732). Other CX fields are rejected.
 * @param {string} text
 * @param {boolean} canonical
 * @returns {string}
 */
export function normalize_reaction_cxsmiles(text, canonical) {
    let deferred4_0;
    let deferred4_1;
    try {
        const val2 = +canonical;
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.normalize_reaction_cxsmiles(ptr0, len0, val2);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Parse and re-serialise a reaction SMILES string, returning the normalised form.
 *
 * Useful for validating reaction SMILES and obtaining a canonical representation.
 * Returns a JS error on parse failure.
 * @param {string} rxn_smiles
 * @returns {string}
 */
export function normalize_reaction_smiles(rxn_smiles) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(rxn_smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.normalize_reaction_smiles(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Apply one bounded metadata edit without changing atom ownership or linkage
 * topology. Returns the same tagged envelope as validation.
 * @param {string} document_json
 * @param {string} command_json
 * @returns {string}
 */
export function nucleic_acid_apply_json_command(document_json, command_json) {
    let deferred3_0;
    let deferred3_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(document_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(command_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.nucleic_acid_apply_json_command(ptr0, len0, ptr1, len1);
        deferred3_0 = ret[0];
        deferred3_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Validate and normalize a bounded `chematic.nucleic-acid.v1` document.
 *
 * Returns a stable JSON envelope with either `ok: true` and the normalized
 * document or `ok: false` and a typed error category.
 * @param {string} document_json
 * @returns {string}
 */
export function nucleic_acid_validate_json(document_json) {
    let deferred2_0;
    let deferred2_1;
    try {
        const ptr0 = passStringToWasm0(document_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.nucleic_acid_validate_json(ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * JSON union of RDKit isotope masses and NUBASE2020 ground-state lifetimes.
 * Missing fields are null. Lifetime values preserve source qualifiers and units.
 * @param {number} atomic_number
 * @returns {string}
 */
export function nuclide_info_json(atomic_number) {
    let deferred2_0;
    let deferred2_1;
    try {
        const ret = wasm.nuclide_info_json(atomic_number);
        var ptr1 = ret[0];
        var len1 = ret[1];
        if (ret[3]) {
            ptr1 = 0; len1 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred2_0 = ptr1;
        deferred2_1 = len1;
        return getStringFromWasm0(ptr1, len1);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Total hydrogen nuclei: explicit nodes plus attached bracket/inferred H.
 * Isotopic, charged, bridging and disconnected H nodes each count once.
 * @param {MolHandle} mol
 * @returns {number}
 */
export function num_hydrogens(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.num_hydrogens(mol.__wbg_ptr);
    return ret >>> 0;
}

/**
 * @param {string} json
 * @returns {string}
 */
export function nwchem_geometry_from_json(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.nwchem_geometry_from_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * @param {string} text
 * @returns {string}
 */
export function nwchem_geometry_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.nwchem_geometry_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write Open Babel ADF Cartesian input from a JSON molecule record.
 * @param {string} json
 * @returns {string}
 */
export function openbabel_adf_from_json(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.openbabel_adf_from_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Parse an OpenDX (APBS scalar-field subset) file and return its full
 * [`chematic_mol::VolumetricGrid`] as JSON (same shape as
 * [`cube_grid_json`]; `atoms` is always empty -- OpenDX has no atom
 * section). No `mol_from_opendx` is provided: an OpenDX grid never carries
 * atoms, so a `MolHandle` from one would always be empty and is not a
 * useful binding.
 * @param {string} text
 * @returns {string}
 */
export function opendx_grid_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.opendx_grid_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * `[nx, ny, nz]` for an OpenDX file's grid, as a `Uint32Array`.
 * @param {string} text
 * @returns {Uint32Array}
 */
export function opendx_shape_u32(text) {
    const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.opendx_shape_u32(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return takeFromExternrefTable0(ret[0]);
}

/**
 * Flat `values` from an OpenDX file's grid, as a `Float64Array` -- same
 * data [`opendx_grid_json`]'s `"values"` field carries.
 * @param {string} text
 * @returns {Float64Array}
 */
export function opendx_values_f64(text) {
    const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.opendx_values_f64(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return takeFromExternrefTable0(ret[0]);
}

/**
 * Read ordered Cartesian values and explicit Angstrom/Bohr units; no rescaling.
 * Refuses ambiguous/unsupported unit or coordinate declarations and %coords.
 * Atom extras remain opaque; no external geometry resources are opened.
 * @param {string} text
 * @returns {string}
 */
export function orca_cartesian_geometry_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.orca_cartesian_geometry_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Coordinates + charge + multiplicity from an ORCA input file's embedded
 * `* xyz ... *` block, in the SAME atom order [`mol_from_orca_input`]
 * returns topology for. Returns JSON
 * `{"coords":[[x,y,z],...],"charge":0,"multiplicity":1}`, or a JS error
 * under the same conditions as [`mol_from_orca_input`].
 * This legacy view returns only Angstrom input. Bohr, conflicting units and
 * %coords overrides are refused; use [`orca_cartesian_geometry_json`] instead.
 * @param {string} text
 * @returns {string}
 */
export function orca_input_coords_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.orca_input_coords_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Parse an ORCA input file and return every field as JSON:
 * `{"comments":[...],"keywords":[...],
 * "blocks":[{"name":"scf","raw":"...","has_end":true},...],
 * "coords":{"type":"xyz"|"xyzfile"|"gzmtfile"|"internal",...}|null}`.
 * See [`chematic_mol::OrcaInput`]'s doc comment for each field's meaning.
 * @param {string} text
 * @returns {string}
 */
export function orca_input_to_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.orca_input_to_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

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
 * @param {string} text
 * @returns {string}
 */
export function orca_output_to_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.orca_output_to_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * PAINS alerts restricted to RDKit FilterCatalog families: `families` is a
 * string of `A`, `B` and/or `C` (e.g. `"AB"`). Returns JSON
 * `[[name, [atom, ...]], ...]`.
 * @param {MolHandle} mol
 * @param {string} families
 * @returns {string}
 */
export function pains_matches_in_families_json(mol, families) {
    let deferred3_0;
    let deferred3_1;
    try {
        _assertClass(mol, MolHandle);
        const ptr0 = passStringToWasm0(families, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.pains_matches_in_families_json(mol.__wbg_ptr, ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * PAINS structural alert names matched by `mol` as a JSON array.
 *
 * Returns `[]` when no alerts fire, or e.g. `["ene_six_het_A(483)"]`.
 * Use alongside `pains_passes()` to know *which* alerts triggered.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function pains_matches_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.pains_matches_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Read a bounded Open Babel Cartesian ADF template as JSON.
 * @param {string} text
 * @returns {string}
 */
export function parse_adf_input_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_adf_input_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read an ADF output as JSON: the ATOMS table, optimization steps, bonding and
 * step energies, charge, multiplicity.
 * @param {string} text
 * @returns {string}
 */
export function parse_adf_output_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_adf_output_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a Alchemy file as editable JSON (plus `atomic_numbers`).
 * @param {string} text
 * @returns {string}
 */
export function parse_alchemy_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_alchemy_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a bounded Ball and Stick record as JSON.
 * @param {string} text
 * @returns {string}
 */
export function parse_ball_stick_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_ball_stick_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a Biosym CAR file as editable JSON (plus `atomic_numbers`).
 * @param {string} text
 * @returns {string}
 */
export function parse_biosym_car_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_biosym_car_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a bounded Cacao Cartesian record as JSON.
 * @param {string} text
 * @returns {string}
 */
export function parse_cacao_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_cacao_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a CASTEP .castep output as JSON: every run and ionic step with cell
 * and positions (Å), energies (eV), forces (eV/Å) and stress (GPa).
 * @param {string} text
 * @returns {string}
 */
export function parse_castep_output_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_castep_output_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * One CCD template including source IDs, charges, explicit bonds, optional
 * coordinates and unassigned stereo labels. No atom_site bond perception.
 * @param {string} text
 * @returns {string}
 */
export function parse_ccd_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_ccd_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a Chem3D Cartesian file as editable JSON (plus `atomic_numbers`).
 * @param {string} text
 * @returns {string}
 */
export function parse_chem3d_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_chem3d_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Inspect strictly validated CJSON with exact source and opaque field paths.
 * @param {string} text
 * @returns {string}
 */
export function parse_cjson_record_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_cjson_record_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a one-step CML reaction with atom-ordered 2D and/or 3D coordinates.
 * @param {string} text
 * @returns {string}
 */
export function parse_cml_reaction_geometry_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_cml_reaction_geometry_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a one-step CML Reaction with graph-only molecular components.
 * @param {string} text
 * @returns {string}
 */
export function parse_cml_reaction_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_cml_reaction_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a bounded CRK structure as JSON.
 * @param {string} text
 * @returns {string}
 */
export function parse_crk_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_crk_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a CSSR file as editable JSON (plus `atomic_numbers`).
 * @param {string} text
 * @returns {string}
 */
export function parse_cssr_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_cssr_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Parse CXSMARTS and return preserved metadata as JSON.
 * Returns error if atom count exceeds 10,000.
 * @param {string} s
 * @returns {string}
 */
export function parse_cxsmarts_json(s) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(s, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_cxsmarts_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Parse CXSMILES and return preserved metadata as JSON.
 *
 * Metadata includes atom labels, molfile atom values, properties, radicals,
 * coordinates and supported bond annotations. The `cxsmiles` field uses the
 * legacy writer and does not retain atom values or coordinates. Its wavy bond indices and
 * start atoms are not guaranteed to round-trip; use `wavyBonds` to inspect
 * input and `normalize_cxsmiles_wavy_checked` for supported wavy output.
 * Returns error if atom count exceeds 10,000.
 * @param {string} s
 * @returns {string}
 */
export function parse_cxsmiles_json(s) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(s, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_cxsmiles_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a bounded Cartesian DALTON input as JSON.
 * @param {string} text
 * @returns {string}
 */
export function parse_dalton_input_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_dalton_input_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a Gaussian formatted checkpoint as editable JSON
 * `{"title", "job_line", "sections": [{"name", "value": {"<Kind>": ...}}]}`;
 * real numbers stay source decimal strings.
 * @param {string} text
 * @returns {string}
 */
export function parse_fchk_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_fchk_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a bounded Feature record as JSON.
 * @param {string} text
 * @returns {string}
 */
export function parse_feat_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_feat_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Parse a bounded FPS fingerprint file into a JSON document.
 * @param {string} text
 * @returns {string}
 */
export function parse_fps_document_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_fps_document_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a bounded fract record as editable JSON. All numeric fields are strings
 * retaining nominal precision and optional opaque uncertainty digits.
 * @param {string} text
 * @returns {string}
 */
export function parse_fract_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_fract_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a GAMESS (US) or Firefly log as JSON: atoms, charge, multiplicity,
 * every geometry-search frame (Å) and every final SCF energy (Hartree).
 * @param {string} text
 * @returns {string}
 */
export function parse_gamess_output_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_gamess_output_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Inspect every ordered Cartesian job with UTF-8 byte ranges in the original source.
 * Coordinate units are unchanged; no inferred bonds or external resource reads.
 * @param {string} text
 * @returns {string}
 */
export function parse_gjf_document_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_gjf_document_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read gpr 100 / one coordinate set as editable JSON. Coordinates stay in nm;
 * partial charges and all decimal tokens retain source representation.
 * @param {string} text
 * @returns {string}
 */
export function parse_gpr_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_gpr_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read geometry as editable JSON, with all blocks, fixed-width payload and caller-owned length-unit context.
 * @param {string} text
 * @param {string} length_unit
 * @returns {string}
 */
export function parse_gromos96_json(text, length_unit) {
    let deferred4_0;
    let deferred4_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(length_unit, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.parse_gromos96_json(ptr0, len0, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Inspect the bounded HIN record, including literal aromatic bonds and charges.
 * @param {string} text
 * @returns {string}
 */
export function parse_hin_record_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_hin_record_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a bounded Cartesian Jaguar input as JSON.
 * @param {string} text
 * @returns {string}
 */
export function parse_jaguar_input_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_jaguar_input_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a Jaguar log as JSON: input, symmetrized, step and final geometries with
 * SCF energies, LMP2 energies, charge, multiplicity.
 * @param {string} text
 * @returns {string}
 */
export function parse_jaguar_output_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_jaguar_output_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read geometry as editable JSON, with raw decimal fields, all frames and column order.
 * @param {string} text
 * @returns {string}
 */
export function parse_lpmd_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_lpmd_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a bounded MacroModel record as JSON.
 * @param {string} text
 * @returns {string}
 */
export function parse_macromodel_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_macromodel_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read an MDFF POSFF/CONTFF geometry record without a companion IONS.POT file.
 * @param {string} text
 * @returns {string}
 */
export function parse_mdff_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_mdff_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read MDFF with opaque type labels and an optional IONS.POT companion.
 * @param {string} text
 * @param {string | null} [ions]
 * @returns {string}
 */
export function parse_mdff_labeled_with_ions_json(text, ions) {
    let deferred4_0;
    let deferred4_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = isLikeNone(ions) ? 0 : passStringToWasm0(ions, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.parse_mdff_labeled_with_ions_json(ptr0, len0, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Read geometry and optional IONS.POT as JSON.
 * @param {string} text
 * @param {string | null} [ions]
 * @returns {string}
 */
export function parse_mdff_with_ions_json(text, ions) {
    let deferred4_0;
    let deferred4_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = isLikeNone(ions) ? 0 : passStringToWasm0(ions, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.parse_mdff_with_ions_json(ptr0, len0, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Inspect partial charges, atom types and source retention for MOL2.
 * @param {string} text
 * @returns {string}
 */
export function parse_mol2_record_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_mol2_record_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a Molpro output as JSON: ATOMIC COORDINATES and optimization geometries,
 * every `!` energy line, charge, multiplicity.
 * @param {string} text
 * @returns {string}
 */
export function parse_molpro_output_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_molpro_output_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read an NWChem log as JSON: every geometry table (Å) with its SCF/DFT
 * energy, total energies, energy-gradient tables, charge, multiplicity.
 * @param {string} text
 * @returns {string}
 */
export function parse_nwchem_output_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_nwchem_output_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a bounded PCModel record as JSON.
 * @param {string} text
 * @returns {string}
 */
export function parse_pcmodel_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_pcmodel_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a bounded POS crystal basis table with optional primitive vectors.
 * @param {string} text
 * @returns {string}
 */
export function parse_pos_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_pos_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a bounded Cartesian PQS input as JSON.
 * @param {string} text
 * @returns {string}
 */
export function parse_pqs_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_pqs_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read PubChem compound JSON (`PC_Compounds`) as a JSON array: per
 * compound its atoms, bonds, total charge, conformers, source object and
 * `smiles`.
 * @param {string} text
 * @returns {string}
 */
export function parse_pubchem_json_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_pubchem_json_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read PubChem XML structural projections as JSON, retaining the source XML.
 * @param {string} text
 * @returns {string}
 */
export function parse_pubchem_xml_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_pubchem_xml_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a Quantum ESPRESSO pw.x output as JSON: every configuration of
 * every run with cell (Å), energy (Ry), forces (Ry/bohr), stress (Ry/bohr³).
 * @param {string} text
 * @returns {string}
 */
export function parse_pwscf_output_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_pwscf_output_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read one Cartesian Q-Chem job as JSON.
 * @param {string} text
 * @returns {string}
 */
export function parse_qchem_input_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_qchem_input_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a Q-Chem log as JSON: every Standard Nuclear Orientation frame (Å)
 * with its SCF energy (Hartree), charge and multiplicity.
 * @param {string} text
 * @returns {string}
 */
export function parse_qchem_output_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_qchem_output_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read a SHELX .ins/.res file as JSON: cell, LATT, SYMM, SFAC, FVAR,
 * atoms and Q peaks as coded.
 * @param {string} text
 * @returns {string}
 */
export function parse_shelx_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_shelx_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Parse a SMILES string into a `MolHandle`.
 *
 * Returns a JS error string on parse failure or if atom count exceeds 10,000.
 * @param {string} s
 * @returns {MolHandle}
 */
export function parse_smiles(s) {
    const ptr0 = passStringToWasm0(s, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.parse_smiles(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Parse a SMILES string, reading `@` and `@@` at a centre with a lone pair as
 * if the lone pair were a hydrogen written in the bracket, like Open Babel,
 * Indigo and CDK.
 *
 * Two kinds of centre come out as the mirror image of `parse_smiles`: one
 * written first (`[S@](=O)(C)CC`), and one with single bonds only and exactly
 * one ring-closure digit (`CC1CC[S@+]1[O-]`).
 * @param {string} s
 * @returns {MolHandle}
 */
export function parse_smiles_lone_pair_as_hydrogen(s) {
    const ptr0 = passStringToWasm0(s, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.parse_smiles_lone_pair_as_hydrogen(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Parse a SMILES string, reading `@` and `@@` at a centre with a lone pair
 * (three ligands, no hydrogen: S, P, Se, As, N) like RDKit.
 *
 * Same as `parse_smiles`; the name states the choice.
 * @param {string} s
 * @returns {MolHandle}
 */
export function parse_smiles_lone_pair_rdkit(s) {
    const ptr0 = passStringToWasm0(s, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.parse_smiles_lone_pair_rdkit(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Parse a SMILES string the way RDKit's `Chem.MolFromSmiles` reads it into a
 * `MolHandle`.
 *
 * `parse_smiles` keeps the molecule as written; this removes hydrogens
 * written as atoms, perceives aromaticity and drops stereo marks that encode
 * nothing, so SMARTS matches and canonical SMILES compare with RDKit's.
 * @param {string} s
 * @returns {MolHandle}
 */
export function parse_smiles_rdkit(s) {
    const ptr0 = passStringToWasm0(s, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.parse_smiles_rdkit(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return MolHandle.__wrap(ret[0]);
}

/**
 * Read a bounded UniChem XYZ record as editable JSON. Coordinate fields are decimal strings
 * retaining precision and signed zero in Angstrom.
 * @param {string} text
 * @returns {string}
 */
export function parse_unixyz_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_unixyz_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read geometry as editable JSON, with raw factor/coordinate strings and fixed axes.
 * @param {string} text
 * @returns {string}
 */
export function parse_viewmol_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_viewmol_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read an XCrySDen XSF/AXSF file as editable JSON; numbers stay source
 * decimal strings.
 * @param {string} text
 * @returns {string}
 */
export function parse_xsf_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.parse_xsf_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Indexed atoms/charges, bonds, coordinates and source serials for the same
 * explicit CONECT projection. Molecular identity and coordinate order agree.
 * @param {string} input
 * @param {boolean} allow_extended_targets
 * @returns {string}
 */
export function pdb_conect_frame_json(input, allow_extended_targets) {
    let deferred4_0;
    let deferred4_1;
    try {
        const val2 = +allow_extended_targets;
        const ptr0 = passStringToWasm0(input, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.pdb_conect_frame_json(ptr0, len0, val2);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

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
 * @param {string} pdb
 * @returns {string}
 */
export function pdb_coords_json(pdb) {
    let deferred2_0;
    let deferred2_1;
    try {
        const ptr0 = passStringToWasm0(pdb, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.pdb_coords_json(ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Read PDBQT atom data as JSON {atomic_numbers, coords, partial_charges}.
 * Arrays share source ATOM/HETATM order. Coordinates are in Å and partial
 * charges in e; parsed finite binary64 values are not rounded/recalculated.
 * No bonds or formal charges are inferred. Source atom identities, AutoDock
 * types, remarks and torsion trees are not retained. Throws on invalid atoms
 * or WASM size limits. Use mol_from_pdbqt separately for an element-only handle.
 * @param {string} pdbqt
 * @returns {string}
 */
export function pdbqt_atom_data_json(pdbqt) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(pdbqt, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.pdbqt_atom_data_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * PEOE_VSA descriptors (14 bins) as a JSON array.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function peoe_vsa_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.peoe_vsa_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Fingerprint a serialized `PeriodicStructure`; invalid or oversized input
 * returns a stable JSON error rather than being treated as a retrieval hit.
 * @param {string} json
 * @param {string} source
 * @returns {string}
 */
export function periodic_structure_fingerprint_json(json, source) {
    let deferred3_0;
    let deferred3_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(source, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.periodic_structure_fingerprint_json(ptr0, len0, ptr1, len1);
        deferred3_0 = ret[0];
        deferred3_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Detect pharmacophore features for virtual screening and lead optimization.
 * Returns JSON array of features: [{type, atom_idx, neighbor_count}, ...]
 * @param {MolHandle} mol
 * @returns {string}
 */
export function pharmacophore_features_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.pharmacophore_features_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Compute 2D pharmacophore fingerprint (2048 bits) as a JSON feature count summary.
 * Returns simplified JSON with feature type counts: {Donor, Acceptor, Aromatic, Hydrophobic, Positive, Negative}
 * @param {MolHandle} mol
 * @returns {string}
 */
export function pharmacophore_fp_2d_summary(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.pharmacophore_fp_2d_summary(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Compute 3D pharmacophore fingerprint from generated 3D coordinates.
 * Returns simplified JSON with feature type counts (3D-aware version).
 * @param {MolHandle} mol
 * @returns {string}
 */
export function pharmacophore_fp_3d_summary(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.pharmacophore_fp_3d_summary(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Compare schema-1 pharmacophore JSON records, rejecting mismatched 2D/3D
 * dimensions or bit-layout versions. Generator versions are provenance only.
 * @param {string} left
 * @param {string} right
 * @returns {number}
 */
export function pharmacophore_record_tanimoto_json(left, right) {
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passStringToWasm0(left, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passStringToWasm0(right, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
        throw e;
    }
    const ret = wasm.pharmacophore_record_tanimoto_json(ptr0, len0, ptr1, len1);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return ret[0];
}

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
 * @param {string} force_field
 * @param {string} ring_torsion_policy
 * @returns {string}
 */
export function pipeline_v2_stereo_safe_config_json(force_field, ring_torsion_policy) {
    let deferred3_0;
    let deferred3_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(force_field, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(ring_torsion_policy, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.pipeline_v2_stereo_safe_config_json(ptr0, len0, ptr1, len1);
        deferred3_0 = ret[0];
        deferred3_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Evaluate a caller-supplied classical point-charge potential grid.
 *
 * `request_json` contains `sites` (`position` in Å and `charge_e` in
 * elementary charges), `origin`, `axes` (three step vectors in Å), `shape`
 * and `epsilon_r`. Values are volts, with the third index varying fastest.
 * This is not a quantum electron-density potential. Requires `surface`.
 * @param {string} request_json
 * @returns {string}
 */
export function point_charge_potential_grid_json(request_json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(request_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.point_charge_potential_grid_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Cartesian coordinates from a PQR file, in the SAME atom order
 * [`mol_from_pqr`] returns topology for. Returns JSON `[[x,y,z],...]` (Å).
 * @param {string} text
 * @returns {string}
 */
export function pqr_coords_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.pqr_coords_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Infer an element from a PQR atom name (see
 * [`chematic_mol::infer_element`]'s doc comment for the heuristic).
 * Returns `undefined` (JS) / `None` if no element could be inferred.
 * @param {string} group_pdb
 * @param {string} res_name
 * @param {string} atom_name
 * @returns {string | undefined}
 */
export function pqr_infer_element(group_pdb, res_name, atom_name) {
    let ptr0, len0, ptr1, len1, ptr2, len2;
    try {
        ptr0 = passStringToWasm0(group_pdb, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passStringToWasm0(res_name, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len1 = WASM_VECTOR_LEN;
        ptr2 = passStringToWasm0(atom_name, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len2 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
        throw e;
    }
    const ret = wasm.pqr_infer_element(ptr0, len0, ptr1, len1, ptr2, len2);
    let v4;
    if (ret[0] !== 0) {
        v4 = getStringFromWasm0(ret[0], ret[1]);
        wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
    }
    return v4;
}

/**
 * Parse a PQR file and return every field (charge, radius, chain,
 * residue, inferred element, ...) as JSON: `{"atoms":[{...}]}`. See
 * [`chematic_mol::PqrAtomRecord`]'s doc comment for each field's meaning.
 * @param {string} text
 * @returns {string}
 */
export function pqr_to_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.pqr_to_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * First-order 1H splitting for each signal of the 1H shift prediction (JSON).
 *
 * `signals` holds `atoms`, `hydrogens`, `shift`, `multiplicity`,
 * `diastereotopic`, `exchangeable_neighbor` and `couplings` (`atoms`,
 * `hydrogens`, `kind`, `j_min`, `j_max` in Hz); `unsupported` lists atoms
 * without a shift. J ranges are typical rule-based values, not fitted ones.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function predict_h1_splitting(mol) {
    let deferred2_0;
    let deferred2_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.predict_h1_splitting(mol.__wbg_ptr);
        var ptr1 = ret[0];
        var len1 = ret[1];
        if (ret[3]) {
            ptr1 = 0; len1 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred2_0 = ptr1;
        deferred2_1 = len1;
        return getStringFromWasm0(ptr1, len1);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Estimate the `"13C"` or `"1H"` NMR shifts of a molecule (JSON).
 *
 * `predictions` holds one entry per set of equivalent atoms with `atoms`,
 * `nuclei`, `shift` and `uncertainty` in ppm; `unsupported` lists atoms left
 * without a value and why. Model terms were fitted to NMRexp (CC BY 4.0).
 * @param {MolHandle} mol
 * @param {string} nucleus
 * @returns {string}
 */
export function predict_nmr_shifts(mol, nucleus) {
    let deferred3_0;
    let deferred3_1;
    try {
        _assertClass(mol, MolHandle);
        const ptr0 = passStringToWasm0(nucleus, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.predict_nmr_shifts(mol.__wbg_ptr, ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Predict pKa for all ionizable sites in a molecule.
 *
 * Returns a JSON array: `[{"atom_idx":8,"pka":4.0,"type":"acid","group":"carboxylic_acid"},...]`
 *
 * Returns `[]` if no ionizable sites are found, or `{"error":"..."}` on parse failure.
 * @param {string} smiles
 * @returns {string}
 */
export function predict_pka_json(smiles) {
    let deferred2_0;
    let deferred2_1;
    try {
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.predict_pka_json(ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Run deterministic SVG publication preflight for a SMILES string.
 *
 * Returns a JSON `PreflightReport` with stable diagnostic paths and a
 * deterministic input fingerprint. Font metrics are conservative estimates;
 * the final browser/renderer remains authoritative for pixel-level validation.
 * The input is capped at the same 1 MiB/10,000-atom limits as other WASM APIs.
 * @param {string} smiles
 * @param {number} width
 * @param {number} height
 * @returns {string}
 */
export function preflight_smiles_json(smiles, width, height) {
    let deferred4_0;
    let deferred4_1;
    try {
        const val2 = +width;
        const val3 = +height;
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.preflight_smiles_json(ptr0, len0, val2, val3);
        deferred4_0 = ret[0];
        deferred4_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Perform RDKit-compatible aromaticity/ring preprocessing once.
 *
 * This is the prepared-molecule counterpart to RDKit's sanitized molecule
 * object. Preparation errors remain typed JS errors and are never replaced by
 * a non-compatible fallback fingerprint.
 * @param {MolHandle} mol
 * @returns {PreparedRdkitEcfp4Handle}
 */
export function prepare_rdkit_ecfp4(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.prepare_rdkit_ecfp4(mol.__wbg_ptr);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return PreparedRdkitEcfp4Handle.__wrap(ret[0]);
}

/**
 * Checked local CJSON graph/Cartesian/name projection; throws on opaque
 * fields, partial charges or conflicting names. No source chemistry validation.
 * @param {string} text
 * @returns {string}
 */
export function project_cjson_to_cml(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.project_cjson_to_cml(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Checked CML graph/Cartesian/name profile; refuses unrepresented payload.
 * @param {string} text
 * @returns {string}
 */
export function project_cml_to_cjson(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.project_cml_to_cjson(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Amino-acid-only mmCIF projection in the same schema as
 * [`protein_from_pdb_json`].
 * @param {string} text
 * @returns {string}
 */
export function protein_from_mmcif_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.protein_from_mmcif_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Amino-acid-only PDB projection as stable JSON.
 * @param {string} text
 * @returns {string}
 */
export function protein_from_pdb_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.protein_from_pdb_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write Q-Chem input from a JSON record containing Cartesian atoms and REM lines.
 * @param {string} json
 * @returns {string}
 */
export function qchem_input_from_json(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.qchem_input_from_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Coordinates (Å) plus molecular charge/multiplicity from a QCSchema
 * `qcschema_molecule` document, in the SAME atom order
 * [`mol_from_qcschema_molecule`] returns topology for. Returns JSON
 * `{"coords":[[x,y,z],...],"molecular_charge":0.0,"molecular_multiplicity":1}`.
 * @param {string} json
 * @returns {string}
 */
export function qcschema_molecule_coords_json(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.qcschema_molecule_coords_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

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
 * @param {string} json
 * @returns {string}
 */
export function qcschema_validate_atomic_input(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.qcschema_validate_atomic_input(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Like [`qcschema_validate_atomic_input`], for a QCSchema
 * `qcschema_output`/`qc_schema_output` (`AtomicResult`) document.
 * @param {string} json
 * @returns {string}
 */
export function qcschema_validate_atomic_result(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.qcschema_validate_atomic_result(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * The eight QED desirabilities (`QED.ads`) of `properties`.
 * @param {Float64Array | number[]} properties
 * @returns {Float64Array}
 */
export function qed_desirabilities(properties) {
    const ptr0 = passArrayF64ToWasm0(properties, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.qed_desirabilities(ptr0, len0);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v2;
}

/**
 * `QED.properties`: `[MW, ALOGP, HBA, HBD, PSA, ROTB, AROM, ALERTS]`.
 * @param {MolHandle} mol
 * @returns {Float64Array}
 */
export function qed_properties(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.qed_properties(mol.__wbg_ptr);
    var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v1;
}

/**
 * `QED.qed(mol, w=weights)`; `weights` has 8 entries in property order.
 * @param {MolHandle} mol
 * @param {Float64Array | number[]} weights
 * @returns {number}
 */
export function qed_weighted(mol, weights) {
    _assertClass(mol, MolHandle);
    const ptr0 = passArrayF64ToWasm0(weights, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.qed_weighted(mol.__wbg_ptr, ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return ret[0];
}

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
 * @param {string} smiles
 * @param {number} count
 * @param {bigint} seed
 * @returns {string}
 */
export function random_smiles_json(smiles, count, seed) {
    let deferred5_0;
    let deferred5_1;
    try {
        const val2 = +count;
        const val3 = BigInt.asIntN(64, seed);
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.random_smiles_json(ptr0, len0, val2, val3);
        var ptr4 = ret[0];
        var len4 = ret[1];
        if (ret[3]) {
            ptr4 = 0; len4 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred5_0 = ptr4;
        deferred5_1 = len4;
        return getStringFromWasm0(ptr4, len4);
    } finally {
        wasm.__wbindgen_free(deferred5_0, deferred5_1, 1);
    }
}

/**
 * RDKit atom-pair atom code for one atom.
 *
 * `branch_subtract` is normally 0 for atom-pair diagnostics, 1 for a
 * torsion endpoint, and 2 for an interior torsion atom.
 * @param {MolHandle} mol
 * @param {number} atom_index
 * @param {number} branch_subtract
 * @returns {number}
 */
export function rdkit_atom_code(mol, atom_index, branch_subtract) {
    _assertClass(mol, MolHandle);
    const ret = wasm.rdkit_atom_code(mol.__wbg_ptr, atom_index, branch_subtract);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return ret[0] >>> 0;
}

/**
 * Return packed bits, folded counts and unhashed counts for 2D Atom Pair.
 * The JSON options are optional. Set `countBounds` to null to disable count
 * simulation. Counts are returned as sorted [identifier, count] arrays.
 * @param {MolHandle} mol
 * @param {string} options_json
 * @returns {string}
 */
export function rdkit_atom_pair_config_detail_json(mol, options_json) {
    let deferred3_0;
    let deferred3_1;
    try {
        _assertClass(mol, MolHandle);
        const ptr0 = passStringToWasm0(options_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.rdkit_atom_pair_config_detail_json(mol.__wbg_ptr, ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * RDKit `CanonicalRankAtoms(mol, breakTies, includeChirality, includeIsotopes)`.
 * @param {MolHandle} mol
 * @param {boolean} break_ties
 * @param {boolean} include_chirality
 * @param {boolean} include_isotopes
 * @returns {Uint32Array}
 */
export function rdkit_canonical_rank_atoms(mol, break_ties, include_chirality, include_isotopes) {
    _assertClass(mol, MolHandle);
    const ret = wasm.rdkit_canonical_rank_atoms(mol.__wbg_ptr, break_ties, include_chirality, include_isotopes);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v1 = getArrayU32FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
    return v1;
}

/**
 * RDKit's full 2D descriptor list (`Descriptors.CalcMolDescriptors`,
 * RDKit 2026.09.3) as a JSON object whose keys keep RDKit's order;
 * `null` where RDKit raises.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function rdkit_descriptor_list_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.rdkit_descriptor_list_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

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
 * @param {MolHandle} mol
 * @returns {Uint8Array}
 */
export function rdkit_ecfp4_bitvec(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.rdkit_ecfp4_bitvec(mol.__wbg_ptr);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v1 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
    return v1;
}

/**
 * Same fingerprint as `rdkit_ecfp4_bitvec`, plus the raw (unfolded) data behind it, as
 * JSON: `{"fingerprint":[u8,...],"sparseCounts":{"rawId":count,...},
 * "rawBitInfo":{"rawId":[[atomIdx,radius],...],...},
 * "foldedBitInfo":{"bit":[[atomIdx,radius],...],...}}`.
 *
 * Returns a JS error on the same preprocessing failures as `rdkit_ecfp4_bitvec`.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function rdkit_ecfp4_detail_json(mol) {
    let deferred2_0;
    let deferred2_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.rdkit_ecfp4_detail_json(mol.__wbg_ptr);
        var ptr1 = ret[0];
        var len1 = ret[1];
        if (ret[3]) {
            ptr1 = 0; len1 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred2_0 = ptr1;
        deferred2_1 = len1;
        return getStringFromWasm0(ptr1, len1);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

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
 * @param {MolHandle} mol
 * @param {number} radius
 * @param {number} nbits
 * @returns {Uint8Array}
 */
export function rdkit_ecfp_config_bitvec(mol, radius, nbits) {
    _assertClass(mol, MolHandle);
    const ret = wasm.rdkit_ecfp_config_bitvec(mol.__wbg_ptr, radius, nbits);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v1 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
    return v1;
}

/**
 * Chirality-enabled variant of [`rdkit_ecfp_config_bitvec`]. E/Z bond stereo
 * is not included by this API yet.
 * @param {MolHandle} mol
 * @param {number} radius
 * @param {number} nbits
 * @returns {Uint8Array}
 */
export function rdkit_ecfp_config_chiral_bitvec(mol, radius, nbits) {
    _assertClass(mol, MolHandle);
    const ret = wasm.rdkit_ecfp_config_chiral_bitvec(mol.__wbg_ptr, radius, nbits);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v1 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
    return v1;
}

/**
 * Chirality-enabled variant of [`rdkit_ecfp_config_detail_json`].
 * @param {MolHandle} mol
 * @param {number} radius
 * @param {number} nbits
 * @returns {string}
 */
export function rdkit_ecfp_config_chiral_detail_json(mol, radius, nbits) {
    let deferred2_0;
    let deferred2_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.rdkit_ecfp_config_chiral_detail_json(mol.__wbg_ptr, radius, nbits);
        var ptr1 = ret[0];
        var len1 = ret[1];
        if (ret[3]) {
            ptr1 = 0; len1 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred2_0 = ptr1;
        deferred2_1 = len1;
        return getStringFromWasm0(ptr1, len1);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Same fingerprint as `rdkit_ecfp_config_bitvec`, plus the raw (unfolded) data -- see
 * `rdkit_ecfp4_detail_json` for the JSON shape (identical, generalized to this
 * function's `radius`/`nbits`).
 * @param {MolHandle} mol
 * @param {number} radius
 * @param {number} nbits
 * @returns {string}
 */
export function rdkit_ecfp_config_detail_json(mol, radius, nbits) {
    let deferred2_0;
    let deferred2_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.rdkit_ecfp_config_detail_json(mol.__wbg_ptr, radius, nbits);
        var ptr1 = ret[0];
        var len1 = ret[1];
        if (ret[3]) {
            ptr1 = 0; len1 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred2_0 = ptr1;
        deferred2_1 = len1;
        return getStringFromWasm0(ptr1, len1);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * RDKit-compatible `MolFromMol2Block` with molecule and coordinates.
 * @param {string} text
 * @param {boolean} sanitize
 * @param {boolean} remove_hs
 * @param {boolean} cleanup_substructures
 * @returns {RdkitReadResult}
 */
export function rdkit_from_mol2_block(text, sanitize, remove_hs, cleanup_substructures) {
    const val2 = +sanitize;
    const val3 = +remove_hs;
    const val4 = +cleanup_substructures;
    const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.rdkit_from_mol2_block(ptr0, len0, val2, val3, val4);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return RdkitReadResult.__wrap(ret[0]);
}

/**
 * RDKit-compatible `MolFromPDBBlock` with molecule and coordinates.
 * @param {string} text
 * @param {boolean} sanitize
 * @param {boolean} remove_hs
 * @param {number} flavor
 * @param {boolean} proximity_bonding
 * @returns {RdkitReadResult}
 */
export function rdkit_from_pdb_block(text, sanitize, remove_hs, flavor, proximity_bonding) {
    const val2 = +sanitize;
    const val3 = +remove_hs;
    const val4 = +flavor;
    const val5 = +proximity_bonding;
    const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.rdkit_from_pdb_block(ptr0, len0, val2, val3, val4, val5);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return RdkitReadResult.__wrap(ret[0]);
}

/**
 * RDKit-compatible `MolFromXYZBlock`; the molecule has atoms but no bonds.
 * @param {string} text
 * @returns {RdkitReadResult}
 */
export function rdkit_from_xyz_block(text) {
    const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.rdkit_from_xyz_block(ptr0, len0);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return RdkitReadResult.__wrap(ret[0]);
}

/**
 * Return the configured RDKit Layered fingerprint and per-atom counters as JSON.
 * Pass `{}` for defaults. `setOnlyBits` is an optional LSB-first packed byte
 * array, and `atomCounts` optionally seeds the returned u32 counters.
 * @param {MolHandle} mol
 * @param {string} options_json
 * @returns {string}
 */
export function rdkit_layered_config_detail_json(mol, options_json) {
    let deferred3_0;
    let deferred3_1;
    try {
        _assertClass(mol, MolHandle);
        const ptr0 = passStringToWasm0(options_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.rdkit_layered_config_detail_json(mol.__wbg_ptr, ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Find the k nearest neighbours using the RDKit-compatible Morgan/ECFP4
 * profile. This is intentionally separate from [`nearest_neighbors_json`],
 * whose historical contract uses chematic's native ECFP4 profile.
 *
 * Returns JSON with the original database indices and six-decimal Tanimoto
 * scores. Any RDKit-profile preprocessing failure is returned as an error;
 * this API never falls back to the native profile.
 * @param {string} query_smiles
 * @param {string} db_smiles_json
 * @param {number} k
 * @returns {string}
 */
export function rdkit_nearest_neighbors_json(query_smiles, db_smiles_json, k) {
    let deferred4_0;
    let deferred4_1;
    try {
        const val3 = +k;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(query_smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(db_smiles_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.rdkit_nearest_neighbors_json(ptr0, len0, ptr1, len1, val3);
        deferred4_0 = ret[0];
        deferred4_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Compute the RDKit-compatible Daylight-like path fingerprint as a bit-packed
 * byte vector (256 bytes = 2048 bits). This is the WASM counterpart of the
 * Python `path_fp` operation and is intentionally separate from native
 * `topo_path_bitvec`.
 * @param {MolHandle} mol
 * @returns {Uint8Array}
 */
export function rdkit_path_bitvec(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.rdkit_path_bitvec(mol.__wbg_ptr);
    var v1 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
    return v1;
}

/**
 * Compute the RDKit-compatible RDKFingerprint as a bit-packed byte vector
 * (256 bytes = 2048 bits). This is separate from both the native
 * `topo_path_bitvec` operation and the RDKit-compatible path operation.
 * @param {MolHandle} mol
 * @returns {Uint8Array}
 */
export function rdkit_rdk_bitvec(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.rdkit_rdk_bitvec(mol.__wbg_ptr);
    var v1 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
    return v1;
}

/**
 * RDKit 2026.09.1 RDKFingerprint with `ignoreAtoms`: every branched path
 * containing one of `ignored_atoms` is excluded. Invalid indices return a JS
 * error; an empty list is bit-identical to [`rdkit_rdk_bitvec`].
 * @param {MolHandle} mol
 * @param {Uint32Array | number[]} ignored_atoms
 * @returns {Uint8Array}
 */
export function rdkit_rdk_bitvec_ignoring_atoms(mol, ignored_atoms) {
    _assertClass(mol, MolHandle);
    const ptr0 = passArray32ToWasm0(ignored_atoms, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.rdkit_rdk_bitvec_ignoring_atoms(mol.__wbg_ptr, ptr0, len0);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v2 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
    return v2;
}

/**
 * Packed RDK bits and folded and sparse counts, using input atom indices.
 * A supplied `countBounds` array enables count simulation for the bit vector.
 * Packed bytes are LSB-first and counts are sorted [identifier, count] pairs.
 * @param {MolHandle} mol
 * @param {string} options_json
 * @returns {string}
 */
export function rdkit_rdk_config_detail_json(mol, options_json) {
    let deferred3_0;
    let deferred3_1;
    try {
        _assertClass(mol, MolHandle);
        const ptr0 = passStringToWasm0(options_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.rdkit_rdk_config_detail_json(mol.__wbg_ptr, ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * RDKit `FindAllSubgraphsOfLengthN` (or `FindUniqueSubgraphsOfLengthN` when
 * `unique`): bond-index lists of the sanitized RDKit model as JSON.
 * @param {MolHandle} mol
 * @param {number} length
 * @param {boolean} use_hs
 * @param {boolean} unique
 * @param {boolean} use_bo
 * @returns {string}
 */
export function rdkit_subgraphs_of_length_json(mol, length, use_hs, unique, use_bo) {
    let deferred2_0;
    let deferred2_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.rdkit_subgraphs_of_length_json(mol.__wbg_ptr, length, use_hs, unique, use_bo);
        var ptr1 = ret[0];
        var len1 = ret[1];
        if (ret[3]) {
            ptr1 = 0; len1 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred2_0 = ptr1;
        deferred2_1 = len1;
        return getStringFromWasm0(ptr1, len1);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Pack a JSON array of atom indices into RDKit's legacy torsion code.
 *
 * The decimal string return type avoids losing precision in JavaScript's
 * `number` type for codes above 2^53.
 * @param {MolHandle} mol
 * @param {string} path_json
 * @returns {string}
 */
export function rdkit_topological_torsion_path_code_decimal(mol, path_json) {
    let deferred3_0;
    let deferred3_1;
    try {
        _assertClass(mol, MolHandle);
        const ptr0 = passStringToWasm0(path_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.rdkit_topological_torsion_path_code_decimal(mol.__wbg_ptr, ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Compute the opt-in RDKit-compatible hashed topological-torsion fingerprint
 * as a bit-packed byte vector (256 bytes = 2048 bits). This remains separate
 * from the native `torsion_bitvec` operation and its similarity semantics.
 * @param {MolHandle} mol
 * @returns {Uint8Array}
 */
export function rdkit_torsion_bitvec(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.rdkit_torsion_bitvec(mol.__wbg_ptr);
    var v1 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
    return v1;
}

/**
 * Return packed bits, folded counts and unhashed Topological Torsion counts.
 * Pass JSON options or `{}` for defaults. A null `countBounds` disables
 * simulation. Sparse identifiers are decimal strings to retain all 64 bits.
 * @param {MolHandle} mol
 * @param {string} options_json
 * @returns {string}
 */
export function rdkit_torsion_config_detail_json(mol, options_json) {
    let deferred3_0;
    let deferred3_1;
    try {
        _assertClass(mol, MolHandle);
        const ptr0 = passStringToWasm0(options_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.rdkit_torsion_config_detail_json(mol.__wbg_ptr, ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Validate and deterministically serialize a rich reaction document JSON.
 *
 * This is the versioned JSON boundary for WASM consumers. It preserves IDs,
 * metadata, and provenance, and rejects malformed documents before returning
 * JSON. Use [`edit_reaction_document_json_v1`] for bounded ID-addressed edits.
 * @param {string} document_json
 * @returns {string}
 */
export function reaction_document_json_v1(document_json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(document_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.reaction_document_json_v1(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Convert a rich reaction document to legacy RXN V2000 with structured loss
 * reporting. A lossy projection is never returned as if it were complete.
 * @param {string} document_json
 * @returns {string}
 */
export function reaction_document_to_rxn_v1(document_json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(document_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.reaction_document_to_rxn_v1(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Check whether a reaction SMILES matches a reaction SMARTS query.
 *
 * The middle section of the query supports agent alternatives separated by
 * `|`. This source-level API remains bounded and returns a typed JS error for
 * invalid input; the generated Node artifact is updated separately when the
 * wasm-bindgen toolchain is available.
 * @param {string} smarts
 * @param {string} reaction_smiles
 * @returns {boolean}
 */
export function reaction_smarts_match(smarts, reaction_smiles) {
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passStringToWasm0(smarts, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passStringToWasm0(reaction_smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
        throw e;
    }
    const ret = wasm.reaction_smarts_match(ptr0, len0, ptr1, len1);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return ret[0] !== 0;
}

/**
 * Read a four-dimensional DCD without dropping its fourth component. The
 * returned JSON frames contain `positions`, `cell` and `fourth`. The source
 * program defines the meaning and units of the fourth component. Files with
 * both fixed atoms and fourth coordinates are not supported.
 * @param {Uint8Array | number[]} data
 * @param {string} dcd_cell_angles
 * @returns {string}
 */
export function read_dcd_four_dimensional_json(data, dcd_cell_angles) {
    let deferred4_0;
    let deferred4_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArray8ToWasm0(data, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(dcd_cell_angles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.read_dcd_four_dimensional_json(ptr0, len0, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Decode a later frame from a fixed-atom DCD trajectory using positions from
 * its first frame. `reference_positions` is a flat Float64Array in Å, from
 * the same unchanged trajectory. The caller is responsible for matching it
 * to the source; incorrect reference coordinates cannot be detected here.
 * @param {Uint8Array | number[]} bytes
 * @param {Uint8Array | number[]} dcd_header
 * @param {Float64Array | number[]} reference_positions
 * @param {string} dcd_cell_angles
 * @returns {TrajectoryStreamFrame}
 */
export function read_fixed_dcd_frame(bytes, dcd_header, reference_positions, dcd_cell_angles) {
    let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3;
    try {
        ptr0 = passArray8ToWasm0(bytes, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArray8ToWasm0(dcd_header, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
        ptr2 = passArrayF64ToWasm0(reference_positions, wasm.__wbindgen_malloc);
        len2 = WASM_VECTOR_LEN;
        ptr3 = passStringToWasm0(dcd_cell_angles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len3 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 1, 1); }
        if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
        throw e;
    }
    const ret = wasm.read_fixed_dcd_frame(ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return TrajectoryStreamFrame.__wrap(ret[0]);
}

/**
 * Read concatenated GRO text as JSON records with common frames and source text.
 * @param {string} text
 * @returns {string}
 */
export function read_gro_trajectory_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.read_gro_trajectory_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Every structure of a file as JSON (title, atomic_numbers, positions,
 * cell, charges, energy, properties, residues, and `smiles` of the graph,
 * with bonds perceived for coordinate-only formats).
 * @param {string} text
 * @param {string} input_format
 * @param {string | null | undefined} file_name
 * @param {boolean} all_frames
 * @returns {string}
 */
export function read_structures_json(text, input_format, file_name, all_frames) {
    let deferred6_0;
    let deferred6_1;
    try {
        const val4 = +all_frames;
        let ptr0, len0, ptr1, len1, ptr2, len2;
        try {
            ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(input_format, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = isLikeNone(file_name) ? 0 : passStringToWasm0(file_name, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.read_structures_json(ptr0, len0, ptr1, len1, ptr2, len2, val4);
        var ptr5 = ret[0];
        var len5 = ret[1];
        if (ret[3]) {
            ptr5 = 0; len5 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred6_0 = ptr5;
        deferred6_1 = len5;
        return getStringFromWasm0(ptr5, len5);
    } finally {
        wasm.__wbindgen_free(deferred6_0, deferred6_1, 1);
    }
}

/**
 * Every structure as JSON, using a finite bond tolerance in Å.
 * @param {string} text
 * @param {string} input_format
 * @param {string | null | undefined} file_name
 * @param {boolean} all_frames
 * @param {number} bond_tolerance
 * @returns {string}
 */
export function read_structures_json_with_tolerance(text, input_format, file_name, all_frames, bond_tolerance) {
    let deferred7_0;
    let deferred7_1;
    try {
        const val4 = +all_frames;
        const val5 = +bond_tolerance;
        let ptr0, len0, ptr1, len1, ptr2, len2;
        try {
            ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(input_format, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = isLikeNone(file_name) ? 0 : passStringToWasm0(file_name, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.read_structures_json_with_tolerance(ptr0, len0, ptr1, len1, ptr2, len2, val4, val5);
        var ptr6 = ret[0];
        var len6 = ret[1];
        if (ret[3]) {
            ptr6 = 0; len6 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred7_0 = ptr6;
        deferred7_1 = len6;
        return getStringFromWasm0(ptr6, len6);
    } finally {
        wasm.__wbindgen_free(deferred7_0, deferred7_1, 1);
    }
}

/**
 * Decode exactly one frame from its bytes (for random access: record
 * `offset` / `byte_length` while streaming once, then read
 * `blob.slice(offset, offset + byte_length)`). DCD needs the file's header
 * bytes from `TrajectoryChunkReader.dcd_header()`.
 * @param {Uint8Array | number[]} bytes
 * @param {string} format
 * @param {Uint8Array | number[] | null | undefined} dcd_header
 * @param {string} dcd_cell_angles
 * @returns {TrajectoryStreamFrame}
 */
export function read_trajectory_frame(bytes, format, dcd_header, dcd_cell_angles) {
    let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3;
    try {
        ptr0 = passArray8ToWasm0(bytes, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passStringToWasm0(format, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len1 = WASM_VECTOR_LEN;
        ptr2 = isLikeNone(dcd_header) ? 0 : passArray8ToWasm0(dcd_header, wasm.__wbindgen_malloc);
        len2 = WASM_VECTOR_LEN;
        ptr3 = passStringToWasm0(dcd_cell_angles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len3 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 1, 1); }
        if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
        throw e;
    }
    const ret = wasm.read_trajectory_frame(ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return TrajectoryStreamFrame.__wrap(ret[0]);
}

/**
 * Read every frame of an XTC, TRR or DCD file; returns a JSON array of
 * frames. `dcd_cell_angles`: `"cosines"` (CHARMM/NAMD, chematic) or
 * `"degrees"`, `"charmm-matrix"`, or heuristic `"auto"`. The heuristic can
 * misclassify an ambiguous positive shape matrix. `"unambiguous"` rejects
 * conflicting numerically valid interpretations. Pass `"auto"` as the
 * format to detect XTC, TRR or DCD from the header.
 * @param {Uint8Array | number[]} data
 * @param {string} format
 * @param {string} dcd_cell_angles
 * @returns {string}
 */
export function read_trajectory_json(data, format, dcd_cell_angles) {
    let deferred5_0;
    let deferred5_1;
    try {
        let ptr0, len0, ptr1, len1, ptr2, len2;
        try {
            ptr0 = passArray8ToWasm0(data, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(format, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passStringToWasm0(dcd_cell_angles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.read_trajectory_json(ptr0, len0, ptr1, len1, ptr2, len2);
        var ptr4 = ret[0];
        var len4 = ret[1];
        if (ret[3]) {
            ptr4 = 0; len4 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred5_0 = ptr4;
        deferred5_1 = len4;
        return getStringFromWasm0(ptr4, len4);
    } finally {
        wasm.__wbindgen_free(deferred5_0, deferred5_1, 1);
    }
}

/**
 * Read frames and report TRR fields omitted by the common representation.
 * The report does not audit XTC/DCD headers or numeric precision.
 * @param {Uint8Array | number[]} data
 * @param {string} format
 * @param {string} dcd_cell_angles
 * @returns {string}
 */
export function read_trajectory_with_source_losses_json(data, format, dcd_cell_angles) {
    let deferred5_0;
    let deferred5_1;
    try {
        let ptr0, len0, ptr1, len1, ptr2, len2;
        try {
            ptr0 = passArray8ToWasm0(data, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(format, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passStringToWasm0(dcd_cell_angles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.read_trajectory_with_source_losses_json(ptr0, len0, ptr1, len1, ptr2, len2);
        var ptr4 = ret[0];
        var len4 = ret[1];
        if (ret[3]) {
            ptr4 = 0; len4 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred5_0 = ptr4;
        deferred5_1 = len4;
        return getStringFromWasm0(ptr4, len4);
    } finally {
        wasm.__wbindgen_free(deferred5_0, deferred5_1, 1);
    }
}

/**
 * Read TRR frames as JSON, retaining lambda, virial, pressure and precision.
 * Positions/cell are in Å, velocities in Å/ps and forces in kJ/(mol nm).
 * @param {Uint8Array | number[]} data
 * @returns {string}
 */
export function read_trr_native_json(data) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passArray8ToWasm0(data, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.read_trr_native_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * `Recap.RecapDecompose`: JSON `{nodes:[{smiles,children,parents}], leaves, all_children}`;
 * node 0 is the input, `leaves` is the standard RECAP fragment set.
 * @param {MolHandle} mol
 * @param {number} min_fragment_size
 * @returns {string}
 */
export function recap_decompose_json(mol, min_fragment_size) {
    let deferred2_0;
    let deferred2_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.recap_decompose_json(mol.__wbg_ptr, min_fragment_size);
        var ptr1 = ret[0];
        var len1 = ret[1];
        if (ret[3]) {
            ptr1 = 0; len1 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred2_0 = ptr1;
        deferred2_1 = len1;
        return getStringFromWasm0(ptr1, len1);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Return a copy of the molecule with all explicit hydrogen atoms removed.
 * @param {MolHandle} mol
 * @returns {MolHandle}
 */
export function remove_hydrogens(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.remove_hydrogens(mol.__wbg_ptr);
    return MolHandle.__wrap(ret);
}

/**
 * Opt-in exact tetrahedral cleanup. Both index and budget must be JS numbers
 * containing integers (bool/string/null are rejected). The kernel caps inputs
 * at 64 atoms/128 bonds and max_visits at 10000000. Errors throw without a result.
 * @param {MolHandle} mol
 * @param {any} atom_index
 * @param {any} max_visits
 * @returns {TetrahedralCleanupResult}
 */
export function remove_redundant_tetrahedral_stereo(mol, atom_index, max_visits) {
    _assertClass(mol, MolHandle);
    const ret = wasm.remove_redundant_tetrahedral_stereo(mol.__wbg_ptr, atom_index, max_visits);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return TetrahedralCleanupResult.__wrap(ret[0]);
}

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
 * @param {MolHandle} mol
 * @param {number} max_results
 * @param {string} reaction_class
 * @returns {string}
 */
export function retro_disconnect_json(mol, max_results, reaction_class) {
    let deferred4_0;
    let deferred4_1;
    try {
        _assertClass(mol, MolHandle);
        const val2 = +max_results;
        const ptr0 = passStringToWasm0(reaction_class, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.retro_disconnect_json(mol.__wbg_ptr, val2, ptr0, len0);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Label-stable R-group decomposition returned as RDKit-style table columns.
 *
 * `core_smarts` accepts the bounded mapped-core contract used by Rust and
 * Python: terminal mapped wildcards such as `[*:2]`, or mapped core atoms.
 * The returned JSON object contains `Core`, `R1`, `R2`, ... arrays parallel
 * to the input rows. Unmatched rows and absent substituents are `null`.
 * Output fragments retain their mapped attachment wildcard. The legacy
 * [`super::rgroup_decompose_json`] function is unchanged.
 * @param {string} smiles_json
 * @param {string} core_smarts
 * @returns {string}
 */
export function rgroup_decompose_columns_json(smiles_json, core_smarts) {
    let deferred4_0;
    let deferred4_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(smiles_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(core_smarts, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.rgroup_decompose_columns_json(ptr0, len0, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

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
 * @param {string} smiles_json
 * @param {string} core_smarts
 * @returns {string}
 */
export function rgroup_decompose_json(smiles_json, core_smarts) {
    let deferred4_0;
    let deferred4_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(smiles_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(core_smarts, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.rgroup_decompose_json(ptr0, len0, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Ring family classification and detection as JSON.
 * Returns an array of ring families with their atoms, ring indices, and topology kind.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function ring_families_json(mol) {
    let deferred2_0;
    let deferred2_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.ring_families_json(mol.__wbg_ptr);
        var ptr1 = ret[0];
        var len1 = ret[1];
        if (ret[3]) {
            ptr1 = 0; len1 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred2_0 = ptr1;
        deferred2_1 = len1;
        return getStringFromWasm0(ptr1, len1);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Validate the local CJSON profile and retain the exact UTF-8 source.
 * @param {string} text
 * @returns {string}
 */
export function roundtrip_cjson_record(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.roundtrip_cjson_record(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Exact bounded XML 1.0 CML source retention. Requires one CML-namespace
 * molecule root; rejects nested molecules/DTDs. Chemistry, references and
 * stereo remain opaque, with no interpretation or schema validation promised.
 * @param {string} text
 * @returns {string}
 */
export function roundtrip_cml_source(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.roundtrip_cml_source(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Retain all explicit Cartesian Link1 jobs as exact source; no job selection.
 * Budgets are cumulative. Opaque sections and external resources are not interpreted.
 * @param {string} text
 * @returns {string}
 */
export function roundtrip_gjf_document(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.roundtrip_gjf_document(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Retain exact single Cartesian GJF source without regenerating job sections.
 * Opaque sections are not interpreted; no external files are opened.
 * @param {string} text
 * @returns {string}
 */
export function roundtrip_gjf_record(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.roundtrip_gjf_record(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Validate a single HIN record and retain exact source text and line endings.
 * @param {string} text
 * @returns {string}
 */
export function roundtrip_hin_record(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.roundtrip_hin_record(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Validate one MOL2 record and preserve its exact source, including metadata.
 * @param {string} text
 * @returns {string}
 */
export function roundtrip_mol2_record(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.roundtrip_mol2_record(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Validate one V3000 MOL block and return its exact source.
 *
 * Unlike the topology-only [`mol_from_v3000_block`] + [`to_mol_v3000_block`]
 * pair, this retains 3D coordinate tokens, IDs, source ordering and opaque
 * fields including SGROUP and COLLECTION. No normalization or opaque chemistry
 * verification is promised. The typed SGroup view remains available through
 * [`v3000_sgroups_json`].
 * @param {string} block
 * @returns {string}
 */
export function roundtrip_mol_v3000_block(block) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(block, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.roundtrip_mol_v3000_block(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Validate every local-profile SDF record and retain exact UTF-8 source.
 * No partial output on record/limit failure. Opaque metadata/stereo is not
 * interpreted or edited. Bounds: 1 MB input/record, 10000 records/total atoms.
 * @param {string} text
 * @returns {string}
 */
export function roundtrip_sdf_source(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.roundtrip_sdf_source(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Apply a SMIRKS reaction template and return product SMILES as a JSON string.
 *
 * `reactants_smiles`: pipe-separated SMILES, one per reactant slot in the SMIRKS.
 * Returns a JSON array of arrays: `[["product_smi", …], …]`.
 * Returns a JS error on parse failure or arity mismatch.
 * Product-template E/Z is resolved after all reactants are assembled, so an
 * unspecified product double bond does not depend on reactant order.
 * @param {string} smirks
 * @param {string} reactants_smiles
 * @returns {string}
 */
export function run_reactants(smirks, reactants_smiles) {
    let deferred4_0;
    let deferred4_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(smirks, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(reactants_smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.run_reactants(ptr0, len0, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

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
 * @param {string} smirks
 * @param {string} reactants_smiles
 * @param {boolean} rdkit_compat
 * @returns {string}
 */
export function run_reactants_checked(smirks, reactants_smiles, rdkit_compat) {
    let deferred4_0;
    let deferred4_1;
    try {
        const val3 = +rdkit_compat;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(smirks, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(reactants_smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.run_reactants_checked(ptr0, len0, ptr1, len1, val3);
        deferred4_0 = ret[0];
        deferred4_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Parse an MDL RXN V2000 file into the typed reaction-document JSON
 * contract shared with the Rust and Python bindings.
 * @param {string} text
 * @returns {string}
 */
export function rxn_document_from_rxn(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.rxn_document_from_rxn(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write typed reaction-document JSON as MDL RXN V2000. Unsupported rich
 * fields return an error instead of being silently discarded.
 * @param {string} document_json
 * @returns {string}
 */
export function rxn_document_to_rxn(document_json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(document_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.rxn_document_to_rxn(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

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
 * @param {string} smiles_batch
 * @param {string} delimiter
 * @returns {string}
 */
export function screen_smiles_json(smiles_batch, delimiter) {
    let deferred3_0;
    let deferred3_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(smiles_batch, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(delimiter, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.screen_smiles_json(ptr0, len0, ptr1, len1);
        deferred3_0 = ret[0];
        deferred3_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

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
 * @param {string} smiles_json
 * @param {string} names_json
 * @param {string} props_json
 * @returns {string}
 */
export function sdf_from_records_json(smiles_json, names_json, props_json) {
    let deferred5_0;
    let deferred5_1;
    try {
        let ptr0, len0, ptr1, len1, ptr2, len2;
        try {
            ptr0 = passStringToWasm0(smiles_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(names_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passStringToWasm0(props_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.sdf_from_records_json(ptr0, len0, ptr1, len1, ptr2, len2);
        var ptr4 = ret[0];
        var len4 = ret[1];
        if (ret[3]) {
            ptr4 = 0; len4 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred5_0 = ptr4;
        deferred5_1 = len4;
        return getStringFromWasm0(ptr4, len4);
    } finally {
        wasm.__wbindgen_free(deferred5_0, deferred5_1, 1);
    }
}

/**
 * Return one deterministic, resumable SDF batch as a JSON manifest.
 *
 * `offset` is the zero-based input record to start at and `batch_size` is
 * bounded by [`crate::WASM_MAX_BATCH_ITEMS`]. Invalid records stay inline as
 * `status: "rejected"` and a parser `error` string; callers can stop requesting later batches to cancel
 * work without a background queue or hidden buffering.
 * @param {string} sdf
 * @param {number} offset
 * @param {number} batch_size
 * @returns {string}
 */
export function sdf_records_batch_json(sdf, offset, batch_size) {
    let deferred5_0;
    let deferred5_1;
    try {
        const val2 = +offset;
        const val3 = +batch_size;
        const ptr0 = passStringToWasm0(sdf, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.sdf_records_batch_json(ptr0, len0, val2, val3);
        var ptr4 = ret[0];
        var len4 = ret[1];
        if (ret[3]) {
            ptr4 = 0; len4 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred5_0 = ptr4;
        deferred5_1 = len4;
        return getStringFromWasm0(ptr4, len4);
    } finally {
        wasm.__wbindgen_free(deferred5_0, deferred5_1, 1);
    }
}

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
 * @param {string} sdf
 * @returns {string}
 */
export function sdf_to_records_json(sdf) {
    let deferred2_0;
    let deferred2_1;
    try {
        const ptr0 = passStringToWasm0(sdf, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.sdf_to_records_json(ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Parse an SDF string and return a JSON array of canonical SMILES strings.
 *
 * Invalid records are represented as `null` in the array.
 * @param {string} sdf
 * @returns {string}
 */
export function sdf_to_smiles_json(sdf) {
    let deferred2_0;
    let deferred2_1;
    try {
        const ptr0 = passStringToWasm0(sdf, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.sdf_to_smiles_json(ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Search by a JSON object containing optional `period`, `group`, `block`,
 * `category` and `min_electronegativity`. Returns an array of atomic numbers
 * and symbols in atomic-number order. Missing electronegativity does not
 * match a minimum. Unknown fields and invalid block names are rejected.
 * @param {string} query
 * @returns {string}
 */
export function search_elements_json(query) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(query, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.search_elements_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Apply an explicit Markush selection command to a semantic model JSON.
 * @param {string} model_json
 * @param {string} command_json
 * @returns {string}
 */
export function semantic_apply_json_command(model_json, command_json) {
    let deferred4_0;
    let deferred4_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(model_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(command_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.semantic_apply_json_command(ptr0, len0, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Expand a validated semantic model against a base SMILES and return the
 * expanded graph plus source-to-expanded atom mapping.
 * @param {string} base_smiles
 * @param {string} model_json
 * @returns {string}
 */
export function semantic_expand_json(base_smiles, model_json) {
    let deferred4_0;
    let deferred4_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(base_smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(model_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.semantic_expand_json(ptr0, len0, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Expand a validated semantic model with explicit finite atom/repeat budgets.
 * @param {string} base_smiles
 * @param {string} model_json
 * @param {number} max_atoms
 * @param {number} max_repeat_count
 * @returns {string}
 */
export function semantic_expand_json_with_limits(base_smiles, model_json, max_atoms, max_repeat_count) {
    let deferred6_0;
    let deferred6_1;
    try {
        const val3 = +max_atoms;
        const val4 = +max_repeat_count;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(base_smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(model_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.semantic_expand_json_with_limits(ptr0, len0, ptr1, len1, val3, val4);
        var ptr5 = ret[0];
        var len5 = ret[1];
        if (ret[3]) {
            ptr5 = 0; len5 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred6_0 = ptr5;
        deferred6_1 = len5;
        return getStringFromWasm0(ptr5, len5);
    } finally {
        wasm.__wbindgen_free(deferred6_0, deferred6_1, 1);
    }
}

/**
 * Validate and normalize a typed Markush/polymer semantic model JSON.
 * @param {string} model_json
 * @returns {string}
 */
export function semantic_model_json(model_json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(model_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.semantic_model_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Set angle i-j-k in degrees and return updated coordinate JSON.
 *
 * Atoms i and j stay fixed; atom k and its side of the graph rotate
 * together. If both angle bonds belong to a ring the operation is rejected.
 * @param {MolHandle} mol
 * @param {string} coords_json
 * @param {number} i
 * @param {number} j
 * @param {number} k
 * @param {number} angle_deg
 * @returns {string}
 */
export function set_bond_angle_from_coords_json(mol, coords_json, i, j, k, angle_deg) {
    let deferred7_0;
    let deferred7_1;
    try {
        _assertClass(mol, MolHandle);
        const val2 = +i;
        const val3 = +j;
        const val4 = +k;
        const val5 = +angle_deg;
        const ptr0 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.set_bond_angle_from_coords_json(mol.__wbg_ptr, ptr0, len0, val2, val3, val4, val5);
        var ptr6 = ret[0];
        var len6 = ret[1];
        if (ret[3]) {
            ptr6 = 0; len6 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred7_0 = ptr6;
        deferred7_1 = len6;
        return getStringFromWasm0(ptr6, len6);
    } finally {
        wasm.__wbindgen_free(deferred7_0, deferred7_1, 1);
    }
}

/**
 * Set bond length i-j in caller-supplied coordinates and return updated JSON.
 *
 * Atom i stays fixed; atom j and its side of the graph move together. Ring
 * bonds are rejected, following RDKit's `SetBondLength` contract.
 * @param {MolHandle} mol
 * @param {string} coords_json
 * @param {number} i
 * @param {number} j
 * @param {number} length
 * @returns {string}
 */
export function set_bond_length_from_coords_json(mol, coords_json, i, j, length) {
    let deferred6_0;
    let deferred6_1;
    try {
        _assertClass(mol, MolHandle);
        const val2 = +i;
        const val3 = +j;
        const val4 = +length;
        const ptr0 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.set_bond_length_from_coords_json(mol.__wbg_ptr, ptr0, len0, val2, val3, val4);
        var ptr5 = ret[0];
        var len5 = ret[1];
        if (ret[3]) {
            ptr5 = 0; len5 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred6_0 = ptr5;
        deferred6_1 = len5;
        return getStringFromWasm0(ptr5, len5);
    } finally {
        wasm.__wbindgen_free(deferred6_0, deferred6_1, 1);
    }
}

/**
 * Set dihedral i-j-k-l in degrees and return updated coordinate JSON.
 *
 * The central j-k bond must exist and must not belong to a ring.
 * @param {MolHandle} mol
 * @param {string} coords_json
 * @param {number} i
 * @param {number} j
 * @param {number} k
 * @param {number} l
 * @param {number} angle_deg
 * @returns {string}
 */
export function set_dihedral_from_coords_json(mol, coords_json, i, j, k, l, angle_deg) {
    let deferred8_0;
    let deferred8_1;
    try {
        _assertClass(mol, MolHandle);
        const val2 = +i;
        const val3 = +j;
        const val4 = +k;
        const val5 = +l;
        const val6 = +angle_deg;
        const ptr0 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.set_dihedral_from_coords_json(mol.__wbg_ptr, ptr0, len0, val2, val3, val4, val5, val6);
        var ptr7 = ret[0];
        var len7 = ret[1];
        if (ret[3]) {
            ptr7 = 0; len7 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred8_0 = ptr7;
        deferred8_1 = len7;
        return getStringFromWasm0(ptr7, len7);
    } finally {
        wasm.__wbindgen_free(deferred8_0, deferred8_1, 1);
    }
}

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
 * @param {string} smiles
 * @param {number} a
 * @param {number} b
 * @param {number} c
 * @param {number} d
 * @param {number} angle_deg
 * @returns {string}
 */
export function set_dihedral_json(smiles, a, b, c, d, angle_deg) {
    let deferred8_0;
    let deferred8_1;
    try {
        const val2 = +a;
        const val3 = +b;
        const val4 = +c;
        const val5 = +d;
        const val6 = +angle_deg;
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.set_dihedral_json(ptr0, len0, val2, val3, val4, val5, val6);
        var ptr7 = ret[0];
        var len7 = ret[1];
        if (ret[3]) {
            ptr7 = 0; len7 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred8_0 = ptr7;
        deferred8_1 = len7;
        return getStringFromWasm0(ptr7, len7);
    } finally {
        wasm.__wbindgen_free(deferred8_0, deferred8_1, 1);
    }
}

/**
 * 3D shape descriptors as a JSON object.
 *
 * Keys: `pmi1`, `pmi2`, `pmi3`, `npr1`, `npr2`, `asphericity`, `eccentricity`,
 * `radiusOfGyration`, `planeOfBestFit`.  Non-finite values (e.g. single-atom
 * molecules where pmi3 = 0) are serialised as JSON `null`.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function shape_descriptors_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.shape_descriptors_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Decoded asymmetric unit as JSON: names, atomic numbers, fractional and
 * Cartesian (Å) positions, occupancies, lattice.
 * @param {string} text
 * @returns {string}
 */
export function shelx_geometry_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.shelx_geometry_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * SlogP_VSA descriptors (12 bins) as a JSON array.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function slogp_vsa_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.slogp_vsa_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Find all substructure matches of a SMARTS pattern in `mol`.
 *
 * Returns JSON array of arrays of atom indices (sorted, 0-based).
 * Example: `[[0,1,2],[3,4,5]]` — two matches.
 * Returns `"[]"` if no match. Returns a JS error on invalid SMARTS.
 * Isotopes in the query are checked, as in RDKit (`[13C]` does not match an
 * unlabelled carbon); use `smarts_match_atoms_with_config` with
 * `{"useIsotopes": false}` to ignore them.
 * @param {string} smarts
 * @param {MolHandle} mol
 * @returns {string}
 */
export function smarts_match_atoms(smarts, mol) {
    let deferred3_0;
    let deferred3_1;
    try {
        _assertClass(mol, MolHandle);
        const ptr0 = passStringToWasm0(smarts, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.smarts_match_atoms(ptr0, len0, mol.__wbg_ptr);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Like `smarts_match_atoms` but with explicit chirality matching control.
 *
 * When `use_chirality=true`, SMARTS chirality primitives `[@]` and `[@@]` are
 * matched against the target molecule's stereochemistry, as in `smarts_match_atoms`.
 * When `false`, chirality is ignored (RDKit default).
 * @param {string} smarts
 * @param {MolHandle} mol
 * @param {boolean} use_chirality
 * @returns {string}
 */
export function smarts_match_atoms_with_chirality(smarts, mol, use_chirality) {
    let deferred4_0;
    let deferred4_1;
    try {
        _assertClass(mol, MolHandle);
        const val2 = +use_chirality;
        const ptr0 = passStringToWasm0(smarts, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.smarts_match_atoms_with_chirality(ptr0, len0, mol.__wbg_ptr, val2);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Match SMARTS with optional `useChirality` (default `true`) and
 * `useIsotopes` (default `true`, as in RDKit) JSON flags.
 * Returns sorted atom indices for each hit. The existing WASM match and visit
 * limits apply. Pass `{}` to use the default settings.
 * @param {string} smarts
 * @param {MolHandle} mol
 * @param {string} config_json
 * @returns {string}
 */
export function smarts_match_atoms_with_config(smarts, mol, config_json) {
    let deferred4_0;
    let deferred4_1;
    try {
        _assertClass(mol, MolHandle);
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(smarts, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(config_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.smarts_match_atoms_with_config(ptr0, len0, mol.__wbg_ptr, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Serialise a JSON array of SMILES to an SDF string.
 *
 * Generates 2D coordinates for each molecule.  Property data can be
 * included by using `sdf_from_records_json` instead.
 * @param {string} smiles_json
 * @returns {string}
 */
export function smiles_array_to_sdf(smiles_json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(smiles_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.smiles_array_to_sdf(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Convert a SMILES to a minimal Tripos MOL2 string (no 3D coordinates).
 *
 * Optional `atom_bond_adjacent=true` emits ATOM → BOND → UNITY. Some
 * readers (including Open Babel 3.2.1) ignore UNITY charges in this order.
 * Omit it to retain existing bytes. Returns `"error:<msg>"` on parse failure.
 * @param {string} smiles
 * @param {boolean | null} [atom_bond_adjacent]
 * @returns {string}
 */
export function smiles_to_mol2(smiles, atom_bond_adjacent) {
    let deferred2_0;
    let deferred2_1;
    try {
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.smiles_to_mol2(ptr0, len0, isLikeNone(atom_bond_adjacent) ? 0xFFFFFF : atom_bond_adjacent ? 1 : 0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Generate screened 3D MOL2 from one SMILES and check chematic's read-back.
 * Other MOL2 readers may interpret the output differently.
 * @param {string} smiles
 * @param {number} random_seed
 * @param {number} max_seeds
 * @returns {string}
 */
export function smiles_to_mol2_3d_checked(smiles, random_seed, max_seeds) {
    let deferred5_0;
    let deferred5_1;
    try {
        const val2 = +random_seed;
        const val3 = +max_seeds;
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.smiles_to_mol2_3d_checked(ptr0, len0, val2, val3);
        var ptr4 = ret[0];
        var len4 = ret[1];
        if (ret[3]) {
            ptr4 = 0; len4 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred5_0 = ptr4;
        deferred5_1 = len4;
        return getStringFromWasm0(ptr4, len4);
    } finally {
        wasm.__wbindgen_free(deferred5_0, deferred5_1, 1);
    }
}

/**
 * Return JSON with `text`, `format`, and `mol2_rejection` (null on success).
 * Other readers may interpret the output differently.
 * @param {string} smiles
 * @param {number} random_seed
 * @param {number} max_seeds
 * @returns {string}
 */
export function smiles_to_mol2_or_mol_checked(smiles, random_seed, max_seeds) {
    let deferred5_0;
    let deferred5_1;
    try {
        const val2 = +random_seed;
        const val3 = +max_seeds;
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.smiles_to_mol2_or_mol_checked(ptr0, len0, val2, val3);
        var ptr4 = ret[0];
        var len4 = ret[1];
        if (ret[3]) {
            ptr4 = 0; len4 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred5_0 = ptr4;
        deferred5_1 = len4;
        return getStringFromWasm0(ptr4, len4);
    } finally {
        wasm.__wbindgen_free(deferred5_0, deferred5_1, 1);
    }
}

/**
 * Write a molecule to AutoDock PDBQT format.
 *
 * `coords_json` — JSON array of `[x,y,z]` arrays (Å). Pass `"[]"` for zero coords.
 * `charges_json` — JSON array of partial charges. Pass `"[]"` to write zeros.
 * `name` — ligand name for the REMARK header.
 *
 * Returns the PDBQT string, or `"error:<msg>"` on failure.
 * @param {string} smiles
 * @param {string} coords_json
 * @param {string} charges_json
 * @param {string} name
 * @returns {string}
 */
export function smiles_to_pdbqt(smiles, coords_json, charges_json, name) {
    let deferred5_0;
    let deferred5_1;
    try {
        let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3;
        try {
            ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passStringToWasm0(charges_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = passStringToWasm0(name, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len3 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 1, 1); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.smiles_to_pdbqt(ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3);
        deferred5_0 = ret[0];
        deferred5_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred5_0, deferred5_1, 1);
    }
}

/**
 * Write rigid PDBQT or throw for malformed/unrepresentable input. Coordinates
 * are JSON [x,y,z] arrays in Å; charges are JSON numbers in e. Both arrays must
 * contain exactly one value per graph atom, including explicit H. No defaults,
 * charge calculation, atom removal or ligand torsion preparation are applied.
 * AutoDock types retain the legacy heuristic, with unknown `X` types rejected.
 * Isotopes are refused; smiles_to_pdbqt_isotope_projection records their omission.
 * @param {string} smiles
 * @param {string} coords_json
 * @param {string} charges_json
 * @param {string} name
 * @returns {string}
 */
export function smiles_to_pdbqt_checked(smiles, coords_json, charges_json, name) {
    let deferred6_0;
    let deferred6_1;
    try {
        let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3;
        try {
            ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passStringToWasm0(charges_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = passStringToWasm0(name, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len3 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 1, 1); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.smiles_to_pdbqt_checked(ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3);
        var ptr5 = ret[0];
        var len5 = ret[1];
        if (ret[3]) {
            ptr5 = 0; len5 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred6_0 = ptr5;
        deferred6_1 = len5;
        return getStringFromWasm0(ptr5, len5);
    } finally {
        wasm.__wbindgen_free(deferred6_0, deferred6_1, 1);
    }
}

/**
 * Explicit isotope projection. Returns JSON {pdbqt, isotopes_omitted} with
 * zero-based source_atom_index, one-based pdbqt_serial, atomic_number and
 * mass_number for each label omitted from PDBQT. Retains all explicit atoms,
 * without H merging, charge recalculation or ligand torsion preparation.
 * @param {string} smiles
 * @param {string} coords_json
 * @param {string} charges_json
 * @param {string} name
 * @returns {string}
 */
export function smiles_to_pdbqt_isotope_projection(smiles, coords_json, charges_json, name) {
    let deferred6_0;
    let deferred6_1;
    try {
        let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3;
        try {
            ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passStringToWasm0(charges_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = passStringToWasm0(name, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len3 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 1, 1); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.smiles_to_pdbqt_isotope_projection(ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3);
        var ptr5 = ret[0];
        var len5 = ret[1];
        if (ret[3]) {
            ptr5 = 0; len5 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred6_0 = ptr5;
        deferred6_1 = len5;
        return getStringFromWasm0(ptr5, len5);
    } finally {
        wasm.__wbindgen_free(deferred6_0, deferred6_1, 1);
    }
}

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
 * @param {string} smiles
 * @param {Uint32Array | number[]} atoms
 * @param {Uint32Array | number[]} bonds
 * @param {string} color
 * @returns {string}
 */
export function smiles_to_svg_highlighted(smiles, atoms, bonds, color) {
    let deferred6_0;
    let deferred6_1;
    try {
        let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3;
        try {
            ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArray32ToWasm0(atoms, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passArray32ToWasm0(bonds, wasm.__wbindgen_malloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = passStringToWasm0(color, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len3 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 1, 1); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 4, 4); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 4, 4); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.smiles_to_svg_highlighted(ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3);
        var ptr5 = ret[0];
        var len5 = ret[1];
        if (ret[3]) {
            ptr5 = 0; len5 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred6_0 = ptr5;
        deferred6_1 = len5;
        return getStringFromWasm0(ptr5, len5);
    } finally {
        wasm.__wbindgen_free(deferred6_0, deferred6_1, 1);
    }
}

/**
 * SMR_VSA descriptors (10 bins) as a JSON array.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function smr_vsa_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.smr_vsa_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Smallest Set of Smallest Rings (SSSR) as a JSON array of atom-index arrays.
 *
 * Example return value for naphthalene:
 * `[[0,1,2,3,4,5],[5,6,7,8,9,4]]`
 * @param {MolHandle} mol
 * @returns {string}
 */
export function sssr_rings_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.sssr_rings_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Standard IUPAC InChI (`InChI=1S/...`) from SMILES, computed by the bundled
 * IUPAC InChI library 1.07.5 (the same output as the native builds, unlike
 * the non-standard [`inchi_from_smiles`]). Throws on a parse error or when
 * the library refuses the molecule. Needs the `standard-inchi` feature (on
 * in the published npm package).
 * @param {string} smiles
 * @returns {string}
 */
export function standard_inchi_from_smiles(smiles) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.standard_inchi_from_smiles(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Standard IUPAC InChIKey (`XXXXXXXXXXXXXX-XXXXXXXXSA-N`) from SMILES; see
 * [`standard_inchi_from_smiles`].
 * @param {string} smiles
 * @returns {string}
 */
export function standard_inchikey_from_smiles(smiles) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.standard_inchikey_from_smiles(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Standardize a SMILES string and return the canonical SMILES of the result.
 *
 * Same as Python `Mol.standardize()` and Rust `standardize` with the default
 * options: keeps every fragment, neutralizes charges, removes explicit
 * hydrogens and picks the canonical tautomer. For other choices use
 * `standardize_smiles_report_json`; up to 1.4 this function kept the largest
 * fragment and neutralized it, which are its first two flags.
 * Returns `"error:<msg>"` on parse failure.
 * @param {string} smiles
 * @returns {string}
 */
export function standardize_smiles(smiles) {
    let deferred2_0;
    let deferred2_1;
    try {
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.standardize_smiles(ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Standardize a SMILES string and return result SMILES plus an audit report as JSON.
 *
 * Boolean flags map directly to `StandardizeOptions`.
 * Returns `"error:<msg>"` on parse or serialization failure.
 * @param {string} smiles
 * @param {boolean} largest_fragment_only
 * @param {boolean} neutralize_charges
 * @param {boolean} remove_explicit_h
 * @param {boolean} canonical_tautomer
 * @returns {string}
 */
export function standardize_smiles_report_json(smiles, largest_fragment_only, neutralize_charges, remove_explicit_h, canonical_tautomer) {
    let deferred6_0;
    let deferred6_1;
    try {
        const val2 = +largest_fragment_only;
        const val3 = +neutralize_charges;
        const val4 = +remove_explicit_h;
        const val5 = +canonical_tautomer;
        const ptr0 = passStringToWasm0(smiles, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.standardize_smiles_report_json(ptr0, len0, val2, val3, val4, val5);
        deferred6_0 = ret[0];
        deferred6_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred6_0, deferred6_1, 1);
    }
}

export function start() {
    wasm.start();
}

/**
 * Compute the stereo Parent and return a status-shaped JSON result.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function stereo_parent_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.stereo_parent_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Analyze a rich reaction document's explicit atom/isotope inventory and
 * formal charges. The returned JSON includes evidence scope, per-step
 * diagnostics, and a status that does not imply chemical completeness.
 * Returns `error:<msg>` when the document or a component is invalid.
 * @param {string} document_json
 * @returns {string}
 */
export function stoichiometry_report_json(document_json) {
    let deferred2_0;
    let deferred2_1;
    try {
        const ptr0 = passStringToWasm0(document_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.stoichiometry_report_json(ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Compute the composed Super Parent with explicit resource limits.
 * @param {MolHandle} mol
 * @param {number} max_transforms
 * @param {number} max_tautomers
 * @param {bigint | null} [timeout_ms]
 * @returns {string}
 */
export function super_parent_json(mol, max_transforms, max_tautomers, timeout_ms) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.super_parent_json(mol.__wbg_ptr, max_transforms, max_tautomers, !isLikeNone(timeout_ms), isLikeNone(timeout_ms) ? BigInt(0) : timeout_ms);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Compute the composed Super Parent and expose every ordered stage.
 * @param {MolHandle} mol
 * @param {number} max_transforms
 * @param {number} max_tautomers
 * @param {bigint | null} [timeout_ms]
 * @returns {string}
 */
export function super_parent_report_json(mol, max_transforms, max_tautomers, timeout_ms) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.super_parent_report_json(mol.__wbg_ptr, max_transforms, max_tautomers, !isLikeNone(timeout_ms), isLikeNone(timeout_ms) ? BigInt(0) : timeout_ms);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Area, vertex normals, and signed volume when consistently edge-closed.
 * Does not establish self-intersection freedom or correct shell nesting.
 * @param {string} mesh_json
 * @returns {string}
 */
export function surface_mesh_metrics_json(mesh_json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(mesh_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.surface_mesh_metrics_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Tanimoto similarity between two molecules using AtomPair fingerprints.
 * @param {MolHandle} a
 * @param {MolHandle} b
 * @returns {number}
 */
export function tanimoto_atom_pair(a, b) {
    _assertClass(a, MolHandle);
    _assertClass(b, MolHandle);
    const ret = wasm.tanimoto_atom_pair(a.__wbg_ptr, b.__wbg_ptr);
    return ret;
}

/**
 * Tanimoto similarity between two molecules using ECFP4 fingerprints.
 * @param {MolHandle} a
 * @param {MolHandle} b
 * @returns {number}
 */
export function tanimoto_ecfp4(a, b) {
    _assertClass(a, MolHandle);
    _assertClass(b, MolHandle);
    const ret = wasm.tanimoto_ecfp4(a.__wbg_ptr, b.__wbg_ptr);
    return ret;
}

/**
 * Tanimoto similarity between `a` and `b` using ECFP6 fingerprints.
 * @param {MolHandle} a
 * @param {MolHandle} b
 * @returns {number}
 */
export function tanimoto_ecfp6(a, b) {
    _assertClass(a, MolHandle);
    _assertClass(b, MolHandle);
    const ret = wasm.tanimoto_ecfp6(a.__wbg_ptr, b.__wbg_ptr);
    return ret;
}

/**
 * Tanimoto similarity between two molecules using FCFP4 fingerprints (pharmacophore-based).
 * @param {MolHandle} a
 * @param {MolHandle} b
 * @returns {number}
 */
export function tanimoto_fcfp4(a, b) {
    _assertClass(a, MolHandle);
    _assertClass(b, MolHandle);
    const ret = wasm.tanimoto_fcfp4(a.__wbg_ptr, b.__wbg_ptr);
    return ret;
}

/**
 * Tanimoto similarity between `a` and `b` using FCFP6 (radius-3 pharmacophore) fingerprints.
 * @param {MolHandle} a
 * @param {MolHandle} b
 * @returns {number}
 */
export function tanimoto_fcfp6(a, b) {
    _assertClass(a, MolHandle);
    _assertClass(b, MolHandle);
    const ret = wasm.tanimoto_fcfp6(a.__wbg_ptr, b.__wbg_ptr);
    return ret;
}

/**
 * Tanimoto similarity between `a` and `b` using MACCS 166-bit fingerprints.
 * @param {MolHandle} a
 * @param {MolHandle} b
 * @returns {number}
 */
export function tanimoto_maccs(a, b) {
    _assertClass(a, MolHandle);
    _assertClass(b, MolHandle);
    const ret = wasm.tanimoto_maccs(a.__wbg_ptr, b.__wbg_ptr);
    return ret;
}

/**
 * Tanimoto-like similarity between two SMILES via MHFP (MinHash Jaccard approximation).
 * @param {string} smi1
 * @param {string} smi2
 * @returns {number}
 */
export function tanimoto_mhfp_smiles(smi1, smi2) {
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passStringToWasm0(smi1, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passStringToWasm0(smi2, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
        throw e;
    }
    const ret = wasm.tanimoto_mhfp_smiles(ptr0, len0, ptr1, len1);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return ret[0];
}

/**
 * Compute ECFP4 Tanimoto similarity from one query SMILES to all db SMILES (dense output).
 *
 * `db_smiles_json`: JSON array of SMILES strings (max 1024 via WASM_MAX_BATCH_ITEMS).
 *
 * Returns a flat JSON array of f32 scores, one per db entry, e.g. `[0.12,0.0,0.85]`.
 * No zero-filtering: the length always equals the number of db entries.
 * Returns `"error:<msg>"` on parse failure or oversized input.
 * @param {string} query_smi
 * @param {string} db_smiles_json
 * @returns {string}
 */
export function tanimoto_row_json(query_smi, db_smiles_json) {
    let deferred3_0;
    let deferred3_1;
    try {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(query_smi, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(db_smiles_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.tanimoto_row_json(ptr0, len0, ptr1, len1);
        deferred3_0 = ret[0];
        deferred3_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Tanimoto similarity between two molecules given only SMILES strings (ECFP4).
 *
 * Returns a JS error on parse failure.
 * @param {string} smiles1
 * @param {string} smiles2
 * @returns {number}
 */
export function tanimoto_smiles(smiles1, smiles2) {
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passStringToWasm0(smiles1, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passStringToWasm0(smiles2, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
        throw e;
    }
    const ret = wasm.tanimoto_smiles(ptr0, len0, ptr1, len1);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return ret[0];
}

/**
 * Tanimoto similarity between two molecules using topological path fingerprints.
 * @param {MolHandle} a
 * @param {MolHandle} b
 * @returns {number}
 */
export function tanimoto_topo_path(a, b) {
    _assertClass(a, MolHandle);
    _assertClass(b, MolHandle);
    const ret = wasm.tanimoto_topo_path(a.__wbg_ptr, b.__wbg_ptr);
    return ret;
}

/**
 * Tanimoto similarity between two molecules using Topological Torsion fingerprints.
 * @param {MolHandle} a
 * @param {MolHandle} b
 * @returns {number}
 */
export function tanimoto_torsion(a, b) {
    _assertClass(a, MolHandle);
    _assertClass(b, MolHandle);
    const ret = wasm.tanimoto_torsion(a.__wbg_ptr, b.__wbg_ptr);
    return ret;
}

/**
 * Compute the tautomer parent with explicit resource limits.
 * Returns `{"smiles":"...","status":"completed"}` (or a structured
 * error) so callers can distinguish a definite result from a budget-limited
 * one.
 * @param {MolHandle} mol
 * @param {number} max_transforms
 * @param {number} max_tautomers
 * @param {bigint | null} [timeout_ms]
 * @returns {string}
 */
export function tautomer_parent_json(mol, max_transforms, max_tautomers, timeout_ms) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.tautomer_parent_json(mol.__wbg_ptr, max_transforms, max_tautomers, !isLikeNone(timeout_ms), isLikeNone(timeout_ms) ? BigInt(0) : timeout_ms);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Write an edited record, refusing unsupported keys rather than dropping them.
 * @param {string} json
 * @returns {string}
 */
export function tinker_xyz_from_record_json(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.tinker_xyz_from_record_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Read one Tinker XYZ frame. Names/types and declared adjacency remain opaque.
 * @param {string} text
 * @returns {string}
 */
export function tinker_xyz_record_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.tinker_xyz_record_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Serialise a `MolHandle` to a CML string with 2D coordinates.
 *
 * Coordinates are generated using the same 2D layout engine as `to_mol_block`.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function to_cml(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.to_cml(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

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
 * @param {MolHandle} mol
 * @param {string} coords_json
 * @param {string} options_json
 * @returns {string}
 */
export function to_extxyz_json(mol, coords_json, options_json) {
    let deferred4_0;
    let deferred4_1;
    try {
        _assertClass(mol, MolHandle);
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(options_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.to_extxyz_json(mol.__wbg_ptr, ptr0, len0, ptr1, len1);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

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
 * @param {MolHandle} mol
 * @returns {string}
 */
export function to_mol_block(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.to_mol_block(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * [`to_mol_block`] that fails, naming the lost centres and bonds, when the
 * block would not carry all of the molecule's stereo.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function to_mol_block_strict(mol) {
    let deferred2_0;
    let deferred2_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.to_mol_block_strict(mol.__wbg_ptr);
        var ptr1 = ret[0];
        var len1 = ret[1];
        if (ret[3]) {
            ptr1 = 0; len1 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred2_0 = ptr1;
        deferred2_1 = len1;
        return getStringFromWasm0(ptr1, len1);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Serialise a `MolHandle` to MOL V3000 format with 2D coordinates.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function to_mol_v3000_block(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.to_mol_v3000_block(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Serialise a `MolHandle` to a MolJSON string (pretty-printed).
 *
 * Atom IDs are assigned as `"a1"`, `"a2"`, … in molecule atom order.
 * The `hydrogens` field reflects computed implicit H count.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function to_moljson(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.to_moljson(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Serialize a `MolHandle` + coordinates (Å) + molecular charge/multiplicity
 * as a QCSchema `qcschema_molecule` JSON document (coordinates converted
 * to Bohr).
 *
 * `coords_json`: `[[x,y,z],...]` (Å), same order and length as `mol`'s
 * atoms.
 * @param {MolHandle} mol
 * @param {string} coords_json
 * @param {number} charge
 * @param {bigint} multiplicity
 * @returns {string}
 */
export function to_qcschema_molecule_json(mol, coords_json, charge, multiplicity) {
    let deferred5_0;
    let deferred5_1;
    try {
        _assertClass(mol, MolHandle);
        const val2 = +charge;
        const val3 = BigInt.asIntN(64, multiplicity);
        const ptr0 = passStringToWasm0(coords_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.to_qcschema_molecule_json(mol.__wbg_ptr, ptr0, len0, val2, val3);
        var ptr4 = ret[0];
        var len4 = ret[1];
        if (ret[3]) {
            ptr4 = 0; len4 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred5_0 = ptr4;
        deferred5_1 = len4;
        return getStringFromWasm0(ptr4, len4);
    } finally {
        wasm.__wbindgen_free(deferred5_0, deferred5_1, 1);
    }
}

/**
 * Serialize a molecule to XYZ format.
 *
 * 3D coordinates are generated via distance-geometry placement.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function to_xyz(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.to_xyz(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Compute the native topological path fingerprint as a bit-packed byte vector
 * (256 bytes = 2048 bits), using the default [`chematic_fp::TopoPathConfig`].
 * This is the native `topo_path` operation, not the RDKit-compatible path
 * fingerprint exposed by the separate `path_fp` Python method.
 * @param {MolHandle} mol
 * @returns {Uint8Array}
 */
export function topo_path_bitvec(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.topo_path_bitvec(mol.__wbg_ptr);
    var v1 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
    return v1;
}

/**
 * Torsion fingerprint as a bit-packed byte vector (256 bytes = 2048 bits).
 * @param {MolHandle} mol
 * @returns {Uint8Array}
 */
export function torsion_bitvec(mol) {
    _assertClass(mol, MolHandle);
    const ret = wasm.torsion_bitvec(mol.__wbg_ptr);
    var v1 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
    return v1;
}

/**
 * Scan the MMFF94 torsion energy for a bonded i-j-k-l atom sequence.
 *
 * Coordinates are generated internally; `MolHandle` stores molecular
 * topology rather than a caller-owned conformer. Returns a JSON array of
 * `{"angle": degrees, "energy": kcal_per_mol}` points, or
 * `{"error":"..."}` for invalid scan parameters or force-field failures.
 * @param {MolHandle} mol
 * @param {number} atom_i
 * @param {number} atom_j
 * @param {number} atom_k
 * @param {number} atom_l
 * @param {number} steps
 * @returns {string}
 */
export function torsion_scan_json(mol, atom_i, atom_j, atom_k, atom_l, steps) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.torsion_scan_json(mol.__wbg_ptr, atom_i, atom_j, atom_k, atom_l, steps);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Proper-rotation RMSD; both fitting and scoring use the selected indices.
 * @param {string} reference_json
 * @param {string} mobile_json
 * @param {string} selection_json
 * @returns {number}
 */
export function trajectory_aligned_rmsd(reference_json, mobile_json, selection_json) {
    let ptr0, len0, ptr1, len1, ptr2, len2;
    try {
        ptr0 = passStringToWasm0(reference_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passStringToWasm0(mobile_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len1 = WASM_VECTOR_LEN;
        ptr2 = passStringToWasm0(selection_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len2 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
        throw e;
    }
    const ret = wasm.trajectory_aligned_rmsd(ptr0, len0, ptr1, len1, ptr2, len2);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return ret[0];
}

/**
 * Map PDB ATOM/HETATM source rows to explicit trajectory indices.
 * Both row arguments are JSON arrays of zero-based indices. The caller must
 * verify that the supplied row mapping matches the trajectory atom order.
 * @param {string} pdb
 * @param {string} selected_rows_json
 * @param {string} frame_to_row_json
 * @param {boolean} allow_metadata_loss
 * @returns {string}
 */
export function trajectory_pdb_selection_json(pdb, selected_rows_json, frame_to_row_json, allow_metadata_loss) {
    let deferred6_0;
    let deferred6_1;
    try {
        const val4 = +allow_metadata_loss;
        let ptr0, len0, ptr1, len1, ptr2, len2;
        try {
            ptr0 = passStringToWasm0(pdb, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(selected_rows_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passStringToWasm0(frame_to_row_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.trajectory_pdb_selection_json(ptr0, len0, ptr1, len1, ptr2, len2, val4);
        var ptr5 = ret[0];
        var len5 = ret[1];
        if (ret[3]) {
            ptr5 = 0; len5 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred6_0 = ptr5;
        deferred6_1 = len5;
        return getStringFromWasm0(ptr5, len5);
    } finally {
        wasm.__wbindgen_free(deferred6_0, deferred6_1, 1);
    }
}

/**
 * @param {string} block
 * @returns {string}
 */
export function v3000_sgroups_json(block) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(block, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.v3000_sgroups_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Validate a vendor-neutral NMR spectrum JSON document without parsing a
 * vendor-specific raw file or predicting peaks.
 * @param {string} json
 * @returns {string}
 */
export function validate_nmr_spectrum_json(json) {
    let deferred2_0;
    let deferred2_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.validate_nmr_spectrum_json(ptr0, len0);
        deferred2_0 = ret[0];
        deferred2_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
    }
}

/**
 * Explicit checked binary64 Angstrom positions; raw parse/write is independent.
 * @param {string} text
 * @returns {string}
 */
export function viewmol_positions_angstrom_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.viewmol_positions_angstrom_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Virtual screen a query SMILES against a database of SMILES using ECFP4 Tanimoto.
 *
 * `db_smiles_json`: JSON array of SMILES strings (max 1024 via WASM_MAX_BATCH_ITEMS).
 * `k`: number of top hits to return; clamped to db size if larger.
 *
 * Returns JSON: `{"results":[{"rank":1,"score":0.85,"smiles":"CCO","idx":42},...]}`.
 * Returns `"error:<msg>"` on any parse failure or oversized input.
 * @param {string} query_smi
 * @param {string} db_smiles_json
 * @param {number} k
 * @returns {string}
 */
export function virtual_screen_ecfp4_json(query_smi, db_smiles_json, k) {
    let deferred4_0;
    let deferred4_1;
    try {
        const val3 = +k;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(query_smi, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(db_smiles_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.virtual_screen_ecfp4_json(ptr0, len0, ptr1, len1, val3);
        deferred4_0 = ret[0];
        deferred4_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Current WebAssembly linear-memory allocation in bytes.
 *
 * This is an allocation boundary, not a resident-set or live-object estimate:
 * freed Rust allocations may remain in the linear-memory reservation. It exists
 * so browser benchmark harnesses can report that dimension explicitly instead
 * of inferring it from JavaScript heap snapshots.
 * @returns {number}
 */
export function wasm_linear_memory_bytes() {
    const ret = wasm.wasm_linear_memory_bytes();
    return ret >>> 0;
}

/**
 * Compute WHIM descriptors (Weighted Holistic Invariant Molecular) from 3D coordinates.
 * Returns JSON array of 22 values: 11 unit-weight descriptors followed by 11 mass-weight
 * descriptors. Each 11-element block is [λ₁, λ₂, λ₃, ν₁, ν₂, ν₃, T, A, V, K, D].
 * @param {MolHandle} mol
 * @returns {string}
 */
export function whim_descriptors_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.whim_descriptors_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Compute combined WHIM + GETAWAY descriptors (**41** values total) as JSON array.
 *
 * Returns WHIM[0..21] (22 values) followed by GETAWAY[0..18] (19 values) = 41 total.
 * Useful for ML pipelines requiring both shape and topologic features.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function whim_getaway_combined_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.whim_getaway_combined_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Write a bounded Open Babel Cartesian ADF template from JSON.
 * @param {string} text
 * @returns {string}
 */
export function write_adf_input_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_adf_input_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a record from `parse_alchemy_json`.
 * @param {string} json
 * @returns {string}
 */
export function write_alchemy_from_json(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_alchemy_from_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a bounded Ball and Stick record from JSON.
 * @param {string} text
 * @returns {string}
 */
export function write_ball_stick_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_ball_stick_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a record from `parse_biosym_car_json`.
 * @param {string} json
 * @returns {string}
 */
export function write_biosym_car_from_json(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_biosym_car_from_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a bounded Cacao Cartesian record from JSON.
 * @param {string} text
 * @returns {string}
 */
export function write_cacao_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_cacao_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a record from `parse_chem3d_json`.
 * @param {string} json
 * @returns {string}
 */
export function write_chem3d_from_json(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_chem3d_from_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a graph-only CML reaction with direct molecule list children.
 * @param {string} text
 * @returns {string}
 */
export function write_cml_reaction_direct_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_cml_reaction_direct_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a rich CML reaction with direct molecule list children.
 * @param {string} text
 * @returns {string}
 */
export function write_cml_reaction_geometry_direct_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_cml_reaction_geometry_direct_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a one-step CML reaction with atom-ordered 2D and/or 3D coordinates.
 * @param {string} text
 * @returns {string}
 */
export function write_cml_reaction_geometry_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_cml_reaction_geometry_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a graph-only one-step CML Reaction.
 * @param {string} text
 * @returns {string}
 */
export function write_cml_reaction_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_cml_reaction_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a bounded CRK structure from JSON.
 * @param {string} text
 * @returns {string}
 */
export function write_crk_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_crk_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a record from `parse_cssr_json`.
 * @param {string} json
 * @returns {string}
 */
export function write_cssr_from_json(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_cssr_from_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a grid (in the JSON shape [`cube_grid_json`] returns) as a
 * Gaussian Cube file.
 * @param {string} grid_json
 * @returns {string}
 */
export function write_cube_json(grid_json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(grid_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_cube_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a bounded Cartesian DALTON input from JSON.
 * @param {string} text
 * @returns {string}
 */
export function write_dalton_input_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_dalton_input_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a record from `parse_fchk_json` in Gaussian's layout.
 * @param {string} json
 * @returns {string}
 */
export function write_fchk_from_json(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_fchk_from_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a bounded Feature record from JSON.
 * @param {string} text
 * @returns {string}
 */
export function write_feat_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_feat_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Validate and write an FPS fingerprint document from JSON.
 * @param {string} json
 * @returns {string}
 */
export function write_fps_document_json(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_fps_document_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Serialize validated edited fields; duplicate/unknown JSON keys refuse.
 * @param {string} json
 * @returns {string}
 */
export function write_fract_from_json(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_fract_from_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write current fields. Duplicate/unknown keys and unsupported semantics refuse.
 * @param {string} json
 * @returns {string}
 */
export function write_gpr_from_json(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_gpr_from_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write JSON GRO records, preserving source labels and titles.
 * @param {string} records_json
 * @param {number} precision
 * @returns {string}
 */
export function write_gro_trajectory(records_json, precision) {
    let deferred4_0;
    let deferred4_1;
    try {
        const val2 = +precision;
        const ptr0 = passStringToWasm0(records_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_gro_trajectory(ptr0, len0, val2);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Write current fields without rescaling; unknown or duplicate keys refuse.
 * @param {string} text
 * @returns {string}
 */
export function write_gromos96_from_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_gromos96_from_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a bounded Cartesian Jaguar input from JSON.
 * @param {string} text
 * @returns {string}
 */
export function write_jaguar_input_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_jaguar_input_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a LAMMPS data file from the JSON shape [`lammps_data_to_json`]
 * returns.
 * @param {string} json
 * @returns {string}
 */
export function write_lammps_data_json(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_lammps_data_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a single LAMMPS dump frame from the JSON shape
 * [`lammps_dump_frame_to_json_str`] returns.
 * @param {string} json
 * @returns {string}
 */
export function write_lammps_dump_frame_json(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_lammps_dump_frame_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a LAMMPS trajectory (N frames concatenated back to back, matching
 * [`chematic_mol::write_lammps_trajectory`]) from a JSON array of frames
 * in the shape [`lammps_dump_frame_to_json_str`] returns.
 * @param {string} json
 * @returns {string}
 */
export function write_lammps_trajectory_json(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_lammps_trajectory_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write current fields without rescaling; unknown or duplicate keys refuse.
 * @param {string} text
 * @returns {string}
 */
export function write_lpmd_from_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_lpmd_from_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a bounded MacroModel record from JSON.
 * @param {string} text
 * @returns {string}
 */
export function write_macromodel_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_macromodel_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write an MDFF POSFF/CONTFF geometry record without a companion IONS.POT file.
 * @param {string} text
 * @returns {string}
 */
export function write_mdff_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_mdff_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write labeled MDFF geometry and its optional companion from JSON.
 * @param {string} text
 * @returns {string}
 */
export function write_mdff_labeled_with_ions_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_mdff_labeled_with_ions_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write geometry and optional IONS.POT from a JSON record.
 * @param {string} text
 * @returns {string}
 */
export function write_mdff_with_ions_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_mdff_with_ions_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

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
 * @param {string} records_json
 * @param {string} cell_json
 * @param {string} space_group
 * @param {string} data_block_name
 * @returns {string}
 */
export function write_mmcif_json(records_json, cell_json, space_group, data_block_name) {
    let deferred6_0;
    let deferred6_1;
    try {
        let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3;
        try {
            ptr0 = passStringToWasm0(records_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(cell_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passStringToWasm0(space_group, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = passStringToWasm0(data_block_name, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len3 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 1, 1); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.write_mmcif_json(ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3);
        var ptr5 = ret[0];
        var len5 = ret[1];
        if (ret[3]) {
            ptr5 = 0; len5 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred6_0 = ptr5;
        deferred6_1 = len5;
        return getStringFromWasm0(ptr5, len5);
    } finally {
        wasm.__wbindgen_free(deferred6_0, deferred6_1, 1);
    }
}

/**
 * Write a grid as an OpenDX file. Fails closed for a
 * [`chematic_mol::GridUnits::Bohr`]-tagged grid (OpenDX has no unit tag of
 * its own and is universally read back as Ångström -- see
 * `chematic_mol::opendx`'s module docs) and for a grid carrying any atoms
 * (OpenDX has no atom section). Use [`write_opendx_lossy_json`] to opt
 * into an explicit Bohr->Ångström conversion instead of failing.
 * @param {string} grid_json
 * @returns {string}
 */
export function write_opendx_json(grid_json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(grid_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_opendx_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Like [`write_opendx_json`], but a [`chematic_mol::GridUnits::Bohr`] grid
 * has its `origin`/`axes` explicitly converted to Ångström rather than
 * rejected (`values` -- the scalar-field samples themselves -- are never
 * rescaled; see `write_opendx_lossy`'s doc comment). Still fails for a
 * grid carrying any atoms.
 * @param {string} grid_json
 * @returns {string}
 */
export function write_opendx_lossy_json(grid_json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(grid_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_opendx_lossy_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write an ORCA input file from the JSON shape [`orca_input_to_json`]
 * returns.
 * @param {string} json
 * @returns {string}
 */
export function write_orca_input_json(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_orca_input_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write represented ORCA input fields with exact finite Cartesian values.
 * Requires explicit fields, rejects unknown/duplicate JSON fields, unit
 * conflicts, %coords and any metadata that would change on structured reparse.
 * Accepts either kind or type coordinate tags, never both. No job validation.
 * @param {string} input_json
 * @returns {string}
 */
export function write_orca_input_json_checked(input_json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(input_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_orca_input_json_checked(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a bounded PCModel record from JSON.
 * @param {string} text
 * @returns {string}
 */
export function write_pcmodel_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_pcmodel_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a PQR file from atom records in the JSON shape [`pqr_to_json`]'s
 * `"atoms"` array uses. Each atom's `chain_id` independently controls
 * whether that line is written with or without the (optional) chain
 * column.
 * @param {string} records_json
 * @returns {string}
 */
export function write_pqr_json(records_json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(records_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_pqr_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write explicit PQR atom records without numeric rounding or bond inference.
 * Strict JSON array: no duplicate/unknown fields, missing required values or
 * incompatible elements. Non-atom source metadata is not represented.
 * @param {string} records_json
 * @returns {string}
 */
export function write_pqr_json_checked(records_json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(records_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_pqr_json_checked(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a bounded Cartesian PQS input from JSON.
 * @param {string} text
 * @returns {string}
 */
export function write_pqs_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_pqs_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write PubChem compound records from JSON, retaining source metadata.
 * @param {string} text
 * @returns {string}
 */
export function write_pubchem_json_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_pubchem_json_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Apply coordinate edits to the preserved PubChem XML source.
 * @param {string} text
 * @returns {string}
 */
export function write_pubchem_xml_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_pubchem_xml_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Non-canonical SMILES for `mol`.
 *
 * Unlike `canonical_smiles`, the output depends on the internal atom ordering
 * and is not normalised.  Useful when round-trip fidelity (preserving atom
 * order) matters more than a canonical form.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function write_smiles(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.write_smiles(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Write a JSON array of frames as XTC, TRR or DCD bytes. Velocities or
 * forces in XTC/DCD are refused; TRR needs `step` and `time_ps`. Other
 * settings (XTC precision 1000/nm, single-precision TRR, lambda 0, DCD
 * first step 0, stride 1, 1 fs) are the library defaults.
 * @param {string} frames_json
 * @param {string} format
 * @returns {Uint8Array}
 */
export function write_trajectory(frames_json, format) {
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passStringToWasm0(frames_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passStringToWasm0(format, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
        throw e;
    }
    const ret = wasm.write_trajectory(ptr0, len0, ptr1, len1);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v3 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
    return v3;
}

/**
 * Write native TRR frames from JSON, using each frame's precision.
 * @param {string} frames_json
 * @returns {Uint8Array}
 */
export function write_trr_native(frames_json) {
    const ptr0 = passStringToWasm0(frames_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.write_trr_native(ptr0, len0);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v2 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
    return v2;
}

/**
 * Serialize validated edited fields; duplicate/unknown JSON keys refuse.
 * @param {string} json
 * @returns {string}
 */
export function write_unixyz_from_json(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_unixyz_from_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write current fields without rescaling; unknown or duplicate keys refuse.
 * @param {string} text
 * @returns {string}
 */
export function write_viewmol_from_json(text) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_viewmol_from_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Write a record from `parse_xsf_json`.
 * @param {string} json
 * @returns {string}
 */
export function write_xsf_from_json(json) {
    let deferred3_0;
    let deferred3_1;
    try {
        const ptr0 = passStringToWasm0(json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.write_xsf_from_json(ptr0, len0);
        var ptr2 = ret[0];
        var len2 = ret[1];
        if (ret[3]) {
            ptr2 = 0; len2 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred3_0 = ptr2;
        deferred3_1 = len2;
        return getStringFromWasm0(ptr2, len2);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * XLogP3 partition coefficient (alternative to Crippen LogP).
 * Returns JSON: `{"xlogp3": float}`.
 * @param {MolHandle} mol
 * @returns {string}
 */
export function xlogp3_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.xlogp3_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * Per-atom XLogP3 contributions.
 * Returns JSON array of floats (one per heavy atom).
 * @param {MolHandle} mol
 * @returns {string}
 */
export function xlogp3_per_atom_json(mol) {
    let deferred1_0;
    let deferred1_1;
    try {
        _assertClass(mol, MolHandle);
        const ret = wasm.xlogp3_per_atom_json(mol.__wbg_ptr);
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}

/**
 * One frame's numbers as JSON
 * `{"atomic_numbers", "positions", "cell", "forces"}` (Å).
 * @param {string} text
 * @param {number} frame
 * @returns {string}
 */
export function xsf_frame_geometry_json(text, frame) {
    let deferred4_0;
    let deferred4_1;
    try {
        const val2 = +frame;
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.xsf_frame_geometry_json(ptr0, len0, val2);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Extract one indexed XSF/AXSF 3D grid into the Cube grid JSON shape.
 * Structures, animation and labels remain in the XSF document, not the grid.
 * @param {string} text
 * @param {number} grid_index
 * @returns {string}
 */
export function xsf_grid_json(text, grid_index) {
    let deferred4_0;
    let deferred4_1;
    try {
        const val2 = +grid_index;
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.xsf_grid_json(ptr0, len0, val2);
        var ptr3 = ret[0];
        var len3 = ret[1];
        if (ret[3]) {
            ptr3 = 0; len3 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred4_0 = ptr3;
        deferred4_1 = len3;
        return getStringFromWasm0(ptr3, len3);
    } finally {
        wasm.__wbindgen_free(deferred4_0, deferred4_1, 1);
    }
}

/**
 * Return one deterministic, resumable plain-XYZ batch as a JSON manifest.
 * Stopping before requesting the next offset is the cancellation boundary.
 * @param {string} text
 * @param {number} offset
 * @param {number} batch_size
 * @returns {string}
 */
export function xyz_frames_batch_json(text, offset, batch_size) {
    let deferred5_0;
    let deferred5_1;
    try {
        const val2 = +offset;
        const val3 = +batch_size;
        const ptr0 = passStringToWasm0(text, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.xyz_frames_batch_json(ptr0, len0, val2, val3);
        var ptr4 = ret[0];
        var len4 = ret[1];
        if (ret[3]) {
            ptr4 = 0; len4 = 0;
            throw takeFromExternrefTable0(ret[2]);
        }
        deferred5_0 = ptr4;
        deferred5_1 = len4;
        return getStringFromWasm0(ptr4, len4);
    } finally {
        wasm.__wbindgen_free(deferred5_0, deferred5_1, 1);
    }
}
function __wbg_get_imports() {
    const import0 = {
        __proto__: null,
        __wbg___wbindgen_is_undefined_d7900680c4b516fa: function(arg0) {
            const ret = arg0 === undefined;
            return ret;
        },
        __wbg___wbindgen_number_get_b43464d9a51bf96f: function(arg0, arg1) {
            const obj = arg1;
            const ret = typeof(obj) === 'number' ? obj : undefined;
            getDataViewMemory0().setFloat64((arg0 >>> 0) + 8 * 1, isLikeNone(ret) ? 0 : ret, true);
            getDataViewMemory0().setInt32((arg0 >>> 0) + 4 * 0, !isLikeNone(ret), true);
        },
        __wbg___wbindgen_string_get_79aced79d7fa0b56: function(arg0, arg1) {
            const obj = arg1;
            const ret = typeof(obj) === 'string' ? obj : undefined;
            var ptr1 = isLikeNone(ret) ? 0 : passStringToWasm0(ret, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            var len1 = WASM_VECTOR_LEN;
            getDataViewMemory0().setInt32((arg0 >>> 0) + 4 * 1, len1, true);
            getDataViewMemory0().setInt32((arg0 >>> 0) + 4 * 0, ptr1, true);
        },
        __wbg___wbindgen_throw_a69a1cfc42edeaa0: function(arg0, arg1) {
            throw new Error(getStringFromWasm0(arg0, arg1));
        },
        __wbg_annotatedmolhandle_new: function(arg0) {
            const ret = AnnotatedMolHandle.__wrap(arg0);
            return ret;
        },
        __wbg_error_bdcb7487ee87101c: function(arg0) {
            console.error(arg0);
        },
        __wbg_molhandle_new: function(arg0) {
            const ret = MolHandle.__wrap(arg0);
            return ret;
        },
        __wbg_new_from_slice_49c14fa4138cb2dc: function(arg0, arg1) {
            const ret = new Uint32Array(getArrayU32FromWasm0(arg0, arg1));
            return ret;
        },
        __wbg_new_from_slice_4bd4024164ba6f8a: function(arg0, arg1) {
            const ret = new Float64Array(getArrayF64FromWasm0(arg0, arg1));
            return ret;
        },
        __wbg_now_e7c6795a7f81e10f: function(arg0) {
            const ret = arg0.now();
            return ret;
        },
        __wbg_performance_7e4e4494fdc9d07a: function(arg0) {
            const ret = arg0.performance;
            return ret;
        },
        __wbg_static_accessor_GLOBAL_5b59c807dad946c8: function() {
            const ret = typeof global === 'undefined' ? undefined : global;
            return isLikeNone(ret) ? 0 : addToExternrefTable0(ret);
        },
        __wbg_static_accessor_GLOBAL_THIS_50347cf7bb427660: function() {
            const ret = typeof globalThis === 'undefined' ? undefined : globalThis;
            return isLikeNone(ret) ? 0 : addToExternrefTable0(ret);
        },
        __wbg_static_accessor_SELF_88fdba72e177fcf4: function() {
            const ret = typeof self === 'undefined' ? undefined : self;
            return isLikeNone(ret) ? 0 : addToExternrefTable0(ret);
        },
        __wbg_static_accessor_WINDOW_7cd050778d82f47e: function() {
            const ret = typeof window === 'undefined' ? undefined : window;
            return isLikeNone(ret) ? 0 : addToExternrefTable0(ret);
        },
        __wbindgen_generic_0000000000000001: function(arg0) {
            // Cast intrinsic for `F64 -> Externref`.
            const ret = arg0;
            return ret;
        },
        __wbindgen_generic_0000000000000002: function(arg0, arg1) {
            // Cast intrinsic for `Ref(String) -> Externref`.
            const ret = getStringFromWasm0(arg0, arg1);
            return ret;
        },
        __wbindgen_init_externref_table: function() {
            const table = wasm.__wbindgen_externrefs;
            table.set(0, undefined);
            table.set(1024, undefined);
            table.set(1025, null);
            table.set(1026, true);
            table.set(1027, false);
        },
    };
    return {
        __proto__: null,
        "./chematic_wasm_bg.js": import0,
    };
}

const AnnotatedMolHandleFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_annotatedmolhandle_free(ptr, 1));
const ConformerHandleFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_conformerhandle_free(ptr, 1));
const DepictOptionsFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_depictoptions_free(ptr, 1));
const MhfpLshHandleFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_mhfplshhandle_free(ptr, 1));
const MolHandleFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_molhandle_free(ptr, 1));
const PharmacophoreFingerprintIndexFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_pharmacophorefingerprintindex_free(ptr, 1));
const PreparedRdkitEcfp4HandleFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_preparedrdkitecfp4handle_free(ptr, 1));
const RdkitReadResultFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_rdkitreadresult_free(ptr, 1));
const RdkitSearchIndexFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_rdkitsearchindex_free(ptr, 1));
const SmilesBatchStreamHandleFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_smilesbatchstreamhandle_free(ptr, 1));
const TetrahedralCleanupResultFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_tetrahedralcleanupresult_free(ptr, 1));
const TrajectoryAtomSelectionFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_trajectoryatomselection_free(ptr, 1));
const TrajectoryChunkReaderFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_trajectorychunkreader_free(ptr, 1));
const TrajectoryRmsfFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_trajectoryrmsf_free(ptr, 1));
const TrajectoryStreamFrameFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_trajectorystreamframe_free(ptr, 1));

function addToExternrefTable0(obj) {
    const idx = wasm.__externref_table_alloc();
    wasm.__wbindgen_externrefs.set(idx, obj);
    return idx;
}

function _assertClass(instance, klass) {
    if (!(instance instanceof klass)) {
        throw new Error(`expected instance of ${klass.name}`);
    }
}

function getArrayF64FromWasm0(ptr, len) {
    ptr = ptr >>> 0;
    return getFloat64ArrayMemory0().subarray(ptr / 8, ptr / 8 + len);
}

function getArrayJsValueFromWasm0(ptr, len) {
    ptr = ptr >>> 0;
    const mem = getDataViewMemory0();
    const result = [];
    for (let i = ptr; i < ptr + 4 * len; i += 4) {
        result.push(wasm.__wbindgen_externrefs.get(mem.getUint32(i, true)));
    }
    wasm.__externref_drop_slice(ptr, len);
    return result;
}

function getArrayU32FromWasm0(ptr, len) {
    ptr = ptr >>> 0;
    return getUint32ArrayMemory0().subarray(ptr / 4, ptr / 4 + len);
}

function getArrayU8FromWasm0(ptr, len) {
    ptr = ptr >>> 0;
    return getUint8ArrayMemory0().subarray(ptr / 1, ptr / 1 + len);
}

let cachedDataViewMemory0 = null;
function getDataViewMemory0() {
    if (cachedDataViewMemory0 === null || cachedDataViewMemory0.buffer.detached === true || (cachedDataViewMemory0.buffer.detached === undefined && cachedDataViewMemory0.buffer !== wasm.memory.buffer)) {
        cachedDataViewMemory0 = new DataView(wasm.memory.buffer);
    }
    return cachedDataViewMemory0;
}

let cachedFloat64ArrayMemory0 = null;
function getFloat64ArrayMemory0() {
    if (cachedFloat64ArrayMemory0 === null || cachedFloat64ArrayMemory0.byteLength === 0) {
        cachedFloat64ArrayMemory0 = new Float64Array(wasm.memory.buffer);
    }
    return cachedFloat64ArrayMemory0;
}

function getStringFromWasm0(ptr, len) {
    ptr = ptr >>> 0;
    if (len <= 12) {
        const mem = getUint8ArrayMemory0();
        const end = ptr + len;
        let str = '';
        let i = ptr;
        for (; i + 4 <= end; i += 4) {
            const a = mem[i], b = mem[i + 1], c = mem[i + 2], d = mem[i + 3];
            if ((a | b | c | d) > 0x7F) break;
            str += String.fromCharCode(a, b, c, d);
        }
        for (; i < end; i++) {
            if (mem[i] > 0x7F) break;
            str += String.fromCharCode(mem[i]);
        }
        if (i === end) return str;
    }
    return decodeText(getUint8ArrayMemory0().subarray(ptr, ptr + len));
}

let cachedUint32ArrayMemory0 = null;
function getUint32ArrayMemory0() {
    if (cachedUint32ArrayMemory0 === null || cachedUint32ArrayMemory0.byteLength === 0) {
        cachedUint32ArrayMemory0 = new Uint32Array(wasm.memory.buffer);
    }
    return cachedUint32ArrayMemory0;
}

let cachedUint8ArrayMemory0 = null;
function getUint8ArrayMemory0() {
    if (cachedUint8ArrayMemory0 === null || cachedUint8ArrayMemory0.byteLength === 0) {
        cachedUint8ArrayMemory0 = new Uint8Array(wasm.memory.buffer);
    }
    return cachedUint8ArrayMemory0;
}

function isLikeNone(x) {
    return x === undefined || x === null;
}

function passArray32ToWasm0(arg, malloc) {
    const ptr = malloc(arg.length * 4, 4) >>> 0;
    getUint32ArrayMemory0().set(arg, ptr / 4);
    WASM_VECTOR_LEN = arg.length;
    return ptr;
}

function passArray8ToWasm0(arg, malloc) {
    const ptr = malloc(arg.length * 1, 1) >>> 0;
    getUint8ArrayMemory0().set(arg, ptr / 1);
    WASM_VECTOR_LEN = arg.length;
    return ptr;
}

function passArrayF64ToWasm0(arg, malloc) {
    const ptr = malloc(arg.length * 8, 8) >>> 0;
    getFloat64ArrayMemory0().set(arg, ptr / 8);
    WASM_VECTOR_LEN = arg.length;
    return ptr;
}

function passStringToWasm0(arg, malloc, realloc) {
    if (realloc === undefined) {
        const buf = cachedTextEncoder.encode(arg);
        const ptr = malloc(buf.length, 1) >>> 0;
        getUint8ArrayMemory0().subarray(ptr, ptr + buf.length).set(buf);
        WASM_VECTOR_LEN = buf.length;
        return ptr;
    }

    let len = arg.length;
    let ptr = malloc(len, 1) >>> 0;

    const mem = getUint8ArrayMemory0();

    let offset = 0;

    for (; offset < len; offset++) {
        const code = arg.charCodeAt(offset);
        if (code > 0x7F) break;
        mem[ptr + offset] = code;
    }
    if (offset !== len) {
        if (offset !== 0) {
            arg = arg.slice(offset);
        }
        ptr = realloc(ptr, len, len = offset + arg.length * 3, 1) >>> 0;
        const view = getUint8ArrayMemory0().subarray(ptr + offset, ptr + len);
        const ret = cachedTextEncoder.encodeInto(arg, view);

        offset += ret.written;
        ptr = realloc(ptr, len, offset, 1) >>> 0;
    }

    WASM_VECTOR_LEN = offset;
    return ptr;
}

function takeFromExternrefTable0(idx) {
    const value = wasm.__wbindgen_externrefs.get(idx);
    wasm.__externref_table_dealloc(idx);
    return value;
}

let cachedTextDecoder = new TextDecoder('utf-8', { ignoreBOM: true });
cachedTextDecoder.decode();
const MAX_SAFARI_DECODE_BYTES = 2146435072;
let numBytesDecoded = 0;
function decodeText(bytes) {
    numBytesDecoded += bytes.length;
    if (numBytesDecoded >= MAX_SAFARI_DECODE_BYTES) {
        cachedTextDecoder = new TextDecoder('utf-8', { ignoreBOM: true });
        cachedTextDecoder.decode();
        numBytesDecoded = bytes.length;
    }
    return cachedTextDecoder.decode(bytes);
}

const cachedTextEncoder = new TextEncoder();

if (!('encodeInto' in cachedTextEncoder)) {
    cachedTextEncoder.encodeInto = function (arg, view) {
        const buf = cachedTextEncoder.encode(arg);
        view.set(buf);
        return {
            read: arg.length,
            written: buf.length
        };
    };
}

let WASM_VECTOR_LEN = 0;

let wasmModule, wasmInstance, wasm;
function __wbg_finalize_init(instance, module) {
    wasmInstance = instance;
    wasm = instance.exports;
    wasmModule = module;
    cachedDataViewMemory0 = null;
    cachedFloat64ArrayMemory0 = null;
    cachedUint32ArrayMemory0 = null;
    cachedUint8ArrayMemory0 = null;
    wasm.__wbindgen_start();
    return wasm;
}

async function __wbg_load(module, imports) {
    if (typeof Response === 'function' && module instanceof Response) {
        if (!module.ok) {
            throw new Error(`failed to fetch Wasm: ${module.status} ${module.statusText} fetching '${module.url}'`);
        }

        if (typeof WebAssembly.instantiateStreaming === 'function') {
            try {
                return await WebAssembly.instantiateStreaming(module, imports);
            } catch (e) {
                const validResponse = expectedResponseType(module.type);

                if (validResponse && module.headers.get('Content-Type') !== 'application/wasm') {
                    console.warn("`WebAssembly.instantiateStreaming` failed because your server does not serve Wasm with `application/wasm` MIME type. Falling back to `WebAssembly.instantiate` which is slower. Original error:\n", e);

                } else { throw e; }
            }
        }

        const bytes = await module.arrayBuffer();
        return await WebAssembly.instantiate(bytes, imports);
    } else {
        const instance = await WebAssembly.instantiate(module, imports);

        if (instance instanceof WebAssembly.Instance) {
            return { instance, module };
        } else {
            return instance;
        }
    }

    function expectedResponseType(type) {
        switch (type) {
            case 'basic': case 'cors': case 'default': return true;
        }
        return false;
    }
}

function initSync(module) {
    if (wasm !== undefined) return wasm;


    if (module !== undefined) {
        if (Object.getPrototypeOf(module) === Object.prototype) {
            ({module} = module)
        } else {
            console.warn('using deprecated parameters for `initSync()`; pass a single object instead')
        }
    }

    const imports = __wbg_get_imports();
    if (!(module instanceof WebAssembly.Module)) {
        module = new WebAssembly.Module(module);
    }
    const instance = new WebAssembly.Instance(module, imports);
    return __wbg_finalize_init(instance, module);
}

let __wbg_init_promise;
async function __wbg_init(module_or_path) {
    if (wasm !== undefined) return wasm;
    if (__wbg_init_promise === undefined) {
        __wbg_init_promise = __wbg_init_once(module_or_path);
        __wbg_init_promise.catch(() => { __wbg_init_promise = undefined; });
    }
    return __wbg_init_promise;
}

async function __wbg_init_once(module_or_path) {

    if (module_or_path !== undefined) {
        if (Object.getPrototypeOf(module_or_path) === Object.prototype) {
            ({module_or_path} = module_or_path)
        } else {
            console.warn('using deprecated parameters for the initialization function; pass a single object instead')
        }
    }

    if (module_or_path === undefined) {
        module_or_path = new URL('chematic_wasm_bg.wasm', import.meta.url);
    }
    const imports = __wbg_get_imports();

    if (typeof module_or_path === 'string' || (typeof Request === 'function' && module_or_path instanceof Request) || (typeof URL === 'function' && module_or_path instanceof URL)) {
        module_or_path = fetch(module_or_path);
    }

    const { instance, module } = await __wbg_load(await module_or_path, imports);

    return __wbg_finalize_init(instance, module);
}

export { initSync, __wbg_init as default };
