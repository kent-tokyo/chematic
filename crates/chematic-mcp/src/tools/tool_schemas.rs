//! Static MCP tool registry and JSON Schema documents.

#![forbid(unsafe_code)]

use serde_json::{Value, json};

// ── tool list schema ──────────────────────────────────────────────────────────

/// Number of tools this server exposes. A single source of truth so
/// registry-invariant tests (`exactly N unique names`, negative controls
/// for "duplicate a tool name" / "remove a tool") never hardcode `20` twice.
pub const TOOL_COUNT: usize = 29;

pub fn list_tools() -> Value {
    let tools = vec![
        element_info_schema(),
        search_elements_schema(),
        parse_smiles_schema(),
        calc_properties_schema(),
        ecfp4_schema(),
        tanimoto_schema(),
        smarts_match_schema(),
        explain_smarts_schema(),
        compare_smarts_schema(),
        canonical_smiles_schema(),
        parse_iupac_name_schema(),
        find_mcs_schema(),
        find_mcs_checked_schema(),
        generate_3d_schema(),
        convert_trajectory_schema(),
        generate_3d_batch_schema(),
        pains_check_schema(),
        brenk_check_schema(),
        sa_score_schema(),
        admet_profile_schema(),
        boiled_egg_schema(),
        lipinski_check_schema(),
        name_to_smiles_schema(),
        resolve_compound_schema(),
        retrosynthesis_schema(),
        smiles_to_moljson_schema(),
        moljson_to_smiles_schema(),
        representation_router_schema(),
        molecule_context_pack_schema(),
    ];
    debug_assert_eq!(tools.len(), TOOL_COUNT);
    json!({ "tools": tools })
}

fn search_elements_schema() -> Value {
    let bound = json!({"type":"object","additionalProperties":false,
        "properties":{"min":{"type":["number","null"]},"max":{"type":["number","null"]}}});
    json!({
        "name":"search_elements",
        "description":"Find elements using combined periodic-table filters and inclusive physical-property ranges. Missing values do not match a range.",
        "inputSchema":{"type":"object","additionalProperties":false,"properties":{
            "period":{"type":["integer","null"],"minimum":0,"maximum":255},
            "group":{"type":["integer","null"],"minimum":0,"maximum":255},
            "block":{"type":["string","null"],"maxLength":1},
            "category":{"type":["string","null"],"maxLength":64},
            "min_electronegativity":{"type":["number","null"]},
            "ranges":{"type":["object","null"],"additionalProperties":false,"properties":{
                "electronegativity":bound, "atomic_radius_pm":bound,
                "ionization_energy_ev":bound, "electron_affinity_ev":bound,
                "melting_point_k":bound, "boiling_point_k":bound, "density_g_cm3":bound
            }}
        }},
        "outputSchema":{"type":"object","additionalProperties":false,
            "properties":{"results":{"type":"array","maxItems":118,"items":{
                "type":"object","additionalProperties":false,"properties":{
                    "atomic_number":{"type":"integer","minimum":1,"maximum":118},"symbol":{"type":"string"}},
                "required":["atomic_number","symbol"]}}},"required":["results"]}
    })
}

fn element_info_schema() -> Value {
    json!({
        "name": "element_info",
        "description": "Look up PubChem element properties by English name, symbol or atomic number. Missing measurements are null.",
        "inputSchema": {"type":"object", "additionalProperties":false,
            "properties":{"query":{"type":"string", "minLength":1, "maxLength":64}}, "required":["query"]},
        "outputSchema": {"type":"object", "additionalProperties":false,
            "properties": {
                "atomic_number":{"type":"integer"}, "symbol":{"type":"string"}, "name":{"type":"string"},
                "period":{"type":"integer"}, "group":{"type":["integer","null"]},
                "electron_configuration":{"type":"string"}, "oxidation_states":{"type":"string"},
                "category":{"type":"string"}, "standard_state":{"type":"string"},
                "electronegativity_pauling":{"type":["number","null"]}, "atomic_radius_vdw_pm":{"type":["number","null"]},
                "ionization_energy_ev":{"type":["number","null"]}, "electron_affinity_ev":{"type":["number","null"]},
                "melting_point_k":{"type":["number","null"]}, "boiling_point_k":{"type":["number","null"]},
                "density_g_cm3_stp":{"type":["number","null"]}, "source":{"type":"string"}
            }, "required":["atomic_number","symbol","name","period","group","electron_configuration","oxidation_states","category","standard_state","electronegativity_pauling","atomic_radius_vdw_pm","ionization_energy_ev","electron_affinity_ev","melting_point_k","boiling_point_k","density_g_cm3_stp","source"]}
    })
}

fn parse_smiles_schema() -> Value {
    json!(
        {
                    "name": "parse_smiles",
                    "description": "Parse a SMILES string and return basic molecular information (atom count, bond count, molecular weight).",
                    "inputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "smiles": { "type": "string", "description": "SMILES string to parse", "minLength": 1, "maxLength": 100000 }
                        },
                        "required": ["smiles"]
                    },
                    "outputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "valid": { "type": "boolean" },
                            "atoms": { "type": "integer", "minimum": 0 },
                            "bonds": { "type": "integer", "minimum": 0 },
                            "mol_weight": { "type": "number", "minimum": 0 },
                            "smiles": { "type": "string" }
                        },
                        "required": ["valid", "atoms", "bonds", "mol_weight", "smiles"]
                    }
                }
    )
}

fn calc_properties_schema() -> Value {
    json!(
        {
                    "name": "calc_properties",
                    "description": "Calculate molecular properties: MW, exact mass, LogP (Crippen), TPSA, HBD, HBA, rotatable bonds, heavy atom count, and QED drug-likeness.",
                    "inputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "smiles": { "type": "string", "description": "SMILES string", "minLength": 1, "maxLength": 100000 }
                        },
                        "required": ["smiles"]
                    },
                    "outputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "mw": { "type": "number", "minimum": 0 },
                            "exact_mass": { "type": "number", "minimum": 0 },
                            "logp": { "type": "number" },
                            "tpsa": { "type": "number", "minimum": 0 },
                            "hbd": { "type": "integer", "minimum": 0 },
                            "hba": { "type": "integer", "minimum": 0 },
                            "rotatable_bonds": { "type": "integer", "minimum": 0 },
                            "heavy_atom_count": { "type": "integer", "minimum": 0 },
                            "qed": { "type": "number", "minimum": 0, "maximum": 1 }
                        },
                        "required": ["mw", "exact_mass", "logp", "tpsa", "hbd", "hba", "rotatable_bonds", "heavy_atom_count", "qed"]
                    }
                }
    )
}

fn ecfp4_schema() -> Value {
    json!(
        {
                    "name": "ecfp4",
                    "description": "Compute the ECFP4 (Morgan radius-2) circular fingerprint as a 2048-bit hex string, plus popcount.",
                    "inputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "smiles": { "type": "string", "description": "SMILES string", "minLength": 1, "maxLength": 100000 }
                        },
                        "required": ["smiles"]
                    },
                    "outputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "fingerprint": { "type": "string", "minLength": 512, "maxLength": 512, "description": "512-char lowercase hex string (256 bytes = 2048 bits)" },
                            "popcount": { "type": "integer", "minimum": 0, "maximum": 2048 }
                        },
                        "required": ["fingerprint", "popcount"]
                    }
                }
    )
}

fn tanimoto_schema() -> Value {
    json!(
        {
                    "name": "tanimoto",
                    "description": "Compute the Tanimoto (Jaccard) similarity between two molecules using ECFP4 fingerprints.",
                    "inputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "smiles1": { "type": "string", "description": "First molecule SMILES", "minLength": 1, "maxLength": 100000 },
                            "smiles2": { "type": "string", "description": "Second molecule SMILES", "minLength": 1, "maxLength": 100000 }
                        },
                        "required": ["smiles1", "smiles2"]
                    },
                    "outputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "similarity": { "type": "number", "minimum": 0, "maximum": 1 },
                            "similarity_percent": { "type": "number", "minimum": 0, "maximum": 100 }
                        },
                        "required": ["similarity", "similarity_percent"]
                    }
                }
    )
}

fn smarts_match_schema() -> Value {
    json!(
        {
                    "name": "smarts_match",
                    "description": "Perform SMARTS substructure search and return whether the pattern matches, match count, and atom index maps.",
                    "inputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "smarts": { "type": "string", "description": "SMARTS pattern", "minLength": 1, "maxLength": 100000 },
                            "smiles": { "type": "string", "description": "Molecule SMILES to search in", "minLength": 1, "maxLength": 100000 }
                        },
                        "required": ["smarts", "smiles"]
                    },
                    "outputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "matches": { "type": "boolean" },
                            "match_count": { "type": "integer", "minimum": 0 },
                            "atom_maps": {
                                "type": "array",
                                "items": { "type": "array", "items": { "type": "integer", "minimum": 0 } }
                            }
                        },
                        "required": ["matches", "match_count", "atom_maps"]
                    }
                }
    )
}

fn explain_smarts_schema() -> Value {
    let int = json!({ "type": "integer", "minimum": 0 });
    let int_list = json!({ "type": "array", "items": int });
    let condition = json!({
        "type": "object",
        "additionalProperties": false,
        "properties": {
            "site": { "type": "string", "enum": ["atom", "bond"] },
            "query_atom": { "type": ["integer", "null"], "minimum": 0 },
            "query_bond": { "type": ["integer", "null"], "minimum": 0 },
            "query_atoms": int_list,
            "kind": { "type": "string" },
            "smarts": { "type": "string" },
            "requirement": { "type": "string" }
        },
        "required": ["site", "query_atom", "query_bond", "query_atoms", "kind", "smarts", "requirement"]
    });
    let cause = json!({
        "type": "object",
        "additionalProperties": false,
        "properties": {
            "conditions": { "type": "array", "items": condition },
            "target_atoms": int_list,
            "observations": {
                "type": "array",
                "items": {
                    "type": "object",
                    "additionalProperties": false,
                    "properties": {
                        "condition": int,
                        "target_atoms": int_list,
                        "target_bond": { "type": ["integer", "null"], "minimum": 0 },
                        "value": { "type": "string" }
                    },
                    "required": ["condition", "target_atoms", "target_bond", "value"]
                }
            },
            "relaxed_smarts": { "type": ["string", "null"] },
            "alternative_smarts": { "type": ["string", "null"] },
            "nested_summary": { "type": ["string", "null"] }
        },
        "required": ["conditions", "target_atoms", "observations", "relaxed_smarts", "alternative_smarts", "nested_summary"]
    });
    let diagnostic = json!({
        "type": "object",
        "additionalProperties": false,
        "properties": {
            "query_atom": int,
            "smarts": { "type": "string" },
            "terms": {
                "type": "array",
                "items": {
                    "type": "object",
                    "additionalProperties": false,
                    "properties": {
                        "kind": { "type": "string" },
                        "smarts": { "type": "string" },
                        "requirement": { "type": "string" },
                        "satisfied_alone": int,
                        "others_satisfied": int,
                        "observed": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "additionalProperties": false,
                                "properties": { "value": { "type": "string" }, "count": int },
                                "required": ["value", "count"]
                            }
                        }
                    },
                    "required": ["kind", "smarts", "requirement", "satisfied_alone", "others_satisfied", "observed"]
                }
            }
        },
        "required": ["query_atom", "smarts", "terms"]
    });
    json!(
        {
                    "name": "explain_smarts",
                    "description": "Explain why a SMARTS pattern does or does not match a molecule. The match decision is exactly smarts_match's (the molecule as written, no aromaticity re-perception, same limits). On a miss it reports the smallest sets of query conditions whose removal makes the pattern match (causes), the target atoms and bonds where they fail, and an alternative SMARTS that was re-checked with smarts_match. cause_search says whether larger relaxations were skipped after the smallest causes were found (smallest_only), the cause list hit its cap (capped), or a search limit stopped the explanation (stopped_at_limit, with search_limit).",
                    "inputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "smarts": { "type": "string", "description": "SMARTS pattern", "minLength": 1, "maxLength": 100000 },
                            "smiles": { "type": "string", "description": "Molecule SMILES to search in", "minLength": 1, "maxLength": 100000 }
                        },
                        "required": ["smarts", "smiles"]
                    },
                    "outputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "status": { "type": "string", "enum": ["matched", "explained", "unexplained", "unsupported", "limit_exceeded"] },
                            "matches": { "type": ["boolean", "null"] },
                            "summary": { "type": "string" },
                            "match_atoms": int_list,
                            "atom_diagnostics": { "type": "array", "items": diagnostic },
                            "causes": { "type": "array", "items": cause },
                            "search_limit": { "type": ["string", "null"], "enum": ["match_budget", "attempts", "visit_budget", null] },
                            "cause_search": { "type": "string", "enum": ["not_run", "complete", "smallest_only", "capped", "stopped_at_limit"] },
                            "attempts": int,
                            "unsupported_reason": { "type": ["string", "null"] }
                        },
                        "required": ["status", "matches", "summary", "match_atoms", "atom_diagnostics", "causes", "search_limit", "cause_search", "attempts", "unsupported_reason"]
                    }
                }
    )
}

fn compare_smarts_schema() -> Value {
    let int = json!({ "type": "integer", "minimum": 0 });
    let direction = json!({
        "type": "object",
        "additionalProperties": false,
        "properties": {
            "count": int,
            "ids": { "type": "array", "items": { "type": "string" } },
            "example": {
                "oneOf": [
                    { "type": "null" },
                    {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "id": { "type": "string" },
                            "smiles": { "type": "string" },
                            "heavy_atoms": int
                        },
                        "required": ["id", "smiles", "heavy_atoms"]
                    }
                ]
            }
        },
        "required": ["count", "ids", "example"]
    });
    let count_only = json!({
        "type": "object",
        "additionalProperties": false,
        "properties": { "count": int },
        "required": ["count"]
    });
    json!(
        {
                    "name": "compare_smarts",
                    "description": "Compare an old and a new SMARTS pattern on up to 100 molecules: which molecules the rewrite gains (only the new pattern matches) or loses (only the old one matches), and how many both or neither match. Each molecule is matched exactly as smarts_match would match it. For each direction the example is the molecule with the fewest heavy atoms (ties: input order); pass it with the pattern that misses it to explain_smarts to see why. Molecules that do not parse or hit a smarts_match limit are listed as undetermined with the reason; the group counts always add up to the number of molecules.",
                    "inputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "old_smarts": { "type": "string", "description": "SMARTS pattern before the rewrite", "minLength": 1, "maxLength": 100000 },
                            "new_smarts": { "type": "string", "description": "SMARTS pattern after the rewrite", "minLength": 1, "maxLength": 100000 },
                            "molecules": {
                                "type": "array",
                                "description": "Molecules with unique ids (1-100)",
                                "minItems": 1,
                                "maxItems": 100,
                                "items": {
                                    "type": "object",
                                    "additionalProperties": false,
                                    "properties": {
                                        "id": { "type": "string", "minLength": 1, "maxLength": 256 },
                                        "smiles": { "type": "string", "minLength": 1, "maxLength": 100000 }
                                    },
                                    "required": ["id", "smiles"]
                                }
                            }
                        },
                        "required": ["old_smarts", "new_smarts", "molecules"]
                    },
                    "outputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "molecule_count": int,
                            "gained": direction,
                            "lost": direction,
                            "both": count_only,
                            "neither": count_only,
                            "undetermined": {
                                "type": "object",
                                "additionalProperties": false,
                                "properties": {
                                    "count": int,
                                    "molecules": {
                                        "type": "array",
                                        "items": {
                                            "type": "object",
                                            "additionalProperties": false,
                                            "properties": {
                                                "id": { "type": "string" },
                                                "reason": { "type": "string", "enum": ["invalid_molecule", "old_match_limit", "new_match_limit", "both_match_limit"] },
                                                "message": { "type": ["string", "null"] }
                                            },
                                            "required": ["id", "reason", "message"]
                                        }
                                    }
                                },
                                "required": ["count", "molecules"]
                            }
                        },
                        "required": ["molecule_count", "gained", "lost", "both", "neither", "undetermined"]
                    }
                }
    )
}

fn canonical_smiles_schema() -> Value {
    json!(
        {
                    "name": "canonical_smiles",
                    "description": "Return the canonical SMILES representation of a molecule.",
                    "inputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "smiles": { "type": "string", "description": "Input SMILES string", "minLength": 1, "maxLength": 100000 }
                        },
                        "required": ["smiles"]
                    },
                    "outputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "canonical": { "type": "string" }
                        },
                        "required": ["canonical"]
                    }
                }
    )
}

fn parse_iupac_name_schema() -> Value {
    json!({
        "name": "parse_iupac_name",
        "description": "Read an English chemical name (IUPAC and many common names) into canonical SMILES, offline; nothing is sent anywhere. Covers the built-in systematic grammar plus a port of OPSIN's rules (fused, bridged and spiro rings, stereochemistry, salts). Fails with NAME_NOT_READ for anything unsupported or ambiguous instead of guessing; name_to_smiles looks up other names on PubChem.",
        "inputSchema": {
            "type": "object",
            "additionalProperties": false,
            "properties": {
                "name": { "type": "string", "minLength": 1, "maxLength": 1000 }
            },
            "required": ["name"]
        },
        "outputSchema": {
            "type": "object",
            "additionalProperties": false,
            "properties": { "smiles": { "type": "string" } },
            "required": ["smiles"]
        }
    })
}

fn find_mcs_schema() -> Value {
    json!(
        {
                    "name": "find_mcs",
                    "description": "Find the maximum common substructure (MCS) across a list of molecules. Returns the MCS as a canonical SMILES string. It uses RDKit FindMCS defaults (single and aromatic bonds may match; bonds maximized first). The search stops after 5 seconds or 20,000,000 search nodes and may then return the best candidate found in time, which is not proven maximal; use find_mcs_checked to learn whether the search finished.",
                    "inputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "smiles_list": {
                                "type": "array",
                                "items": { "type": "string", "minLength": 1, "maxLength": 100000 },
                                "description": "List of SMILES strings (2–20 molecules)",
                                "minItems": 2,
                                "maxItems": 20
                            }
                        },
                        "required": ["smiles_list"]
                    },
                    "outputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "mcs": { "type": ["string", "null"] },
                            "atom_count": { "type": "integer", "minimum": 0 },
                            "bond_count": { "type": "integer", "minimum": 0 }
                        },
                        "required": ["mcs", "atom_count", "bond_count"]
                    }
                }
    )
}

fn find_mcs_checked_schema() -> Value {
    json!(
        {
                    "name": "find_mcs_checked",
                    "description": "Find the maximum common substructure (MCS) like find_mcs, with the same inputs, limits and result fields, and also report whether the search finished. search_status is exhaustive when the result is proven maximal (mcs null then means the molecules share no atom), timed_out when the 5-second limit stopped the search, and resource_limited when the search-node limit did; in the last two cases mcs is the best candidate found in time, or null if none was found.",
                    "inputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "smiles_list": {
                                "type": "array",
                                "items": { "type": "string", "minLength": 1, "maxLength": 100000 },
                                "description": "List of SMILES strings (2–20 molecules)",
                                "minItems": 2,
                                "maxItems": 20
                            }
                        },
                        "required": ["smiles_list"]
                    },
                    "outputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "mcs": { "type": ["string", "null"] },
                            "atom_count": { "type": "integer", "minimum": 0 },
                            "bond_count": { "type": "integer", "minimum": 0 },
                            "search_status": { "type": "string", "enum": ["exhaustive", "timed_out", "resource_limited"] }
                        },
                        "required": ["mcs", "atom_count", "bond_count", "search_status"]
                    }
                }
    )
}

fn generate_3d_schema() -> Value {
    json!(
        {
                    "name": "generate_3d",
                    "description": "Generate 3D coordinates for a molecule using rule-based placement and DREIDING force-field minimization. Returns XYZ format.",
                    "inputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "smiles": { "type": "string", "description": "SMILES string", "minLength": 1, "maxLength": 100000 }
                        },
                        "required": ["smiles"]
                    },
                    "outputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "xyz": { "type": "string" },
                            "atom_count": { "type": "integer", "minimum": 0 }
                        },
                        "required": ["xyz", "atom_count"]
                    }
                }
    )
}

fn convert_trajectory_schema() -> Value {
    json!({
        "name":"convert_trajectory",
        "description":"Convert bounded XTC, TRR and DCD binary trajectories encoded as base64, reporting per-frame metadata loss.",
        "inputSchema":{
            "type":"object", "additionalProperties":false,
            "properties":{
                "data_base64":{"type":"string","minLength":1,"maxLength":266668},
                "input_format":{"type":"string","enum":["auto","xtc","trr","dcd"]},
                "output_format":{"type":"string","enum":["xtc","trr","dcd"]},
                "dcd_cell_angles":{"type":"string","enum":["cosines","degrees"]},
                "allow_metadata_loss":{"type":"boolean"},
                "trr_double":{"type":"boolean"}
            },"required":["data_base64","output_format"]
        },
        "outputSchema":{
            "type":"object", "additionalProperties":false,
            "properties":{
                "input_format":{"type":"string","enum":["xtc","trr","dcd"]},
                "output_format":{"type":"string","enum":["xtc","trr","dcd"]},
                "data_base64":{"type":"string"},
                "frames":{"type":"integer","minimum":1},
                "atoms":{"type":"integer","minimum":1},
                "metadata_losses":{"type":"array","items":{
                    "type":"object","additionalProperties":false,
                    "properties":{"frame_index":{"type":"integer","minimum":0}, "field":{"type":"string","enum":["step","time"]}},
                    "required":["frame_index","field"]}},
                "source_losses":{"type":"array","items":{
                    "type":"object","additionalProperties":false,
                    "properties":{"frame_index":{"type":"integer","minimum":0}, "field":{"type":"string","enum":["lambda","virial","pressure"]}},
                    "required":["frame_index","field"]}},
                "precision":{"type":"string"}
            },"required":["input_format","output_format","data_base64","frames","atoms","metadata_losses","source_losses","precision"]
        }
    })
}

fn generate_3d_batch_schema() -> Value {
    json!({
        "name": "generate_3d_batch",
        "description": "Generate bounded 3D conformer ensembles for SMILES; reports individual failures and attempt diagnostics.",
        "inputSchema": {
            "type":"object", "additionalProperties":false,
            "properties": {
                "smiles": {"type":"array", "minItems":1, "maxItems":16,
                    "items":{"type":"string", "minLength":1, "maxLength":4096}},
                "conformers": {"type":"integer", "minimum":1, "maximum":10},
                "threads": {"type":"integer", "minimum":1, "maximum":4},
                "seed": {"type":"integer", "minimum":0, "maximum":4294967295_u64},
                "prune_rms": {"type":"number", "minimum":0, "maximum":10},
                "max_symmetry_mappings": {"type":"integer", "minimum":1, "maximum":1000000, "description":"Per-comparison streaming symmetry mapping limit"},
                "max_symmetry_visits": {"type":"integer", "minimum":1, "maximum":100000000, "description":"Per-comparison streaming symmetry visit limit"},
                "optimize": {"type":"string", "enum":["none", "mmff94", "uff", "mmff94_uff_fallback"]},
                "add_hydrogens": {"type":"boolean"}
            }, "required":["smiles"]
        },
        "outputSchema": {
            "type":"object", "additionalProperties":false,
            "properties": {"results": {"type":"array", "items": {
                "type":"object", "properties": {
                    "smiles":{"type":"string"}, "status":{"type":"string", "enum":["ok","error","no_conformers"]},
                    "stage":{"type":"string"}, "error":{"type":"string"},
                    "atom_symbols":{"type":"array", "items":{"type":"string"}},
                    "conformers_angstrom":{"type":"array", "items":{"type":"array", "items":{"type":"array", "minItems":3, "maxItems":3, "items":{"type":"number"}}}},
                    "attempts":{"type":"array", "items":{"type":"object"}},
                    "termination":{"type":"string"}, "mixed_force_field":{"type":"boolean"}
                }, "required":["smiles","status"], "additionalProperties":false
            }}}, "required":["results"]
        }
    })
}

fn pains_check_schema() -> Value {
    json!(
        {
                    "name": "pains_check",
                    "description": "Check whether a molecule contains Pan-Assay Interference Compounds (PAINS) structural alerts. PAINS compounds often produce false positives in high-throughput screening.",
                    "inputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "smiles": { "type": "string", "description": "SMILES string", "minLength": 1, "maxLength": 100000 }
                        },
                        "required": ["smiles"]
                    },
                    "outputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "passes": { "type": "boolean" },
                            "alert_count": { "type": "integer", "minimum": 0 },
                            "alerts": { "type": "array", "items": { "type": "string" } }
                        },
                        "required": ["passes", "alert_count", "alerts"]
                    }
                }
    )
}

fn brenk_check_schema() -> Value {
    json!(
        {
                    "name": "brenk_check",
                    "description": "Check whether a molecule contains Brenk structural alerts (unwanted functional groups associated with toxicity, metabolic instability, or undesirable reactivity).",
                    "inputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "smiles": { "type": "string", "description": "SMILES string", "minLength": 1, "maxLength": 100000 }
                        },
                        "required": ["smiles"]
                    },
                    "outputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "passes": { "type": "boolean" },
                            "alert_count": { "type": "integer", "minimum": 0 },
                            "alerts": { "type": "array", "items": { "type": "string" } }
                        },
                        "required": ["passes", "alert_count", "alerts"]
                    }
                }
    )
}

fn sa_score_schema() -> Value {
    json!(
        {
                    "name": "sa_score",
                    "description": "Estimate synthetic accessibility (SA Score, Ertl & Schuffenhauer 2009). Returns a score from 1 (easy to synthesize) to 10 (very difficult). Drug-like molecules typically score 2–4.",
                    "inputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "smiles": { "type": "string", "description": "SMILES string", "minLength": 1, "maxLength": 100000 }
                        },
                        "required": ["smiles"]
                    },
                    "outputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "sa_score": { "type": "number", "minimum": 1, "maximum": 10 },
                            "easy_to_synthesize": { "type": "boolean" },
                            "note": { "type": "string" }
                        },
                        "required": ["sa_score", "easy_to_synthesize", "note"]
                    }
                }
    )
}

fn admet_profile_schema() -> Value {
    json!(
        {
                    "name": "admet_profile",
                    "description": "Compute a full ADMET (Absorption, Distribution, Metabolism, Excretion, Toxicity) profile including BBB penetration, Caco-2 permeability, hERG risk, CYP3A4 inhibition risk, AMES mutagenicity risk, plasma protein binding, and hepatic clearance class.",
                    "inputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "smiles": { "type": "string", "description": "SMILES string", "minLength": 1, "maxLength": 100000 }
                        },
                        "required": ["smiles"]
                    },
                    "outputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "bbb_score": { "type": "number" },
                            "bbb_passes": { "type": "boolean" },
                            "caco2_logp": { "type": "number" },
                            "herg_risk": { "type": "number" },
                            "cyp3a4_risk": { "type": "number" },
                            "pka_acid": { "type": ["number", "null"] },
                            "pka_base": { "type": ["number", "null"] },
                            "esol_logs": { "type": "number" },
                            "logd_74": { "type": "number" },
                            "mw": { "type": "number", "minimum": 0 },
                            "logp": { "type": "number" },
                            "tpsa": { "type": "number", "minimum": 0 },
                            "hbd": { "type": "integer", "minimum": 0 },
                            "hba": { "type": "integer", "minimum": 0 },
                            "rotatable_bonds": { "type": "integer", "minimum": 0 },
                            "ames_risk": { "type": "number" },
                            "ppb_percent": { "type": "number" },
                            "clearance_class": { "type": "string" }
                        },
                        "required": [
                            "bbb_score", "bbb_passes", "caco2_logp", "herg_risk", "cyp3a4_risk",
                            "pka_acid", "pka_base", "esol_logs", "logd_74", "mw", "logp", "tpsa",
                            "hbd", "hba", "rotatable_bonds", "ames_risk", "ppb_percent", "clearance_class"
                        ]
                    }
                }
    )
}

fn boiled_egg_schema() -> Value {
    json!(
        {
                    "name": "boiled_egg",
                    "description": "Predict passive gastrointestinal (GI) absorption and blood-brain barrier (BBB) penetration using the BOILED-Egg method (Daina & Zoete 2016). Uses LogP and TPSA thresholds to classify molecules into the egg-white (GI absorbed) and egg-yolk (BBB penetrant) zones.",
                    "inputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "smiles": { "type": "string", "description": "SMILES string", "minLength": 1, "maxLength": 100000 }
                        },
                        "required": ["smiles"]
                    },
                    "outputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "gi_absorbed": { "type": "boolean" },
                            "bbb_penetrant": { "type": "boolean" },
                            "logp": { "type": "number" },
                            "tpsa": { "type": "number", "minimum": 0 },
                            "method": { "type": "string" },
                            "thresholds": {
                                "type": "object",
                                "additionalProperties": false,
                                "properties": {
                                    "gi_white": { "type": "string" },
                                    "bbb_yolk": { "type": "string" }
                                },
                                "required": ["gi_white", "bbb_yolk"]
                            }
                        },
                        "required": ["gi_absorbed", "bbb_penetrant", "logp", "tpsa", "method", "thresholds"]
                    }
                }
    )
}

fn lipinski_check_schema() -> Value {
    json!(
        {
                    "name": "lipinski_check",
                    "description": "Check Lipinski's Rule of Five for oral drug-likeness (MW ≤ 500, LogP ≤ 5, HBD ≤ 5, HBA ≤ 10). Returns whether the molecule passes and individual property values.",
                    "inputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "smiles": { "type": "string", "description": "SMILES string", "minLength": 1, "maxLength": 100000 }
                        },
                        "required": ["smiles"]
                    },
                    "outputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "passes": { "type": "boolean" },
                            "mw": { "type": "number", "minimum": 0 },
                            "logp": { "type": "number" },
                            "hbd": { "type": "integer", "minimum": 0 },
                            "hba": { "type": "integer", "minimum": 0 },
                            "rules": {
                                "type": "object",
                                "additionalProperties": false,
                                "properties": {
                                    "mw_le_500": { "type": "boolean" },
                                    "logp_le_5": { "type": "boolean" },
                                    "hbd_le_5": { "type": "boolean" },
                                    "hba_le_10": { "type": "boolean" }
                                },
                                "required": ["mw_le_500", "logp_le_5", "hbd_le_5", "hba_le_10"]
                            }
                        },
                        "required": ["passes", "mw", "logp", "hbd", "hba", "rules"]
                    }
                }
    )
}

fn name_to_smiles_schema() -> Value {
    json!(
        {
                    "name": "name_to_smiles",
                    "description": "Convert a chemical name (IUPAC, trivial, or trade name, in any language such as English, Japanese, Chinese or Korean) to an isomeric SMILES string via the PubChem REST API. Sends the name to PubChem: do not use for confidential names. Fails with PUBCHEM_AMBIGUOUS (candidates in error details) when the name matches several compounds; use resolve_compound then. Examples: 'aspirin', 'アスピリン', '阿司匹林', '아스피린'.",
                    "inputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "name": { "type": "string", "description": "Chemical name (IUPAC, common, or trade name)", "minLength": 1, "maxLength": 500 }
                        },
                        "required": ["name"]
                    },
                    "outputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "name": { "type": "string" },
                            "smiles": { "type": "string" },
                            "source": { "type": "string" },
                            "cid": { "type": "integer", "minimum": 1 }
                        },
                        "required": ["name", "smiles", "source"]
                    }
                }
    )
}

fn resolve_compound_schema() -> Value {
    let opt_str = json!({ "type": ["string", "null"] });
    json!(
        {
                    "name": "resolve_compound",
                    "description": "Resolve a compound name (English, Japanese, Chinese, Korean...), CAS number, SMILES, InChI, InChIKey or PubChem CID to PubChem compound records (CID, IUPAC name, SMILES, InChI, InChIKey, formula), optionally with synonyms filtered by language. Never picks the first of several hits: status is unique, ambiguous_stereo (same skeleton, different stereo/isotopes), ambiguous or not_found. Sends the query to PubChem: do not use for confidential structures or names. Han-only names cannot be split into ja/zh and are listed under both.",
                    "inputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "query": { "type": "string", "description": "Name, CAS number, SMILES, InChI, InChIKey or CID", "minLength": 1, "maxLength": 500 },
                            "kind": { "type": "string", "enum": ["auto", "name", "cas", "smiles", "inchi", "inchikey", "cid"], "description": "How to read query (default auto: CAS, InChIKey, InChI and 'CID 123' are recognised, everything else is a name; SMILES must be given explicitly)" },
                            "synonym_langs": { "type": "array", "items": { "type": "string", "enum": ["en", "ja", "zh", "ko"] }, "maxItems": 4, "description": "Also return up to 50 synonyms per language (only when status is unique)" }
                        },
                        "required": ["query"]
                    },
                    "outputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "query": { "type": "string" },
                            "kind": { "type": "string" },
                            "provider": { "type": "string" },
                            "status": { "type": "string", "enum": ["unique", "ambiguous_stereo", "ambiguous", "not_found"] },
                            "total_candidates": { "type": "integer", "minimum": 0 },
                            "candidates": {
                                "type": "array",
                                "items": {
                                    "type": "object",
                                    "additionalProperties": false,
                                    "properties": {
                                        "cid": { "type": "integer", "minimum": 1 },
                                        "iupac_name": opt_str,
                                        "smiles": opt_str,
                                        "connectivity_smiles": opt_str,
                                        "inchi": opt_str,
                                        "inchikey": opt_str,
                                        "molecular_formula": opt_str
                                    },
                                    "required": ["cid"]
                                }
                            },
                            "synonyms": {
                                "type": "object",
                                "additionalProperties": { "type": "array", "items": { "type": "string" } }
                            }
                        },
                        "required": ["query", "kind", "provider", "status", "total_candidates", "candidates"]
                    }
                }
    )
}

fn retrosynthesis_schema() -> Value {
    json!(
        {
                    "name": "retrosynthesis",
                    "description": "One-step retrosynthetic disconnection via BRICS (Breaking of Retrosynthetically Interesting Chemical Substructures, Dien 2008). Identifies all BRICS-breakable bonds, cuts each one individually, and returns the resulting fragment pairs ranked by their maximum SA Score (1=easy to synthesize, 10=hard). Lower max-SA means both building blocks are easier to make. Useful for identifying practical synthetic disconnections for drug-like molecules.",
                    "inputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "smiles": { "type": "string", "description": "SMILES string of the target molecule", "minLength": 1, "maxLength": 100000 }
                        },
                        "required": ["smiles"]
                    },
                    "outputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "target": { "type": "string" },
                            "target_sa_score": { "type": "number" },
                            "disconnections": {
                                "type": "array",
                                "items": {
                                    "type": "object",
                                    "additionalProperties": false,
                                    "properties": {
                                        "fragments": { "type": "array", "items": { "type": "string" }, "minItems": 2, "maxItems": 2 },
                                        "fragment_sa_scores": { "type": "array", "items": { "type": "number" }, "minItems": 2, "maxItems": 2 },
                                        "max_fragment_sa": { "type": "number" }
                                    },
                                    "required": ["fragments", "fragment_sa_scores", "max_fragment_sa"]
                                }
                            },
                            "total_brics_bonds": { "type": "integer", "minimum": 0 },
                            "note": { "type": "string" }
                        },
                        "required": ["target", "target_sa_score", "disconnections", "total_brics_bonds", "note"]
                    }
                }
    )
}

fn smiles_to_moljson_schema() -> Value {
    json!(
        {
                    "name": "smiles_to_moljson",
                    "description": "Convert a SMILES string to MolJSON — a JSON-based molecular representation designed for LLM compatibility. MolJSON makes atoms, bonds, and connectivity explicit without domain-specific parsing rules.",
                    "inputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "smiles": { "type": "string", "description": "SMILES string to convert", "minLength": 1, "maxLength": 100000 }
                        },
                        "required": ["smiles"]
                    },
                    "outputSchema": {
                        "type": "string",
                        "description": "MolJSON, serialized as a JSON string (the tool's own output IS a JSON document, so the MCP structuredContent value is a string containing it, not an already-parsed object)."
                    }
                }
    )
}

fn moljson_to_smiles_schema() -> Value {
    json!(
        {
                    "name": "moljson_to_smiles",
                    "description": "Convert a MolJSON string to canonical SMILES.",
                    "inputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "json": { "type": "string", "description": "MolJSON string to convert", "minLength": 1, "maxLength": 1000000 }
                        },
                        "required": ["json"]
                    },
                    "outputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "canonical_smiles": { "type": "string" }
                        },
                        "required": ["canonical_smiles"]
                    }
                }
    )
}

fn representation_router_schema() -> Value {
    json!(
        {
                    "name": "representation_router",
                    "description": "Convert SMILES to the best molecular text representation for an LLM task. Based on arXiv 2026: CML/MolJSON outperform SMILES on structural reasoning; InChI is best for identification.",
                    "inputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "smiles": { "type": "string", "description": "SMILES string", "minLength": 1, "maxLength": 100000 },
                            "task":   { "type": "string",
                                        "enum": ["structural_reasoning","shortest_path","identification","property_prediction","generation","editing","default"],
                                        "description": "LLM task type — omit to use default (canonical_smiles)" }
                        },
                        "required": ["smiles"]
                    },
                    "outputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "task": { "type": "string" },
                            "format": { "type": "string", "enum": ["moljson", "inchi", "cml", "canonical_smiles"] },
                            "representation": { "type": "string" }
                        },
                        "required": ["task", "format", "representation"]
                    }
                }
    )
}

fn molecule_context_pack_schema() -> Value {
    json!(
        {
                    "name": "molecule_context_pack",
                    "description": "Assemble a rich molecular context for LLM/RAG use. Returns identifiers, physicochemical properties, drug-likeness flags, ADMET profile, structural alerts, and MolJSON representation in a single JSON object.",
                    "inputSchema": {
                        "type": "object",
                        "additionalProperties": false,
                        "properties": {
                            "smiles": { "type": "string", "description": "SMILES string", "minLength": 1, "maxLength": 100000 },
                            "format": { "type": "string",
                                        "enum": ["json", "markdown", "prompt"],
                                        "description": "Output format: json (default), markdown (for LLM prompts), prompt (compact one-liner)" }
                        },
                        "required": ["smiles"]
                    },
                    "outputSchema": {
                        "description": "Shape depends on the `format` argument: `markdown`/`prompt` return a short text summary; the default `json` format returns the full structured context object.",
                        "oneOf": [
                            {
                                "type": "object",
                                "additionalProperties": false,
                                "properties": {
                                    "format": { "const": "markdown" },
                                    "context": { "type": "string" }
                                },
                                "required": ["format", "context"]
                            },
                            {
                                "type": "object",
                                "additionalProperties": false,
                                "properties": {
                                    "format": { "const": "prompt" },
                                    "context": { "type": "string" }
                                },
                                "required": ["format", "context"]
                            },
                            {
                                "type": "object",
                                "additionalProperties": false,
                                "properties": {
                                    "identifiers": {
                                        "type": "object",
                                        "additionalProperties": false,
                                        "properties": {
                                            "smiles": { "type": "string" },
                                            "inchi": { "type": ["string", "null"], "description": "Standard InChI; null when it cannot be generated" },
                                            "inchi_error": { "type": "string" },
                                            "mw": { "type": "number" },
                                            "exact_mass": { "type": "number" }
                                        },
                                        "required": ["smiles", "inchi", "mw", "exact_mass"]
                                    },
                                    "properties": {
                                        "type": "object",
                                        "additionalProperties": false,
                                        "properties": {
                                            "logp": { "type": "number" },
                                            "tpsa": { "type": "number" },
                                            "hbd": { "type": "integer" },
                                            "hba": { "type": "integer" },
                                            "rotatable_bonds": { "type": "integer" },
                                            "heavy_atoms": { "type": "integer" },
                                            "qed": { "type": "number" },
                                            "sa_score": { "type": "number" }
                                        },
                                        "required": ["logp", "tpsa", "hbd", "hba", "rotatable_bonds", "heavy_atoms", "qed", "sa_score"]
                                    },
                                    "drug_likeness": {
                                        "type": "object",
                                        "additionalProperties": false,
                                        "properties": {
                                            "lipinski_passes": { "type": "boolean" },
                                            "pains_passes": { "type": "boolean" },
                                            "brenk_passes": { "type": "boolean" },
                                            "pains_alerts": { "type": "array", "items": { "type": "string" } },
                                            "brenk_alerts": { "type": "array", "items": { "type": "string" } }
                                        },
                                        "required": ["lipinski_passes", "pains_passes", "brenk_passes", "pains_alerts", "brenk_alerts"]
                                    },
                                    "representations": {
                                        "type": "object",
                                        "additionalProperties": false,
                                        "properties": {
                                            "canonical_smiles": { "type": "string" },
                                            "moljson": { "type": "string" }
                                        },
                                        "required": ["canonical_smiles", "moljson"]
                                    }
                                },
                                "required": ["identifiers", "properties", "drug_likeness", "representations"]
                            }
                        ]
                    }
                }
    )
}
