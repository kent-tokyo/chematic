use super::grid::grid_units_str;
use super::*;

/// Extract an isosurface directly from bounded Cube input. Output positions
/// retain the grid's units and triangle indices are zero-based.
#[wasm_bindgen]
pub fn cube_isosurface_json(
    text: &str,
    level: f64,
    max_triangles: usize,
) -> Result<String, JsValue> {
    check_input_len("cube input", text)?;
    if max_triangles > 1_000_000 {
        return Err(JsValue::from_str("max_triangles exceeds 1000000"));
    }
    let grid = chematic_mol::parse_cube_with_limits(text, &wasm_cube_limits())
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    let mesh = chematic_surface::mesh::isosurface(&grid, level, max_triangles)
        .map_err(|e| JsValue::from_str(&format!("isosurface: {e:?}")))?;
    to_json_string(
        &serde_json::json!({"vertices": mesh.vertices, "triangles": mesh.triangles, "units": grid_units_str(grid.units)}),
    )
}

/// Extract a piecewise-linear tetrahedral surface for grids with ambiguous cells.
#[wasm_bindgen]
pub fn cube_tetrahedral_isosurface_json(
    text: &str,
    level: f64,
    max_triangles: usize,
) -> Result<String, JsValue> {
    check_input_len("cube input", text)?;
    if max_triangles > 1_000_000 {
        return Err(JsValue::from_str("max_triangles exceeds 1000000"));
    }
    let grid = chematic_mol::parse_cube_with_limits(text, &wasm_cube_limits())
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    let mesh = chematic_surface::mesh::isosurface_tetrahedral(&grid, level, max_triangles)
        .map_err(|e| JsValue::from_str(&format!("isosurface: {e:?}")))?;
    to_json_string(
        &serde_json::json!({"vertices": mesh.vertices, "triangles": mesh.triangles, "units": grid_units_str(grid.units)}),
    )
}

/// Sample Cube values at JSON-encoded Cartesian points, in the Cube grid's
/// units. Useful for assigning another scalar field to surface vertices.
#[wasm_bindgen]
pub fn cube_sample_points_json(text: &str, points_json: &str) -> Result<String, JsValue> {
    check_input_len("cube input", text)?;
    check_input_len("points JSON", points_json)?;
    let points: Vec<[f64; 3]> = serde_json::from_str(points_json)
        .map_err(|e| JsValue::from_str(&format!("invalid points JSON: {e}")))?;
    let grid = chematic_mol::parse_cube_with_limits(text, &wasm_cube_limits())
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    let sampler = chematic_surface::GridSampler::new(&grid)
        .map_err(|e| JsValue::from_str(&format!("grid sampler: {e:?}")))?;
    let values = sampler
        .sample_points(&points, 100_000)
        .map_err(|e| JsValue::from_str(&format!("grid sample: {e:?}")))?;
    to_json_string(&serde_json::json!(values))
}

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct SurfaceMeshInput {
    vertices: Vec<[f64; 3]>,
    triangles: Vec<[usize; 3]>,
}

/// Area, vertex normals, and signed volume when consistently edge-closed.
/// Does not establish self-intersection freedom or correct shell nesting.
#[wasm_bindgen]
pub fn surface_mesh_metrics_json(mesh_json: &str) -> Result<String, JsValue> {
    check_input_len("mesh JSON", mesh_json)?;
    let input: SurfaceMeshInput = serde_json::from_str(mesh_json)
        .map_err(|e| JsValue::from_str(&format!("invalid mesh JSON: {e}")))?;
    if input.vertices.len() > 1_000_000 || input.triangles.len() > 1_000_000 {
        return Err(JsValue::from_str("mesh exceeds vertex or triangle limit"));
    }
    let metrics = chematic_surface::mesh::Mesh {
        vertices: input.vertices,
        triangles: input.triangles,
    }
    .metrics()
    .map_err(|e| JsValue::from_str(&format!("surface mesh: {e:?}")))?;
    to_json_string(
        &serde_json::json!({"area": metrics.area, "vertex_normals": metrics.vertex_normals, "signed_volume": metrics.signed_volume}),
    )
}

/// Evaluate a caller-supplied classical point-charge potential grid.
///
/// `request_json` contains `sites` (`position` in Å and `charge_e` in
/// elementary charges), `origin`, `axes` (three step vectors in Å), `shape`
/// and `epsilon_r`. Values are volts, with the third index varying fastest.
/// This is not a quantum electron-density potential. Requires `surface`.
#[wasm_bindgen]
pub fn point_charge_potential_grid_json(request_json: &str) -> Result<String, JsValue> {
    point_charge_potential_grid_impl(request_json).map_err(|e| JsValue::from_str(&e))
}

fn point_charge_potential_grid_impl(request_json: &str) -> Result<String, String> {
    use chematic_surface::electrostatic::{ChargeSite, point_charge_potential_grid};
    use serde::Deserialize;
    #[derive(Deserialize)]
    #[serde(deny_unknown_fields)]
    struct Site {
        position: [f64; 3],
        charge_e: f64,
    }
    #[derive(Deserialize)]
    #[serde(deny_unknown_fields)]
    struct Request {
        sites: Vec<Site>,
        origin: [f64; 3],
        axes: [[f64; 3]; 3],
        shape: [usize; 3],
        epsilon_r: f64,
    }
    if request_json.len() > 1_000_000 {
        return Err("request exceeds 1000000 bytes".into());
    }
    let request: Request = serde_json::from_str(request_json)
        .map_err(|e| format!("invalid point-charge grid request: {e}"))?;
    if request.sites.is_empty() || request.sites.len() > 10_000 {
        return Err("sites must contain 1 to 10000 charges".into());
    }
    let sites: Vec<_> = request
        .sites
        .into_iter()
        .map(|s| ChargeSite {
            position: s.position,
            charge_e: s.charge_e,
        })
        .collect();
    let grid = point_charge_potential_grid(
        &sites,
        request.origin,
        request.axes,
        request.shape,
        request.epsilon_r,
        250_000,
        5_000_000,
    )
    .map_err(|e| format!("point-charge potential: {e:?}"))?;
    let value = serde_json::json!({
        "origin": grid.origin, "axes": grid.axes, "shape": grid.shape,
        "values": grid.values, "length_unit": "angstrom", "potential_unit": "volt",
        "value_order": "i_j_k_k_fastest", "model": "classical_point_charges",
        "epsilon_r": request.epsilon_r,
    });
    let output = serde_json::to_string(&value).map_err(|e| e.to_string())?;
    if output.len() > crate::WASM_MAX_OUTPUT_BYTES {
        return Err("potential grid output exceeds byte limit".into());
    }
    Ok(output)
}

#[cfg(test)]
mod point_charge_tests {
    use super::point_charge_potential_grid_impl;
    use serde_json::json;
    #[test]
    fn evaluates_potential_and_rejects_singular_or_oversized_grids() {
        let mut input = json!({"sites":[{"position":[0.,0.,0.],"charge_e":1.}],
            "origin":[1.,0.,0.],"axes":[[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]],
            "shape":[2,1,1],"epsilon_r":2.});
        let value: serde_json::Value =
            serde_json::from_str(&point_charge_potential_grid_impl(&input.to_string()).unwrap())
                .unwrap();
        assert_eq!(value["potential_unit"], "volt");
        assert!((value["values"][0].as_f64().unwrap() - 7.19982273921275).abs() < 1e-12);
        assert!((value["values"][1].as_f64().unwrap() - 3.599911369606375).abs() < 1e-12);
        input["origin"] = json!([0., 0., 0.]);
        assert!(
            point_charge_potential_grid_impl(&input.to_string())
                .unwrap_err()
                .contains("CoincidentPoint")
        );
        input["shape"] = json!([251, 1000, 1]);
        assert!(
            point_charge_potential_grid_impl(&input.to_string())
                .unwrap_err()
                .contains("ResourceLimit")
        );
    }
}
