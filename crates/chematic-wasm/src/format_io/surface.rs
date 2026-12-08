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
