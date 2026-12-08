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
