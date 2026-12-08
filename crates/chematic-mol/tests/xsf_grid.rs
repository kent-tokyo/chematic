use chematic_mol::{
    xsf::parse_xsf,
    xsf_grid::{XsfGridError, XsfGridLimits, extract_xsf_grids},
};

fn limits() -> XsfGridLimits {
    XsfGridLimits {
        max_grids: 3,
        max_points_per_grid: 100,
        max_total_points: 100,
    }
}
#[test]
fn ase_datagrid_has_correct_axis_order_and_skewed_geometry() {
    let record = parse_xsf(include_str!("fixtures/xsf_grid/ase.xsf")).unwrap();
    assert_eq!(record.frames.len(), 1);
    let grids = extract_xsf_grids(&record, limits()).unwrap();
    assert_eq!(grids.len(), 1);
    assert_eq!(grids[0].grid_label, "grid#1");
    let grid = &grids[0].grid;
    assert_eq!(grid.shape, [2, 3, 4]);
    assert_eq!(grid.origin, [1., 2., 3.]);
    assert_eq!(grid.axes, [[2., 0., 0.], [0.5, 2., 0.], [0., 0., 2.]]);
    for x in 0..2 {
        for y in 0..3 {
            for z in 0..4 {
                assert_eq!(grid.get(x, y, z).unwrap(), (100 * x + 10 * y + z) as f64);
            }
        }
    }
}
#[test]
fn rejects_invalid_value_count_dimensions_and_limits() {
    let source = include_str!("fixtures/xsf_grid/ase.xsf");
    let record = parse_xsf(source).unwrap();
    assert!(matches!(
        extract_xsf_grids(
            &record,
            XsfGridLimits {
                max_points_per_grid: 23,
                ..limits()
            }
        ),
        Err(XsfGridError::Limit)
    ));
    assert!(matches!(
        extract_xsf_grids(
            &record,
            XsfGridLimits {
                max_grids: 0,
                ..limits()
            }
        ),
        Err(XsfGridError::Limit)
    ));
    let short = source.replace("23.000000 123.000000", "23.000000");
    assert!(matches!(
        extract_xsf_grids(&parse_xsf(&short).unwrap(), limits()),
        Err(XsfGridError::Invalid("too few values"))
    ));
    let nonfinite = source.replace("23.000000 123.000000", "nan 123.000000");
    assert!(matches!(
        extract_xsf_grids(&parse_xsf(&nonfinite).unwrap(), limits()),
        Err(XsfGridError::Invalid("value"))
    ));
    let invalid = source.replace("  2 3 4\n", "  1 3 4\n");
    assert!(matches!(
        extract_xsf_grids(&parse_xsf(&invalid).unwrap(), limits()),
        Err(XsfGridError::Invalid("dimensions below two"))
    ));
}
#[test]
fn multiple_grids_need_shared_geometry_and_total_budget() {
    let source = include_str!("fixtures/xsf_grid/ase.xsf");
    let start = source.find(" BEGIN_DATAGRID_3D").unwrap();
    let end = source.find("END_BLOCK_DATAGRID_3D").unwrap();
    let duplicated = format!(
        "{}{}{}",
        &source[..end],
        &source[start..end],
        &source[end..]
    );
    let record = parse_xsf(&duplicated).unwrap();
    assert_eq!(extract_xsf_grids(&record, limits()).unwrap().len(), 2);
    assert!(matches!(
        extract_xsf_grids(
            &record,
            XsfGridLimits {
                max_total_points: 47,
                ..limits()
            }
        ),
        Err(XsfGridError::Limit)
    ));
    let second =
        source[start..end].replace("1.000000 2.000000 3.000000", "1.000000 2.000000 4.000000");
    let changed = format!("{}{}{}", &source[..end], second, &source[end..]);
    assert!(matches!(
        extract_xsf_grids(&parse_xsf(&changed).unwrap(), limits()),
        Err(XsfGridError::Invalid("inconsistent block geometry"))
    ));
}

#[test]
fn animated_xsf_keeps_frames_and_extracts_document_grid() {
    let text = include_str!("fixtures/xsf_grid/ase.xsf")
        .replacen("CRYSTAL\nPRIMVEC\n", "ANIMSTEPS 1\nCRYSTAL\nPRIMVEC 1\n", 1)
        .replacen("PRIMCOORD\n", "PRIMCOORD 1\n", 1);
    let record = parse_xsf(&text).unwrap();
    assert_eq!(record.animsteps, Some(1));
    assert_eq!(record.frames[0].step, Some(1));
    let grids = extract_xsf_grids(&record, limits()).unwrap();
    assert_eq!(grids[0].grid.get(1, 2, 3), Some(123.));
}

#[test]
fn line_level_corruption_never_panics_and_errors_display() {
    let source = include_str!("fixtures/xsf_grid/ase.xsf");
    let lines: Vec<&str> = source.lines().collect();
    let mut variants = Vec::new();
    for i in 0..lines.len() {
        let mut dropped = lines.clone();
        dropped.remove(i);
        variants.push(dropped.join("\n"));
        for replacement in [
            "x",
            "",
            "1e999 0 0",
            "-1 2 3",
            "BEGIN_BLOCK_DATAGRID_3D",
            "END_DATAGRID_3D",
        ] {
            let mut changed = lines.clone();
            changed[i] = replacement;
            variants.push(changed.join("\n"));
        }
        let mut doubled = lines.clone();
        doubled.insert(i, lines[i]);
        variants.push(doubled.join("\n"));
    }
    for text in variants {
        if let Ok(record) = parse_xsf(&text) {
            if let Err(e) = extract_xsf_grids(&record, limits()) {
                assert!(!e.to_string().is_empty());
            }
        }
    }
    assert!(!XsfGridError::Limit.to_string().is_empty());
    assert!(!XsfGridError::Invalid("x").to_string().is_empty());
}
