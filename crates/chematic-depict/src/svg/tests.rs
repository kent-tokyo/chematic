use super::*;
use chematic_smiles::parse;

fn mol(s: &str) -> chematic_core::Molecule {
    parse(s).unwrap_or_else(|e| panic!("parse '{s}': {e}"))
}

#[test]
fn test_perp_unit_horizontal() {
    let (px, py) = perp_unit(Point::new(0.0, 0.0), Point::new(1.0, 0.0));
    assert!((px.abs() - 0.0).abs() < 1e-9);
    assert!((py.abs() - 1.0).abs() < 1e-9);
}

#[test]
fn isolated_water_label_h2o() {
    let m = mol("O");
    let layout = crate::layout::compute_layout(&m);
    let svg = render_svg(&m, &layout);
    assert!(
        svg.contains("H₂O"),
        "water 'O' should show H₂O label, got: {}",
        svg
    );
}

#[test]
fn isolated_methane_label_ch4() {
    let m = mol("C");
    let layout = crate::layout::compute_layout(&m);
    let svg = render_svg(&m, &layout);
    assert!(
        svg.contains("CH₄"),
        "methane 'C' should show CH₄ label, got: {}",
        svg
    );
    assert!(svg.contains("<text"), "single C must have a text label now");
}

#[test]
fn isolated_ammonia_label_h3n() {
    let m = mol("N");
    let layout = crate::layout::compute_layout(&m);
    let svg = render_svg(&m, &layout);
    assert!(svg.contains("H₃N"), "ammonia 'N' should show H₃N label");
}

#[test]
fn multi_atom_carbon_no_label() {
    let m = mol("CC");
    let layout = crate::layout::compute_layout(&m);
    let svg = render_svg(&m, &layout);
    assert!(!svg.contains("<text"), "ethane should have no atom labels");
}

#[test]
fn render_opts_transparent_no_bg_rect() {
    let m = mol("c1ccccc1");
    let layout = crate::layout::compute_layout(&m);
    let opts = RenderOptions {
        background: "transparent".into(),
        ..Default::default()
    };
    let svg = render_svg_opts(&m, &layout, &opts);
    assert!(svg.contains("<svg"), "must be valid SVG");
    // No background rect when transparent.
    assert!(
        !svg.contains("fill=\"transparent\""),
        "no bg rect fill for transparent"
    );
}

#[test]
fn render_opts_custom_size() {
    let m = mol("CCO");
    let layout = crate::layout::compute_layout(&m);
    let opts = RenderOptions {
        width: Some(300),
        height: Some(200),
        ..Default::default()
    };
    let svg = render_svg_opts(&m, &layout, &opts);
    assert!(svg.contains("width=\"300\""), "SVG width should be 300");
    assert!(svg.contains("height=\"200\""), "SVG height should be 200");
}

#[test]
fn render_opts_dark_theme_white_bonds() {
    let m = mol("CC");
    let layout = crate::layout::compute_layout(&m);
    let opts = RenderOptions {
        dark: true,
        background: "#0f172a".into(),
        ..Default::default()
    };
    let svg = render_svg_opts(&m, &layout, &opts);
    assert!(
        svg.contains("stroke=\"white\""),
        "dark theme bonds should be white"
    );
}

#[test]
fn render_opts_highlight_atoms() {
    let m = mol("c1ccncc1");
    let layout = crate::layout::compute_layout(&m);
    let n_idx = m
        .atoms()
        .find(|(_, a)| a.element.atomic_number() == 7)
        .map(|(idx, _)| idx)
        .expect("pyridine has N");
    let mut hl = std::collections::HashSet::new();
    hl.insert(n_idx);
    let opts = RenderOptions {
        highlight_atoms: hl,
        ..Default::default()
    };
    let svg = render_svg_opts(&m, &layout, &opts);
    assert!(svg.contains("<circle"), "highlight must produce a circle");
}

#[test]
fn test_atom_color_rgb_matches_hex() {
    // Verify atom_color_rgb values match atom_color hex strings.
    for atomic_number in [7u8, 8, 9, 15, 16, 17, 35, 53, 6] {
        let hex = atom_color(atomic_number);
        let rgb = atom_color_rgb(atomic_number);
        let r = u8::from_str_radix(&hex[1..3], 16).unwrap();
        let g = u8::from_str_radix(&hex[3..5], 16).unwrap();
        let b = u8::from_str_radix(&hex[5..7], 16).unwrap();
        assert_eq!(
            rgb,
            [r, g, b],
            "mismatch for atomic_number {atomic_number}: hex={hex}"
        );
    }
}

#[test]
fn test_atom_color_rgb_nitrogen_blue() {
    assert_eq!(atom_color_rgb(7), [0x30, 0x50, 0xF8]);
}

#[test]
fn test_atom_display_label_terminal_carbon() {
    let m = mol("CC");
    // Terminal carbon has 3 implicit H
    let label = atom_display_label(&m, chematic_core::AtomIdx(0));
    assert_eq!(label, "CH₃", "terminal carbon should show CH₃");
}

#[test]
fn test_atom_display_label_interior_carbon() {
    let m = mol("CCC");
    // Interior carbons have 2 implicit H
    let label = atom_display_label(&m, chematic_core::AtomIdx(1));
    assert_eq!(label, "", "interior carbon should have empty label");
}

#[test]
fn test_atom_display_label_isolated_oxygen() {
    let m = mol("O");
    let label = atom_display_label(&m, chematic_core::AtomIdx(0));
    assert_eq!(label, "H₂O", "isolated oxygen should show H₂O");
}

#[test]
fn test_atom_label_with_h_nitrogen() {
    let m = mol("CCN");
    let label = atom_label_with_h(&m, chematic_core::AtomIdx(2));
    assert_eq!(label.symbol, "N");
    assert_eq!(label.h_count, 2);
    assert_eq!(label.h_position, HPosition::Right);
}

#[test]
fn test_atom_color_rgb_unknown_black() {
    assert_eq!(atom_color_rgb(0), [0, 0, 0]);
    assert_eq!(atom_color_rgb(118), [0, 0, 0]);
}

// C5 Tests: Dative and query bond rendering

#[test]
fn test_render_dative_bond() {
    // Test that dative bonds render with arrow notation
    let p1 = Point::new(0.0, 0.0);
    let p2 = Point::new(10.0, 0.0);
    let svg = render_dative_bond(p1, p2, "black");

    // Should contain line SVG element
    assert!(
        svg.contains("<line"),
        "dative bond should include line element"
    );
    // Should contain polygon for arrowhead
    assert!(
        svg.contains("<polygon"),
        "dative bond should include arrowhead polygon"
    );
}

#[test]
fn test_render_query_any_bond() {
    // Test that query_any bonds render with dotted line and asterisk
    let p1 = Point::new(0.0, 0.0);
    let p2 = Point::new(10.0, 0.0);
    let svg = render_query_any_bond(p1, p2, "black");

    // Should contain dashed line
    assert!(
        svg.contains("stroke-dasharray"),
        "query_any should have dashed line"
    );
    // Should contain asterisk marker
    assert!(
        svg.contains("*"),
        "query_any should include asterisk marker"
    );
    assert!(
        svg.contains("<text"),
        "query_any should include text for asterisk"
    );
}

#[test]
fn test_render_query_single_or_double() {
    // Test query single-or-double bond with short dashes
    let p1 = Point::new(0.0, 0.0);
    let p2 = Point::new(10.0, 0.0);
    let svg = render_query_dashed_bond(p1, p2, "black", "2,2");

    assert!(
        svg.contains("stroke-dasharray=\"2,2\""),
        "should have correct dash pattern"
    );
}

#[test]
fn test_render_query_single_or_aromatic() {
    // Test query single-or-aromatic bond with medium dashes
    let p1 = Point::new(0.0, 0.0);
    let p2 = Point::new(10.0, 0.0);
    let svg = render_query_dashed_bond(p1, p2, "black", "4,2");

    assert!(
        svg.contains("stroke-dasharray=\"4,2\""),
        "should have correct dash pattern"
    );
}

#[test]
fn test_render_query_double_or_aromatic() {
    // Test query double-or-aromatic bond with long dashes
    let p1 = Point::new(0.0, 0.0);
    let p2 = Point::new(10.0, 0.0);
    let svg = render_query_dashed_bond(p1, p2, "black", "3,3");

    assert!(
        svg.contains("stroke-dasharray=\"3,3\""),
        "should have correct dash pattern"
    );
}

#[test]
fn test_bond_rendering_all_types() {
    // Comprehensive test ensuring all bond types render without errors
    let positions = vec![
        (BondOrder::Single, "single"),
        (BondOrder::Double, "double"),
        (BondOrder::Triple, "triple"),
        (BondOrder::Aromatic, "aromatic"),
        (BondOrder::Up, "wedge up"),
        (BondOrder::Down, "down"),
        (BondOrder::Dative, "dative"),
        (BondOrder::QueryAny, "query any"),
        (BondOrder::QuerySingleOrDouble, "query single-or-double"),
        (BondOrder::QuerySingleOrAromatic, "query single-or-aromatic"),
        (BondOrder::QueryDoubleOrAromatic, "query double-or-aromatic"),
    ];

    let p1 = Point::new(0.0, 0.0);
    let p2 = Point::new(10.0, 0.0);

    for (bond_order, name) in positions {
        let svg = render_bond_c(bond_order, p1, p2, "black");
        assert!(
            !svg.is_empty(),
            "{} bond should produce non-empty SVG",
            name
        );
        assert!(
            svg.contains("<"),
            "{} bond should contain SVG elements",
            name
        );
    }
}

#[test]
fn test_dative_bond_color() {
    // Test that dative bond respects color parameter
    let p1 = Point::new(0.0, 0.0);
    let p2 = Point::new(10.0, 0.0);
    let svg = render_dative_bond(p1, p2, "#FF0000");

    assert!(
        svg.contains("#FF0000"),
        "dative bond should use specified color"
    );
}

#[test]
fn test_query_any_bond_midpoint_marker() {
    // Test that asterisk appears approximately at bond midpoint
    let p1 = Point::new(0.0, 0.0);
    let p2 = Point::new(20.0, 0.0);
    let svg = render_query_any_bond(p1, p2, "black");

    // Should have text element with coordinates near midpoint (10.0, 0.0)
    assert!(
        svg.contains("x=\"10.00\""),
        "asterisk should be near midpoint"
    );
}

#[test]
fn test_bond_rendering_coverage() {
    // Ensure all BondOrder variants are handled
    let orders = vec![
        BondOrder::Zero,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Triple,
        BondOrder::Aromatic,
        BondOrder::Up,
        BondOrder::Down,
        BondOrder::Quadruple,
        BondOrder::Dative,
        BondOrder::QueryAny,
        BondOrder::QuerySingleOrDouble,
        BondOrder::QuerySingleOrAromatic,
        BondOrder::QueryDoubleOrAromatic,
    ];

    let p1 = Point::new(0.0, 0.0);
    let p2 = Point::new(10.0, 0.0);

    for order in orders {
        // Each should render without panicking
        let _ = render_bond_c(order, p1, p2, "black");
    }
}

// #1328: an opaque background must cover the whole requested viewport.

fn parse_attr4(svg: &str, prefix: &str) -> [f64; 4] {
    let start = svg
        .find(prefix)
        .unwrap_or_else(|| panic!("{prefix} missing in {svg}"))
        + prefix.len();
    let rest = &svg[start..];
    let end = rest.find('"').unwrap();
    let v: Vec<f64> = rest[..end]
        .split_whitespace()
        .map(|t| t.parse().unwrap())
        .collect();
    [v[0], v[1], v[2], v[3]]
}

fn background_rect(svg: &str) -> Option<[f64; 4]> {
    let line = svg.lines().nth(1)?.trim();
    if !line.starts_with("<rect ") {
        return None;
    }
    let get = |name: &str| -> f64 {
        let key = format!("{name}=\"");
        let s = line.find(&key).unwrap() + key.len();
        let e = line[s..].find('"').unwrap();
        line[s..s + e].parse().unwrap()
    };
    Some([get("x"), get("y"), get("width"), get("height")])
}

#[test]
fn opaque_background_covers_requested_viewport_for_any_aspect() {
    for smiles in ["O", "CCO", "c1ccccc1CCCCCC", "C(C)(C)(C)C"] {
        let m = mol(smiles);
        let layout = crate::layout::compute_layout(&m);
        let auto = render_svg_opts(&m, &layout, &RenderOptions::default());
        let natural = parse_attr4(&auto, "viewBox=\"");
        for (w, h) in [(320u32, 220u32), (120, 400), (300, 300)] {
            let opts = RenderOptions {
                width: Some(w),
                height: Some(h),
                background: "#ffffff".into(),
                ..Default::default()
            };
            let svg = render_svg_opts(&m, &layout, &opts);
            assert!(svg.contains(&format!("width=\"{w}\" height=\"{h}\"")));
            let vb = parse_attr4(&svg, "viewBox=\"");
            // Same aspect as the viewport => no letterbox margins.
            let ratio = vb[2] / vb[3];
            assert!(
                (ratio - w as f64 / h as f64).abs() < 0.01,
                "{smiles} {w}x{h}: viewBox {vb:?}"
            );
            // The natural (molecule + padding) box is still fully inside: no clipping,
            // and only widened, never scaled per axis.
            assert!(vb[0] <= natural[0] + 0.01 && vb[1] <= natural[1] + 0.01);
            assert!(vb[0] + vb[2] >= natural[0] + natural[2] - 0.01);
            assert!(vb[1] + vb[3] >= natural[1] + natural[3] - 0.01);
            assert!(
                (vb[2] - natural[2]).abs() < 0.01 || (vb[3] - natural[3]).abs() < 0.01,
                "{smiles} {w}x{h}: one axis must stay at its natural size"
            );
            // The background rect is exactly the viewBox.
            let rect = background_rect(&svg).expect("background rect");
            for i in 0..4 {
                assert!(
                    (rect[i] - vb[i]).abs() < 0.011,
                    "{smiles} {w}x{h}: {rect:?} vs {vb:?}"
                );
            }
        }
    }
}

#[test]
fn transparent_background_stays_transparent_with_explicit_viewport() {
    let m = mol("O");
    let layout = crate::layout::compute_layout(&m);
    let opts = RenderOptions {
        width: Some(320),
        height: Some(220),
        background: "transparent".into(),
        ..Default::default()
    };
    let svg = render_svg_opts(&m, &layout, &opts);
    assert!(background_rect(&svg).is_none(), "{svg}");
    assert!(!svg.contains("<rect"), "no label rects either: {svg}");
}

#[test]
fn auto_sized_svg_keeps_its_natural_viewbox() {
    let m = mol("CCO");
    let layout = crate::layout::compute_layout(&m);
    let svg = render_svg_opts(&m, &layout, &RenderOptions::default());
    let vb = parse_attr4(&svg, "viewBox=\"");
    let w: f64 = svg
        .split("width=\"")
        .nth(1)
        .unwrap()
        .split('"')
        .next()
        .unwrap()
        .parse()
        .unwrap();
    assert!((vb[2].round() - w).abs() < 1e-9);
}

// #1327: atom-label text colors independent of highlights.

fn text_fill(svg: &str, label: &str) -> Vec<String> {
    svg.lines()
        .filter(|l| l.contains("<text") && l.contains(&format!(">{label}</text>")))
        .map(|l| {
            l.split("fill=\"")
                .nth(1)
                .unwrap()
                .split('"')
                .next()
                .unwrap()
                .to_string()
        })
        .collect()
}

fn wcag_contrast(a: &str, b: &str) -> f64 {
    fn lum(h: &str) -> f64 {
        let h = h.trim_start_matches('#');
        let c: Vec<f64> = (0..3)
            .map(|i| u8::from_str_radix(&h[i * 2..i * 2 + 2], 16).unwrap() as f64 / 255.0)
            .map(|c| {
                if c <= 0.03928 {
                    c / 12.92
                } else {
                    ((c + 0.055) / 1.055).powf(2.4)
                }
            })
            .collect();
        0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2]
    }
    let (x, y) = (lum(a), lum(b));
    (x.max(y) + 0.05) / (x.min(y) + 0.05)
}

#[test]
fn element_label_colors_change_only_text_fill() {
    let m = mol("OCCNCCO");
    let layout = crate::layout::compute_layout(&m);
    let base = render_svg_opts(&m, &layout, &RenderOptions::default());
    let labels = LabelColors::new()
        .with_element(8, "#C41E1E")
        .with_element(7, "#2D47C8");
    let svg = render_svg_with_label_colors(&m, &layout, &RenderOptions::default(), &labels);
    // Both oxygens (repeated element) and the nitrogen are recolored.
    let o: Vec<_> = text_fill(&svg, "OH");
    assert_eq!(o, vec!["#C41E1E", "#C41E1E"], "{svg}");
    assert_eq!(text_fill(&svg, "NH"), vec!["#2D47C8"], "{svg}");
    // No highlight circles, and nothing else changed.
    assert!(!svg.contains("<circle"));
    assert_eq!(
        svg.replace("#C41E1E", "#FF0D0D")
            .replace("#2D47C8", "#3050F8"),
        base
    );
}

#[test]
fn atom_label_override_beats_element_palette_and_keeps_highlight_semantics() {
    let m = mol("OCCO");
    let layout = crate::layout::compute_layout(&m);
    let labels = LabelColors::new()
        .with_element(8, "#C41E1E")
        .with_atom(AtomIdx(3), "#00AA00");
    let mut opts = RenderOptions::default();
    // atom_color_map still means "highlight this atom".
    opts.atom_color_map.insert(AtomIdx(0), "#007a00".into());
    let svg = render_svg_with_label_colors(&m, &layout, &opts, &labels);
    assert_eq!(text_fill(&svg, "HO").len() + text_fill(&svg, "OH").len(), 2);
    let fills: Vec<_> = [text_fill(&svg, "HO"), text_fill(&svg, "OH")].concat();
    assert!(fills.contains(&"#C41E1E".to_string()), "{svg}");
    assert!(fills.contains(&"#00AA00".to_string()), "{svg}");
    assert_eq!(svg.matches("<circle").count(), 1);
    assert!(svg.contains("fill=\"#007a00\" opacity=\"0.5\""));
}

#[test]
fn label_color_is_xml_escaped() {
    let m = mol("O");
    let layout = crate::layout::compute_layout(&m);
    let labels = LabelColors::new().with_element(8, "red\" onload=\"x");
    let svg = render_svg_with_label_colors(&m, &layout, &RenderOptions::default(), &labels);
    assert!(!svg.contains("onload=\"x"), "{svg}");
    assert!(svg.contains("red&quot; onload=&quot;x"), "{svg}");
}

#[test]
fn accessible_presets_meet_wcag_aa_on_their_reference_background() {
    for theme in [LabelPaletteTheme::Light, LabelPaletteTheme::Dark] {
        let bg = theme.reference_background();
        let labels = LabelColors::accessible(theme);
        let palette = &labels.by_element;
        for z in [1u8, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53] {
            let c = &palette[&z];
            let ratio = wcag_contrast(c, bg);
            assert!(ratio >= 4.5, "{theme:?} Z={z} {c} on {bg}: {ratio:.2}");
        }
        // Applied end to end, light and dark backgrounds.
        let m = mol("NCCO");
        let layout = crate::layout::compute_layout(&m);
        let opts = RenderOptions {
            background: bg.into(),
            dark: theme == LabelPaletteTheme::Dark,
            ..Default::default()
        };
        let svg = render_svg_with_label_colors(&m, &layout, &opts, &labels);
        let o = &palette[&8];
        let n = &palette[&7];
        assert!(svg.contains(&format!("fill=\"{o}\"")), "{svg}");
        assert!(svg.contains(&format!("fill=\"{n}\"")), "{svg}");
    }
    // Defaults are unchanged.
    assert_eq!(
        LabelColors::default().resolve(false, AtomIdx(0), 8),
        "#FF0D0D"
    );
}

/// Issue #1362: highlighted bonds use the requested color and keep their order.
#[test]
fn highlighted_double_bond_keeps_order_and_requested_color() {
    let m = mol("CC=C");
    let layout = crate::layout::compute_layout(&m);
    let plain = render_svg(&m, &layout);
    let mut opts = RenderOptions {
        highlight_color: "#d33d3d".into(),
        ..Default::default()
    };
    opts.highlight_bonds.insert(BondIdx(1));
    let svg = render_svg_opts(&m, &layout, &opts);
    assert!(svg.contains("class=\"bond-highlight\""));
    assert!(svg.contains("stroke=\"#d33d3d\""));
    assert!(!svg.contains("#FF8C00"));
    // Same bond strokes as the unhighlighted depiction (two lines for C=C).
    let strokes = |s: &str| s.matches("stroke=\"black\"").count();
    assert_eq!(strokes(&svg), strokes(&plain));
    assert_eq!(strokes(&plain), 3);
    // Underlay is drawn beneath the bond strokes.
    assert!(svg.find("bond-highlight").unwrap() < svg.find("stroke=\"black\"").unwrap());
}

#[test]
fn highlighted_bond_default_color_stays_orange_and_triple_kept() {
    let m = mol("CC#N");
    let layout = crate::layout::compute_layout(&m);
    let plain = render_svg(&m, &layout);
    let mut opts = RenderOptions::default();
    opts.highlight_bonds.insert(BondIdx(1));
    let svg = render_svg_opts(&m, &layout, &opts);
    assert!(svg.contains("stroke=\"#FF8C00\""));
    let strokes = |s: &str| s.matches("stroke=\"black\"").count();
    assert_eq!(strokes(&svg), strokes(&plain));
}
