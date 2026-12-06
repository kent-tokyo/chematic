//! Surfaces and pictures Open Babel writes: points on the van der Waals
//! surface (`pointcloud`), an STL mesh of the atom spheres (`stl`), and 2D
//! depictions as painter commands (`paint`) or a PNG image (`png`). The
//! binary formats are base64 in the text API.

use std::f64::consts::PI;
use std::fmt::Write as _;

use chematic_core::Element;

use super::graph::{elements, positions};
use super::legacy_out::g6;
use super::{HubOptions, HubStructure};

/// `None` when `id` is not one of these formats.
pub(super) fn write(
    id: &str,
    all: &[HubStructure],
    o: &HubOptions,
) -> Option<Result<String, String>> {
    Some(match id {
        "pointcloud" => all.iter().map(pointcloud).collect(),
        "stl" => stl(all),
        "paint" => all.iter().map(|s| paint(s, o)).collect(),
        "png" => png(all, o),
        _ => return None,
    })
}

/// Van der Waals radius, with 1.1 Å for hydrogen as Open Babel uses.
fn radius(e: Element) -> f64 {
    if e == Element::H {
        1.1
    } else {
        f64::from(e.vdw_radius())
    }
}

/// The atoms as (centre, radius); the surface needs coordinates.
fn spheres(s: &HubStructure) -> Result<Vec<([f64; 3], f64)>, String> {
    if s.positions.is_none() {
        return Err("a surface needs atom coordinates".into());
    }
    Ok(positions(s)?
        .iter()
        .copied()
        .zip(elements(s)?.into_iter().map(radius))
        .collect())
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// About one point per Å² of each atom's sphere (a Fibonacci lattice, so
/// the output is reproducible), keeping the points no other atom buries.
fn pointcloud(s: &HubStructure) -> Result<String, String> {
    let atoms = spheres(s)?;
    let mut out = String::new();
    for (i, &(c, r)) in atoms.iter().enumerate() {
        let n = (4.0 * PI * r * r).round().max(1.0) as usize;
        let golden = PI * (3.0 - 5f64.sqrt());
        for k in 0..n {
            let z = 1.0 - 2.0 * (k as f64 + 0.5) / n as f64;
            let ring = (1.0 - z * z).sqrt();
            let phi = golden * k as f64;
            let p = [
                c[0] + r * ring * phi.cos(),
                c[1] + r * ring * phi.sin(),
                c[2] + r * z,
            ];
            let buried = atoms
                .iter()
                .enumerate()
                .any(|(j, &(cj, rj))| j != i && dist(p, cj) < rj);
            if !buried {
                let _ = writeln!(out, "{}\t{}\t{}", g6(p[0]), g6(p[1]), g6(p[2]));
            }
        }
    }
    Ok(out)
}

/// The unit icosahedron subdivided three times: 1280 triangles.
fn unit_sphere() -> Vec<[[f64; 3]; 3]> {
    let t = (1.0 + 5f64.sqrt()) / 2.0;
    let v = [
        [-1.0, t, 0.0],
        [1.0, t, 0.0],
        [-1.0, -t, 0.0],
        [1.0, -t, 0.0],
        [0.0, -1.0, t],
        [0.0, 1.0, t],
        [0.0, -1.0, -t],
        [0.0, 1.0, -t],
        [t, 0.0, -1.0],
        [t, 0.0, 1.0],
        [-t, 0.0, -1.0],
        [-t, 0.0, 1.0],
    ]
    .map(normalize);
    const FACES: [[usize; 3]; 20] = [
        [0, 11, 5],
        [0, 5, 1],
        [0, 1, 7],
        [0, 7, 10],
        [0, 10, 11],
        [1, 5, 9],
        [5, 11, 4],
        [11, 10, 2],
        [10, 7, 6],
        [7, 1, 8],
        [3, 9, 4],
        [3, 4, 2],
        [3, 2, 6],
        [3, 6, 8],
        [3, 8, 9],
        [4, 9, 5],
        [2, 4, 11],
        [6, 2, 10],
        [8, 6, 7],
        [9, 8, 1],
    ];
    let mut tris: Vec<[[f64; 3]; 3]> = FACES.iter().map(|f| f.map(|i| v[i])).collect();
    for _ in 0..3 {
        tris = tris
            .iter()
            .flat_map(|&[a, b, c]| {
                let mid = |p: [f64; 3], q: [f64; 3]| {
                    normalize([
                        (p[0] + q[0]) / 2.0,
                        (p[1] + q[1]) / 2.0,
                        (p[2] + q[2]) / 2.0,
                    ])
                };
                let (ab, bc, ca) = (mid(a, b), mid(b, c), mid(c, a));
                [[a, ab, ca], [b, bc, ab], [c, ca, bc], [ab, bc, ca]]
            })
            .collect();
    }
    tris
}

fn normalize(p: [f64; 3]) -> [f64; 3] {
    let n = dist(p, [0.0; 3]);
    p.map(|x| x / n)
}

/// Binary STL: one closed sphere per atom of every structure, with outward
/// facet normals (Open Babel leaves them zero).
fn stl(all: &[HubStructure]) -> Result<String, String> {
    let unit = unit_sphere();
    let mut atoms = Vec::new();
    for s in all {
        atoms.extend(spheres(s)?);
    }
    let count = u32::try_from(atoms.len() * unit.len()).map_err(|e| e.to_string())?;
    let mut b = Vec::with_capacity(84 + 50 * count as usize);
    let mut header = [b' '; 80];
    let label = b"chematic STL: van der Waals spheres";
    header[..label.len()].copy_from_slice(label);
    b.extend_from_slice(&header);
    b.extend_from_slice(&count.to_le_bytes());
    for (c, r) in atoms {
        for tri in &unit {
            let n = normalize([
                tri[0][0] + tri[1][0] + tri[2][0],
                tri[0][1] + tri[1][1] + tri[2][1],
                tri[0][2] + tri[1][2] + tri[2][2],
            ]);
            let points = std::iter::once(n).chain(
                tri.iter()
                    .map(|v| [c[0] + r * v[0], c[1] + r * v[1], c[2] + r * v[2]]),
            );
            for p in points {
                for x in p {
                    b.extend_from_slice(&(x as f32).to_le_bytes());
                }
            }
            b.extend_from_slice(&[0, 0]);
        }
    }
    Ok(super::cdx::base64_encode(&b))
}

/// The structure's 2D depiction, as the hub's SVG draws it.
fn depiction(
    s: &HubStructure,
    o: &HubOptions,
) -> Result<(chematic_core::Molecule, chematic_depict::Layout), String> {
    super::simple::drawing(s, o)
}

/// PNG of a single structure (an image holds one picture).
fn png(all: &[HubStructure], o: &HubOptions) -> Result<String, String> {
    let [s] = all else {
        return Err(format!("png holds one structure, not {}", all.len()));
    };
    let (m, layout) = depiction(s, o)?;
    Ok(super::cdx::base64_encode(&chematic_depict::render_png(
        &m, &layout,
    )))
}

/// Open Babel's painter commands for the same drawing the hub's EPS and
/// SVG make: canvas, pen colours, lines, filled wedges and atom labels, in
/// a y-down canvas.
fn paint(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let (m, layout) = depiction(s, o)?;
    let opts = chematic_depict::RenderOptions {
        background: "transparent".into(),
        ..chematic_depict::RenderOptions::default()
    };
    Ok(eps_to_paint(&chematic_depict::render_eps_opts(
        &m, &layout, &opts,
    )))
}

/// Translates the hub's own EPS drawing operators.
fn eps_to_paint(eps: &str) -> String {
    let mut out = String::new();
    let mut height = 0.0;
    let mut font = 12.0;
    let mut text_end = (0.0, 0.0);
    let mut pen = String::new();
    for line in eps.lines() {
        let t: Vec<&str> = line.split_whitespace().collect();
        let num = |k: usize| t.get(k).and_then(|x| x.parse::<f64>().ok()).unwrap_or(0.0);
        if let Some(rest) = line.strip_prefix("%%BoundingBox: 0 0 ") {
            let wh: Vec<f64> = rest
                .split_whitespace()
                .filter_map(|x| x.parse().ok())
                .collect();
            height = wh.get(1).copied().unwrap_or(0.0);
            let _ = writeln!(
                out,
                "NewCanvas {:.1} {:.1}",
                wh.first().copied().unwrap_or(0.0),
                height
            );
        } else if line.ends_with("setrgbcolor") {
            let next = format!(
                "SetPenColor {:.1} {:.1} {:.1} 1.0 (rgba)\n",
                num(0),
                num(1),
                num(2)
            );
            if next != pen {
                out.push_str(&next);
                pen = next;
            }
        } else if line.ends_with("scalefont setfont") {
            font = num(2);
            let _ = writeln!(out, "SetFontSize {font}");
        } else if line.ends_with("lineto stroke") && t.len() == 7 {
            let _ = writeln!(
                out,
                "DrawLine {:.1} {:.1} to {:.1} {:.1}",
                num(0),
                height - num(1),
                num(3),
                height - num(4)
            );
        } else if line.ends_with("closepath fill") {
            let corners: Vec<String> = (0..3)
                .map(|k| format!("{:.1} {:.1}", num(3 * k), height - num(3 * k + 1)))
                .collect();
            let _ = writeln!(out, "DrawPolygon {}", corners.join(" to "));
        } else if let Some((pos, text)) = line.split_once('(')
            && let Some(text) = text.strip_suffix(") show")
        {
            let text = text
                .replace("\\(", "(")
                .replace("\\)", ")")
                .replace("\\\\", "\\");
            let at = if pos.trim_end().ends_with("rmoveto") {
                (text_end.0, text_end.1 - num(1))
            } else {
                (num(0), height - num(1))
            };
            let _ = writeln!(out, "DrawText {:.1} {:.1} \"{text}\"", at.0, at.1);
            text_end = (at.0 + 0.6 * font * text.chars().count() as f64, at.1);
        }
    }
    out
}
