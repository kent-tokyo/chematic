//! Surfaces and pictures Open Babel writes: points on the van der Waals
//! surface (`pointcloud`), an STL mesh of the atom spheres (`stl`), and 2D
//! depictions as painter commands (`paint`) or a PNG image (`png`), and a
//! ball-and-stick POV-Ray scene (`pov`). The binary formats are base64 in
//! the text API.

use std::collections::HashMap;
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
        "pov" => pov(all, o),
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
    crate::vector3::distance(&a, &b)
}

/// About one point per Å² of each atom's sphere (a Fibonacci lattice, so
/// the output is reproducible), keeping the points no other atom buries.
fn pointcloud(s: &HubStructure) -> Result<String, String> {
    let atoms = spheres(s)?;
    // A point on atom `i` can only be buried by an atom whose sphere overlaps
    // the sphere of `i`: find those once, through cells as wide as the widest
    // overlap.
    const MARGIN: f64 = 1e-6;
    let cell = 2.0 * atoms.iter().map(|&(_, r)| r).fold(1.0, f64::max) + MARGIN;
    let key = |p: [f64; 3]| p.map(|x| (x / cell).floor() as i64);
    let mut grid: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
    for (i, &(c, _)) in atoms.iter().enumerate() {
        grid.entry(key(c)).or_default().push(i);
    }
    let mut near: Vec<([f64; 3], f64)> = Vec::new();
    let mut out = String::new();
    for (i, &(c, r)) in atoms.iter().enumerate() {
        let home = key(c);
        near.clear();
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let at = [
                        home[0].saturating_add(dx),
                        home[1].saturating_add(dy),
                        home[2].saturating_add(dz),
                    ];
                    for &j in grid.get(&at).into_iter().flatten() {
                        let (cj, rj) = atoms[j];
                        if j != i && dist(c, cj) < r + rj + MARGIN {
                            near.push((cj, rj));
                        }
                    }
                }
            }
        }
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
            let buried = near.iter().any(|&(cj, rj)| dist(p, cj) < rj);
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

/// Colour of an atom ball: white hydrogen, grey carbon, else the
/// depiction's element colour.
fn ball_colour(z: u8) -> [f64; 3] {
    match z {
        1 => [1.0, 1.0, 1.0],
        6 => [0.45, 0.45, 0.45],
        _ => chematic_depict::atom_color_rgb(z).map(|c| f64::from(c) / 255.0),
    }
}

/// A self-contained POV-Ray 3.7 ball-and-stick scene of every structure
/// (Open Babel's needs its `babel_povray3.inc`). POV-Ray's axes are
/// left-handed, so z is negated to keep the structure's handedness.
fn pov(all: &[HubStructure], o: &HubOptions) -> Result<String, String> {
    let mut atoms: Vec<([f64; 3], u8)> = Vec::new();
    let mut bonds: Vec<(usize, usize, chematic_core::BondOrder)> = Vec::new();
    for s in all {
        let m = super::graph::graph(s, o)?;
        let (p, _) = super::graph::positions_or_layout(s, &m)?;
        let base = atoms.len();
        for (a, atom) in m.atoms() {
            let q = p[a.0 as usize];
            atoms.push(([q[0], q[1], -q[2]], atom.element.atomic_number()));
        }
        for (_, b) in m.bonds() {
            bonds.push((
                base + b.atom1.0 as usize,
                base + b.atom2.0 as usize,
                b.order,
            ));
        }
    }
    let n = atoms.len().max(1) as f64;
    let centre = [0, 1, 2].map(|k| atoms.iter().map(|(p, _)| p[k]).sum::<f64>() / n);
    let reach = atoms
        .iter()
        .map(|(p, _)| dist(*p, centre))
        .fold(0.0, f64::max)
        + 2.0;
    let v = |p: [f64; 3]| format!("<{:.4}, {:.4}, {:.4}>", p[0], p[1], p[2]);
    let mut out = format!(
        "// POV-Ray 3.7 scene written by chematic: ball and stick, no include files\n\
         #version 3.7;\n\
         global_settings {{ assumed_gamma 1.0 }}\n\
         background {{ color rgb <1, 1, 1> }}\n\
         camera {{\n  location {}\n  look_at {}\n  right x*image_width/image_height\n  angle 40\n}}\n\
         light_source {{ {} color rgb <1, 1, 1> }}\n\
         light_source {{ {} color rgb <0.4, 0.4, 0.4> shadowless }}\n\
         #declare Shine = finish {{ ambient 0.15 diffuse 0.75 specular 0.5 roughness 0.02 }}\n\
         #declare BondRadius = 0.12;\n\n\
         union {{\n",
        v([centre[0], centre[1], centre[2] - 3.0 * reach]),
        v(centre),
        v([
            centre[0] + 2.0 * reach,
            centre[1] + 3.0 * reach,
            centre[2] - 4.0 * reach
        ]),
        v([
            centre[0] - 3.0 * reach,
            centre[1] - reach,
            centre[2] - 2.0 * reach
        ]),
    );
    let paint = |z: u8| {
        let c = ball_colour(z);
        format!(
            "pigment {{ color rgb <{:.3}, {:.3}, {:.3}> }} finish {{ Shine }}",
            c[0], c[1], c[2]
        )
    };
    for &(p, z) in &atoms {
        let r = 0.25 * radius(Element::from_atomic_number(z).unwrap_or(Element::C));
        let _ = writeln!(out, "  sphere {{ {}, {r:.3} {} }}", v(p), paint(z));
    }
    for &(a, b, order) in &bonds {
        let ((pa, za), (pb, zb)) = (atoms[a], atoms[b]);
        let mid = [0, 1, 2].map(|k| (pa[k] + pb[k]) / 2.0);
        // Double and triple bonds are drawn thicker.
        let width = match order {
            chematic_core::BondOrder::Double | chematic_core::BondOrder::Aromatic => 1.4,
            chematic_core::BondOrder::Triple => 1.8,
            _ => 1.0,
        };
        for (from, z) in [(pa, za), (pb, zb)] {
            let _ = writeln!(
                out,
                "  cylinder {{ {}, {}, {width}*BondRadius {} }}",
                v(from),
                v(mid),
                paint(z)
            );
        }
    }
    out.push_str("}\n");
    Ok(out)
}
