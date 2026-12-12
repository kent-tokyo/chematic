//! Classic marching cubes, rejecting ambiguous faces rather than guessing connectivity.
use crate::{GridSampler, SurfaceError, classic_table::TRIANGLES};
use chematic_mol::VolumetricGrid;
use std::collections::{HashMap, HashSet};
use std::io::Write;
type TrianglePoints = ([f64; 3], [f64; 3], [f64; 3]);

fn component_root(parents: &mut [usize], mut index: usize) -> usize {
    while parents[index] != index {
        parents[index] = parents[parents[index]];
        index = parents[index];
    }
    index
}

fn join_components(parents: &mut [usize], rank: &mut [u8], a: usize, b: usize) {
    let mut a = component_root(parents, a);
    let mut b = component_root(parents, b);
    if a == b {
        return;
    }
    if rank[a] < rank[b] {
        std::mem::swap(&mut a, &mut b);
    }
    parents[b] = a;
    if rank[a] == rank[b] {
        rank[a] += 1;
    }
}

#[derive(Debug, Clone)]
pub struct Mesh {
    pub vertices: Vec<[f64; 3]>,
    pub triangles: Vec<[usize; 3]>,
}

/// Geometric measurements. Signed volume is absent when edge closure or
/// orientation cannot be established; it does not prove a non-self-intersecting
/// manifold or correct nesting of disconnected shells.
#[derive(Debug)]
pub struct MeshMetrics {
    pub area: f64,
    pub vertex_normals: Vec<[f64; 3]>,
    pub signed_volume: Option<f64>,
}

#[derive(Debug)]
pub enum MeshWriteError {
    Invalid(SurfaceError),
    Io(std::io::Error),
}

impl Mesh {
    /// Calculate area, area-weighted normals and, for an edge-closed oriented
    /// mesh, algebraic signed volume. Open or inconsistently oriented edges
    /// yield `None` for volume; other invalid mesh conditions return an error.
    pub fn metrics(&self) -> Result<MeshMetrics, SurfaceError> {
        let area = self.area()?;
        let vertex_normals = self.vertex_normals()?;
        let signed_volume = match self.closed_signed_volume() {
            Ok(value) => Some(value),
            Err(SurfaceError::OpenOrInconsistentMesh) => None,
            Err(error) => return Err(error),
        };
        Ok(MeshMetrics {
            area,
            vertex_normals,
            signed_volume,
        })
    }

    /// Write OBJ positions and one-indexed triangular faces. The caller owns
    /// any file replacement or buffering policy.
    pub fn write_obj<W: Write>(&self, mut output: W) -> Result<(), MeshWriteError> {
        self.area().map_err(MeshWriteError::Invalid)?;
        if self.vertices.iter().flatten().any(|x| !x.is_finite()) {
            return Err(MeshWriteError::Invalid(SurfaceError::InvalidMesh));
        }
        for vertex in &self.vertices {
            writeln!(output, "v {} {} {}", vertex[0], vertex[1], vertex[2])
                .map_err(MeshWriteError::Io)?;
        }
        for &[a, b, c] in &self.triangles {
            writeln!(output, "f {} {} {}", a + 1, b + 1, c + 1).map_err(MeshWriteError::Io)?;
        }
        Ok(())
    }

    /// Write ASCII PLY positions and zero-indexed triangular faces.
    pub fn write_ply<W: Write>(&self, mut output: W) -> Result<(), MeshWriteError> {
        self.area().map_err(MeshWriteError::Invalid)?;
        if self.vertices.len() > i32::MAX as usize
            || self.vertices.iter().flatten().any(|x| !x.is_finite())
        {
            return Err(MeshWriteError::Invalid(SurfaceError::InvalidMesh));
        }
        write!(output, "ply\nformat ascii 1.0\nelement vertex {}\nproperty double x\nproperty double y\nproperty double z\nelement face {}\nproperty list uchar int vertex_indices\nend_header\n", self.vertices.len(), self.triangles.len()).map_err(MeshWriteError::Io)?;
        for p in &self.vertices {
            writeln!(output, "{} {} {}", p[0], p[1], p[2]).map_err(MeshWriteError::Io)?;
        }
        for &[a, b, c] in &self.triangles {
            writeln!(output, "3 {a} {b} {c}").map_err(MeshWriteError::Io)?;
        }
        Ok(())
    }
    /// Area-weighted vertex normals from triangle winding. Degenerate faces,
    /// invalid indices and zero-length accumulated normals are rejected.
    pub fn vertex_normals(&self) -> Result<Vec<[f64; 3]>, SurfaceError> {
        let mut normals = vec![[0.; 3]; self.vertices.len()];
        for &face in &self.triangles {
            let (a, b, c) = self.face(face)?;
            let n = cross(sub(b, a), sub(c, a));
            if !norm(n).is_finite() || norm(n) == 0. {
                return Err(SurfaceError::InvalidMesh);
            }
            for &i in &face {
                for axis in 0..3 {
                    normals[i][axis] += n[axis];
                }
            }
        }
        for normal in &mut normals {
            let norm = norm(*normal);
            if !norm.is_finite() || norm == 0. {
                return Err(SurfaceError::InvalidMesh);
            }
            for v in normal {
                *v /= norm;
            }
        }
        Ok(normals)
    }

    /// Sum of triangle areas in squared coordinate units.
    pub fn area(&self) -> Result<f64, SurfaceError> {
        let mut area = 0.;
        for &face in &self.triangles {
            let (a, b, c) = self.face(face)?;
            let n = cross(sub(b, a), sub(c, a));
            let size = norm(n);
            if !size.is_finite() || size == 0. {
                return Err(SurfaceError::InvalidMesh);
            }
            area += size * 0.5;
        }
        if !area.is_finite() {
            return Err(SurfaceError::NumericOverflow);
        }
        Ok(area)
    }

    /// Algebraic signed volume for a consistently oriented edge-closed mesh.
    /// This checks edge incidence and orientation, not self-intersections,
    /// vertex manifoldness or whether disconnected shells are correctly nested.
    pub fn closed_signed_volume(&self) -> Result<f64, SurfaceError> {
        if self.triangles.is_empty() {
            return Err(SurfaceError::OpenOrInconsistentMesh);
        }
        let mut edges: HashMap<(usize, usize), (usize, i32)> = HashMap::new();
        let mut parents: Vec<usize> = (0..self.vertices.len()).collect();
        let mut rank = vec![0u8; self.vertices.len()];
        for &face in &self.triangles {
            let (a, b, c) = self.face(face)?;
            let n = cross(sub(b, a), sub(c, a));
            if !norm(n).is_finite() || norm(n) == 0. {
                return Err(SurfaceError::InvalidMesh);
            }
            join_components(&mut parents, &mut rank, face[0], face[1]);
            join_components(&mut parents, &mut rank, face[0], face[2]);
            for (u, v) in [(face[0], face[1]), (face[1], face[2]), (face[2], face[0])] {
                let key = (u.min(v), u.max(v));
                let entry = edges.entry(key).or_insert((0, 0));
                entry.0 += 1;
                entry.1 += if u < v { 1 } else { -1 };
            }
        }
        if edges
            .values()
            .any(|&(n, orientation)| n != 2 || orientation != 0)
        {
            return Err(SurfaceError::OpenOrInconsistentMesh);
        }
        // Use an origin from each connected component. This avoids cancellation
        // from absolute coordinates, including for widely separated shells.
        let mut volume = 0.0;
        let mut correction = 0.0;
        for &[i, j, k] in &self.triangles {
            let origin = self.vertices[component_root(&mut parents, i)];
            let a = sub(self.vertices[i], origin);
            let b = sub(self.vertices[j], origin);
            let c = sub(self.vertices[k], origin);
            let term = dot(a, cross(b, c)) / 6.0;
            // Compensated summation reduces error when signed contributions cancel.
            let adjusted = term - correction;
            let next = volume + adjusted;
            correction = (next - volume) - adjusted;
            volume = next;
        }
        if !volume.is_finite() {
            return Err(SurfaceError::NumericOverflow);
        }
        Ok(volume)
    }

    fn face(&self, [i, j, k]: [usize; 3]) -> Result<TrianglePoints, SurfaceError> {
        if i == j || j == k || i == k {
            return Err(SurfaceError::InvalidMesh);
        }
        let a = *self.vertices.get(i).ok_or(SurfaceError::InvalidMesh)?;
        let b = *self.vertices.get(j).ok_or(SurfaceError::InvalidMesh)?;
        let c = *self.vertices.get(k).ok_or(SurfaceError::InvalidMesh)?;
        if a.iter().chain(&b).chain(&c).any(|v| !v.is_finite()) {
            return Err(SurfaceError::InvalidMesh);
        }
        Ok((a, b, c))
    }
}
fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| a[i] - b[i])
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn norm(v: [f64; 3]) -> f64 {
    v[0].hypot(v[1]).hypot(v[2])
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

const CORNERS: [[usize; 3]; 8] = [
    [0, 0, 0],
    [1, 0, 0],
    [1, 1, 0],
    [0, 1, 0],
    [0, 0, 1],
    [1, 0, 1],
    [1, 1, 1],
    [0, 1, 1],
];
const EDGES: [[usize; 2]; 12] = [
    [0, 1],
    [1, 2],
    [2, 3],
    [3, 0],
    [4, 5],
    [5, 6],
    [6, 7],
    [7, 4],
    [0, 4],
    [1, 5],
    [2, 6],
    [3, 7],
];
const FACES: [[usize; 4]; 6] = [
    [0, 1, 2, 3],
    [4, 5, 6, 7],
    [0, 1, 5, 4],
    [1, 2, 6, 5],
    [2, 3, 7, 6],
    [3, 0, 4, 7],
];

struct TetContext<'a> {
    indices: &'a [usize; 8],
    values: &'a [f64; 8],
    corners: &'a [[f64; 3]; 8],
    level: f64,
    max_triangles: usize,
    edges: &'a mut HashMap<(usize, usize), usize>,
    unique: &'a mut HashSet<[usize; 3]>,
}
fn add_tetrahedron(
    ctx: &mut TetContext<'_>,
    tet: [usize; 4],
    mesh: &mut Mesh,
) -> Result<(), SurfaceError> {
    let indices = ctx.indices;
    let values = ctx.values;
    let corners = ctx.corners;
    let level = ctx.level;
    let max_triangles = ctx.max_triangles;
    let edges = &mut ctx.edges;
    let unique = &mut ctx.unique;
    let low: Vec<_> = tet.iter().copied().filter(|&v| values[v] < level).collect();
    let high: Vec<_> = tet
        .iter()
        .copied()
        .filter(|&v| values[v] >= level)
        .collect();
    if low.is_empty() || high.is_empty() {
        return Ok(());
    }
    let mut edge = |a: usize, b: usize| -> Result<usize, SurfaceError> {
        let key = if values[a] == level {
            (indices[a], indices[a])
        } else if values[b] == level {
            (indices[b], indices[b])
        } else {
            (indices[a].min(indices[b]), indices[a].max(indices[b]))
        };
        if let Some(&v) = edges.get(&key) {
            return Ok(v);
        }
        let t = (level - values[a]) / (values[b] - values[a]);
        let p = std::array::from_fn(|d| corners[a][d] + t * (corners[b][d] - corners[a][d]));
        if !t.is_finite() || p.iter().any(|v: &f64| !v.is_finite()) {
            return Err(SurfaceError::NumericOverflow);
        }
        let id = mesh.vertices.len();
        mesh.vertices.push(p);
        edges.insert(key, id);
        Ok(id)
    };
    let mut triangles = Vec::new();
    if low.len() == 1 || high.len() == 1 {
        let (one, others) = if low.len() == 1 {
            (low[0], &high)
        } else {
            (high[0], &low)
        };
        triangles.push([
            edge(one, others[0])?,
            edge(one, others[1])?,
            edge(one, others[2])?,
        ]);
    } else {
        let a = edge(low[0], high[0])?;
        let b = edge(low[0], high[1])?;
        let c = edge(low[1], high[0])?;
        let d = edge(low[1], high[1])?;
        triangles.push([a, b, c]);
        triangles.push([b, d, c]);
    }
    let centroid = |vertices: &[usize]| -> [f64; 3] {
        std::array::from_fn(|axis| {
            vertices.iter().map(|&v| corners[v][axis]).sum::<f64>() / vertices.len() as f64
        })
    };
    let direction = sub(centroid(&high), centroid(&low));
    append_oriented_triangles(mesh, unique, max_triangles, triangles, direction)?;
    Ok(())
}
fn append_oriented_triangles(
    mesh: &mut Mesh,
    unique: &mut HashSet<[usize; 3]>,
    max_triangles: usize,
    triangles: Vec<[usize; 3]>,
    direction: [f64; 3],
) -> Result<(), SurfaceError> {
    for mut tri in triangles {
        if tri[0] == tri[1] || tri[1] == tri[2] || tri[0] == tri[2] {
            continue;
        }
        let a = mesh.vertices[tri[0]];
        let b = mesh.vertices[tri[1]];
        let c = mesh.vertices[tri[2]];
        let normal = cross(sub(b, a), sub(c, a));
        let size = dot(normal, normal);
        if !size.is_finite() {
            return Err(SurfaceError::NumericOverflow);
        }
        if size == 0. {
            continue;
        }
        if dot(normal, direction) < 0. {
            tri.swap(1, 2);
        }
        let mut key = tri;
        key.sort_unstable();
        if unique.insert(key) {
            if mesh.triangles.len() >= max_triangles {
                return Err(SurfaceError::TriangleLimit);
            }
            mesh.triangles.push(tri);
        }
    }
    Ok(())
}
fn compact_mesh(mut mesh: Mesh) -> Mesh {
    let mut used = vec![false; mesh.vertices.len()];
    for face in &mesh.triangles {
        for &v in face {
            used[v] = true;
        }
    }
    let mut remap = vec![0usize; used.len()];
    let mut vertices = Vec::new();
    for (i, vertex) in mesh.vertices.iter().enumerate() {
        if used[i] {
            remap[i] = vertices.len();
            vertices.push(*vertex);
        }
    }
    for face in &mut mesh.triangles {
        for v in face {
            *v = remap[*v];
        }
    }
    mesh.vertices = vertices;
    mesh
}

/// Extract an isosurface by consistently splitting each cube into six
/// tetrahedra. This provides a piecewise-linear alternative for ambiguous
/// classic marching-cubes cells. Values equal to the level are on the high
/// side; coincident node vertices are shared and zero-area faces are omitted.
pub fn isosurface_tetrahedral(
    grid: &VolumetricGrid,
    level: f64,
    max_triangles: usize,
) -> Result<Mesh, SurfaceError> {
    if !level.is_finite() {
        return Err(SurfaceError::InvalidLevel);
    }
    let _validated = GridSampler::new(grid)?;
    const TETS: [[usize; 4]; 6] = [
        [0, 1, 2, 6],
        [0, 2, 3, 6],
        [0, 3, 7, 6],
        [0, 7, 4, 6],
        [0, 4, 5, 6],
        [0, 5, 1, 6],
    ];
    let mut mesh = Mesh {
        vertices: Vec::new(),
        triangles: Vec::new(),
    };
    let mut edges = HashMap::<(usize, usize), usize>::new();
    let mut unique = HashSet::<[usize; 3]>::new();
    let [nx, ny, nz] = grid.shape;
    for i in 0..nx.saturating_sub(1) {
        for j in 0..ny.saturating_sub(1) {
            for k in 0..nz.saturating_sub(1) {
                let indices = CORNERS.map(|v| {
                    grid.checked_index(i + v[0], j + v[1], k + v[2])
                        .expect("validated")
                });
                let values = indices.map(|v| grid.values[v]);
                let corners: [[f64; 3]; 8] = CORNERS.map(|v| {
                    std::array::from_fn(|d| {
                        grid.origin[d]
                            + (0..3)
                                .map(|axis| ([i, j, k][axis] + v[axis]) as f64 * grid.axes[axis][d])
                                .sum::<f64>()
                    })
                });
                if corners.iter().flatten().any(|x| !x.is_finite()) {
                    return Err(SurfaceError::NumericOverflow);
                }
                let mut context = TetContext {
                    indices: &indices,
                    values: &values,
                    corners: &corners,
                    level,
                    max_triangles,
                    edges: &mut edges,
                    unique: &mut unique,
                };
                for tet in TETS {
                    add_tetrahedron(&mut context, tet, &mut mesh)?;
                }
            }
        }
    }
    Ok(compact_mesh(mesh))
}

/// Extract a classic marching-cubes surface with shared edge vertices.
/// Values exactly on the level and alternating face signs are rejected,
/// because their topology requires an explicit tie/ambiguity policy.
pub fn isosurface(
    grid: &VolumetricGrid,
    level: f64,
    max_triangles: usize,
) -> Result<Mesh, SurfaceError> {
    if !level.is_finite() {
        return Err(SurfaceError::InvalidLevel);
    }
    let _sampler = GridSampler::new(grid)?;
    let mut mesh = Mesh {
        vertices: Vec::new(),
        triangles: Vec::new(),
    };
    let mut edges: HashMap<(usize, usize), usize> = HashMap::new();
    let [nx, ny, nz] = grid.shape;
    for i in 0..nx.saturating_sub(1) {
        for j in 0..ny.saturating_sub(1) {
            for k in 0..nz.saturating_sub(1) {
                let mut indices = [0usize; 8];
                let mut values = [0.; 8];
                let mut mask = 0usize;
                for (n, corner) in CORNERS.iter().enumerate() {
                    indices[n] = grid
                        .checked_index(i + corner[0], j + corner[1], k + corner[2])
                        .expect("validated grid");
                    values[n] = grid.values[indices[n]];
                    if values[n] == level {
                        return Err(SurfaceError::AmbiguousCell);
                    }
                    if values[n] < level {
                        mask |= 1 << n;
                    }
                }
                if mask == 0 || mask == 255 {
                    continue;
                }
                if FACES.iter().any(|f| {
                    let b = f.map(|n| (mask >> n) & 1);
                    b[0] == b[2] && b[1] == b[3] && b[0] != b[1]
                }) {
                    return Err(SurfaceError::AmbiguousCell);
                }
                let row = &TRIANGLES[mask];
                for tri in row.as_chunks::<3>().0 {
                    if tri[0] < 0 {
                        break;
                    }
                    if mesh.triangles.len() >= max_triangles {
                        return Err(SurfaceError::TriangleLimit);
                    }
                    let mut face = [0usize; 3];
                    for vertex in 0..3 {
                        let [a, b] = EDGES[tri[vertex] as usize];
                        let key = if indices[a] < indices[b] {
                            (indices[a], indices[b])
                        } else {
                            (indices[b], indices[a])
                        };
                        face[vertex] = if let Some(&v) = edges.get(&key) {
                            v
                        } else {
                            let t = (level - values[a]) / (values[b] - values[a]);
                            let g: [f64; 3] = std::array::from_fn(|d| {
                                [i, j, k][d] as f64
                                    + CORNERS[a][d] as f64
                                    + t * (CORNERS[b][d] as f64 - CORNERS[a][d] as f64)
                            });
                            let p = std::array::from_fn(|d| {
                                grid.origin[d]
                                    + (0..3).map(|axis| g[axis] * grid.axes[axis][d]).sum::<f64>()
                            });
                            if !t.is_finite() || p.iter().any(|x: &f64| !x.is_finite()) {
                                return Err(SurfaceError::NumericOverflow);
                            }
                            let v = mesh.vertices.len();
                            mesh.vertices.push(p);
                            edges.insert(key, v);
                            v
                        };
                    }
                    mesh.triangles.push(face);
                }
            }
        }
    }
    Ok(mesh)
}
