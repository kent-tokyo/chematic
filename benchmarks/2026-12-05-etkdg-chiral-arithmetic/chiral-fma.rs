#![allow(dead_code)]

pub(crate) fn chiral_volume(
    i1: usize,
    i2: usize,
    i3: usize,
    i4: usize,
    pos: &[f64],
    dim: usize,
) -> f64 {
    let p = |a: usize, k: usize| pos[a * dim + k];
    let v1 = [
        p(i1, 0) - p(i4, 0),
        p(i1, 1) - p(i4, 1),
        p(i1, 2) - p(i4, 2),
    ];
    let v2 = [
        p(i2, 0) - p(i4, 0),
        p(i2, 1) - p(i4, 1),
        p(i2, 2) - p(i4, 2),
    ];
    let v3 = [
        p(i3, 0) - p(i4, 0),
        p(i3, 1) - p(i4, 1),
        p(i3, 2) - p(i4, 2),
    ];
    let cx = v2[1].mul_add(v3[2], -(v2[2]*v3[1]));
    let cy = (-v2[0]).mul_add(v3[2], v2[2]*v3[0]);
    let cz = v2[0].mul_add(v3[1], -(v2[1]*v3[0]));
    v1[2].mul_add(cz, v1[0].mul_add(cx, v1[1]*cy))
}

pub(crate) fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        -a[0] * b[2] + a[2] * b[0],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub(crate) fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

struct ChiralContrib {
    idx: [usize; 4],
    vol_upper: f64,
    vol_lower: f64,
    weight: f64,
}

struct DgField { dim: usize, chiral: Vec<ChiralContrib> }

impl DgField {
fn chiral_energy(&self, pos: &[f64]) -> f64 {
        let mut res = 0.0;
        for c in &self.chiral {
            let vol = chiral_volume(c.idx[0], c.idx[1], c.idx[2], c.idx[3], pos, self.dim);
            if vol < c.vol_lower {
                res = (c.weight * (vol - c.vol_lower)).mul_add(vol - c.vol_lower, res);
            } else if vol > c.vol_upper {
                res = (c.weight * (vol - c.vol_upper)).mul_add(vol - c.vol_upper, res);
            }
        }
        res
    }
 fn chiral_grad(&self,pos:&[f64],grad:&mut[f64]) { let dim=self.dim; {
            for c in &self.chiral {
                let [i1, i2, i3, i4] = c.idx;
                let p = |a: usize, k: usize| pos[a * dim + k];
                let v1 = [
                    p(i1, 0) - p(i4, 0),
                    p(i1, 1) - p(i4, 1),
                    p(i1, 2) - p(i4, 2),
                ];
                let v2 = [
                    p(i2, 0) - p(i4, 0),
                    p(i2, 1) - p(i4, 1),
                    p(i2, 2) - p(i4, 2),
                ];
                let v3 = [
                    p(i3, 0) - p(i4, 0),
                    p(i3, 1) - p(i4, 1),
                    p(i3, 2) - p(i4, 2),
                ];
                let vol = chiral_volume(i1, i2, i3, i4, pos, dim);
                let pre = if vol < c.vol_lower {
                    c.weight * (vol - c.vol_lower)
                } else if vol > c.vol_upper {
                    c.weight * (vol - c.vol_upper)
                } else {
                    continue;
                };
                let (x, y, zz) = (0, 1, 2);
                let cross = |a: f64,b: f64,c: f64,d: f64| a.mul_add(b,-(c*d));
                grad[dim*i1] = pre.mul_add(cross(v2[y],v3[zz],v3[y],v2[zz]),grad[dim*i1]);
                grad[dim*i1+1] = pre.mul_add(cross(v3[x],v2[zz],v2[x],v3[zz]),grad[dim*i1+1]);
                grad[dim*i1+2] = pre.mul_add(cross(v2[x],v3[y],v3[x],v2[y]),grad[dim*i1+2]);
                grad[dim*i2] = pre.mul_add(cross(v3[y],v1[zz],v3[zz],v1[y]),grad[dim*i2]);
                grad[dim*i2+1] = pre.mul_add(cross(v3[zz],v1[x],v3[x],v1[zz]),grad[dim*i2+1]);
                grad[dim*i2+2] = pre.mul_add(cross(v3[x],v1[y],v3[y],v1[x]),grad[dim*i2+2]);
                grad[dim*i3] = pre.mul_add(cross(v2[zz],v1[y],v2[y],v1[zz]),grad[dim*i3]);
                grad[dim*i3+1] = pre.mul_add(cross(v2[x],v1[zz],v2[zz],v1[x]),grad[dim*i3+1]);
                grad[dim*i3+2] = pre.mul_add(cross(v2[y],v1[x],v2[x],v1[y]),grad[dim*i3+2]);
                let g4x=p(i3,2).mul_add(p(i1,1)-p(i2,1),p(i1,2).mul_add(p(i2,1)-p(i3,1),p(i2,2)*(p(i3,1)-p(i1,1))));
                let g4y=p(i3,0).mul_add(p(i1,2)-p(i2,2),p(i1,0).mul_add(p(i2,2)-p(i3,2),p(i2,0)*(p(i3,2)-p(i1,2))));
                let g4z=p(i3,1).mul_add(p(i1,0)-p(i2,0),p(i1,1).mul_add(p(i2,0)-p(i3,0),p(i2,1)*(p(i3,0)-p(i1,0))));
                grad[dim*i4]=pre.mul_add(g4x,grad[dim*i4]);
                grad[dim*i4+1]=pre.mul_add(g4y,grad[dim*i4+1]);
                grad[dim*i4+2]=pre.mul_add(g4z,grad[dim*i4+2]);
            }
        } }
}

#[no_mangle]
pub unsafe extern "C" fn evaluate(pos:*const f64,npos:usize,inds:*const usize,bounds:*const f64,nterms:usize,grad:*mut f64)->f64 {
 let p=std::slice::from_raw_parts(pos,npos); let ii=std::slice::from_raw_parts(inds,nterms*4);let bb=std::slice::from_raw_parts(bounds,nterms*3);let g=std::slice::from_raw_parts_mut(grad,npos);g.fill(0.0);
 let field=DgField{dim:4,chiral:(0..nterms).map(|i|ChiralContrib{idx:ii[4*i..4*i+4].try_into().unwrap(),vol_lower:bb[3*i],vol_upper:bb[3*i+1],weight:bb[3*i+2]}).collect()};let e=field.chiral_energy(p);field.chiral_grad(p,g);e
}