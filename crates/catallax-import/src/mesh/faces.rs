//! The planar faces of a closed mesh, for every reader that needs them.
//!
//! A B-rep of the mesh and a caller that moves colours to its faces must agree
//! on which triangles make a face and on what the face is called. Both ask here.

use std::collections::BTreeMap;

use catallax_numbers::{Decider, Refusal};

use super::ClosedMesh;

/// One planar face of a closed mesh.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PlanarFace {
    /// Its triangles, in file order.
    pub triangles: Vec<u32>,
    /// Its boundary as vertex loops, the outer one first.
    pub loops: Vec<Vec<u32>>,
}

impl PlanarFace {
    /// The face's name in the file: `t` and the number of its first triangle,
    /// counted from 0. The file is fixed by its hash, so the name is too.
    pub fn key(&self) -> String {
        format!("t{}", self.triangles[0])
    }
}

fn root(parents: &mut [u32], mut t: u32) -> u32 {
    while parents[t as usize] != t {
        let up = parents[parents[t as usize] as usize];
        parents[t as usize] = up;
        t = up;
    }
    t
}

impl ClosedMesh {
    /// Joins each edge-connected set of coplanar triangles that share a label
    /// into one face. `labels` has one label for each triangle, or is empty
    /// where all are alike. A region whose boundary passes a vertex twice is
    /// given triangle by triangle. Faces come in the order of their first
    /// triangles. The cost is linear in the triangles and is charged to `dec`.
    pub fn planar_faces(
        &self,
        labels: &[u32],
        dec: &mut Decider,
    ) -> Result<Vec<PlanarFace>, Refusal> {
        let triangles = self.triangles();
        let label = |t: u32| labels.get(t as usize).copied().unwrap_or(0);
        let mut parents: Vec<u32> = (0..triangles.len() as u32).collect();
        for t in 0..triangles.len() as u32 {
            for slot in 0..3 {
                let u = self.twin(t, slot);
                if t < u && label(t) == label(u) && self.coplanar_across(t, slot, dec)? {
                    let (a, b) = (root(&mut parents, t), root(&mut parents, u));
                    parents[a.max(b) as usize] = a.min(b);
                }
            }
        }
        let of: Vec<u32> = (0..triangles.len() as u32)
            .map(|t| root(&mut parents, t))
            .collect();
        let mut regions: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
        for (t, &r) in of.iter().enumerate() {
            regions.entry(r).or_default().push(t as u32);
        }
        let mut faces = Vec::with_capacity(regions.len());
        for region in regions.into_values() {
            // Building a face is linear in the region's triangles.
            dec.charge_work(region.len() as u64)?;
            match self.region_loops(&region, &of, dec)? {
                Some(loops) => faces.push(PlanarFace {
                    triangles: region,
                    loops,
                }),
                None => faces.extend(region.into_iter().map(|t| PlanarFace {
                    triangles: vec![t],
                    loops: vec![triangles[t as usize].to_vec()],
                })),
            }
        }
        Ok(faces)
    }

    /// Boundary loops of one coplanar region, outer loop first, or `None` when
    /// a boundary vertex is passed twice.
    fn region_loops(
        &self,
        region: &[u32],
        of: &[u32],
        dec: &mut Decider,
    ) -> Result<Option<Vec<Vec<u32>>>, Refusal> {
        let mut next: BTreeMap<u32, u32> = BTreeMap::new();
        let mut starts = Vec::new();
        for &t in region {
            let tri = self.triangles()[t as usize];
            for slot in 0..3 {
                if of[self.twin(t, slot) as usize] != of[t as usize] {
                    let (a, b) = (tri[slot], tri[(slot + 1) % 3]);
                    if next.insert(a, b).is_some() {
                        return Ok(None);
                    }
                    starts.push(a);
                }
            }
        }
        let mut loops = Vec::new();
        for start in starts {
            if !next.contains_key(&start) {
                continue;
            }
            let mut lp = vec![start];
            let mut at = next.remove(&start).expect("present");
            while at != start {
                lp.push(at);
                let Some(following) = next.remove(&at) else {
                    return Ok(None);
                };
                at = following;
            }
            loops.push(lp);
        }
        let (k, sign) = self.projection(region[0]);
        let mut outer = Vec::new();
        for (i, lp) in loops.iter().enumerate() {
            if self.loop_area_sign(k, lp, dec)? == sign {
                outer.push(i);
            }
        }
        if outer.len() != 1 {
            return Ok(None);
        }
        loops.swap(0, outer[0]);
        Ok(Some(loops))
    }
}
