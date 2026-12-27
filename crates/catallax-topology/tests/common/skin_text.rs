//! Skins as plain numbers, for the skin tests and the `move_skin` example.
//!
//! `vertices N` and `x y z` for each; `edges N` and, for each, a curve, its
//! range, its two vertices and its tolerance; `faces N` and, for each, a
//! surface, whether its normal is outward (1 or 0), and its loops. A curve is
//! `degree knots... ; controls...`, a surface has two degrees and two knot rows,
//! each list after its length. Weights follow the controls after a 1, or a 0
//! stands for none. A use is `edge way`.

use catallax_topology::numerical::surface::skin::{
    Skin, SkinCurve, SkinEdge, SkinFace, SkinSurface, SkinUse, SkinVertex,
};
use std::fmt::Write as _;

struct Words<'a>(std::str::SplitWhitespace<'a>);

impl Words<'_> {
    fn number(&mut self) -> f64 {
        self.0.next().expect("a number").parse().expect("a number")
    }
    fn count(&mut self) -> usize {
        self.0.next().expect("a count").parse().expect("a count")
    }
    fn named(&mut self, name: &str) -> usize {
        assert_eq!(self.0.next(), Some(name));
        self.count()
    }
    fn row(&mut self) -> Vec<f64> {
        (0..self.count()).map(|_| self.number()).collect()
    }
    fn point(&mut self) -> [f64; 3] {
        std::array::from_fn(|_| self.number())
    }
}

pub fn read(text: &str) -> Skin {
    let mut words = Words(text.split_whitespace());
    let w = &mut words;
    let vertices = (0..w.named("vertices"))
        .map(|_| SkinVertex {
            point: w.point(),
            tolerance_mm: 0.0,
        })
        .collect();
    let edges = (0..w.named("edges"))
        .map(|_| {
            let degree = w.count();
            let knots = w.row();
            let controls: Vec<_> = (0..w.count()).map(|_| w.point()).collect();
            let weights =
                (w.count() == 1).then(|| (0..controls.len()).map(|_| w.number()).collect());
            SkinEdge {
                curve: SkinCurve {
                    degree,
                    knots,
                    controls,
                    weights,
                },
                range: [w.number(), w.number()],
                ends: [w.count(), w.count()],
                tolerance_mm: w.number(),
            }
        })
        .collect();
    let faces = (0..w.named("faces"))
        .map(|_| {
            let degrees = [w.count(), w.count()];
            let knots = [w.row(), w.row()];
            let count = [w.count(), w.count()];
            let controls = (0..count[0])
                .map(|_| (0..count[1]).map(|_| w.point()).collect())
                .collect();
            let weights = (w.count() == 1).then(|| {
                (0..count[0])
                    .map(|_| (0..count[1]).map(|_| w.number()).collect())
                    .collect()
            });
            SkinFace {
                surface: SkinSurface {
                    degrees,
                    knots,
                    controls,
                    weights,
                },
                same: w.count() == 1,
                loops: (0..w.count())
                    .map(|_| {
                        (0..w.count())
                            .map(|_| SkinUse {
                                edge: w.count(),
                                forward: w.count() == 1,
                            })
                            .collect()
                    })
                    .collect(),
            }
        })
        .collect();
    Skin {
        vertices,
        edges,
        faces,
    }
}

#[allow(dead_code)]
pub fn write(skin: &Skin) -> String {
    let mut out = String::new();
    let row = |out: &mut String, row: &[f64]| {
        write!(out, "{}", row.len()).unwrap();
        for x in row {
            write!(out, " {x:?}").unwrap();
        }
        out.push('\n');
    };
    let point = |out: &mut String, p: &[f64; 3]| {
        writeln!(out, "{:?} {:?} {:?}", p[0], p[1], p[2]).unwrap();
    };
    writeln!(out, "vertices {}", skin.vertices.len()).unwrap();
    for v in &skin.vertices {
        point(&mut out, &v.point);
    }
    writeln!(out, "edges {}", skin.edges.len()).unwrap();
    for e in &skin.edges {
        writeln!(out, "{}", e.curve.degree).unwrap();
        row(&mut out, &e.curve.knots);
        writeln!(out, "{}", e.curve.controls.len()).unwrap();
        for p in &e.curve.controls {
            point(&mut out, p);
        }
        let ([a, b], [i, j]) = (e.range, e.ends);
        writeln!(out, "0 {a:?} {b:?} {i} {j} {:?}", e.tolerance_mm).unwrap();
    }
    writeln!(out, "faces {}", skin.faces.len()).unwrap();
    for f in &skin.faces {
        let s = &f.surface;
        writeln!(out, "{} {}", s.degrees[0], s.degrees[1]).unwrap();
        row(&mut out, &s.knots[0]);
        row(&mut out, &s.knots[1]);
        writeln!(out, "{} {}", s.controls.len(), s.controls[0].len()).unwrap();
        for p in s.controls.iter().flatten() {
            point(&mut out, p);
        }
        writeln!(out, "0 {} {}", u8::from(f.same), f.loops.len()).unwrap();
        for l in &f.loops {
            write!(out, "{}", l.len()).unwrap();
            for u in l {
                write!(out, " {} {}", u.edge, u8::from(u.forward)).unwrap();
            }
            out.push('\n');
        }
    }
    out
}
