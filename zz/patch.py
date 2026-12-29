"""Adds the probe's helper to a source tree: the faces of the edge nearest a point."""
import pathlib, sys
p = pathlib.Path(sys.argv[1]) / "crates/catallax-import/src/tolerant/edit.rs"
text = p.read_text()
mark = "    /// The least and greatest corner of the body.\n"
assert text.count(mark) == 1
p.write_text(text.replace(mark, """    #[doc(hidden)]
    pub fn edge_near(&self, p: [f64; 3]) -> Option<[Origin; 2]> {
        let mut users: Vec<Vec<usize>> = vec![Vec::new(); self.solid.edges.len()];
        for (i, face) in self.solid.faces.iter().enumerate() {
            for u in face.loops.iter().flatten() {
                users[u.edge].push(i);
            }
        }
        let mut best: Option<(f64, usize)> = None;
        for (i, e) in self.solid.edges.iter().enumerate() {
            if users[i].len() != 2 || users[i][0] == users[i][1] {
                continue;
            }
            let (_, t) = solid::Chords::of(e, 1e-3).nearest(p);
            let gap = geom::dist(e.curve.point(e.curve.refine(p, t, Some(e.range))), p);
            if best.is_none_or(|b| gap < b.0) {
                best = Some((gap, i));
            }
        }
        let [a, b] = users[best?.1][..] else { return None };
        Some([
            self.solid.faces[a].origins.first()?.clone(),
            self.solid.faces[b].origins.first()?.clone(),
        ])
    }

""" + mark))
