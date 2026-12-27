//! The cones into which a few planes through one point cut the space round it.
//!
//! Near a corner or an edge between flat faces a solid is a union of these
//! cones. Two solids share no interior there when no cone lies in both, and one
//! point of a cone tells for all of it. Directions are worked out in binary64.
//! They only choose the points: whether a cone exists at all is proven by the
//! margin its best direction has, and a doubtful margin is reported.

pub(super) type V = [f64; 3];

pub(super) fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(super) fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub(super) fn plus(a: V, b: V, share: f64) -> V {
    [0, 1, 2].map(|i| b[i].mul_add(share, a[i]))
}

pub(super) fn unit(a: V) -> Option<V> {
    let long = dot(a, a).sqrt();
    (long > 0.0 && long.is_finite()).then(|| a.map(|v| v / long))
}

/// A margin below this is no more than the rounding of these few products.
pub(super) const DOUBT: f64 = 1e-9;

/// A direction into each cone of the planes with these unit normals, with its
/// least height over them.
pub(super) struct Cones {
    pub(super) into: Vec<(V, f64)>,
    /// Whether some cone is so thin that its existence is in doubt.
    pub(super) thin: bool,
    /// Planes that may share one line. Where they do, no cone is thin.
    pub(super) lines: Vec<[usize; 3]>,
}

/// The direction that stays farthest from a set of planes on given sides rests
/// against one, two or three of them, so those are all the candidates.
pub(super) fn cones(normals: &[V]) -> Cones {
    let n = normals.len();
    let mut found = Cones {
        into: Vec::new(),
        thin: false,
        lines: Vec::new(),
    };
    for i in 0..n {
        for j in i + 1..n {
            for k in j + 1..n {
                let volume = dot(normals[i], cross(normals[j], normals[k]));
                if volume.abs() < DOUBT {
                    found.lines.push([i, j, k]);
                }
            }
        }
    }
    for signs in 0..1_u32 << n {
        let faced: Vec<V> = (0..n)
            .map(|i| {
                if signs >> i & 1 == 0 {
                    normals[i]
                } else {
                    normals[i].map(|v| -v)
                }
            })
            .collect();
        let mut candidates = faced.clone();
        for i in 0..n {
            for j in i + 1..n {
                candidates.extend(unit(plus(faced[i], faced[j], 1.0)));
                for k in j + 1..n {
                    let [a, b, c] = [faced[i], faced[j], faced[k]];
                    if dot(a, cross(b, c)).abs() >= DOUBT {
                        let sum = plus(plus(cross(b, c), cross(c, a), 1.0), cross(a, b), 1.0);
                        candidates.extend(unit(sum));
                        candidates.extend(unit(sum.map(|v| -v)));
                    }
                }
            }
        }
        let least = |d: V| {
            faced
                .iter()
                .map(|&m| dot(m, d))
                .fold(f64::INFINITY, f64::min)
        };
        let best = candidates
            .into_iter()
            .map(|d| (d, least(d)))
            .max_by(|a, b| a.1.total_cmp(&b.1));
        match best {
            Some((d, height)) if height > DOUBT => found.into.push((d, height)),
            Some((_, height)) if height > -DOUBT => found.thin = true,
            _ => {}
        }
    }
    found
}

/// The distance between two segments.
pub(super) fn between(one: [V; 2], two: [V; 2]) -> f64 {
    let to_segment = |p: V, [a, b]: [V; 2]| {
        let (along, away) = (plus(b, a, -1.0), plus(p, a, -1.0));
        let square = dot(along, along);
        let share = if square > 0.0 {
            (dot(away, along) / square).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let off = plus(away, along, -share);
        dot(off, off).sqrt()
    };
    // The nearest points are an end of one, or inside both on the common normal.
    let ends = one
        .iter()
        .map(|&p| to_segment(p, two))
        .chain(two.iter().map(|&p| to_segment(p, one)))
        .fold(f64::INFINITY, f64::min);
    let (u, v) = (plus(one[1], one[0], -1.0), plus(two[1], two[0], -1.0));
    let (w, common) = (plus(two[0], one[0], -1.0), cross(u, v));
    let turned = dot(common, common);
    if turned > 0.0 {
        let inside = |share: f64| (-DOUBT..=1.0 + DOUBT).contains(&share);
        if inside(dot(cross(w, v), common) / turned) && inside(dot(cross(w, u), common) / turned) {
            return ends.min(dot(w, common).abs() / turned.sqrt());
        }
    }
    ends
}
