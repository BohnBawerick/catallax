//! A solid of elliptic cross-section, semi-axes 1 and 1/2 mm and 3 mm high, as a
//! definition for the numerical checks.
use catallax_numbers::{Ball, Rational};
use catallax_shapes::{Curve, Ellipse, EllipticCylinder, Line, Plane, RPoint3, RVector3, Surface};
use catallax_topology::{Sense, numerical as n};

pub fn definition() -> n::NumericalDefinition {
    let q = |text: &str| Rational::parse(text).unwrap();
    let point = |z: i64| RPoint3::new(0.into(), 0.into(), z.into()).to_real();
    let vector = |[x, y, z]: [i64; 3]| RVector3::new(x.into(), y.into(), z.into()).to_real();
    let period = Ball::pi(128).mid() * q("2");
    let rim = |key: &str, z: i64, vertex: usize| n::NumericalEdge {
        key: key.into(),
        curve: Curve::Ellipse(Ellipse {
            center: point(z),
            normal: vector([0, 0, 1]),
            major_dir: vector([1, 0, 0]),
            major_sq: 1.into(),
            minor_sq: q("1/4").into(),
        }),
        vertices: [vertex, vertex],
        parameters: [q("0"), period.clone()],
    };
    let trim = |edge, sense, uv| n::NumericalTrim {
        tag: n::CopyTag::Independent,
        edge,
        sense,
        uv,
    };
    let cap = |key: &str, z: i64, rim: usize, sense| n::NumericalFace {
        key: key.into(),
        surface: Surface::Plane(Plane {
            origin: point(z),
            normal: vector([0, 0, 1]),
            ref_dir: vector([1, 0, 0]),
        }),
        sense,
        loops: vec![vec![trim(rim, sense, [[q("1"), q("0")], [q("1"), q("0")]])]],
    };
    let at = |u: &Rational, v: &str| [u.clone(), q(v)];
    let zero = q("0");
    n::NumericalDefinition {
        name: "elliptic".into(),
        vertices: ["0", "3"]
            .iter()
            .enumerate()
            .map(|(index, z)| n::NumericalVertex {
                key: format!("v{index}"),
                position: [q("1"), q("0"), q(z)],
            })
            .collect(),
        edges: vec![
            rim("lower", 0, 0),
            rim("upper", 3, 1),
            n::NumericalEdge {
                key: "seam".into(),
                curve: Curve::Line(Line {
                    origin: RPoint3::new(1.into(), 0.into(), 0.into()).to_real(),
                    dir: vector([0, 0, 3]),
                }),
                vertices: [0, 1],
                parameters: [q("0"), q("1")],
            },
        ],
        faces: vec![
            cap("bottom", 0, 0, Sense::Reversed),
            cap("top", 3, 1, Sense::Same),
            n::NumericalFace {
                key: "side".into(),
                surface: Surface::EllipticCylinder(EllipticCylinder {
                    origin: point(0),
                    axis: vector([0, 0, 1]),
                    major_dir: vector([1, 0, 0]),
                    major_sq: 1.into(),
                    minor_sq: q("1/4").into(),
                }),
                sense: Sense::Same,
                loops: vec![vec![
                    trim(0, Sense::Same, [at(&zero, "0"), at(&period, "0")]),
                    trim(2, Sense::Same, [at(&period, "0"), at(&period, "3")]),
                    trim(1, Sense::Reversed, [at(&period, "3"), at(&zero, "3")]),
                    trim(2, Sense::Reversed, [at(&zero, "3"), at(&zero, "0")]),
                ]],
            },
        ],
    }
}
