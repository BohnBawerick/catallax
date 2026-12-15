use super::geometry_source::{
    Curve, Geometry, ParsedStep, PlacementLink, Surface, Topology, TrimSelect, TrimmingPreference,
};
use catallax_numbers::Decider;

pub fn selected_faces(parsed: &ParsedStep, occurrence: u64) -> (u64, Vec<u64>) {
    let mut dec = Decider::default();
    let PlacementLink::MappedItem(map, _) = parsed.placement_link(occurrence, &mut dec).unwrap()
    else {
        panic!("source occurrence #{occurrence} must map to a written prototype");
    };
    let PlacementLink::RepresentationMap(_, representation) =
        parsed.placement_link(map, &mut dec).unwrap()
    else {
        panic!("expected a representation map");
    };
    let solids: Vec<_> = parsed
        .representation(representation)
        .unwrap()
        .items
        .into_iter()
        .filter_map(|id| match parsed.topology(id, &mut dec) {
            Ok(solid @ Topology::Solid { .. }) => Some((id, solid)),
            _ => None,
        })
        .collect();
    let [(root, Topology::Solid { outer, .. })] = solids.as_slice() else {
        panic!("expected one solid in the mapped representation");
    };
    let Topology::Shell { faces, .. } = parsed.topology(*outer, &mut dec).unwrap() else {
        panic!("expected a shell for solid #{root}");
    };
    (*root, faces)
}

pub fn assert_selected_ellipse(parsed: &ParsedStep, occurrence: u64, numerical: bool) -> u64 {
    let (root, faces) = selected_faces(parsed, occurrence);
    let mut dec = Decider::default();
    assert_eq!(faces.len(), 3);
    let walls: Vec<_> = faces
        .into_iter()
        .filter_map(|face| match parsed.topology(face, &mut dec).unwrap() {
            Topology::Face {
                surface: Some(surface),
                bounds,
                ..
            } if matches!(
                parsed.geometry(surface, &mut dec),
                Ok(Geometry::Surface(Surface::Extrusion(..)))
            ) =>
            {
                Some((surface, bounds))
            }
            _ => None,
        })
        .collect();
    let [(wall, bounds)] = walls.as_slice() else {
        panic!("expected one extrusion wall on solid #{root}");
    };
    let [bound] = bounds.as_slice() else {
        panic!("expected a single wall bound");
    };
    let Topology::FaceBound { loop_id, .. } = parsed.topology(*bound, &mut dec).unwrap() else {
        panic!("expected a face bound");
    };
    let Topology::EdgeLoop(uses) = parsed.topology(loop_id, &mut dec).unwrap() else {
        panic!("expected an edge loop");
    };
    let mut rim_count = 0;
    for edge_use in uses {
        let Topology::OrientedEdge(edge, _) = parsed.topology(edge_use, &mut dec).unwrap() else {
            panic!("expected an oriented edge");
        };
        let Topology::Edge {
            curve: Some(curve), ..
        } = parsed.topology(edge, &mut dec).unwrap()
        else {
            panic!("expected an edge curve");
        };
        let Geometry::Curve(Curve::SurfaceCurve(space, associated, ..)) =
            parsed.geometry(curve, &mut dec).unwrap()
        else {
            panic!("expected curves on the wall");
        };
        if !matches!(
            parsed.geometry(space, &mut dec).unwrap(),
            Geometry::Curve(Curve::Ellipse(..))
        ) {
            continue;
        }
        rim_count += 1;
        let definitions: Vec<_> = associated
            .into_iter()
            .filter_map(|id| match parsed.geometry(id, &mut dec).unwrap() {
                Geometry::Curve(Curve::Pcurve(surface, definition)) if surface == *wall => {
                    Some(definition)
                }
                _ => None,
            })
            .collect();
        let [definition] = definitions.as_slice() else {
            panic!("expected one pcurve for each elliptic rim on the wall");
        };
        let Geometry::DefinitionalRepresentation(items, _) =
            parsed.geometry(*definition, &mut dec).unwrap()
        else {
            panic!("expected a pcurve definition");
        };
        let [curve] = items.as_slice() else {
            panic!("expected one curve in the pcurve definition");
        };
        let curve = parsed.geometry(*curve, &mut dec).unwrap();
        if !numerical {
            assert!(matches!(curve, Geometry::Curve(Curve::BSpline(_))));
            continue;
        }
        let Geometry::Curve(Curve::Trimmed(basis, [lo, hi], true, TrimmingPreference::Parameter)) =
            curve
        else {
            panic!("expected a parameter-trimmed curve on the numerical wall");
        };
        assert!(matches!(
            parsed.geometry(basis, &mut dec).unwrap(),
            Geometry::Curve(Curve::Line(..))
        ));
        let ([TrimSelect::Parameter(lo)], [TrimSelect::Parameter(hi)]) =
            (lo.as_slice(), hi.as_slice())
        else {
            panic!("expected one finite parameter per rim endpoint");
        };
        assert!(((hi - lo).to_f64_nearest() - std::f64::consts::TAU).abs() < 1e-12);
    }
    assert_eq!(rim_count, 2);
    root
}
