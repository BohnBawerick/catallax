//! One rigid motion of a model's geometry that keeps what the geometry shares.

use std::{collections::BTreeMap, sync::Arc};

use crate::{
    Curve, IntersectionCurve, Isometry, RationalAtlas, RationalPatch, SplineSupport, Surface,
};

/// Moves surfaces and curves by one isometry.
///
/// A curve cut on a spline face retains the face's own charts, and exact
/// queries recognise them by identity, not by comparing coefficients. Each
/// chart is therefore moved once, and everything that shared it before the
/// motion shares its image after it.
pub struct Mover<'a> {
    map: &'a Isometry,
    // Keyed by the address of the shared definition. The source is kept
    // beside its image, so an address is not reused while the mover lives.
    patches: BTreeMap<usize, (RationalPatch, RationalPatch)>,
    atlases: BTreeMap<usize, (RationalAtlas, RationalAtlas)>,
}

impl<'a> Mover<'a> {
    /// A mover that has moved nothing yet.
    pub fn new(map: &'a Isometry) -> Self {
        Self {
            map,
            patches: BTreeMap::new(),
            atlases: BTreeMap::new(),
        }
    }

    /// The motion.
    pub fn map(&self) -> &'a Isometry {
        self.map
    }

    /// The image of a supporting surface.
    pub fn surface(&mut self, surface: &Surface) -> Surface {
        match surface {
            Surface::BSpline(SplineSupport::RationalPatch(patch)) => {
                Surface::BSpline(SplineSupport::RationalPatch(self.patch(patch)))
            }
            Surface::BSpline(SplineSupport::RationalAtlas(atlas)) => {
                Surface::BSpline(SplineSupport::RationalAtlas(self.atlas(atlas)))
            }
            _ => self.map.surface(surface),
        }
    }

    /// The image of a curve that holds its own definition, with the same
    /// parameter and direction. An intersection curve names its surfaces and
    /// witness in a store, so it comes back for the caller to remap there.
    pub fn curve(&mut self, curve: &Curve) -> Result<Curve, IntersectionCurve> {
        Ok(match curve {
            Curve::Line(c) => Curve::Line(self.map.line(c)),
            Curve::Ray(crate::Ray(c)) => Curve::Ray(crate::Ray(self.map.line(c))),
            Curve::Circle(c) => Curve::Circle(self.map.circle(c)),
            Curve::Ellipse(c) => Curve::Ellipse(self.map.ellipse(c)),
            Curve::BSpline(c) => Curve::BSpline(c.mapped(self.map)),
            Curve::PatchSection(c) => Curve::PatchSection(c.moved(self)),
            Curve::PatchPair(c) => Curve::PatchPair(c.moved(self)),
            Curve::Charted(c) => Curve::Charted(c.moved(self)?),
            Curve::Intersection(c) => return Err(c.clone()),
        })
    }

    pub(crate) fn patch(&mut self, patch: &RationalPatch) -> RationalPatch {
        let map = self.map;
        self.patches
            .entry(patch.definition_address())
            .or_insert_with(|| (patch.clone(), patch.mapped(map)))
            .1
            .clone()
    }

    pub(crate) fn atlas(&mut self, atlas: &RationalAtlas) -> RationalAtlas {
        let key = atlas.definition_address();
        if let Some((_, moved)) = self.atlases.get(&key) {
            return moved.clone();
        }
        let moved = atlas.moved(self);
        self.atlases.insert(key, (atlas.clone(), moved.clone()));
        moved
    }
}

/// The address of a shared definition, for identity only.
pub(crate) fn address<T>(shared: &Arc<T>) -> usize {
    Arc::as_ptr(shared).cast::<()>() as usize
}
