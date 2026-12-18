//! Complete analytic sections over every chart of a joined atlas face.

use super::*;
use crate::rational_patch::{Cover, search_cover, vanishing_side_row};
use crate::{BSplineCurve, PatchSectionBranch, Point3, SectionSearch, SectionSurface};

mod axis;

/// A complete checked section of one logical atlas face, retaining rational
/// components or cell-cover branches joined across chart seams.
#[derive(Clone, Debug)]
pub struct AtlasSection {
    branches: Vec<PatchSectionBranch>,
    points: Vec<Point3>,
    curves: Vec<(BSplineCurve, bool)>,
    middles: Vec<Option<ChartPoint>>,
    search: SectionSearch,
}

/// A chart index and that chart's parameters at a curve's parameter 1/2.
pub type ChartPoint = (usize, [catallax_numbers::Real; 2]);

impl AtlasSection {
    /// Finite rational components and whether their owned sides cross the cutter.
    pub fn curves(&self) -> impl Iterator<Item = (&BSplineCurve, bool)> {
        self.curves
            .iter()
            .map(|(curve, crossing)| (curve, *crossing))
    }
    /// For each curve of [`Self::curves`], the chart and its parameters at
    /// the curve's parameter 1/2, where the section found the curve as rows.
    pub fn curve_middles(&self) -> &[Option<ChartPoint>] {
        &self.middles
    }
    /// Isolated contacts retained by the complete cell search.
    pub fn points(&self) -> &[Point3] {
        &self.points
    }
    /// Exact connected components, open between physical borders or closed.
    pub fn branches(&self) -> &[PatchSectionBranch] {
        &self.branches
    }
    /// Cell counts and decision work over all charts.
    pub fn search(&self) -> &SectionSearch {
        &self.search
    }
}

impl RationalAtlas {
    /// Complete finite sections by an admitted analytic surface. Each chart is
    /// searched in the source parameters; arc ends join exactly across chart
    /// seams and periodic rows. Open ends lie on physical face borders.
    pub fn sections(
        &self,
        surface: &SectionSurface,
        dec: &mut Decider,
    ) -> Result<AtlasSection, Refusal> {
        self.section_search(surface, false, dec)
    }

    /// Complete sections whose retained cells also have strict power-form
    /// transverse derivative bounds for Taylor tracing. Refines the same
    /// section search without changing ordinary query admission or allowances.
    pub fn sections_for_tracing(
        &self,
        surface: &SectionSurface,
        dec: &mut Decider,
    ) -> Result<AtlasSection, Refusal> {
        self.section_search(surface, true, dec)
    }

    fn section_search(
        &self,
        surface: &SectionSurface,
        trace_ready: bool,
        dec: &mut Decider,
    ) -> Result<AtlasSection, Refusal> {
        surface.validate(dec)?;
        let start = dec.stats().work;
        let charts: Arc<[RationalPatch]> =
            self.charts().iter().map(|c| c.patch().clone()).collect();
        // A chart whose net lies strictly to one side of a plane holds no
        // point of its section, a whole side row included.
        let apart: Vec<bool> = charts
            .iter()
            .map(|chart| plane_misses(chart, surface))
            .collect();
        let mut has_row = false;
        for (chart, &apart) in charts.iter().zip(&apart) {
            if !apart {
                has_row |= vanishing_side_row(chart, surface, dec)?;
            }
        }
        let algebraic = self.charts().iter().any(|chart| {
            let carrier = chart.patch().carrier();
            carrier
                .controls()
                .iter()
                .any(|control| control.as_rational().is_none())
                || carrier
                    .weights()
                    .iter()
                    .any(|weight: &catallax_numbers::Real| weight.rational_ref().is_none())
        });
        let product = if matches!(surface, SectionSurface::Plane(_)) && algebraic && !has_row {
            axis::product_section(self, surface, &apart, dec)?
        } else {
            None
        };
        if let Some(found) = product {
            let (curves, middles) = found
                .into_iter()
                .map(|(curve, crossing, middle)| ((curve, crossing), Some(middle)))
                .unzip();
            return Ok(AtlasSection {
                branches: Vec::new(),
                points: Vec::new(),
                curves,
                middles,
                search: SectionSearch {
                    work: dec.stats().work - start,
                    ..SectionSearch::default()
                },
            });
        }
        if matches!(surface, SectionSurface::Plane(_))
            && let Some(components) = axis::section(self, surface, has_row, dec)?
        {
            // A row of the only chart holds its middle there and in no
            // other chart.
            let alone = charts.len() == 1;
            let (curves, middles) = components
                .into_iter()
                .map(|(curve, crossing, middle)| ((curve, crossing), middle.filter(|_| alone)))
                .unzip();
            return Ok(AtlasSection {
                branches: Vec::new(),
                points: Vec::new(),
                curves,
                middles,
                search: SectionSearch {
                    work: dec.stats().work - start,
                    ..SectionSearch::default()
                },
            });
        }
        if has_row {
            return Err(Refusal::new(
                "intersect.atlas-section-row",
                "the section contains a whole chart boundary row",
            ));
        }
        let sides = [
            SplineBoundary::UMin,
            SplineBoundary::UMax,
            SplineBoundary::VMin,
            SplineBoundary::VMax,
        ];
        let cover = Cover {
            physical: self
                .charts()
                .iter()
                .map(|c| sides.map(|side| c.neighbor(side).is_none()))
                .collect(),
            charts,
            wrap: std::array::from_fn(|axis| {
                self.has_periodic_join(axis)
                    .then(|| self.source().domain()[axis].map(Clone::clone))
            }),
        };
        let section = search_cover(&cover, surface, trace_ready, dec)?;
        Ok(AtlasSection {
            branches: section.branches,
            points: section.points,
            curves: Vec::new(),
            middles: Vec::new(),
            search: section.search,
        })
    }
}

/// Whether a chart's control points lie strictly to one side of a section
/// plane. A positive-weight patch lies in the hull of its control points, so
/// the chart then holds no point of the plane. Hardware intervals from each
/// value's cached enclosure; no decision is made.
fn plane_misses(chart: &RationalPatch, surface: &SectionSurface) -> bool {
    let SectionSurface::Plane(plane) = surface else {
        return false;
    };
    let normal = [&plane.normal.x, &plane.normal.y, &plane.normal.z].map(|x| x.approx());
    let origin = [&plane.origin.x, &plane.origin.y, &plane.origin.z].map(|x| x.approx());
    let carrier = chart.carrier();
    let (mut above, mut below) = (true, true);
    for (control, weight) in carrier.controls().iter().zip(carrier.weights()) {
        let weight = weight.approx();
        if weight.lo().is_nan() || weight.lo() <= 0.0 {
            return false;
        }
        let offset = (control.x.approx() - origin[0]) * normal[0]
            + (control.y.approx() - origin[1]) * normal[1]
            + (control.z.approx() - origin[2]) * normal[2];
        above &= offset.lo() > 0.0;
        below &= offset.hi() < 0.0;
    }
    above || below
}
