//! Handles, write-once arenas and the geometry store.

mod transfer;

#[cfg(feature = "work-span")]
use im::Vector;
use im::{OrdMap, OrdSet};
use std::cmp::Ordering;
use std::fmt;
use std::hash::{Hash, Hasher};
use std::marker::PhantomData;
use std::sync::{Arc, OnceLock};

use catallax_numbers::{
    Ball, Coincidence, Decider, Fact, FactBook, FactKind, FactOrigin, FactRead, Grown, NotExact,
    Outcome, Rational, Real, RealPoly, Refusal, Sign, StrictSign, Watch, ZeroProof,
};

use crate::binary64::{CurveForm, SurfaceForm};
use crate::math;
use crate::{Curve, MeetOf, Point3, PointDef, Position, Surface, Vector3};

/// A typed index into an `Arena`. Meaningful only for the arena that issued it.
pub struct Handle<T> {
    index: u32,
    _kind: PhantomData<fn() -> T>,
}

impl<T> Handle<T> {
    /// Position in the arena.
    pub fn index(&self) -> u32 {
        self.index
    }

    /// The handle `by` places later in the same arena. A journal replayed
    /// onto a longer arena moves the handles it made by the difference.
    pub fn moved(self, by: u32) -> Self {
        Self {
            index: self
                .index
                .checked_add(by)
                .expect("arena handle space exhausted"),
            _kind: PhantomData,
        }
    }
}

impl<T> Clone for Handle<T> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<T> Copy for Handle<T> {}

impl<T> PartialEq for Handle<T> {
    fn eq(&self, other: &Self) -> bool {
        self.index == other.index
    }
}

impl<T> Eq for Handle<T> {}

impl<T> PartialOrd for Handle<T> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl<T> Ord for Handle<T> {
    fn cmp(&self, other: &Self) -> Ordering {
        self.index.cmp(&other.index)
    }
}

impl<T> Hash for Handle<T> {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.index.hash(state);
    }
}

impl<T> fmt::Debug for Handle<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "#{}", self.index)
    }
}

/// An append-only store. Clones share chunks; appending copies only the changed path.
#[cfg_attr(not(feature = "work-span"), derive(Clone, Debug))]
pub struct Arena<T: Clone> {
    values: Grown<T>,
    // Work-span observation only. This copy's number, and for every entry the
    // number of the copy that appended it: a clone shares its original's
    // entries and history but appends under its own number.
    #[cfg(feature = "work-span")]
    span: catallax_numbers::work_span::Instance,
    #[cfg(feature = "work-span")]
    owners: Vector<u64>,
}

#[cfg(feature = "work-span")]
impl<T: Clone> Clone for Arena<T> {
    fn clone(&self) -> Self {
        let span = catallax_numbers::work_span::Instance::new();
        catallax_numbers::work_span::copy_at(EXTENT, (self.span.id(), 0), (span.id(), 0));
        Self {
            values: self.values.clone(),
            span,
            owners: self.owners.clone(),
        }
    }
}

#[cfg(feature = "work-span")]
impl<T: Clone + fmt::Debug> fmt::Debug for Arena<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Arena")
            .field("values", &self.values)
            .finish()
    }
}

impl<T: Clone> Default for Arena<T> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T: Clone> Arena<T> {
    /// An empty arena.
    pub fn new() -> Self {
        Self {
            values: Grown::default(),
            #[cfg(feature = "work-span")]
            span: catallax_numbers::work_span::Instance::new(),
            #[cfg(feature = "work-span")]
            owners: Vector::new(),
        }
    }

    /// The observer's resource for an entry: the copy that appended it, and
    /// its index.
    #[cfg(feature = "work-span")]
    pub fn span_key(&self, handle: Handle<T>) -> (u64, u64) {
        (
            self.owners
                .get(handle.index as usize)
                .copied()
                .unwrap_or(self.span.id()),
            u64::from(handle.index),
        )
    }

    /// Adds an entity and returns its handle; handles are issued in order from 0.
    pub fn push(&mut self, value: T) -> Handle<T> {
        let index = u32::try_from(self.values.len()).expect("arena handle space exhausted");
        self.values.push(value);
        // Appending an entity is a write of it and of the arena's extent. The
        // handle number itself is allocation order, which an ordered append
        // reproduces, so it is not a dependency.
        #[cfg(feature = "work-span")]
        {
            let owner = self.span.id();
            self.owners.push_back(owner);
            catallax_numbers::work_span::write_at(
                std::any::type_name::<T>(),
                owner,
                u64::from(index),
            );
            catallax_numbers::work_span::write_at(EXTENT, owner, 0);
        }
        Handle {
            index,
            _kind: PhantomData,
        }
    }

    /// The entity behind a handle. Panics on a handle from another arena that is out of range.
    pub fn get(&self, handle: Handle<T>) -> &T {
        #[cfg(feature = "work-span")]
        {
            let (owner, index) = self.span_key(handle);
            catallax_numbers::work_span::read_at(std::any::type_name::<T>(), owner, index);
        }
        &self.values[handle.index as usize]
    }

    /// Number of entities.
    pub fn len(&self) -> usize {
        #[cfg(feature = "work-span")]
        catallax_numbers::work_span::read_at(EXTENT, self.span.id(), 0);
        self.values.len()
    }

    /// Whether the arena is empty.
    pub fn is_empty(&self) -> bool {
        #[cfg(feature = "work-span")]
        catallax_numbers::work_span::read_at(EXTENT, self.span.id(), 0);
        self.values.is_empty()
    }

    /// All handles in order.
    pub fn handles(&self) -> Vec<Handle<T>> {
        #[cfg(feature = "work-span")]
        catallax_numbers::work_span::read_at(EXTENT, self.span.id(), 0);
        (0..self.values.len())
            .map(|i| Handle {
                index: u32::try_from(i).expect("valid arena index"),
                _kind: PhantomData,
            })
            .collect()
    }
}

// Each copy of an arena has its own extent, starting from its original's:
// reading the length waits for the latest append this copy can see.
#[cfg(feature = "work-span")]
use catallax_numbers::work_span::EXTENT;

/// Handle of a surface.
pub type SurfaceId = Handle<Surface>;
/// Handle of a curve.
pub type CurveId = Handle<Curve>;
/// Handle of a point definition.
pub type PointId = Handle<PointDef>;

/// Names a geometric object in the fact book.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug, catallax_numbers::Transfer)]
pub enum GeomKey {
    /// A surface.
    Surface(SurfaceId),
    /// A curve.
    Curve(CurveId),
    /// A point.
    Point(PointId),
}

/// Which side of a surface, relative to its normal.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug, catallax_numbers::Transfer)]
pub enum Side {
    /// The side the normal points to (implicit positive).
    Front,
    /// The other side (implicit negative).
    Back,
}

/// Proven not to coincide or not to be incident.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub struct Apart;

/// `Curve::equations` per curve, built on first use. Curves and implicits never
/// change once added, so a clone sharing a cell with this store needs the same
/// equations. Whether a cell is filled is not part of the store's value, so the
/// debug form leaves the cells out.
#[derive(Clone, Default, catallax_numbers::Transfer)]
struct EquationCells(Grown<OnceLock<Option<Vec<RealPoly>>>>);

impl fmt::Debug for EquationCells {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("..")
    }
}

#[derive(Clone, Default)]
struct CurveCell(Arc<OnceLock<Option<CurveForm>>>);
#[derive(Clone, Default)]
struct SurfaceCell(Arc<OnceLock<SurfaceForm>>);

/// The binary64 form of each curve and surface, read on first use. A clone
/// shares the cells: a definition never changes, so neither does its form. What
/// a fill costs is charged where the form is asked for, every time, so who asks
/// first changes no request's work. Only a finished form is kept: a request that
/// ran out of time says nothing of the next one. A store read back starts with empty cells.
#[derive(Clone, Default)]
struct FormCells {
    curves: Grown<CurveCell>,
    surfaces: Grown<SurfaceCell>,
}

impl fmt::Debug for FormCells {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("..")
    }
}

/// What reading a form is charged: one unit for every 64 numbers of it.
fn form_price(surface: Option<&Surface>, curve: Option<&Curve>) -> u64 {
    fn of_curve(curve: &Curve) -> usize {
        match curve {
            Curve::BSpline(c) => c.knots().len() + 4 * c.control_count(),
            Curve::Charted(crate::ChartedCurve::Offset(c)) => 4 + of_curve(c.basis()),
            _ => 12,
        }
    }
    fn of_net(net: &crate::BSplineSurface) -> usize {
        let [u, v] = net.knots();
        let [rows, columns] = net.control_count();
        u.len() + v.len() + 4 * rows * columns
    }
    fn of_surface(surface: &Surface) -> usize {
        match surface {
            Surface::BSpline(s) => of_net(s.carrier()),
            Surface::Charted(crate::ChartedSurface::Spline(s)) => of_net(s),
            Surface::Charted(crate::ChartedSurface::Revolved(s)) => 6 + of_curve(s.curve()),
            Surface::Charted(crate::ChartedSurface::Extruded(s)) => 3 + of_curve(s.curve()),
            Surface::Charted(crate::ChartedSurface::Offset(s)) => 1 + of_surface(s.basis()),
            _ => 12,
        }
    }
    let numbers = surface.map_or(0, of_surface) + curve.map_or(0, of_curve);
    1 + numbers as u64 / 64
}

/// The write-once store of surfaces, curves and points, with its fact book.
#[derive(Clone, Debug, Default)]
pub struct GeomStore {
    surfaces: Arena<Surface>,
    curves: Arena<Curve>,
    points: Arena<PointDef>,
    facts: FactBook<GeomKey>,
    implicits: Grown<Option<RealPoly>>,
    curve_equations: EquationCells,
    approximate_points: Grown<[f64; 3]>,
    forms: FormCells,
    closed_conic_supports: OrdMap<CurveId, OrdSet<SurfaceId>>,
    shared_sphere_ellipses: OrdSet<usize>,
    // What has been added since `journal_begin`, while a journal is kept.
    journal: Option<GeomJournal>,
    // What this store and its copies have been asked since `watch`.
    watch: Watch<GeomRead>,
    // Work-span observation only: which copy of the store last changed each
    // curve's conic support entry.
    #[cfg(feature = "work-span")]
    conic_span: catallax_numbers::work_span::Entries,
    #[cfg(feature = "work-span")]
    shared_sphere_span: catallax_numbers::work_span::Entries,
}

/// One change to a store, as its caller asked for it.
#[derive(Clone, Debug)]
enum GeomOp {
    Surface(Surface),
    Curve(Curve),
    Point(PointDef),
    Fact(Fact<GeomKey>),
    SharedSphereEllipse(CurveId),
}

/// What was added to a copy of a store between [`GeomStore::journal_begin`]
/// and [`GeomStore::journal_end`], in the order it was added.
///
/// A store only grows: entities are appended and facts recorded. So what a
/// piece of work did to its own copy can be done again, in the same order, to
/// the store the copy was taken from, even after that store has grown.
/// [`GeomStore::replay`] does it through the store's own adding methods, so
/// every index and fact those methods keep is kept as if the work had run
/// there.
#[derive(Clone, Debug)]
pub struct GeomJournal {
    // Surfaces, curves and points the copy held when the journal began.
    base: [u32; 3],
    ops: Vec<GeomOp>,
}

impl GeomJournal {
    /// Whether nothing was added.
    pub fn is_empty(&self) -> bool {
        self.ops.is_empty()
    }
}

// One thing a store was asked that later additions can change the answer to.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum GeomRead {
    // How many surfaces, curves or points there are.
    Count(usize),
    // The surfaces a closed conic is known to lie on.
    ConicSupports(CurveId),
    SharedSphereEllipse(CurveId),
}

/// What work on a copy of a store asked it, between [`GeomStore::watch`] and
/// [`GeomStore::watched`], that later additions can change the answer to.
///
/// What a handle names never changes, so reading a surface, a curve or a
/// point by its handle is not listed. Listed are the questions whose answers
/// grow: what the fact book holds, how many objects there are, which surfaces
/// a conic lies on. [`GeomStore::unchanged_where_read`] checks them.
#[derive(Clone, Debug, Default)]
pub struct GeomReads {
    facts: Vec<FactRead<GeomKey>>,
    own: Vec<GeomRead>,
}

/// Where the handles a journal made on its copy landed in the store it was
/// replayed onto. Handles older than the journal are unchanged.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct GeomRemap {
    base: [u32; 3],
    shift: [u32; 3],
}

impl GeomRemap {
    fn moved<T>(&self, arena: usize, id: Handle<T>) -> Handle<T> {
        if id.index >= self.base[arena] {
            id.moved(self.shift[arena])
        } else {
            id
        }
    }

    /// The replayed handle of a surface.
    pub fn surface(&self, id: SurfaceId) -> SurfaceId {
        self.moved(0, id)
    }

    /// The replayed handle of a curve.
    pub fn curve(&self, id: CurveId) -> CurveId {
        self.moved(1, id)
    }

    /// The replayed handle of a point.
    pub fn point(&self, id: PointId) -> PointId {
        self.moved(2, id)
    }

    /// The replayed name of a geometric object.
    pub fn key(&self, key: GeomKey) -> GeomKey {
        match key {
            GeomKey::Surface(id) => GeomKey::Surface(self.surface(id)),
            GeomKey::Curve(id) => GeomKey::Curve(self.curve(id)),
            GeomKey::Point(id) => GeomKey::Point(self.point(id)),
        }
    }

    fn curve_value(&self, curve: &Curve) -> Curve {
        match curve {
            Curve::Intersection(i) => Curve::Intersection(crate::IntersectionCurve {
                surfaces: i.surfaces.map(|surface| self.surface(surface)),
                witness: self.point(i.witness),
            }),
            other => other.clone(),
        }
    }

    fn point_value(&self, point: &PointDef) -> PointDef {
        match point {
            PointDef::Meet(meet) => PointDef::Meet(crate::Meet {
                of: match &meet.of {
                    MeetOf::Surfaces(surfaces) => {
                        MeetOf::Surfaces(surfaces.iter().map(|s| self.surface(*s)).collect())
                    }
                    MeetOf::CurveSurface(curve, surface) => {
                        MeetOf::CurveSurface(self.curve(*curve), self.surface(*surface))
                    }
                    MeetOf::Curves(a, b) => MeetOf::Curves(self.curve(*a), self.curve(*b)),
                },
                position: meet.position.clone(),
            }),
            other => other.clone(),
        }
    }
}

/// Whether a corner of `a`, a point of it, lies strictly outside the box of
/// the controls of `b`, which holds `b` because its weights are positive.
/// Hardware intervals: no decision is made and no work is charged.
fn corner_outside(a: &crate::BSplineSurface, b: &crate::BSplineSurface) -> bool {
    let coordinates = |p: &Point3| [p.x.approx(), p.y.approx(), p.z.approx()];
    let [nu, nv] = a.control_count();
    let corners = a.controls();
    let controls = b.controls();
    [0, nv - 1, (nu - 1) * nv, nu * nv - 1]
        .into_iter()
        .any(|corner| {
            let at = coordinates(&corners[corner]);
            (0..3).any(|axis| {
                controls
                    .iter()
                    .all(|control| coordinates(control)[axis].hi() < at[axis].lo())
                    || controls
                        .iter()
                        .all(|control| coordinates(control)[axis].lo() > at[axis].hi())
            })
        })
}

/// A clamped carrier whose corner controls are points of the support: a
/// patch's or an extrusion's own carrier, or an atlas's first chart. An
/// atlas's source can reach past the logical face, so its corners need not be.
fn corner_carrier(support: &crate::SplineSupport) -> Option<&crate::BSplineSurface> {
    match support {
        crate::SplineSupport::RationalPatch(patch) => Some(patch.carrier()),
        crate::SplineSupport::RationalAtlas(atlas) => {
            atlas.charts().first().map(|chart| chart.patch().carrier())
        }
        crate::SplineSupport::BezierExtrusion(extrusion) => Some(extrusion.carrier()),
        _ => None,
    }
}

impl GeomStore {
    /// An empty store.
    pub fn new() -> Self {
        Self::default()
    }

    fn extent(&self) -> [u32; 3] {
        [
            self.surfaces.values.len(),
            self.curves.values.len(),
            self.points.values.len(),
        ]
        .map(|len| u32::try_from(len).expect("arena handle space exhausted"))
    }

    /// Starts a journal of everything added to this store from here on.
    /// Take a copy of the store first: the journal is for replaying onto the
    /// original.
    pub fn journal_begin(&mut self) {
        self.journal = Some(GeomJournal {
            base: self.extent(),
            ops: Vec::new(),
        });
    }

    /// Ends the journal and returns it. Panics when none was begun.
    pub fn journal_end(&mut self) -> GeomJournal {
        self.journal.take().expect("a journal was begun")
    }

    /// Adds to this store, in order, what a journal's copy had added to it,
    /// and returns where the copy's new handles landed here. This store must
    /// be the one the copy was taken from, or have grown from it.
    pub fn replay(&mut self, journal: &GeomJournal) -> GeomRemap {
        let extent = self.extent();
        let remap = GeomRemap {
            base: journal.base,
            shift: std::array::from_fn(|arena| {
                extent[arena]
                    .checked_sub(journal.base[arena])
                    .expect("a journal is replayed onto a store grown from its own")
            }),
        };
        for op in &journal.ops {
            match op {
                GeomOp::Surface(surface) => {
                    self.add_surface(surface.clone());
                }
                GeomOp::Curve(curve) => {
                    self.add_curve(remap.curve_value(curve));
                }
                GeomOp::Point(point) => {
                    self.add_point(remap.point_value(point));
                }
                GeomOp::Fact(fact) => {
                    self.record_fact(Fact {
                        kind: fact.kind,
                        a: remap.key(fact.a),
                        b: remap.key(fact.b),
                        at: fact.at.map(|key| remap.key(key)),
                        origin: fact.origin,
                    });
                }
                GeomOp::SharedSphereEllipse(curve) => {
                    self.mark_shared_sphere_ellipse(remap.curve(*curve));
                }
            }
        }
        remap
    }

    /// Starts a list of what this store is asked from here on that later
    /// additions can change the answer to. Take a copy of the store first: the
    /// list is for checking the original.
    pub fn watch(&mut self) {
        self.watch.begin();
        self.facts.watch();
    }

    /// Ends the list and returns it. Panics when none was begun.
    pub fn watched(&mut self) -> GeomReads {
        GeomReads {
            facts: self.facts.watched(),
            own: self.watch.end(),
        }
    }

    /// Whether this store answers everything in `reads` as `base` does. This
    /// store must be `base` or have grown from it, and `reads` must come from
    /// work on a copy of `base`. When this holds, the work would have found
    /// the same answers here, so it would have done the same here.
    pub fn unchanged_where_read(&self, base: &GeomStore, reads: &GeomReads) -> bool {
        let before = base.extent();
        let old = |key| match key {
            GeomKey::Surface(id) => id.index < before[0],
            GeomKey::Curve(id) => id.index < before[1],
            GeomKey::Point(id) => id.index < before[2],
        };
        let now = self.extent();
        reads.own.iter().all(|read| match *read {
            GeomRead::Count(arena) => now[arena] == before[arena],
            GeomRead::ConicSupports(curve) => {
                curve.index >= before[1]
                    || base.closed_conic_supports.get(&curve)
                        == self.closed_conic_supports.get(&curve)
            }
            GeomRead::SharedSphereEllipse(curve) => {
                curve.index >= before[1]
                    || base.is_shared_sphere_ellipse(curve) == self.is_shared_sphere_ellipse(curve)
            }
        }) && self
            .facts
            .unchanged_where_read(&base.facts, &reads.facts, old)
    }

    /// Adds a surface without searching unrelated geometry for relations.
    pub fn add_surface(&mut self, s: Surface) -> SurfaceId {
        if let Some(journal) = &mut self.journal {
            journal.ops.push(GeomOp::Surface(s.clone()));
        }
        self.implicits.push(s.implicit());
        self.forms.surfaces.push(SurfaceCell::default());
        self.surfaces.push(s)
    }

    /// Adds a curve; an intersection curve also records its incidence facts.
    pub fn add_curve(&mut self, c: Curve) -> CurveId {
        if let Some(journal) = &mut self.journal {
            journal.ops.push(GeomOp::Curve(c.clone()));
        }
        if let Curve::Intersection(i) = &c {
            assert_ne!(
                i.surfaces[0], i.surfaces[1],
                "intersection requires distinct surfaces"
            );
        }
        let id = self.curves.push(c);
        self.curve_equations.0.push(OnceLock::new());
        self.forms.curves.push(CurveCell::default());
        if let Curve::Intersection(i) = self.curves.get(id) {
            let surfaces = i.surfaces;
            for s in surfaces {
                self.incident(GeomKey::Curve(id), GeomKey::Surface(s));
            }
        }
        id
    }

    /// Adds a point; a meeting point also records its incidence facts.
    pub fn add_point(&mut self, p: PointDef) -> PointId {
        if let Some(journal) = &mut self.journal {
            journal.ops.push(GeomOp::Point(p.clone()));
        }
        if let PointDef::Meet(m) = &p {
            if let MeetOf::Surfaces(surfaces) = &m.of {
                assert!(
                    surfaces.len() >= 2,
                    "meeting requires at least two surfaces"
                );
                for (i, s) in surfaces.iter().enumerate() {
                    assert!(
                        !surfaces[..i].contains(s),
                        "meeting requires distinct surfaces"
                    );
                }
            }
            if let Position::Isolated(root) = &m.position {
                assert_eq!(
                    root.root_box().dimension(),
                    3,
                    "point root requires three variables"
                );
            }
        }
        let id = self.points.push(p);
        let approximate = match self.points.get(id) {
            PointDef::Explicit(p) => [&p.x, &p.y, &p.z].map(Real::to_f64),
            PointDef::Meet(_) => {
                let p = self.position(id);
                [p.x.to_f64(), p.y.to_f64(), p.z.to_f64()]
            }
        };
        self.approximate_points.push(approximate);
        if let PointDef::Meet(m) = self.points.get(id) {
            let facts = &mut self.facts;
            let mut record = |object| {
                facts.record(Fact {
                    kind: FactKind::Incident,
                    a: GeomKey::Point(id),
                    b: object,
                    at: None,
                    origin: FactOrigin::Construction("shapes.definition"),
                });
            };
            match &m.of {
                MeetOf::Surfaces(s) => {
                    for surface in s {
                        record(GeomKey::Surface(*surface));
                    }
                }
                MeetOf::CurveSurface(c, s) => {
                    record(GeomKey::Curve(*c));
                    record(GeomKey::Surface(*s));
                }
                MeetOf::Curves(a, b) => {
                    record(GeomKey::Curve(*a));
                    record(GeomKey::Curve(*b));
                }
            }
        }
        id
    }

    /// The surface behind a handle.
    pub fn surface(&self, id: SurfaceId) -> &Surface {
        self.surfaces.get(id)
    }

    /// The curve behind a handle.
    pub fn curve(&self, id: CurveId) -> &Curve {
        self.curves.get(id)
    }

    /// The point definition behind a handle.
    pub fn point(&self, id: PointId) -> &PointDef {
        self.points.get(id)
    }

    /// Number of surfaces.
    pub fn surface_count(&self) -> usize {
        self.watch.note(|| GeomRead::Count(0));
        self.surfaces.len()
    }

    /// Number of curves.
    pub fn curve_count(&self) -> usize {
        self.watch.note(|| GeomRead::Count(1));
        self.curves.len()
    }

    /// Number of points.
    pub fn point_count(&self) -> usize {
        self.watch.note(|| GeomRead::Count(2));
        self.points.len()
    }

    /// The fact book.
    pub fn facts(&self) -> &FactBook<GeomKey> {
        &self.facts
    }

    /// Records a fact and circular-carrier relations it guarantees; `false`
    /// when the supplied fact is already present.
    pub fn record_fact(&mut self, fact: Fact<GeomKey>) -> bool {
        if let Some(journal) = &mut self.journal {
            journal.ops.push(GeomOp::Fact(fact));
        }
        let curve_coincidence = fact.kind == FactKind::Coincident
            && fact.a != fact.b
            && matches!((fact.a, fact.b), (GeomKey::Curve(_), GeomKey::Curve(_)));
        let previous = curve_coincidence
            .then(|| [fact.a, fact.b].map(|key| self.facts.coincidence_class(key)));
        let recorded = self.facts.record(fact);
        if let Some(previous) = previous
            && (recorded || fact.origin == FactOrigin::Proof(ZeroProof::SharedSphereEllipse))
        {
            let class = self.facts.coincidence_class(fact.a).unwrap();
            let mut marked = fact.origin == FactOrigin::Proof(ZeroProof::SharedSphereEllipse);
            for old in previous.into_iter().flatten().filter(|&old| old != class) {
                #[cfg(feature = "work-span")]
                self.shared_sphere_span
                    .read("shared sphere ellipse", old as u64);
                marked |= self.shared_sphere_ellipses.remove(&old).is_some();
            }
            if marked {
                self.mark_shared_sphere_class(class);
            }
        }
        if fact.kind == FactKind::Incident
            && fact.at.is_none()
            && let (GeomKey::Curve(curve), GeomKey::Surface(surface)) = (fact.a, fact.b)
            && matches!(self.curve(curve), Curve::Circle(_) | Curve::Ellipse(_))
        {
            // An index of retained proofs, not a search for geometric matches.
            self.closed_conic_supports
                .entry(curve)
                .or_default()
                .insert(surface);
            #[cfg(feature = "work-span")]
            self.conic_span
                .write("conic supports", u64::from(curve.index));
        }
        if fact.kind == FactKind::Incident
            && fact.at.is_none()
            && let (GeomKey::Curve(curve), GeomKey::Surface(surface)) = (fact.a, fact.b)
            && let Curve::Circle(circle) = self.curve(curve)
        {
            let surface = self.surface(surface);
            // Circular sections of circular cylinders and cones share their
            // carrier's axis. Tori also admit non-axial circular sections.
            let coaxial = match surface {
                Surface::Cylinder(_) | Surface::Cone(_) => true,
                Surface::Torus(torus) => crate::intent::parallel(&circle.normal, &torus.axis),
                Surface::TorusSheet(sheet) => crate::intent::parallel(&circle.normal, &sheet.axis),
                _ => false,
            };
            let concentric = crate::intent::center(surface)
                .is_some_and(|center| crate::intent::same_point(center, &circle.center));
            for (kind, holds) in [
                (FactKind::Coaxial, coaxial),
                (FactKind::Concentric, concentric),
            ] {
                if holds {
                    self.facts.record(Fact {
                        kind,
                        a: fact.a,
                        b: fact.b,
                        at: None,
                        origin: fact.origin,
                    });
                }
            }
        }
        recorded
    }

    /// Borrowed global analytic equation, absent for a parametric support.
    pub fn implicit(&self, s: SurfaceId) -> Option<&RealPoly> {
        self.implicits[s.index as usize].as_ref()
    }

    /// Borrowed `Curve::equations` of a curve in this store.
    pub fn curve_equations(&self, c: CurveId) -> Option<&[RealPoly]> {
        self.curve_equations.0[c.index as usize]
            // An uncharged memo on a shared store: its fill is not counted.
            .get_or_init(|| catallax_numbers::uncounted_memo(|| self.curve(c).equations(self)))
            .as_deref()
    }

    /// The binary64 form of a curve, or `None` for one that is only known as a
    /// meeting of others. Points of it prove nothing.
    pub fn curve_form(&self, c: CurveId, dec: &mut Decider) -> Result<Option<&CurveForm>, Refusal> {
        let curve = self.curve(c);
        dec.charge_work(form_price(None, Some(curve)))?;
        let cell = &self.forms.curves[c.index as usize].0;
        if let Some(form) = cell.get() {
            return Ok(form.as_ref());
        }
        let form = catallax_numbers::uncharged_memo(|| CurveForm::of(curve, dec))?;
        Ok(cell.get_or_init(|| form).as_ref())
    }

    /// This store with binary64 forms of its own, none of them read yet. A form that is
    /// searched keeps what the search found out about it, which over a spline is large,
    /// for as long as the form lives. One who searches forms once reads them here, and
    /// drops them with this store.
    #[must_use]
    pub fn with_forms_apart(&self) -> Self {
        let mut store = self.clone();
        store.forms = FormCells::default();
        for _ in 0..self.forms.curves.len() {
            store.forms.curves.push(CurveCell::default());
        }
        for _ in 0..self.forms.surfaces.len() {
            store.forms.surfaces.push(SurfaceCell::default());
        }
        store
    }

    /// The binary64 form of a surface. Points of it prove nothing.
    pub fn surface_form(&self, s: SurfaceId, dec: &mut Decider) -> Result<&SurfaceForm, Refusal> {
        let surface = self.surface(s);
        dec.charge_work(form_price(Some(surface), None))?;
        let cell = &self.forms.surfaces[s.index as usize].0;
        if let Some(form) = cell.get() {
            return Ok(form);
        }
        let form = catallax_numbers::uncharged_memo(|| SurfaceForm::of(surface, dec))?;
        Ok(cell.get_or_init(|| form))
    }

    /// Exact position of a point.
    pub fn position(&self, p: PointId) -> Point3 {
        match self.point(p) {
            PointDef::Explicit(p) => p.clone(),
            PointDef::Meet(m) => match &m.position {
                Position::Closed(p) => p.clone(),
                Position::Isolated(root) => {
                    Point3::new(root.coordinate(0), root.coordinate(1), root.coordinate(2))
                }
            },
        }
    }

    /// Cached approximate coordinates, for display and search only.
    pub fn approx_point(&self, p: PointId) -> [f64; 3] {
        self.approximate_points[p.index as usize]
    }

    /// Proven enclosure of a point, as narrow as `max_width` if the budget allows.
    pub fn enclose_point(
        &self,
        p: PointId,
        max_width: &Rational,
        dec: &mut Decider,
    ) -> Result<[Ball; 3], Refusal> {
        let p = self.position(p);
        Ok([
            dec.enclose(&p.x, max_width)?,
            dec.enclose(&p.y, max_width)?,
            dec.enclose(&p.z, max_width)?,
        ])
    }

    /// Outward normal covector at a surface point. A parametric support must
    /// prove its finite chart preimage; it has no global implicit gradient.
    pub fn normal(&self, s: SurfaceId, p: PointId, dec: &mut Decider) -> Result<Vector3, Refusal> {
        if let Surface::BSpline(crate::SplineSupport::BezierExtrusion(wall)) = self.surface(s)
            && self
                .facts
                .holds(FactKind::Incident, GeomKey::Point(p), GeomKey::Surface(s))
        {
            return wall.normal_on(&self.position(p), dec);
        }
        self.surface(s).normal_at(&self.position(p), dec)
    }

    /// Which side of `s` the point `p` is on; coincident when on its carrier.
    /// Facts first; a not-exact outcome carries a distance bound.
    pub fn side(&self, s: SurfaceId, p: PointId, dec: &mut Decider) -> Outcome<Side> {
        if self
            .facts
            .holds(FactKind::Incident, GeomKey::Point(p), GeomKey::Surface(s))
        {
            return fact_decision(dec);
        }
        self.side_of(s, &self.position(p), dec)
    }

    /// Which side of `s` an exact point is on; coincident when on its carrier.
    /// A not-exact outcome carries a distance bound.
    pub fn side_of(&self, s: SurfaceId, p: &Point3, dec: &mut Decider) -> Outcome<Side> {
        let surface = self.surface(s);
        if let Surface::BSpline(spline) = surface {
            return match spline.side_at(p, dec) {
                Ok(Sign::Positive) => Outcome::Proven(Side::Front),
                Ok(Sign::Negative) => Outcome::Proven(Side::Back),
                Ok(Sign::Zero) => Outcome::ProvenCoincident(Coincidence {
                    proof: ZeroProof::Algebraic,
                }),
                Err(refusal) => Outcome::Refused(refusal),
            };
        }
        let Some(value) = surface.value(p) else {
            return Outcome::Refused(missing_equation());
        };
        match dec.sign(&value).map(|s| match s {
            StrictSign::Positive => Side::Front,
            StrictSign::Negative => Side::Back,
        }) {
            Outcome::NotExact(mut n) => match surface.distance_bound(&n.bound, dec) {
                Ok(bound) => {
                    n.bound = bound;
                    Outcome::NotExact(n)
                }
                Err(refusal) => Outcome::Refused(refusal),
            },
            other => other,
        }
    }

    /// Whether a curve is a spline wall's section by a plane, and the point is
    /// recorded on both. The plane is square to the extrusion, so the section is
    /// all that the two share. The point's place on the wall gives its parameter.
    fn on_wall_section(
        &self,
        (c, curve): (CurveId, &crate::BSplineCurve),
        (p, position): (PointId, &Point3),
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let held = |surface| {
            self.facts.holds(
                FactKind::Incident,
                GeomKey::Point(p),
                GeomKey::Surface(surface),
            )
        };
        let mut wall = None;
        let mut plane = false;
        for fact in self.facts.facts_about(GeomKey::Curve(c)) {
            let ((GeomKey::Surface(surface), _) | (_, GeomKey::Surface(surface))) =
                (fact.a, fact.b)
            else {
                continue;
            };
            if fact.kind != FactKind::Incident {
                continue;
            }
            match self.surface(surface) {
                Surface::Plane(_) => plane |= held(surface),
                Surface::BSpline(crate::SplineSupport::BezierExtrusion(support))
                    if held(surface) =>
                {
                    wall = Some(support);
                }
                _ => {}
            }
        }
        let (Some(wall), true) = (wall, plane) else {
            return Ok(false);
        };
        let Some((_, forward)) = wall.section_parameter(curve, dec)? else {
            return Ok(false);
        };
        if let Some((u, _)) = wall.kept_place(position, dec)? {
            let at = if forward { u } else { &Real::one() - &u };
            curve.keep_unique_point(position, &at, dec);
        }
        Ok(true)
    }

    /// Whether `p` lies on the defining equations and satisfies any stored ray domain.
    /// Facts first; a not-exact outcome carries a distance bound.
    pub fn point_on_curve(&self, c: CurveId, p: PointId, dec: &mut Decider) -> Outcome<Apart> {
        let curve = self.curve(c);
        if let Curve::PatchSection(branch) = curve {
            return match branch.contains(&self.position(p), dec) {
                Ok(true) => Outcome::ProvenCoincident(Coincidence {
                    proof: ZeroProof::Algebraic,
                }),
                Ok(false) => Outcome::Proven(Apart),
                Err(error) => Outcome::Refused(error),
            };
        }
        if let Curve::PatchPair(branch) = curve {
            return match branch.contains(&self.position(p), dec) {
                Ok(true) => Outcome::ProvenCoincident(Coincidence {
                    proof: ZeroProof::Algebraic,
                }),
                Ok(false) => Outcome::Proven(Apart),
                Err(error) => Outcome::Refused(error),
            };
        }
        let known_supports = match curve {
            Curve::Intersection(c) => c.surfaces.map(|s| {
                self.facts
                    .holds(FactKind::Incident, GeomKey::Point(p), GeomKey::Surface(s))
            }),
            _ => [false; 2],
        };
        if known_supports.into_iter().all(|known| known)
            || self
                .facts
                .holds(FactKind::Incident, GeomKey::Point(p), GeomKey::Curve(c))
            || self.has_conic_incidence(c, p)
        {
            return fact_decision(dec);
        }
        let position = self.position(p);
        if let Curve::Ray(ray) = curve {
            match ray.retains(&position, dec) {
                Ok(true) => {}
                Ok(false) => return Outcome::Proven(Apart),
                Err(error) => return Outcome::Refused(error),
            }
        }
        if let Curve::BSpline(curve) = curve {
            match self.on_wall_section((c, curve), (p, &position), dec) {
                Ok(true) => return fact_decision(dec),
                Ok(false) => {}
                Err(refusal) => return Outcome::Refused(refusal),
            }
            return match curve.parameter_of(&position, dec) {
                Ok(Some(_)) => Outcome::ProvenCoincident(Coincidence {
                    proof: ZeroProof::Algebraic,
                }),
                Ok(None) => Outcome::Proven(Apart),
                Err(refusal) => Outcome::Refused(refusal),
            };
        }
        let coordinates = [position.x, position.y, position.z];
        let Some(equations) = self.curve_equations(c) else {
            return Outcome::Refused(missing_equation());
        };
        // A retained incidence discharges only its own support equation. Keep
        // the remaining equations and their distance-bound indices unchanged.
        let mut indices = [0, 1, 2];
        let mut count = 0;
        for i in 0..equations.len() {
            if known_supports.get(i).copied().unwrap_or(false) {
                dec.note_fact_decision();
            } else {
                indices[count] = i;
                count += 1;
            }
        }
        let indices = &indices[..count];
        decide_zeroes(
            indices
                .iter()
                .map(|&i| equations[i].eval_real(&coordinates)),
            dec,
            |bounds, dec| {
                let mut original = std::array::from_fn::<_, 3, _>(|_| Rational::zero());
                for (&i, bound) in indices.iter().zip(bounds) {
                    original[i] = bound.clone();
                }
                let bounds = &original[..equations.len()];
                match curve {
                    Curve::Line(c) | Curve::Ray(crate::Ray(c)) => {
                        Ok(math::sqrt_upper(&sum_squares(bounds))
                            * math::inverse_length_upper(&c.dir, dec)?)
                    }
                    Curve::Circle(c) => {
                        let h_squared =
                            &Real::from(&bounds[0] * &bounds[0]) / &c.normal.norm_squared();
                        let value =
                            &Real::from(bounds[1].clone()) + &(&Real::from_i64(2) * &h_squared);
                        if let Some(value) = value.as_rational() {
                            return Ok(math::sqrt_upper(&value));
                        }
                        Ok(dec.enclose_at(&value.sqrt(), 64)?.hi())
                    }
                    Curve::Ellipse(c) => {
                        let major = if let Some(value) = c.major_sq.as_rational() {
                            math::sqrt_upper(&value)
                        } else {
                            dec.enclose_at(&c.major_sq.sqrt(), 64)?.hi()
                        };
                        Ok(&major * &bounds[1]
                            + &bounds[0] * &math::inverse_length_upper(&c.normal, dec)?)
                    }
                    Curve::Intersection(c) => Ok(self
                        .surface(c.surfaces[0])
                        .distance_bound(&bounds[0], dec)?
                        .max(
                            self.surface(c.surfaces[1])
                                .distance_bound(&bounds[1], dec)?,
                        )),
                    Curve::BSpline(_)
                    | Curve::PatchSection(_)
                    | Curve::PatchPair(_)
                    | Curve::Charted(_) => Err(missing_equation()),
                }
            },
        )
    }

    /// Records a construction proof for the curve's coincidence class.
    ///
    /// The caller must have proved that the curve is an ellipse selected by a
    /// shared-sphere cone–cylinder intersection.
    pub fn mark_shared_sphere_ellipse(&mut self, curve: CurveId) {
        let class = self.facts.ensure_coincidence_class(GeomKey::Curve(curve));
        if self.mark_shared_sphere_class(class)
            && let Some(journal) = &mut self.journal
        {
            journal.ops.push(GeomOp::SharedSphereEllipse(curve));
        }
    }

    fn mark_shared_sphere_class(&mut self, class: usize) -> bool {
        let added = self.shared_sphere_ellipses.insert(class).is_none();
        #[cfg(feature = "work-span")]
        if added {
            self.shared_sphere_span
                .write("shared sphere ellipse", class as u64);
        }
        added
    }

    /// Whether the coincidence class has a recorded shared-sphere ellipse proof.
    pub fn is_shared_sphere_ellipse(&self, curve: CurveId) -> bool {
        self.watch.note(|| GeomRead::SharedSphereEllipse(curve));
        let Some(class) = self.facts.coincidence_class(GeomKey::Curve(curve)) else {
            return false;
        };
        #[cfg(feature = "work-span")]
        self.shared_sphere_span
            .read("shared sphere ellipse", class as u64);
        self.shared_sphere_ellipses.contains(&class)
    }

    /// Whether retained plane and quadric facts prove circle/ellipse membership.
    /// `false` is inconclusive. This reads proofs without arithmetic or mutation;
    /// callers consuming it as a decision must call `Decider::note_fact_decision`.
    pub fn has_conic_incidence(&self, curve: CurveId, point: PointId) -> bool {
        #[cfg(feature = "work-span")]
        self.conic_span
            .read("conic supports", u64::from(curve.index));
        self.watch.note(|| GeomRead::ConicSupports(curve));
        let mut plane = false;
        let mut quadric = false;
        for &surface in self.closed_conic_supports.get(&curve).into_iter().flatten() {
            if !self.facts.holds(
                FactKind::Incident,
                GeomKey::Point(point),
                GeomKey::Surface(surface),
            ) {
                continue;
            }
            match self.surface(surface) {
                Surface::Plane(_) => plane = true,
                Surface::Sphere(_)
                | Surface::Cylinder(_)
                | Surface::Cone(_)
                | Surface::EllipticCylinder(_) => quadric = true,
                _ => {}
            }
            // These positive-radius quadrics have no plane component. Their
            // restriction to a plane containing a full nondegenerate circle or
            // ellipse is a nonzero multiple of that conic's equation. A point
            // on both supports is therefore on the conic. A torus can cut the
            // same plane in two circles, so it is deliberately not a quadric.
            if plane && quadric {
                return true;
            }
        }
        false
    }

    /// Whether two points coincide. Facts first; a not-exact outcome carries
    /// a distance bound.
    pub fn same_point(&self, a: PointId, b: PointId, dec: &mut Decider) -> Outcome<Apart> {
        if self
            .facts
            .holds(FactKind::Coincident, GeomKey::Point(a), GeomKey::Point(b))
        {
            return fact_decision(dec);
        }
        let d = self.position(a).minus(&self.position(b));
        decide_zeroes([d.x, d.y, d.z], dec, |bounds, _| {
            Ok(math::sqrt_upper(&sum_squares(bounds)))
        })
    }

    /// Whether two surfaces define the same point set. Facts and rational
    /// arithmetic retain their fast paths; algebraic comparisons require proofs.
    pub fn same_surface(&self, a: SurfaceId, b: SurfaceId, dec: &mut Decider) -> Outcome<Apart> {
        if self.facts.holds(
            FactKind::Coincident,
            GeomKey::Surface(a),
            GeomKey::Surface(b),
        ) {
            return fact_decision(dec);
        }
        let known = |kind, dec: &mut Decider| {
            let holds = self
                .facts
                .holds(kind, GeomKey::Surface(a), GeomKey::Surface(b));
            if holds {
                dec.note_fact_decision();
            }
            holds
        };
        let zero =
            |value: Real, dec: &mut Decider| math::sign(&value, dec).map(|s| s == Sign::Zero);
        let equal = (|| -> Result<bool, Refusal> {
            Ok(match (self.surface(a), self.surface(b)) {
                // One definition is one surface. Of two, nothing is claimed: a
                // given surface may be any other in different numbers.
                (first @ Surface::Charted(_), second) | (first, second @ Surface::Charted(_)) => {
                    if !first.same_definition(second) {
                        return Err(Refusal::new(
                            "shapes.parametric-query",
                            "whether a given surface is the same as another is not decided exactly",
                        ));
                    }
                    true
                }
                (Surface::Plane(a), Surface::Plane(b)) => {
                    (known(FactKind::Parallel, dec)
                        || zero(a.normal.cross(&b.normal).norm_squared(), dec)?)
                        && zero(b.origin.minus(&a.origin).dot(&a.normal), dec)?
                }
                (Surface::Cylinder(a), Surface::Cylinder(b)) => {
                    zero(&a.radius_sq - &b.radius_sq, dec)?
                        && (known(FactKind::Coaxial, dec)
                            || (zero(a.axis.cross(&b.axis).norm_squared(), dec)?
                                && zero(
                                    b.origin.minus(&a.origin).cross(&a.axis).norm_squared(),
                                    dec,
                                )?))
                }
                (Surface::Cone(a), Surface::Cone(b)) => {
                    zero(a.apex.minus(&b.apex).norm_squared(), dec)?
                        && zero(&a.slope - &b.slope, dec)?
                        && (known(FactKind::Parallel, dec)
                            || zero(a.axis.cross(&b.axis).norm_squared(), dec)?)
                        && math::sign(&a.axis.dot(&b.axis), dec)? == Sign::Positive
                }
                (Surface::Sphere(a), Surface::Sphere(b)) => {
                    (known(FactKind::Concentric, dec)
                        || zero(a.center.minus(&b.center).norm_squared(), dec)?)
                        && zero(&a.radius - &b.radius, dec)?
                }
                (Surface::Torus(a), Surface::Torus(b)) => {
                    (known(FactKind::Concentric, dec)
                        || zero(a.center.minus(&b.center).norm_squared(), dec)?)
                        && zero(&a.major - &b.major, dec)?
                        && zero(&a.minor - &b.minor, dec)?
                        && (known(FactKind::Parallel, dec)
                            || zero(a.axis.cross(&b.axis).norm_squared(), dec)?)
                }
                (Surface::TorusSheet(a), Surface::TorusSheet(b)) => {
                    (known(FactKind::Concentric, dec)
                        || zero(a.center.minus(&b.center).norm_squared(), dec)?)
                        && zero(&a.major - &b.major, dec)?
                        && zero(&a.minor - &b.minor, dec)?
                        && (known(FactKind::Parallel, dec)
                            || zero(a.axis.cross(&b.axis).norm_squared(), dec)?)
                }
                (Surface::EllipticCylinder(_), Surface::EllipticCylinder(_)) => self
                    .implicit(a)
                    .ok_or_else(missing_equation)?
                    .equals(self.implicit(b).ok_or_else(missing_equation)?, dec)?,
                // The finite polynomial patch cannot equal a complete analytic
                // surface: that has no border, and a curved polynomial span
                // lies on no line, circle or ellipse.
                (Surface::BSpline(crate::SplineSupport::BezierExtrusion(_)), other)
                | (other, Surface::BSpline(crate::SplineSupport::BezierExtrusion(_)))
                    if !matches!(other, Surface::BSpline(_)) =>
                {
                    false
                }
                (
                    Surface::BSpline(crate::SplineSupport::BezierExtrusion(a)),
                    Surface::BSpline(crate::SplineSupport::BezierExtrusion(b)),
                ) => a.same_patch(b, dec)?,
                (Surface::BSpline(a), Surface::BSpline(b)) => {
                    dec.check_deadline()?;
                    if a.carrier().same_definition(b.carrier()) {
                        true
                    } else if let (Some(first), Some(second)) =
                        (corner_carrier(a), corner_carrier(b))
                        && (corner_outside(first, b.carrier())
                            || corner_outside(second, a.carrier()))
                    {
                        // One patch has a point the other cannot hold.
                        false
                    } else {
                        return Err(Refusal::new(
                            "shapes.parametric-query",
                            "unrelated spline supports need a certified equality solver",
                        ));
                    }
                }
                (Surface::BSpline(spline), Surface::Plane(plane))
                | (Surface::Plane(plane), Surface::BSpline(spline)) => {
                    if !spline.proves_off_plane(plane, dec)? {
                        return Err(Refusal::new(
                            "shapes.parametric-query",
                            "cross-kind spline support equality is not covered",
                        ));
                    }
                    false
                }
                (Surface::BSpline(crate::SplineSupport::RationalPatch(patch)), other)
                | (other, Surface::BSpline(crate::SplineSupport::RationalPatch(patch)))
                    if !matches!(other, Surface::BSpline(_)) =>
                {
                    // A corner of the patch is a point of it. One corner
                    // strictly off the other support separates the two.
                    let equation = other.implicit().ok_or_else(|| {
                        Refusal::new(
                            "shapes.parametric-query",
                            "cross-kind spline support equality is not covered",
                        )
                    })?;
                    let [nu, nv] = patch.carrier().control_count();
                    let controls = patch.carrier().controls();
                    let mut apart = false;
                    for corner in [0, nv - 1, (nu - 1) * nv, nu * nv - 1] {
                        let at = &controls[corner];
                        if !zero(
                            equation.eval_real(&[at.x.clone(), at.y.clone(), at.z.clone()]),
                            dec,
                        )? {
                            apart = true;
                            break;
                        }
                    }
                    if !apart {
                        return Err(Refusal::new(
                            "shapes.parametric-query",
                            "cross-kind spline support equality is not covered",
                        ));
                    }
                    false
                }
                (Surface::BSpline(_), _) | (_, Surface::BSpline(_)) => {
                    return Err(Refusal::new(
                        "shapes.parametric-query",
                        "cross-kind spline support equality is not covered",
                    ));
                }
                _ => false,
            })
        })();
        match equal {
            Ok(true) => Outcome::ProvenCoincident(Coincidence {
                proof: if self.surface(a).has_rational_definition()
                    && self.surface(b).has_rational_definition()
                {
                    ZeroProof::ExactArithmetic
                } else {
                    ZeroProof::Algebraic
                },
            }),
            Ok(false) => Outcome::Proven(Apart),
            Err(refusal) => Outcome::Refused(refusal),
        }
    }

    /// Sign of the dot product of two co-oriented surface normals at `at`.
    /// A not-exact outcome bounds the dot product itself, not a displacement.
    pub fn normals_agree(
        &self,
        a: SurfaceId,
        b: SurfaceId,
        at: PointId,
        dec: &mut Decider,
    ) -> Outcome<StrictSign> {
        let p = self.position(at);
        let first = match self.surface(a).normal_at(&p, dec) {
            Ok(normal) => normal,
            Err(refusal) => return Outcome::Refused(refusal),
        };
        let second = match self.surface(b).normal_at(&p, dec) {
            Ok(normal) => normal,
            Err(refusal) => return Outcome::Refused(refusal),
        };
        dec.sign(&first.dot(&second))
    }

    fn incident(&mut self, a: GeomKey, b: GeomKey) {
        self.facts.record(Fact {
            kind: FactKind::Incident,
            a,
            b,
            at: None,
            origin: FactOrigin::Construction("shapes.definition"),
        });
    }
}

fn missing_equation() -> Refusal {
    Refusal::new(
        "shapes.parametric-query",
        "this query needs a finite parametric solver rather than global equations",
    )
}

fn fact_decision<T>(dec: &mut Decider) -> Outcome<T> {
    dec.note_fact_decision();
    Outcome::ProvenCoincident(Coincidence {
        proof: ZeroProof::ConstructionFact,
    })
}

fn sum_squares(bounds: &[Rational]) -> Rational {
    bounds.iter().fold(Rational::zero(), |s, b| s + b * b)
}

#[cfg_attr(feature = "work-span", track_caller)]
fn decide_zeroes(
    values: impl IntoIterator<Item = Real>,
    dec: &mut Decider,
    distance_bound: impl FnOnce(&[Rational], &Decider) -> Result<Rational, Refusal>,
) -> Outcome<Apart> {
    // Keep equation indices: curve-distance bounds use different units
    // for different equations, even when a later equation is tested first.
    let mut pending = [None, None, None];
    let mut count = 0;
    for (i, value) in values.into_iter().enumerate() {
        pending[i] = Some(value);
        count = i + 1;
    }
    let mut order = [0, 1, 2];
    if let Some(i) = (0..count).find(|&i| {
        let value = pending[i].as_ref().unwrap();
        value.approx().sign().is_some()
            || value.as_rational().is_some_and(|r| r.sign() != Sign::Zero)
    }) {
        order.swap(0, i);
    } else {
        for value in pending.iter().take(count).flatten() {
            if value.as_rational().is_some() {
                continue;
            }
            let Some(width) = Rational::from_f64_exact(value.approx().width()) else {
                continue;
            };
            if width.sign() != Sign::Positive {
                continue;
            }
            match dec.enclose_sign(value, &width) {
                Ok(ball) if ball.sign().is_some() => {
                    // One nonzero coordinate or equation already proves separation.
                    return Outcome::Proven(Apart);
                }
                Err(r) if r.code == "numbers.deadline" => return Outcome::Refused(r),
                _ => {}
            }
        }
    }
    let mut bounds = std::array::from_fn::<_, 3, _>(|_| Rational::zero());
    let mut first_uncertain: Option<NotExact> = None;
    let mut coincidence = None;
    for i in order.into_iter().take(count) {
        let value = pending[i].take().unwrap();
        match dec.sign(&value) {
            Outcome::Proven(_) => return Outcome::Proven(Apart),
            Outcome::Refused(r) => return Outcome::Refused(r),
            Outcome::ProvenCoincident(c) => coincidence = Some(c),
            Outcome::NotExact(n) => {
                bounds[i] = n.bound.clone();
                if first_uncertain.is_none() {
                    first_uncertain = Some(n);
                }
            }
        }
    }
    if let Some(mut n) = first_uncertain {
        match distance_bound(&bounds[..count], dec) {
            Ok(bound) => {
                n.bound = bound;
                Outcome::NotExact(n)
            }
            Err(refusal) => Outcome::Refused(refusal),
        }
    } else {
        Outcome::ProvenCoincident(coincidence.expect("at least one equation"))
    }
}

#[cfg(test)]
mod contact_fact_tests {
    use super::*;
    use crate::{IntersectionCurve, Plane, Sphere};
    use catallax_numbers::BudgetPolicy;

    #[test]
    fn a_separated_coordinate_needs_no_second_sign_proof() {
        let rounded = Real::from(Rational::from_f64_exact(std::f64::consts::SQRT_2).unwrap());
        let root = Real::from_i64(2).sqrt();
        let coordinate = &root - &rounded;
        assert!(coordinate.approx().sign().is_none());
        let width = Rational::from_f64_exact(coordinate.approx().width()).unwrap();
        let (ball, proof) = catallax_numbers::with_operation_budget(1_000_000, || {
            Decider::default().enclose(&coordinate, &width).unwrap()
        });
        assert!(!proof.exhausted);
        assert!(ball.sign().is_some());
        let mut store = GeomStore::new();
        let a = store.add_point(PointDef::Explicit(Point3::new(
            root,
            Real::zero(),
            Real::zero(),
        )));
        let b = store.add_point(PointDef::Explicit(Point3::new(
            rounded,
            Real::zero(),
            Real::zero(),
        )));
        let (answer, work) = catallax_numbers::with_operation_budget(proof.used, || {
            store.same_point(a, b, &mut Decider::default())
        });
        assert!(matches!(answer, Outcome::Proven(Apart)), "{answer:?}");
        assert!(!work.exhausted);
        assert!(work.used <= proof.used);
    }

    fn fixture() -> (GeomStore, SurfaceId, CurveId, PointId) {
        let mut store = GeomStore::new();
        let mut dec = Decider::default();
        let sphere = store.add_surface(Surface::Sphere(
            Sphere::new(
                Point3::origin(),
                Real::one(),
                Vector3::new(Real::zero(), Real::zero(), Real::one()),
                Vector3::new(Real::one(), Real::zero(), Real::zero()),
                &mut dec,
            )
            .unwrap(),
        ));
        let plane = store.add_surface(Surface::Plane(
            Plane::new(
                Point3::origin(),
                Vector3::new(Real::zero(), Real::zero(), Real::one()),
                Vector3::new(Real::one(), Real::zero(), Real::zero()),
                &mut dec,
            )
            .unwrap(),
        ));
        // 1/3 + 2/3 = 1 proves this point is on the unit sphere.
        let third = Real::one() / Real::from_i64(3);
        let p = Point3::new(
            third.clone().sqrt(),
            (third * Real::from_i64(2)).sqrt(),
            Real::zero(),
        );
        assert!(
            dec.sign(&store.surface(sphere).value(&p).unwrap())
                .is_coincident()
        );
        let point = store.add_point(PointDef::Explicit(p));
        let curve = store.add_curve(Curve::Intersection(IntersectionCurve {
            surfaces: [sphere, plane],
            witness: point,
        }));
        (store, sphere, curve, point)
    }
    fn small() -> Decider {
        Decider::new(BudgetPolicy {
            max_precision_bits: 64,
            max_work: 8,
        })
    }
    #[test]
    fn retained_partial_support_regression() {
        let (mut store, sphere, curve, point) = fixture();
        assert!(
            !store
                .point_on_curve(curve, point, &mut small())
                .is_coincident()
        );
        store.record_fact(Fact {
            kind: FactKind::Incident,
            a: GeomKey::Point(point),
            b: GeomKey::Surface(sphere),
            at: None,
            origin: FactOrigin::Proof(ZeroProof::Algebraic),
        });
        let facts = store.facts().len();
        let mut dec = small();
        assert!(store.point_on_curve(curve, point, &mut dec).is_coincident());
        assert_eq!(
            store.facts().len(),
            facts,
            "a read-only decision must not append facts"
        );
        assert!(dec.stats().coincident_fact > 0);
    }
    #[test]
    fn one_support_fact_does_not_discharge_the_other_support() {
        let (mut store, sphere, curve, _) = fixture();
        let point = store.add_point(PointDef::Explicit(Point3::new(
            Real::zero(),
            Real::zero(),
            Real::one(),
        )));
        store.record_fact(Fact {
            kind: FactKind::Incident,
            a: GeomKey::Point(point),
            b: GeomKey::Surface(sphere),
            at: None,
            origin: FactOrigin::Proof(ZeroProof::ExactArithmetic),
        });
        assert!(matches!(
            store.point_on_curve(curve, point, &mut small()),
            Outcome::Proven(Apart)
        ));
        let (mut store, sphere, curve, point) = fixture();
        store.record_fact(Fact {
            kind: FactKind::Incident,
            a: GeomKey::Point(point),
            b: GeomKey::Surface(sphere),
            at: None,
            origin: FactOrigin::Proof(ZeroProof::Algebraic),
        });
        let mut zero = Decider::new(BudgetPolicy {
            max_precision_bits: 64,
            max_work: 0,
        });
        assert!(
            !store
                .point_on_curve(curve, point, &mut zero)
                .is_coincident()
        );
    }
    #[test]
    fn partial_support_keeps_the_unknown_equations_distance_units() {
        let mut store = GeomStore::new();
        let mut dec = Decider::default();
        let z = Real::one() / Real::from_i64(3);
        let point = Point3::new((Real::from_i64(49) - z.square()).sqrt(), Real::zero(), z);
        let sphere = store.add_surface(Surface::Sphere(
            Sphere::new(
                Point3::origin(),
                Real::from_i64(7),
                Vector3::new(Real::zero(), Real::zero(), Real::one()),
                Vector3::new(Real::one(), Real::zero(), Real::zero()),
                &mut dec,
            )
            .unwrap(),
        ));
        let plane = store.add_surface(Surface::Plane(
            Plane::new(
                Point3::origin(),
                Vector3::new(Real::zero(), Real::zero(), Real::one()),
                Vector3::new(Real::one(), Real::zero(), Real::zero()),
                &mut dec,
            )
            .unwrap(),
        ));
        assert!(
            dec.sign(&store.surface(sphere).value(&point).unwrap())
                .is_coincident()
        );
        let point = store.add_point(PointDef::Explicit(point));
        let witness = store.add_point(PointDef::Explicit(Point3::new(
            Real::from_i64(7),
            Real::zero(),
            Real::zero(),
        )));
        let curve = store.add_curve(Curve::Intersection(IntersectionCurve {
            surfaces: [sphere, plane],
            witness,
        }));
        store.record_fact(Fact {
            kind: FactKind::Incident,
            a: GeomKey::Point(point),
            b: GeomKey::Surface(sphere),
            at: None,
            origin: FactOrigin::Proof(ZeroProof::Algebraic),
        });
        let policy = BudgetPolicy {
            max_precision_bits: 64,
            max_work: 0,
        };
        let value = store.surface(plane).value(&store.position(point)).unwrap();
        let Outcome::NotExact(expected) = Decider::new(policy).sign(&value) else {
            panic!("zero budget retains the unresolved plane value");
        };
        let expected = store
            .surface(plane)
            .distance_bound(&expected.bound, &Decider::new(policy))
            .unwrap();
        let Outcome::NotExact(actual) =
            store.point_on_curve(curve, point, &mut Decider::new(policy))
        else {
            panic!("the unknown support remains unresolved");
        };
        assert_eq!(actual.bound, expected);
        assert!(actual.bound >= Rational::one() / Rational::from_i64(3));
    }
    #[test]
    fn closed_conic_retains_its_plane_and_quadric_incidence() {
        let mut store = GeomStore::new();
        let mut dec = Decider::default();
        let axis = Vector3::new(Real::zero(), Real::zero(), Real::one());
        let reference = Vector3::new(Real::one(), Real::zero(), Real::zero());
        let sphere = store.add_surface(Surface::Sphere(
            Sphere::new(
                Point3::new(Real::zero(), Real::zero(), Real::from_i64(3)),
                Real::from_i64(5),
                axis.clone(),
                reference.clone(),
                &mut dec,
            )
            .unwrap(),
        ));
        let plane = store.add_surface(Surface::Plane(
            Plane::new(Point3::origin(), axis.clone(), reference.clone(), &mut dec).unwrap(),
        ));
        let circle = store.add_curve(Curve::Circle(
            crate::Circle::new(
                Point3::origin(),
                axis,
                Real::from_i64(16),
                reference,
                &mut dec,
            )
            .unwrap(),
        ));
        let coordinate = Real::from_i64(2).sqrt() * Real::from_i64(2);
        let point = store.add_point(PointDef::Explicit(Point3::new(
            coordinate.clone(),
            coordinate,
            Real::zero(),
        )));
        // On z=0, the radius-5 sphere centred at z=3 cuts exactly x²+y²=16.
        for surface in [sphere, plane] {
            for subject in [GeomKey::Curve(circle), GeomKey::Point(point)] {
                store.record_fact(Fact {
                    kind: FactKind::Incident,
                    a: subject,
                    b: GeomKey::Surface(surface),
                    at: None,
                    origin: FactOrigin::Proof(ZeroProof::Algebraic),
                });
            }
        }
        let facts = store.facts().len();
        let mut budget = small();
        assert!(
            store
                .point_on_curve(circle, point, &mut budget)
                .is_coincident()
        );
        assert_eq!(store.facts().len(), facts);
        assert_eq!(budget.stats().coincident_fact, 1);
    }

    fn retain_section(
        store: &mut GeomStore,
        curve: CurveId,
        point: PointId,
        supports: [SurfaceId; 2],
    ) {
        for surface in supports {
            for subject in [GeomKey::Curve(curve), GeomKey::Point(point)] {
                store.record_fact(Fact {
                    kind: FactKind::Incident,
                    a: subject,
                    b: GeomKey::Surface(surface),
                    at: None,
                    origin: FactOrigin::Proof(ZeroProof::Algebraic),
                });
            }
        }
    }
    #[test]
    fn closed_conics_on_cylinders_and_cones_use_complete_support_proofs() {
        for kind in 0..3 {
            let mut store = GeomStore::new();
            let mut dec = Decider::default();
            let axis = Vector3::new(Real::zero(), Real::zero(), Real::one());
            let reference = Vector3::new(Real::one(), Real::zero(), Real::zero());
            let z = Real::from_i64(if kind == 1 { 2 } else { 0 });
            let center = Point3::new(Real::zero(), Real::zero(), z.clone());
            let support = store.add_surface(match kind {
                0 => Surface::Cylinder(
                    crate::Cylinder::new(
                        Point3::origin(),
                        axis.clone(),
                        Real::from_i64(2),
                        reference.clone(),
                        &mut dec,
                    )
                    .unwrap(),
                ),
                1 => Surface::Cone(
                    crate::Cone::new(
                        Point3::origin(),
                        axis.clone(),
                        Real::one(),
                        reference.clone(),
                        &mut dec,
                    )
                    .unwrap(),
                ),
                _ => Surface::EllipticCylinder(
                    crate::EllipticCylinder::new(
                        Point3::origin(),
                        axis.clone(),
                        reference.clone(),
                        Real::from_i64(4),
                        Real::one(),
                        &mut dec,
                    )
                    .unwrap(),
                ),
            });
            let plane = store.add_surface(Surface::Plane(
                Plane::new(center.clone(), axis.clone(), reference.clone(), &mut dec).unwrap(),
            ));
            let curve = store.add_curve(if kind == 2 {
                Curve::Ellipse(
                    crate::Ellipse::new(
                        center,
                        axis,
                        reference,
                        Real::from_i64(4),
                        Real::one(),
                        &mut dec,
                    )
                    .unwrap(),
                )
            } else {
                Curve::Circle(
                    crate::Circle::new(center, axis, Real::from_i64(4), reference, &mut dec)
                        .unwrap(),
                )
            });
            let x = Real::from_i64(2).sqrt();
            let y = if kind == 2 {
                Real::one() / x.clone()
            } else {
                x.clone()
            };
            let point = store.add_point(PointDef::Explicit(Point3::new(x, y, z)));
            retain_section(&mut store, curve, point, [support, plane]);
            let mut dec = small();
            assert!(store.point_on_curve(curve, point, &mut dec).is_coincident());
            assert_eq!(dec.stats().coincident_fact, 1);
        }
    }
    #[test]
    fn torus_and_plane_facts_do_not_select_one_of_two_circles() {
        let mut store = GeomStore::new();
        let mut dec = Decider::default();
        let axis = Vector3::new(Real::zero(), Real::zero(), Real::one());
        let reference = Vector3::new(Real::one(), Real::zero(), Real::zero());
        let torus = store.add_surface(Surface::Torus(
            crate::Torus::new(
                Point3::origin(),
                axis.clone(),
                Real::from_i64(3),
                Real::one(),
                reference.clone(),
                &mut dec,
            )
            .unwrap(),
        ));
        let plane = store.add_surface(Surface::Plane(
            Plane::new(Point3::origin(), axis.clone(), reference.clone(), &mut dec).unwrap(),
        ));
        let outer = store.add_curve(Curve::Circle(
            crate::Circle::new(
                Point3::origin(),
                axis,
                Real::from_i64(16),
                reference,
                &mut dec,
            )
            .unwrap(),
        ));
        let point = store.add_point(PointDef::Explicit(Point3::new(
            Real::from_i64(2),
            Real::zero(),
            Real::zero(),
        )));
        // The radius-2 point and radius-4 circle lie on the same torus and plane.
        retain_section(&mut store, outer, point, [torus, plane]);
        assert!(matches!(
            store.point_on_curve(outer, point, &mut small()),
            Outcome::Proven(Apart)
        ));
    }
    #[test]
    fn a_conic_support_index_forks_with_its_geometry_store() {
        let mut store = GeomStore::new();
        let mut dec = Decider::default();
        let axis = Vector3::new(Real::zero(), Real::zero(), Real::one());
        let reference = Vector3::new(Real::one(), Real::zero(), Real::zero());
        let cylinder = store.add_surface(Surface::Cylinder(
            crate::Cylinder::new(
                Point3::origin(),
                axis.clone(),
                Real::from_i64(2),
                reference.clone(),
                &mut dec,
            )
            .unwrap(),
        ));
        let plane = store.add_surface(Surface::Plane(
            Plane::new(Point3::origin(), axis.clone(), reference.clone(), &mut dec).unwrap(),
        ));
        let circle = store.add_curve(Curve::Circle(
            crate::Circle::new(
                Point3::origin(),
                axis,
                Real::from_i64(4),
                reference,
                &mut dec,
            )
            .unwrap(),
        ));
        store.record_fact(Fact {
            kind: FactKind::Incident,
            a: GeomKey::Curve(circle),
            b: GeomKey::Surface(cylinder),
            at: None,
            origin: FactOrigin::Construction("test.section"),
        });
        let mut fork = store.clone();
        fork.record_fact(Fact {
            kind: FactKind::Incident,
            a: GeomKey::Curve(circle),
            b: GeomKey::Surface(plane),
            at: None,
            origin: FactOrigin::Construction("test.section"),
        });
        assert!(!store.closed_conic_supports[&circle].contains(&plane));
        assert!(fork.closed_conic_supports[&circle].contains(&plane));
    }
}

#[cfg(all(test, feature = "work-span"))]
mod span_tests {
    use super::Arena;
    use catallax_numbers::{
        Decider,
        work_span::{parallel, with_work_span_on_this_thread},
    };

    // A copy of an arena shares the entries appended before the copy and
    // nothing appended after it, so two copies' appends at the same index
    // never wait for each other, while an inherited entry still does.
    #[test]
    fn arena_copies_share_history_but_not_later_appends() {
        let ((), work) = catallax_numbers::with_operation_budget(1_000, || {
            let ((), report) = with_work_span_on_this_thread(|| {
                let mut dec = Decider::default();
                let mut original: Arena<u32> = Arena::new();
                dec.charge_work(7).unwrap();
                let inherited = original.push(0);
                let mut copy = original.clone();
                let tasks = parallel("copies");
                let first = {
                    let _task = tasks.task();
                    dec.charge_work(10).unwrap();
                    original.push(1)
                };
                {
                    let _task = tasks.task();
                    let second = copy.push(2);
                    assert_eq!(first, second);
                    assert_eq!(*copy.get(second), 2);
                    assert_eq!(*copy.get(inherited), 0);
                    dec.charge_work(5).unwrap();
                }
            });
            // Each charge also pays one checkpoint unit: 8, then
            // max(11, 6). The copy's read of its own index 1 does not wait
            // for the original's append at index 1. Only the feature-level
            // model runs this loop's tasks in turn.
            let spans: Vec<_> = report.spans.iter().map(|row| row.span).collect();
            assert_eq!(spans, [25, 19, 19, 19, 19]);
        });
        assert_eq!(work.used, 25);
    }
}

#[cfg(test)]
mod journal_tests {
    use super::*;
    use crate::{IntersectionCurve, Meet, Plane};

    fn axis(x: i64, y: i64, z: i64) -> Vector3 {
        Vector3::new(Real::from_i64(x), Real::from_i64(y), Real::from_i64(z))
    }

    fn at(x: i64) -> PointDef {
        PointDef::Explicit(Point3::new(Real::from_i64(x), Real::zero(), Real::zero()))
    }

    // The plane z = 0 or the plane x = 0.
    fn plane(flat: bool) -> Surface {
        let mut dec = Decider::default();
        let (normal, along) = if flat {
            (axis(0, 0, 1), axis(1, 0, 0))
        } else {
            (axis(1, 0, 0), axis(0, 1, 0))
        };
        Surface::Plane(Plane::new(Point3::origin(), normal, along, &mut dec).unwrap())
    }

    // A piece of work that adds one of everything and ties new to old: a
    // surface, a point, the curve where an old surface meets the new one, a
    // point defined on that curve, and a fact between a new and an old point.
    fn work(
        store: &mut GeomStore,
        surface: SurfaceId,
        point: PointId,
    ) -> (SurfaceId, CurveId, PointId) {
        let upright = store.add_surface(plane(false));
        let witness = store.add_point(at(7));
        let curve = store.add_curve(Curve::Intersection(IntersectionCurve {
            surfaces: [surface, upright],
            witness,
        }));
        let meet = store.add_point(PointDef::Meet(Meet {
            of: MeetOf::CurveSurface(curve, surface),
            position: Position::Closed(Point3::origin()),
        }));
        store.record_fact(Fact {
            kind: FactKind::Coincident,
            a: GeomKey::Point(meet),
            b: GeomKey::Point(point),
            at: Some(GeomKey::Curve(curve)),
            origin: FactOrigin::Construction("test"),
        });
        (upright, curve, meet)
    }

    #[test]
    fn a_journal_replays_onto_a_store_that_has_grown() {
        let mut original = GeomStore::new();
        let surface = original.add_surface(plane(true));
        let point = original.add_point(at(1));

        let mut copy = original.clone();
        copy.journal_begin();
        let made = work(&mut copy, surface, point);
        let journal = copy.journal_end();
        assert!(!journal.is_empty());

        // The original gains a surface and two points before the replay.
        original.add_surface(plane(false));
        original.add_point(at(2));
        original.add_point(at(3));

        let mut direct = original.clone();
        let expected = work(&mut direct, surface, point);

        let remap = original.replay(&journal);
        assert_eq!(
            (
                remap.surface(made.0),
                remap.curve(made.1),
                remap.point(made.2)
            ),
            expected
        );
        assert_ne!(made, expected, "the handles had to move");
        // Old handles stay where they were.
        assert_eq!(
            (remap.surface(surface), remap.point(point)),
            (surface, point)
        );
        assert!(original.facts().holds(
            FactKind::Coincident,
            GeomKey::Point(expected.2),
            GeomKey::Point(point)
        ));
        assert_eq!(format!("{original:?}"), format!("{direct:?}"));
    }

    #[test]
    fn a_journal_replayed_at_once_moves_nothing() {
        let mut original = GeomStore::new();
        let surface = original.add_surface(plane(true));
        let point = original.add_point(at(1));
        let mut direct = original.clone();
        let expected = work(&mut direct, surface, point);

        let mut copy = original.clone();
        copy.journal_begin();
        let made = work(&mut copy, surface, point);
        let journal = copy.journal_end();
        let remap = original.replay(&journal);
        assert_eq!(made, expected);
        assert_eq!(remap.point(made.2), made.2);
        assert_eq!(format!("{original:?}"), format!("{direct:?}"));
        // A copy that kept a journal is the store its work made.
        assert_eq!(format!("{copy:?}"), format!("{direct:?}"));
    }

    fn incident(a: GeomKey, b: GeomKey) -> Fact<GeomKey> {
        Fact {
            kind: FactKind::Incident,
            a,
            b,
            at: None,
            origin: FactOrigin::Construction("test"),
        }
    }

    // What `work` asked a watched copy of `base`.
    fn asked(base: &GeomStore, work: impl FnOnce(&mut GeomStore)) -> GeomReads {
        let mut copy = base.clone();
        copy.watch();
        work(&mut copy);
        copy.watched()
    }

    #[test]
    fn a_store_that_grew_elsewhere_answers_what_was_read_the_same() {
        let mut base = GeomStore::new();
        let surface = base.add_surface(plane(true));
        let point = base.add_point(at(1));
        let other = base.add_point(at(2));
        base.record_fact(incident(GeomKey::Point(point), GeomKey::Surface(surface)));

        // The work asks about old objects, adds its own and asks about those.
        let reads = asked(&base, |store| {
            let on = |store: &GeomStore, point| {
                store.facts().holds(
                    FactKind::Incident,
                    GeomKey::Point(point),
                    GeomKey::Surface(surface),
                )
            };
            assert!(on(store, point));
            work(store, surface, point);
            let made = store.add_point(at(8));
            assert!(!on(store, made));
            store.record_fact(incident(GeomKey::Point(made), GeomKey::Surface(surface)));
            assert!(on(store, made));
        });
        assert!(base.unchanged_where_read(&base, &reads));

        // Other work added a point of its own and put it on the surface, and
        // found the second old point on the surface too. The work asked about
        // neither.
        let mut grown = base.clone();
        let theirs = grown.add_point(at(9));
        grown.record_fact(incident(GeomKey::Point(theirs), GeomKey::Surface(surface)));
        grown.record_fact(incident(GeomKey::Point(other), GeomKey::Surface(surface)));
        assert!(grown.unchanged_where_read(&base, &reads));
    }

    #[test]
    fn a_fact_a_count_or_a_support_the_work_read_is_checked() {
        let mut dec = Decider::default();
        let mut base = GeomStore::new();
        let surface = base.add_surface(plane(true));
        let point = base.add_point(at(1));
        let circle = base.add_curve(Curve::Circle(
            crate::Circle::new(
                Point3::origin(),
                axis(0, 0, 1),
                Real::from_i64(4),
                axis(1, 0, 0),
                &mut dec,
            )
            .unwrap(),
        ));

        // The work found the point on no surface. Other work then proved it
        // is on one: here the work would have skipped a proof.
        let reads = asked(&base, |store| {
            assert!(!store.facts().holds(
                FactKind::Incident,
                GeomKey::Point(point),
                GeomKey::Surface(surface)
            ));
        });
        let mut grown = base.clone();
        grown.record_fact(incident(GeomKey::Point(point), GeomKey::Surface(surface)));
        assert!(!grown.unchanged_where_read(&base, &reads));

        // The work counted the points.
        let reads = asked(&base, |store| {
            assert_eq!(store.point_count(), 1);
        });
        let mut grown = base.clone();
        grown.add_surface(plane(false));
        assert!(grown.unchanged_where_read(&base, &reads));
        grown.add_point(at(9));
        assert!(!grown.unchanged_where_read(&base, &reads));

        // The work asked which surfaces the circle is known to lie on.
        let reads = asked(&base, |store| {
            assert!(!store.has_conic_incidence(circle, point));
        });
        let mut grown = base.clone();
        grown.record_fact(incident(GeomKey::Curve(circle), GeomKey::Surface(surface)));
        assert!(!grown.unchanged_where_read(&base, &reads));
    }
}
