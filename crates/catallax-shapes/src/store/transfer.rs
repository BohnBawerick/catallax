use super::*;
use catallax_numbers::transfer::{Codec, Reader, Registry, Writer};

impl Codec for GeomStore {
    fn write(&self, writer: &mut Writer<'_>) -> Result<(), Refusal> {
        self.surfaces.write(writer)?;
        self.curves.write(writer)?;
        self.points.write(writer)?;
        self.facts.write(writer)?;
        self.implicits.write(writer)?;
        self.curve_equations.write(writer)?;
        self.approximate_points.write(writer)?;
        self.closed_conic_supports.write(writer)?;
        self.shared_sphere_ellipses.write(writer)
    }

    fn read(reader: &mut Reader<'_>) -> Result<Self, Refusal> {
        let surfaces: Arena<Surface> = Codec::read(reader)?;
        let curves: Arena<Curve> = Codec::read(reader)?;
        let forms = FormCells {
            curves: curves.values.iter().map(|_| CurveCell::default()).collect(),
            surfaces: surfaces
                .values
                .iter()
                .map(|_| SurfaceCell::default())
                .collect(),
        };
        Ok(Self {
            forms,
            surfaces,
            curves,
            points: Codec::read(reader)?,
            facts: Codec::read(reader)?,
            implicits: Codec::read(reader)?,
            curve_equations: Codec::read(reader)?,
            approximate_points: Codec::read(reader)?,
            closed_conic_supports: Codec::read(reader)?,
            shared_sphere_ellipses: Codec::read(reader)?,
            ..Self::default()
        })
    }

    fn register(registry: &mut Registry) {
        registry.add::<Arena<Surface>>();
        registry.add::<Arena<Curve>>();
        registry.add::<Arena<PointDef>>();
        registry.add::<FactBook<GeomKey>>();
        registry.add::<Vector<Option<RealPoly>>>();
        registry.add::<EquationCells>();
        registry.add::<Vector<[f64; 3]>>();
        registry.add::<OrdMap<CurveId, OrdSet<SurfaceId>>>();
        registry.add::<OrdSet<usize>>();
    }
}

impl<T: 'static> Codec for Handle<T> {
    fn write(&self, writer: &mut Writer) -> Result<(), Refusal> {
        self.index.write(writer)
    }
    fn read(reader: &mut Reader<'_>) -> Result<Self, Refusal> {
        let index = u32::read(reader)?;
        reader.handle::<T>(index);
        Ok(Self {
            index,
            _kind: PhantomData,
        })
    }
}

impl<T: Codec + Clone> Codec for Arena<T> {
    fn write(&self, writer: &mut Writer) -> Result<(), Refusal> {
        self.values.write(writer)
    }
    fn read(reader: &mut Reader<'_>) -> Result<Self, Refusal> {
        let mut arena = Self::new();
        for value in Vector::<T>::read(reader)? {
            arena.push(value);
        }
        reader.arena::<T>(arena.len())?;
        Ok(arena)
    }
    fn register(registry: &mut Registry) {
        registry.add::<T>();
    }
}
