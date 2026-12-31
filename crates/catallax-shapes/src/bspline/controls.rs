//! The exact control points of a spline.

use std::sync::OnceLock;

use catallax_numbers::transfer::{Codec, Reader, Registry, Writer};
use catallax_numbers::{Rational, Real, Refusal, ShortRational};

use crate::Point3;
use crate::spline_tools::RationalPoint;

/// The control points of a spline. The numbers a file states are short: they are held
/// side by side, and made into points where exact work asks for them. A large net of a
/// file that is only drawn would otherwise hold a whole expression for each number.
pub(super) struct Controls {
    stated: Option<Stated>,
    points: OnceLock<Vec<Point3>>,
}

struct Stated {
    numbers: Vec<[Stored; 3]>,
    /// The few numbers that are not short.
    long: Vec<Real>,
}

#[derive(Clone, Copy)]
enum Stored {
    Short(ShortRational),
    Long(u32),
}
const _: () = assert!(size_of::<Stored>() == 16);

impl Stated {
    fn real(&self, number: Stored) -> Real {
        match number {
            Stored::Short(short) => Real::from_rational(short.value()),
            Stored::Long(at) => self.long[at as usize].clone(),
        }
    }
}

impl From<Vec<Point3>> for Controls {
    fn from(points: Vec<Point3>) -> Self {
        Self {
            stated: None,
            points: points.into(),
        }
    }
}

impl Controls {
    /// The points a file states.
    pub(super) fn stated(points: &[RationalPoint]) -> Self {
        let mut long = Vec::new();
        let numbers = points
            .iter()
            .map(|point| {
                point.each_ref().map(|value| {
                    ShortRational::of(value).map_or_else(
                        || {
                            long.push(Real::from_rational(value.clone()));
                            Stored::Long(u32::try_from(long.len() - 1).expect("a net in memory"))
                        },
                        Stored::Short,
                    )
                })
            })
            .collect();
        Self {
            stated: Some(Stated { numbers, long }),
            points: OnceLock::new(),
        }
    }

    pub(super) fn len(&self) -> usize {
        match &self.stated {
            Some(stated) => stated.numbers.len(),
            None => self.points().len(),
        }
    }

    pub(super) fn points(&self) -> &[Point3] {
        self.points.get_or_init(|| {
            let stated = self.stated.as_ref().expect("points or stated numbers");
            // A memo on a shared spline: its fill is not counted.
            catallax_numbers::uncounted_memo(|| {
                stated
                    .numbers
                    .iter()
                    .map(|point| {
                        let [x, y, z] = point.map(|number| stated.real(number));
                        Point3::new(x, y, z)
                    })
                    .collect()
            })
        })
    }

    /// The coordinates of one point as they are held, without making the points.
    pub(super) fn numbers(&self, at: usize) -> [ControlNumber<'_>; 3] {
        match &self.stated {
            Some(stated) => stated.numbers[at].map(|number| match number {
                Stored::Short(short) => ControlNumber::Short(short),
                Stored::Long(at) => ControlNumber::Real(&stated.long[at as usize]),
            }),
            None => {
                let point = &self.points()[at];
                [&point.x, &point.y, &point.z].map(ControlNumber::Real)
            }
        }
    }
}

/// One coordinate of a control point, for a reader who does not keep it.
#[derive(Clone, Copy)]
pub(crate) enum ControlNumber<'a> {
    Short(ShortRational),
    Real(&'a Real),
}

impl ControlNumber<'_> {
    /// Its value, where it is rational as it is written.
    pub(crate) fn as_rational(&self) -> Option<Rational> {
        match self {
            Self::Short(short) => Some(short.value()),
            Self::Real(value) => value.as_rational(),
        }
    }
}

// Whether the points have been made is no part of the spline.
impl std::fmt::Debug for Controls {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.points().fmt(f)
    }
}

impl Codec for Controls {
    fn write(&self, writer: &mut Writer<'_>) -> Result<(), Refusal> {
        writer.charge(self.len())?;
        self.len().write(writer)?;
        self.points()
            .iter()
            .try_for_each(|point| point.write(writer))
    }
    fn read(reader: &mut Reader<'_>) -> Result<Self, Refusal> {
        Ok(Vec::<Point3>::read(reader)?.into())
    }
    fn register(registry: &mut Registry) {
        registry.add::<Vec<Point3>>();
    }
}
