//! Immutable definitions with eager hardware bounds and demand-evaluated construction metadata.

use crate::{
    Algebraic, Ball, Decider, Integer, Interval, IsolatedRoot, Rational, Refusal,
    transfer::{Codec, Reader, Writer},
};
use num_traits::ToPrimitive;
use std::{
    borrow::Cow,
    collections::HashMap,
    num::NonZeroU64,
    sync::{Arc, LazyLock, OnceLock},
};

/// Exact real expression. Cloning shares its immutable definition and caches.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
#[transfer(value)]
pub struct Real {
    pub(crate) node: Arc<Node>,
}
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub(crate) enum Expr {
    // A binary node holds two child pointers, not space for a number leaf.
    Rational(Leaf),
    Algebraic(Box<Algebraic>),
    Coordinate(Arc<IsolatedRoot>, usize),
    Add(Real, Real),
    Sub(Real, Real),
    Mul(Real, Real),
    Div(Real, Real),
    Neg(Real),
    Sqrt(Real),
    Square(Real),
    Pow(Real, u32),
}
const _: () = assert!(size_of::<Expr>() == 24);

/// An exact rational as an expression holds it. The numbers of a file are short: such a
/// one takes no room of its own, and is made whole where exact work asks for it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum Leaf {
    Short(ShortRational),
    Long(Box<Rational>),
}

/// A rational whose numerator and denominator fit a machine word each, as nearly every
/// number of a file does.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ShortRational {
    numerator: i64,
    denominator: NonZeroU64,
}

impl ShortRational {
    /// The same number, where it fits.
    pub fn of(value: &Rational) -> Option<Self> {
        Some(Self {
            numerator: value.n.0.to_i64()?,
            denominator: value.d.0.to_u64().and_then(NonZeroU64::new)?,
        })
    }

    /// The number whole.
    pub fn value(self) -> Rational {
        Rational {
            n: Integer(self.numerator.into()),
            d: Integer(self.denominator.get().into()),
        }
    }

    /// The double nearest to it.
    #[expect(clippy::cast_precision_loss, reason = "both parts are exact doubles")]
    pub fn to_f64_nearest(self) -> f64 {
        const EXACT: u64 = 1 << f64::MANTISSA_DIGITS;
        let (n, d) = (self.numerator, self.denominator.get());
        if n.unsigned_abs() <= EXACT && d <= EXACT {
            // The quotient of two exact doubles is rounded once.
            n as f64 / d as f64
        } else {
            self.value().to_f64_nearest()
        }
    }
}

impl Leaf {
    fn new(value: Rational) -> Self {
        match ShortRational::of(&value) {
            Some(short) => Self::Short(short),
            None => Self::Long(Box::new(value)),
        }
    }

    pub(crate) fn value(&self) -> Cow<'_, Rational> {
        match self {
            Self::Short(short) => Cow::Owned(short.value()),
            Self::Long(value) => Cow::Borrowed(value),
        }
    }

    pub(crate) fn to_f64_nearest(&self) -> f64 {
        match self {
            Self::Short(short) => short.to_f64_nearest(),
            Self::Long(value) => value.to_f64_nearest(),
        }
    }
}

impl Codec for Leaf {
    const VALUE: bool = true;
    fn write(&self, writer: &mut Writer) -> Result<(), Refusal> {
        self.value().write(writer)
    }
    fn read(reader: &mut Reader<'_>) -> Result<Self, Refusal> {
        Rational::read(reader).map(Self::new)
    }
}

#[derive(catallax_numbers::Transfer)]
#[transfer(value)]
pub(crate) struct Node {
    pub expr: Expr,
    pub approx: Interval,
    // Most nodes in a subdivided spline net are never asked for either
    // memo. Keep their exact definitions, not inline space for two results.
    coarse: OnceLock<Option<Box<Ball>>>,
    rational: OnceLock<Option<Box<Rational>>>,
    pub fast_defined: bool,
    // Construction metadata for routing an optional proof method: bit 0 means
    // an algebraic leaf outside the native quadratic/quartic routes; bit 1
    // means a pinned system coordinate; bit 2 means original-equation provenance;
    // bit 3 permits a rational joint-system consequence before refinement.
    // This only selects a method: the provenance itself must prove the identity.
    pub identity_atoms: u8,
    rational_possible: bool,
    // Run-ahead bookkeeping (`ahead.rs`): the fork count when this node was
    // made. It is not part of the definition, and no decision reads it.
    #[transfer(skip)]
    pub(crate) epoch: u64,
}

impl Node {
    fn new(
        expr: Expr,
        approx: Interval,
        fast_defined: bool,
        frozen: Option<(Option<Rational>, Option<Ball>)>,
    ) -> Self {
        let (identity_atoms, rational_possible) = match &expr {
            Expr::Algebraic(a) => (
                u8::from(matches!(&a.repr,
                    crate::algebraic::AlgebraicRepr::Root(root)
                        if root.polynomial.degree().is_some_and(|degree| degree == 3 || degree > 4))),
                frozen
                    .as_ref()
                    .is_some_and(|(rational, _)| rational.is_some()),
            ),
            Expr::Coordinate(root, _) => (
                2 | if root.original_equations.is_some() {
                    4
                } else {
                    0
                },
                false,
            ),
            Expr::Sqrt(a) => (a.node.identity_atoms, false),
            Expr::Neg(a) | Expr::Square(a) | Expr::Pow(a, _) => {
                (a.node.identity_atoms, a.node.rational_possible)
            }
            Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) | Expr::Div(a, b) => (
                a.node.identity_atoms | b.node.identity_atoms,
                a.node.rational_possible && b.node.rational_possible,
            ),
            Expr::Rational(_) => (0, true),
        };
        let (rational, coarse) = match frozen {
            Some((rational, coarse)) => (
                OnceLock::from(rational.map(Box::new)),
                OnceLock::from(coarse.map(Box::new)),
            ),
            None => (OnceLock::new(), OnceLock::new()),
        };
        Self {
            expr,
            approx,
            coarse,
            rational,
            fast_defined,
            identity_atoms,
            rational_possible,
            epoch: crate::ahead::epoch(),
        }
    }

    fn rational_ready(&self) -> bool {
        !self.rational_possible
            || matches!(&self.expr, Expr::Rational(_))
            || self.rational.get().is_some()
    }

    fn is_rational(&self) -> bool {
        matches!(&self.expr, Expr::Rational(_)) || self.rational_value().is_some()
    }

    fn rational_value(&self) -> Option<&Rational> {
        if !self.rational_possible {
            return None;
        }
        if let Expr::Rational(leaf) = &self.expr {
            return match leaf {
                Leaf::Long(value) => Some(value),
                Leaf::Short(..) => self
                    .rational
                    .get_or_init(|| Some(Box::new(leaf.value().into_owned())))
                    .as_deref(),
            };
        }
        self.rational
            .get()
            .expect("rational metadata dependencies must be initialized")
            .as_deref()
    }

    fn coarse_value(&self) -> Option<&Ball> {
        self.coarse
            .get()
            .expect("coarse metadata dependencies must be initialized")
            .as_deref()
    }

    fn rational_ref(&self) -> Option<&Rational> {
        CacheTask::Rational(self).ensure();
        self.rational_value()
    }

    pub(crate) fn coarse_ref(&self) -> Option<&Ball> {
        CacheTask::Coarse(self).ensure();
        self.coarse_value()
    }

    fn calculate_rational(&self) -> Option<Rational> {
        match &self.expr {
            Expr::Add(a, b) => a
                .node
                .rational_value()
                .and_then(|a| b.node.rational_value().map(|b| a + b)),
            Expr::Sub(a, b) => a
                .node
                .rational_value()
                .and_then(|a| b.node.rational_value().map(|b| a - b)),
            Expr::Mul(a, b) => a
                .node
                .rational_value()
                .and_then(|a| b.node.rational_value().map(|b| a * b)),
            Expr::Div(a, b) => a
                .node
                .rational_value()
                .and_then(|a| b.node.rational_value().and_then(|b| a.checked_div(b))),
            Expr::Neg(a) => a.node.rational_value().map(|a| -a),
            Expr::Square(a) => a.node.rational_value().map(|a| a * a),
            Expr::Pow(a, exp) => a.node.rational_value().map(|a| {
                let mut value = Rational::one();
                let mut n = *exp;
                if n != 0 {
                    let mut a = a.clone();
                    while n != 0 {
                        if n & 1 != 0 {
                            value = &value * &a;
                        }
                        n >>= 1;
                        if n != 0 {
                            a = &a * &a;
                        }
                    }
                }
                value
            }),
            Expr::Rational(_) | Expr::Algebraic(_) | Expr::Coordinate(..) | Expr::Sqrt(_) => {
                unreachable!("leaf and nonrational metadata is already available")
            }
        }
    }

    fn budgeted_operand<'a>(
        &'a self,
        values: &'a HashMap<*const Node, Option<Rational>>,
    ) -> Option<Option<&'a Rational>> {
        if !self.rational_possible {
            return Some(None);
        }
        match &self.expr {
            Expr::Rational(_) | Expr::Algebraic(_) => Some(self.rational_value()),
            _ => values.get(&std::ptr::from_ref(self)).map(Option::as_ref),
        }
    }

    fn budgeted_dependency<'a>(
        &'a self,
        values: &HashMap<*const Node, Option<Rational>>,
    ) -> Option<&'a Node> {
        let (first, second) = match &self.expr {
            Expr::Neg(a) | Expr::Square(a) | Expr::Pow(a, _) => (a, None),
            Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) | Expr::Div(a, b) => (a, Some(b)),
            _ => return None,
        };
        match first.node.budgeted_operand(values) {
            None => Some(&first.node),
            Some(None) => None,
            Some(Some(_)) => {
                let second = second?;
                second
                    .node
                    .budgeted_operand(values)
                    .is_none()
                    .then_some(&second.node)
            }
        }
    }

    fn calculate_rational_budgeted(
        &self,
        values: &HashMap<*const Node, Option<Rational>>,
        dec: &mut Decider,
    ) -> Result<Option<Rational>, Refusal> {
        fn operand<'a>(
            operand: &'a Real,
            values: &'a HashMap<*const Node, Option<Rational>>,
        ) -> Option<&'a Rational> {
            operand
                .node
                .budgeted_operand(values)
                .expect("charged dependency is ready")
        }
        fn binary<'a>(
            a: &'a Real,
            b: &'a Real,
            values: &'a HashMap<*const Node, Option<Rational>>,
        ) -> Option<(&'a Rational, &'a Rational)> {
            Some((operand(a, values)?, operand(b, values)?))
        }
        Ok(match &self.expr {
            Expr::Add(a, b) => binary(a, b, values)
                .map(|(a, b)| dec.exact_add(a, b))
                .transpose()?,
            Expr::Sub(a, b) => binary(a, b, values)
                .map(|(a, b)| dec.exact_sub(a, b))
                .transpose()?,
            Expr::Mul(a, b) => binary(a, b, values)
                .map(|(a, b)| dec.exact_mul(a, b))
                .transpose()?,
            Expr::Div(a, b) => binary(a, b, values)
                .filter(|(_, b)| !b.is_zero())
                .map(|(a, b)| dec.exact_div(a, b))
                .transpose()?,
            Expr::Neg(a) => {
                let Some(value) = operand(a, values) else {
                    return Ok(None);
                };
                dec.reserve_rational_copy(value)?;
                Some(-value)
            }

            Expr::Square(a) => operand(a, values)
                .map(|a| dec.exact_mul(a, a))
                .transpose()?,
            Expr::Pow(a, exponent) => {
                let Some(factor) = operand(a, values) else {
                    return Ok(None);
                };
                let mut factor = Cow::Borrowed(factor);
                let mut value = Rational::one();
                let mut n = *exponent;
                while n != 0 {
                    if n & 1 != 0 {
                        value = dec.exact_mul(&value, &factor)?;
                    }
                    n >>= 1;
                    if n != 0 {
                        factor = Cow::Owned(dec.exact_mul(&factor, &factor)?);
                    }
                }
                Some(value)
            }
            _ => unreachable!("leaf and nonrational metadata is already available"),
        })
    }

    fn calculate_coarse(&self) -> Option<Ball> {
        if let Expr::Rational(leaf) = &self.expr {
            return Some(Ball::from_rational(&leaf.value(), 1));
        }
        if let Some(rational) = self.rational_value() {
            return Some(Ball::from_rational(rational, 1));
        }
        let coarse = match &self.expr {
            Expr::Add(a, b) => a
                .node
                .coarse_value()
                .and_then(|a| b.node.coarse_value().map(|b| a + b)),
            Expr::Sub(a, b) => a
                .node
                .coarse_value()
                .and_then(|a| b.node.coarse_value().map(|b| a - b)),
            Expr::Mul(a, b) => a
                .node
                .coarse_value()
                .and_then(|a| b.node.coarse_value().map(|b| a * b)),
            Expr::Div(a, b) => a
                .node
                .coarse_value()
                .and_then(|a| b.node.coarse_value().and_then(|b| a.checked_div(b))),
            Expr::Neg(a) => a.node.coarse_value().map(|a| -a),
            Expr::Sqrt(a) => a.node.coarse_value().and_then(Ball::sqrt),
            Expr::Square(a) => a.node.coarse_value().map(Ball::square),
            Expr::Pow(a, exp) => a.node.coarse_value().map(|a| a.pow_u32(*exp)),
            Expr::Rational(_) | Expr::Algebraic(_) | Expr::Coordinate(..) => {
                unreachable!("leaf construction bounds are frozen")
            }
        };
        coarse.or_else(|| {
            if self.fast_defined && self.approx.is_finite() {
                Some(Ball::bounds(
                    Rational::from_f64_exact(self.approx.lo()).unwrap(),
                    Rational::from_f64_exact(self.approx.hi()).unwrap(),
                    1,
                ))
            } else {
                None
            }
        })
    }
}

impl std::fmt::Debug for Node {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Node")
            .field("expr", &self.expr)
            .field("approx", &self.approx)
            .field("coarse", &self.coarse_ref())
            .field("rational", &self.rational_ref())
            .field("fast_defined", &self.fast_defined)
            .field("identity_atoms", &self.identity_atoms)
            .finish()
    }
}

#[derive(Clone, Copy)]
enum CacheTask<'a> {
    Rational(&'a Node),
    Coarse(&'a Node),
}

impl<'a> CacheTask<'a> {
    fn node(self) -> &'a Node {
        match self {
            Self::Rational(node) | Self::Coarse(node) => node,
        }
    }

    fn child(self, value: &'a Real) -> Self {
        match self {
            Self::Rational(_) => Self::Rational(&value.node),
            Self::Coarse(_) => Self::Coarse(&value.node),
        }
    }

    fn ready(self) -> bool {
        match self {
            Self::Rational(node) => node.rational_ready(),
            Self::Coarse(node) => node.coarse.get().is_some(),
        }
    }

    fn present(self) -> bool {
        match self {
            Self::Rational(node) => node.is_rational(),
            Self::Coarse(node) => node.coarse_value().is_some(),
        }
    }

    fn dependency(self) -> Option<Self> {
        let node = self.node();
        if let Self::Coarse(_) = self {
            if !node.rational_ready() {
                return Some(Self::Rational(node));
            }
            if node.is_rational() {
                return None;
            }
        }
        let (first, second) = match &node.expr {
            Expr::Neg(a) | Expr::Sqrt(a) | Expr::Square(a) | Expr::Pow(a, _) => (a, None),
            Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) | Expr::Div(a, b) => (a, Some(b)),
            Expr::Rational(_) | Expr::Algebraic(_) | Expr::Coordinate(..) => return None,
        };
        let first = self.child(first);
        if !first.ready() {
            return Some(first);
        }
        if !first.present() {
            return None;
        }
        let second = self.child(second?);
        (!second.ready()).then_some(second)
    }

    // The fill of a value's own memo is not counted (`uncounted_memo`): the
    // node is shared, and whichever thread or request reads it first fills
    // it, once.
    fn materialize(self) {
        let _memo = crate::operation::Uncounted::enter();
        match self {
            Self::Rational(node) => {
                node.rational
                    .get_or_init(|| node.calculate_rational().map(Box::new));
            }
            Self::Coarse(node) => {
                node.coarse
                    .get_or_init(|| node.calculate_coarse().map(Box::new));
            }
        }
    }

    fn ensure(self) {
        if self.ready() {
            return;
        }
        let Some(dependency) = self.dependency() else {
            self.materialize();
            return;
        };
        // Resolve dependencies before locking: no recursion or nested cache locks.
        let mut pending = vec![self, dependency];
        while let Some(&task) = pending.last() {
            if task.ready() {
                pending.pop();
            } else if let Some(dependency) = task.dependency() {
                pending.push(dependency);
            } else {
                task.materialize();
                pending.pop();
            }
        }
    }
}

impl Real {
    /// Whether construction already proved that this expression is defined.
    /// A false result is inconclusive and still needs a domain decision.
    pub fn is_known_defined(&self) -> bool {
        self.node.fast_defined
    }

    /// Zero.
    pub fn zero() -> Self {
        Self::from_i64(0)
    }
    /// One.
    pub fn one() -> Self {
        Self::from_i64(1)
    }
    /// Exact rational leaf.
    pub fn from_rational(r: Rational) -> Self {
        if r.is_integer()
            && let Some(shared) = r.numerator().to_i64().and_then(Self::shared_integer)
        {
            return shared;
        }
        Self::rational_leaf(r)
    }
    fn shared_integer(value: i64) -> Option<Self> {
        // Intern only literal values. Arithmetic definitions and their domain
        // checks remain intact, even when their rational result is -1, 0 or 1.
        static ZERO: LazyLock<Real> = LazyLock::new(|| Real::rational_leaf(Rational::zero()));
        static ONE: LazyLock<Real> = LazyLock::new(|| Real::rational_leaf(Rational::one()));
        static NEGATIVE_ONE: LazyLock<Real> =
            LazyLock::new(|| Real::rational_leaf(Rational::from_i64(-1)));
        match value {
            0 => Some(ZERO.clone()),
            1 => Some(ONE.clone()),
            -1 => Some(NEGATIVE_ONE.clone()),
            _ => None,
        }
    }
    fn rational_leaf(r: Rational) -> Self {
        let approx = Interval::from_rational(&r);
        Self::make(Expr::Rational(Leaf::new(r)), approx, true)
    }
    /// Exact integer leaf.
    pub fn from_i64(v: i64) -> Self {
        Self::shared_integer(v).unwrap_or_else(|| Self::rational_leaf(Rational::from_i64(v)))
    }
    /// Exact algebraic leaf.
    pub fn from_algebraic(a: Algebraic) -> Self {
        let (lo, hi) = a.isolating_interval();
        let approx = Interval::from_rational(&lo).hull(&Interval::from_rational(&hi));
        let coarse = || Ball::bounds(lo, hi, 1);
        let rational = a.as_rational().cloned();
        Self::frozen_leaf(Expr::Algebraic(Box::new(a)), approx, rational, coarse)
    }
    /// The root as [`Real::from_algebraic`] gives it, with the hardware
    /// enclosure of a narrower interval `[lo, hi]` that also holds it.
    pub(crate) fn from_algebraic_within(a: Algebraic, lo: &Rational, hi: &Rational) -> Self {
        let (wide_lo, wide_hi) = a.isolating_interval();
        debug_assert!(&wide_lo <= lo && lo <= hi && hi <= &wide_hi);
        let approx = Interval::from_rational(lo).hull(&Interval::from_rational(hi));
        let coarse = || Ball::bounds(wide_lo, wide_hi, 1);
        let rational = a.as_rational().cloned();
        Self::frozen_leaf(Expr::Algebraic(Box::new(a)), approx, rational, coarse)
    }
    /// Coordinate of a certified system root; panics for an invalid axis.
    pub fn from_root_coordinate(root: &IsolatedRoot, axis: usize) -> Self {
        Self::from_shared_root_coordinate(Arc::new(root.clone()), axis)
    }
    pub(crate) fn from_shared_root_coordinate(root: Arc<IsolatedRoot>, axis: usize) -> Self {
        Self::root_coordinate(root, axis, false)
    }
    pub(crate) fn from_shared_joint_root_coordinate(root: Arc<IsolatedRoot>, axis: usize) -> Self {
        Self::root_coordinate(root, axis, true)
    }
    fn root_coordinate(root: Arc<IsolatedRoot>, axis: usize, joint: bool) -> Self {
        assert!(axis < root.root_box().dimension());
        let lo = root.root_box().lo()[axis].clone();
        let hi = root.root_box().hi()[axis].clone();
        let approx = Interval::from_rational(&lo).hull(&Interval::from_rational(&hi));
        let mut node = Node::new(
            Expr::Coordinate(root, axis),
            approx,
            true,
            Some((None, Some(Ball::bounds(lo, hi, 1)))),
        );
        if joint {
            node.identity_atoms |= 8;
        }
        Self {
            node: Arc::new(node),
        }
    }
    /// Lazy square root. Domain validation belongs to the decider.
    pub fn sqrt(&self) -> Self {
        let approx = self.node.approx.sqrt().unwrap_or(Interval::entire());
        Self::make(
            Expr::Sqrt(self.clone()),
            approx,
            self.node.fast_defined && self.node.approx.lo() >= 0.0,
        )
    }
    /// Lazy square, retaining the entire operand definition.
    pub fn square(&self) -> Self {
        Self::make(
            Expr::Square(self.clone()),
            self.node.approx.square(),
            self.node.fast_defined,
        )
    }
    /// Lazy non-negative integer power, retaining definedness even for exponent zero.
    pub fn pow_u32(&self, exp: u32) -> Self {
        let mut a = self.node.approx;
        let mut r = Interval::point(1.0).unwrap();
        let mut n = exp;
        while n != 0 {
            if n & 1 != 0 {
                r = r * a;
            }
            n >>= 1;
            if n != 0 {
                a = a.square();
            }
        }
        Self::make(Expr::Pow(self.clone(), exp), r, self.node.fast_defined)
    }
    /// Exact value of a structurally rational expression; does not refine.
    ///
    /// The value of a short number is made for the caller and not kept: a file states
    /// many, and few of them are asked for twice.
    pub fn as_rational(&self) -> Option<Rational> {
        match &self.node.expr {
            Expr::Rational(leaf) => Some(leaf.value().into_owned()),
            _ => self.rational_ref().cloned(),
        }
    }
    /// Whether the expression is structurally rational; does not refine.
    pub fn is_rational(&self) -> bool {
        matches!(self.node.expr, Expr::Rational(_)) || self.rational_ref().is_some()
    }
    /// The double nearest to a structurally rational expression; does not refine.
    pub fn rational_f64(&self) -> Option<f64> {
        match &self.node.expr {
            Expr::Rational(leaf) => Some(leaf.to_f64_nearest()),
            _ => self.rational_ref().map(Rational::to_f64_nearest),
        }
    }
    /// Whether the definition holds a root that is not built from square and
    /// fourth roots, so that exact proofs about it are dear.
    pub fn beyond_radicals(&self) -> bool {
        self.node.identity_atoms & 0b11 != 0
    }
    /// The value of a definition known to be defined, where rational arithmetic
    /// and products by zero alone give it, as they do for a coordinate that a
    /// flat curve never leaves. `None` says nothing. Reads a bounded number of
    /// definitions and decides nothing.
    pub fn plain_rational(&self) -> Option<Rational> {
        fn read(value: &Real, left: &mut u32) -> Option<Rational> {
            if let Some(value) = value.rational_ref() {
                return Some(value.clone());
            }
            *left = left.checked_sub(1)?;
            Some(match &value.node.expr {
                Expr::Add(a, b) => read(a, left)? + read(b, left)?,
                Expr::Sub(a, b) => read(a, left)? - read(b, left)?,
                Expr::Neg(a) => -read(a, left)?,
                Expr::Mul(a, b) => match (read(a, left), read(b, left)) {
                    (Some(a), Some(b)) => a * b,
                    (Some(zero), None) | (None, Some(zero)) if zero.is_zero() => zero,
                    _ => return None,
                },
                Expr::Div(a, b) => {
                    let a = read(a, left)?;
                    if a.is_zero() {
                        return Some(a);
                    }
                    let b = read(b, left)?;
                    if b.is_zero() {
                        return None;
                    }
                    a / b
                }
                _ => return None,
            })
        }
        read(self, &mut 64)
    }
    /// Realizes syntactically rational coefficients within the current allowance, independent of shared memo state.
    pub fn rational_budgeted(&self, dec: &mut Decider) -> Result<Option<Rational>, Refusal> {
        let root = self.node.as_ref();
        let mut values = HashMap::new();
        if let Some(value) = root.budgeted_operand(&values) {
            if let Some(value) = value {
                dec.reserve_rational_copy(value)?;
                return Ok(Some(value.clone()));
            }
            return Ok(None);
        }
        dec.charge_work(1)?;
        let mut pending = vec![root];
        while let Some(&node) = pending.last() {
            if let Some(dependency) = node.budgeted_dependency(&values) {
                dec.charge_work(1)?;
                pending.push(dependency);
            } else {
                let value = node.calculate_rational_budgeted(&values, dec)?;
                values.insert(std::ptr::from_ref(node), value);
                pending.pop();
            }
        }
        Ok(values.remove(&std::ptr::from_ref(root)).unwrap())
    }

    /// Borrows a literal rational without evaluating expressions or consulting their caches.
    pub fn rational_leaf_ref(&self) -> Option<&Rational> {
        match &self.node.expr {
            Expr::Rational(_) => self.node.rational_value(),
            _ => None,
        }
    }

    /// Borrows a syntactically rational value, computing exact metadata without refinement.
    pub fn rational_ref(&self) -> Option<&Rational> {
        self.node.rational_ref()
    }

    /// Whether immutable construction definitions agree. Different definitions
    /// do not prove different values. This does not preserve expression-node sharing.
    pub fn same_definition(&self, other: &Self) -> bool {
        if let Some(a) = self.rational_ref()
            && let Some(b) = other.rational_ref()
        {
            return a == b;
        }
        self.construction_cmp(other).is_eq()
    }
    /// Whether this definition is the negation of `other`, without constructing
    /// an expression or refining either value. A false result is inconclusive.
    pub fn same_negated_definition(&self, other: &Self) -> bool {
        if let Some(a) = self.rational_ref()
            && let Some(b) = other.rational_ref()
        {
            return a.d == b.d
                && a.n.0.magnitude() == b.n.0.magnitude()
                && (a.is_zero() || a.sign() != b.sign());
        }
        match (&self.node.expr, &other.node.expr) {
            (Expr::Neg(a), _) => a.same_definition(other),
            (_, Expr::Neg(b)) => self.same_definition(b),
            _ => false,
        }
    }
    /// Whether two values share the same immutable definition node.
    /// Use only for caches whose reuse must preserve expression-DAG sharing;
    /// distinct nodes do not prove distinct mathematical values.
    pub fn same_node(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.node, &other.node)
    }
    /// Whether this is `a * b` as it is made from exactly these two values,
    /// so that making the product again gives the same definition.
    pub fn is_product_of(&self, a: &Self, b: &Self) -> bool {
        matches!(&self.node.expr, Expr::Mul(x, y) if x.same_node(a) && y.same_node(b))
    }
    /// Cached, conservative double enclosure.
    pub fn approx(&self) -> Interval {
        self.node.approx
    }
    /// Double approximation for display only.
    pub fn to_f64(&self) -> f64 {
        self.rational_f64().unwrap_or_else(|| self.approx().mid())
    }

    /// Orders immutable construction records, not their mathematical values.
    pub(crate) fn construction_cmp(&self, other: &Self) -> std::cmp::Ordering {
        use crate::algebraic::AlgebraicRepr;
        use std::cmp::Ordering;
        if Arc::ptr_eq(&self.node, &other.node) {
            return Ordering::Equal;
        }
        let tag = |e: &Expr| match e {
            Expr::Rational(_) => 0,
            Expr::Algebraic(_) => 1,
            Expr::Coordinate(_, _) => 2,
            Expr::Add(_, _) => 3,
            Expr::Sub(_, _) => 4,
            Expr::Mul(_, _) => 5,
            Expr::Div(_, _) => 6,
            Expr::Neg(_) => 7,
            Expr::Sqrt(_) => 8,
            Expr::Square(_) => 9,
            Expr::Pow(_, _) => 10,
        };
        tag(&self.node.expr)
            .cmp(&tag(&other.node.expr))
            .then_with(|| match (&self.node.expr, &other.node.expr) {
                (Expr::Rational(a), Expr::Rational(b)) => a.value().cmp(&b.value()),
                (Expr::Algebraic(a), Expr::Algebraic(b)) => match (&a.repr, &b.repr) {
                    (AlgebraicRepr::Rational(a), AlgebraicRepr::Rational(b)) => a.cmp(b),
                    (AlgebraicRepr::Rational(_), AlgebraicRepr::Root(_)) => Ordering::Less,
                    (AlgebraicRepr::Root(_), AlgebraicRepr::Rational(_)) => Ordering::Greater,
                    (AlgebraicRepr::Root(a), AlgebraicRepr::Root(b)) => a
                        .polynomial
                        .coefficients()
                        .cmp(b.polynomial.coefficients())
                        .then_with(|| a.lo.cmp(&b.lo))
                        .then_with(|| a.hi.cmp(&b.hi)),
                },
                (Expr::Coordinate(a, i), Expr::Coordinate(b, j)) => a
                    .system()
                    .dimension()
                    .cmp(&b.system().dimension())
                    .then_with(|| {
                        a.system()
                            .equations()
                            .iter()
                            .zip(b.system().equations())
                            .map(|(a, b)| a.construction_cmp(b))
                            .find(|o| *o != Ordering::Equal)
                            .unwrap_or(Ordering::Equal)
                    })
                    .then_with(|| a.root_box().lo().cmp(b.root_box().lo()))
                    .then_with(|| a.root_box().hi().cmp(b.root_box().hi()))
                    .then_with(|| i.cmp(j)),
                (Expr::Add(a, b), Expr::Add(c, d))
                | (Expr::Sub(a, b), Expr::Sub(c, d))
                | (Expr::Mul(a, b), Expr::Mul(c, d))
                | (Expr::Div(a, b), Expr::Div(c, d)) => {
                    a.construction_cmp(c).then_with(|| b.construction_cmp(d))
                }
                (Expr::Neg(a), Expr::Neg(b))
                | (Expr::Sqrt(a), Expr::Sqrt(b))
                | (Expr::Square(a), Expr::Square(b)) => a.construction_cmp(b),
                (Expr::Pow(a, n), Expr::Pow(b, m)) => a.construction_cmp(b).then_with(|| n.cmp(m)),
                _ => unreachable!("matching construction tags"),
            })
    }
    fn make(expr: Expr, approx: Interval, fast_defined: bool) -> Self {
        Self {
            node: Arc::new(Node::new(expr, approx, fast_defined, None)),
        }
    }

    fn frozen_leaf(
        expr: Expr,
        approx: Interval,
        rational: Option<Rational>,
        coarse: impl FnOnce() -> Ball,
    ) -> Self {
        // Preserve construction bounds independently of later refinement caches.
        let coarse = rational
            .as_ref()
            .map(|r| Ball::from_rational(r, 1))
            .unwrap_or_else(coarse);
        Self {
            node: Arc::new(Node::new(
                expr,
                approx,
                true,
                Some((rational, Some(coarse))),
            )),
        }
    }
    fn add(&self, rhs: &Self) -> Self {
        Self::make(
            Expr::Add(self.clone(), rhs.clone()),
            self.approx() + rhs.approx(),
            self.node.fast_defined && rhs.node.fast_defined,
        )
    }
    fn sub(&self, rhs: &Self) -> Self {
        Self::make(
            Expr::Sub(self.clone(), rhs.clone()),
            self.approx() - rhs.approx(),
            self.node.fast_defined && rhs.node.fast_defined,
        )
    }
    fn mul(&self, rhs: &Self) -> Self {
        Self::make(
            Expr::Mul(self.clone(), rhs.clone()),
            self.approx() * rhs.approx(),
            self.node.fast_defined && rhs.node.fast_defined,
        )
    }
    fn div(&self, rhs: &Self) -> Self {
        Self::make(
            Expr::Div(self.clone(), rhs.clone()),
            self.approx() / rhs.approx(),
            self.node.fast_defined && rhs.node.fast_defined && rhs.approx().sign().is_some(),
        )
    }
    fn neg(&self) -> Self {
        Self::make(
            Expr::Neg(self.clone()),
            -self.approx(),
            self.node.fast_defined,
        )
    }
}
binops!(Real; Add::add, Sub::sub, Mul::mul, Div::div);
negop!(Real);
impl From<Rational> for Real {
    fn from(r: Rational) -> Self {
        Self::from_rational(r)
    }
}
impl From<i64> for Real {
    fn from(v: i64) -> Self {
        Self::from_i64(v)
    }
}
impl From<Algebraic> for Real {
    fn from(a: Algebraic) -> Self {
        Self::from_algebraic(a)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::with_operation_budget;

    #[test]
    fn budgeted_realization_keeps_a_wide_product_memo_cold() {
        let scale = Real::from(Rational::one().mul_pow2(8192));
        let product = &scale * &scale;
        assert!(product.node.rational.get().is_none());

        let (result, work) =
            with_operation_budget(512, || product.rational_budgeted(&mut Decider::default()));
        assert_eq!(result.unwrap_err().code, "numbers.operation-budget");
        assert!(work.uncharged < 130 * 130);
        assert!(product.node.rational.get().is_none());

        let (result, _) = with_operation_budget(100_000, || {
            product.rational_budgeted(&mut Decider::default())
        });
        assert_eq!(result.unwrap(), Some(Rational::one().mul_pow2(16_384)));
        assert!(product.node.rational.get().is_none());
    }

    #[test]
    fn a_number_of_a_file_takes_no_room_of_its_own_until_it_is_asked_for_exactly() {
        for (text, short) in [
            ("-12.3456789012345", true),
            ("9007199254740993", true),
            ("0.3333333333333333", true),
            ("-9223372036854775808", true),
            ("9223372036854775808", false),
            ("0.00000000000000000001", false),
        ] {
            let exact = Rational::parse(text).unwrap();
            let value = Real::from(exact.clone());
            let Expr::Rational(leaf) = &value.node.expr else {
                panic!("{text} is a rational")
            };
            assert_eq!(matches!(leaf, Leaf::Short(..)), short, "{text}");
            assert_eq!(value.to_f64(), text.parse::<f64>().unwrap(), "{text}");
            assert!(value.node.coarse_ref().unwrap().contains(&exact), "{text}");
            assert!(value.node.rational.get().is_none(), "{text}");
            assert_eq!(value.rational_ref(), Some(&exact), "{text}");
            assert_eq!(value.rational_leaf_ref(), Some(&exact), "{text}");
        }
    }
}
