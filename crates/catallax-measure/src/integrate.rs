//! Validated Taylor integration. All coefficients are balls, including the remainder.

use std::cell::RefCell;
use std::collections::BTreeMap;
use std::ops::{Add, Div, Mul, Neg, Sub};
use std::sync::{Arc, Mutex, OnceLock};

use catallax_intersect::TracePiece;
use catallax_numbers::{Ball, BudgetPolicy, Decider, Rational, Real, Refusal};

mod analytic;
pub(crate) mod disk;
mod gauss;
mod gauss_nodes;
pub(crate) mod section;
pub(crate) use analytic::{Analytic, ArcInputs, Polynomial, Reduced};
pub(crate) use gauss::{BoundaryJets, NativeArea, Rule as GaussRule};

const ORDER: usize = 20;
const SIZE: usize = ORDER + 1;

#[derive(Clone, Debug)]
pub(crate) enum Stop {
    Budget,
    Split,
    GaugeSplit,
    Refusal(Refusal),
}

impl From<Refusal> for Stop {
    fn from(refusal: Refusal) -> Self {
        Self::Refusal(refusal)
    }
}

/// A rule with what making it took from the measure's own allowance and from
/// the request's.
#[derive(Clone)]
struct KeptRule {
    rule: Arc<GaussRule>,
    cost: u64,
    checkpoints: Option<u64>,
}

pub(crate) type Checked<T> = Result<T, Stop>;
type Jet = [Ball; SIZE];

pub(crate) struct Work<'a> {
    pub(crate) precision: u32,
    pub(crate) dec: &'a Decider,
    remaining: u64,
    zero: Ball,
    pub(crate) quadrature_dominates: bool,
    pub(crate) tensor_quadrature_dominates: bool,
    pub(crate) native_quadrature_dominates: bool,
    pub(crate) tensor_error: [f64; 2],
    pub(crate) native_area: bool,
    pub(crate) tensor_depth: [u32; 2],
    /// Whether a binary64 panel of grouped wall areas asked for a finer
    /// split: only those panels need one, whatever the other faces' depth.
    pub(crate) tensor_split: bool,
    /// How many times a rectangle panel of a rational patch may halve both
    /// ways when its integrand has no enclosure. Zero outside the one round
    /// that looks for a first enclosure; see `engine::refine`.
    pub(crate) local_splits: u32,
    gauss: Option<Arc<GaussRule>>,
    wide_gauss: Option<Arc<GaussRule>>,
    /// The request's relative and absolute accuracy, which panels along
    /// sections aim inside.
    pub(crate) relative: Rational,
    pub(crate) absolute: Rational,
}

impl<'a> Work<'a> {
    pub(crate) fn new(
        policy: &BudgetPolicy,
        precision: u32,
        remaining: u64,
        dec: &'a Decider,
    ) -> Checked<Self> {
        dec.check_deadline()?;
        assert!(precision > 0 && precision <= policy.max_precision_bits);
        let limbs = u64::from(precision.div_ceil(64));
        let remaining = remaining.checked_sub(limbs * limbs).ok_or(Stop::Budget)?;
        Ok(Self {
            precision,
            dec,
            remaining,
            zero: Ball::from_rational(&Rational::zero(), precision),
            quadrature_dominates: false,
            tensor_quadrature_dominates: false,
            native_quadrature_dominates: false,
            tensor_error: [0.; 2],
            native_area: false,
            tensor_depth: [0; 2],
            tensor_split: false,
            local_splits: 0,
            gauss: None,
            wide_gauss: None,
            relative: Rational::one().mul_pow2(-40),
            absolute: Rational::zero(),
        })
    }

    pub(crate) fn charge_native(&mut self, units: u64) -> Checked<()> {
        self.dec.check_deadline()?;
        self.remaining = self.remaining.checked_sub(units).ok_or(Stop::Budget)?;
        catallax_numbers::OperationAllowance::reserve(units)?;
        Ok(())
    }

    pub(crate) fn remaining(&self) -> u64 {
        self.remaining
    }

    /// Replay a completed rational contribution. If the local allowance
    /// cannot cover it, the caller must run the panel to preserve the order
    /// in which the local and operation allowances can refuse.
    pub(crate) fn reuse(&mut self, cost: u64, checkpoints: Option<u64>) -> Checked<bool> {
        let Some(remaining) = self.remaining.checked_sub(cost) else {
            return Ok(false);
        };
        if catallax_numbers::operation_budget_active() {
            let Some(checkpoints) = checkpoints else {
                return Ok(false);
            };
            for _ in 0..checkpoints {
                self.dec.check_deadline()?;
            }
        }
        self.remaining = remaining;
        Ok(true)
    }
    pub(crate) fn gauss_rule(&mut self) -> Checked<Arc<GaussRule>> {
        if let Some(rule) = &self.gauss {
            return Ok(rule.clone());
        }
        let rule = self.kept_rule(false)?;
        self.gauss = Some(rule.clone());
        Ok(rule)
    }

    /// The sixteen-point rule of the panels along sections.
    pub(crate) fn wide_gauss_rule(&mut self) -> Checked<Arc<GaussRule>> {
        if let Some(rule) = &self.wide_gauss {
            return Ok(rule.clone());
        }
        let rule = self.kept_rule(true)?;
        self.wide_gauss = Some(rule.clone());
        Ok(rule)
    }

    /// The rule at this precision, made once for the process. A caller that
    /// asks for each face of a part on its own would otherwise find and prove
    /// the same nodes again for every face. The work of making it is charged
    /// each time, so no request's work depends on what ran before it.
    fn kept_rule(&mut self, wide: bool) -> Checked<Arc<GaussRule>> {
        static RULES: Mutex<BTreeMap<(bool, u32), KeptRule>> = Mutex::new(BTreeMap::new());
        let rules = || {
            RULES
                .lock()
                .unwrap_or_else(|poisoned| poisoned.into_inner())
        };
        let key = (wide, self.precision);
        let kept = rules().get(&key).cloned();
        if let Some(kept) = kept
            && self.reuse(kept.cost, kept.checkpoints)?
        {
            return Ok(kept.rule);
        }
        let before = catallax_numbers::operation_budget_active()
            .then(catallax_numbers::current_operation_work);
        let remaining = self.remaining;
        let rule = catallax_numbers::uncounted_memo(|| {
            if wide {
                GaussRule::wide(self)
            } else {
                GaussRule::new(self)
            }
        });
        let rule = Arc::new(rule?);
        let checkpoints = before.and_then(|before| {
            let after = catallax_numbers::current_operation_work();
            (!before.exhausted && !after.exhausted).then(|| after.used - before.used)
        });
        // One made without an allowance says nothing of its price under one.
        if checkpoints.is_some() || !rules().contains_key(&key) {
            let kept = KeptRule {
                rule: rule.clone(),
                cost: remaining - self.remaining,
                checkpoints,
            };
            rules().insert(key, kept);
        }
        Ok(rule)
    }

    pub(crate) fn has_gauss_rule(&self) -> bool {
        self.gauss.is_some()
    }

    /// Gives a panel worker a ceiling, not a reservation. Only the writer can
    /// admit a contribution after spending the preceding faces' work.
    pub(crate) fn panel_worker<'b>(&self, dec: &'b Decider) -> Work<'b> {
        Work {
            precision: self.precision,
            dec,
            remaining: self.remaining,
            zero: self.zero.clone(),
            quadrature_dominates: false,
            tensor_quadrature_dominates: false,
            native_quadrature_dominates: false,
            tensor_error: [0.; 2],
            native_area: self.native_area,
            tensor_depth: self.tensor_depth,
            tensor_split: false,
            local_splits: self.local_splits,
            gauss: self.gauss.clone(),
            wide_gauss: self.wide_gauss.clone(),
            relative: self.relative.clone(),
            absolute: self.absolute.clone(),
        }
    }

    pub(crate) fn adopt_panels(
        &mut self,
        cost: u64,
        quadrature_dominates: bool,
        charges: &catallax_numbers::Charges,
    ) -> bool {
        let Some(remaining) = self.remaining.checked_sub(cost) else {
            return false;
        };
        if !charges.adopt(self.dec) {
            return false;
        }
        self.remaining = remaining;
        self.quadrature_dominates |= quadrature_dominates;
        true
    }

    fn charge(&mut self) -> Checked<()> {
        self.dec.check_deadline()?;
        let limbs = u64::from(self.precision.div_ceil(64));
        let cost = limbs * limbs;
        self.remaining = self.remaining.checked_sub(cost).ok_or(Stop::Budget)?;
        Ok(())
    }

    pub(crate) fn rational(&mut self, r: &Rational) -> Checked<Ball> {
        if r.is_zero() {
            return Ok(self.zero.clone());
        }
        self.charge()?;
        Ok(Ball::from_rational(r, self.precision))
    }

    /// A fraction that need not be in lowest terms, over a positive denominator.
    pub(crate) fn ratio(
        &mut self,
        numerator: &catallax_numbers::Integer,
        denominator: &catallax_numbers::Integer,
    ) -> Checked<Ball> {
        if numerator.is_zero() {
            return Ok(self.zero.clone());
        }
        self.charge()?;
        Ok(Ball::from_ratio(numerator, denominator, self.precision).expect("a denominator"))
    }

    pub(crate) fn real(&mut self, value: &Real) -> Checked<Ball> {
        if let Some(value) = value.rational_ref() {
            return self.rational(value);
        }
        self.charge()?;
        Ok(self.dec.enclose_at(value, self.precision)?)
    }

    pub(crate) fn pi(&mut self) -> Checked<Ball> {
        self.charge()?;
        Ok(Ball::pi_checked(self.precision, self.dec)?)
    }

    pub(crate) fn add(&mut self, a: &Ball, b: &Ball) -> Checked<Ball> {
        if a.is_exact_zero() {
            return Ok(b.clone());
        }
        if b.is_exact_zero() {
            return Ok(a.clone());
        }
        self.charge()?;
        Ok(a + b)
    }

    pub(crate) fn sub(&mut self, a: &Ball, b: &Ball) -> Checked<Ball> {
        if b.is_exact_zero() {
            return Ok(a.clone());
        }
        self.charge()?;
        Ok(a - b)
    }

    pub(crate) fn mul(&mut self, a: &Ball, b: &Ball) -> Checked<Ball> {
        if a.is_exact_zero() || b.is_exact_zero() {
            return Ok(self.zero.clone());
        }
        self.mul_nonzero(a, b)
    }

    #[inline]
    fn mul_nonzero(&mut self, a: &Ball, b: &Ball) -> Checked<Ball> {
        self.charge()?;
        Ok(a * b)
    }

    pub(crate) fn div(&mut self, a: &Ball, b: &Ball) -> Checked<Ball> {
        if b.contains_zero() {
            return Err(Stop::Split);
        }
        if a.is_exact_zero() {
            return Ok(self.zero.clone());
        }
        self.charge()?;
        self.charge()?;
        a.checked_div(b).ok_or(Stop::Split)
    }

    pub(crate) fn sqrt(&mut self, a: &Ball) -> Checked<Ball> {
        self.charge()?;
        a.sqrt().ok_or(Stop::Split)
    }

    pub(crate) fn atan(&mut self, a: &Ball) -> Checked<Ball> {
        self.charge()?;
        Ok(a.atan_checked(self.dec)?)
    }

    pub(crate) fn hull(&mut self, a: &Ball, b: &Ball) -> Checked<Ball> {
        self.charge()?;
        Ok(a.hull(b))
    }

    pub(crate) fn interval(&mut self, lo: &Rational, hi: &Rational) -> Checked<Ball> {
        let a = self.rational(lo)?;
        let b = self.rational(hi)?;
        self.hull(&a, &b)
    }

    fn zeros<const N: usize>(&self) -> [Ball; N] {
        std::array::from_fn(|_| self.zero.clone())
    }
}

fn support(jet: &[Ball]) -> u32 {
    jet.iter().enumerate().fold(0, |bits, (k, value)| {
        bits | (u32::from(!value.is_exact_zero()) << k)
    })
}

#[derive(Clone, PartialEq, Eq, PartialOrd, Ord)]
enum Node {
    Constant(Rational),
    Exact(usize),
    Input(usize),
    Add(usize, usize),
    Mul(usize, usize),
    Div(usize, usize),
    GaugeDiv(usize, usize),
    Neg(usize),
    Sqrt(usize),
    /// The angle in `(0, pi)` with this cosine and sine.
    Angle(usize, usize),
}

#[derive(Default)]
struct Nodes {
    entries: Vec<Node>,
    defined: Vec<bool>,
    nonzero: Vec<bool>,
    lookup: BTreeMap<Node, usize>,
    exact: Vec<Real>,
}

#[derive(Default)]
pub(crate) struct Builder(RefCell<Nodes>);

#[derive(Clone, Copy)]
pub(crate) struct Expr<'a> {
    index: usize,
    builder: &'a Builder,
}

impl Builder {
    fn node(&self, node: Node) -> Expr<'_> {
        let mut nodes = self.0.borrow_mut();
        let constant = |i: usize| match &nodes.entries[i] {
            Node::Constant(r) => Some(r),
            _ => None,
        };
        // Fold exact rational identities before interval evaluation. Identities
        // that erase a child are used only when that child is everywhere defined.
        let node = match node {
            Node::Add(a, b) => {
                if let (Some(x), Some(y)) = (constant(a), constant(b)) {
                    Node::Constant(x + y)
                } else if constant(a).is_some_and(Rational::is_zero) {
                    return Expr {
                        index: b,
                        builder: self,
                    };
                } else if constant(b).is_some_and(Rational::is_zero) {
                    return Expr {
                        index: a,
                        builder: self,
                    };
                } else if (nodes.entries[a] == Node::Neg(b) && nodes.defined[b])
                    || (nodes.entries[b] == Node::Neg(a) && nodes.defined[a])
                {
                    Node::Constant(Rational::zero())
                } else {
                    Node::Add(a.min(b), a.max(b))
                }
            }
            Node::Mul(a, b) => {
                if let (Some(x), Some(y)) = (constant(a), constant(b)) {
                    Node::Constant(x * y)
                } else if (constant(a).is_some_and(Rational::is_zero) && nodes.defined[b])
                    || (constant(b).is_some_and(Rational::is_zero) && nodes.defined[a])
                {
                    Node::Constant(Rational::zero())
                } else if constant(a).is_some_and(|x| *x == Rational::one()) {
                    return Expr {
                        index: b,
                        builder: self,
                    };
                } else if constant(b).is_some_and(|x| *x == Rational::one()) {
                    return Expr {
                        index: a,
                        builder: self,
                    };
                } else {
                    Node::Mul(a.min(b), a.max(b))
                }
            }
            division @ (Node::Div(a, b) | Node::GaugeDiv(a, b)) => {
                if let (Some(x), Some(y)) = (constant(a), constant(b))
                    && let Some(value) = x.checked_div(y)
                {
                    Node::Constant(value)
                } else if constant(a).is_some_and(Rational::is_zero) && nodes.nonzero[b] {
                    Node::Constant(Rational::zero())
                } else if constant(b).is_some_and(|x| *x == Rational::one()) {
                    return Expr {
                        index: a,
                        builder: self,
                    };
                } else {
                    division
                }
            }
            Node::Neg(a) => {
                if let Some(value) = constant(a) {
                    Node::Constant(-value)
                } else if let Node::Neg(child) = nodes.entries[a] {
                    return Expr {
                        index: child,
                        builder: self,
                    };
                } else {
                    Node::Neg(a)
                }
            }
            Node::Sqrt(a) => {
                if constant(a).is_some_and(|x| x.is_zero() || *x == Rational::one()) {
                    return Expr {
                        index: a,
                        builder: self,
                    };
                } else {
                    Node::Sqrt(a)
                }
            }
            other => other,
        };
        if let Some(index) = nodes.lookup.get(&node) {
            return Expr {
                index: *index,
                builder: self,
            };
        }
        let (defined, nonzero) = match &node {
            Node::Constant(value) => (true, !value.is_zero()),
            Node::Exact(_) => (false, false),
            Node::Input(_) => (true, false),
            Node::Add(a, b) => (nodes.defined[*a] && nodes.defined[*b], false),
            Node::Mul(a, b) => (
                nodes.defined[*a] && nodes.defined[*b],
                nodes.nonzero[*a] && nodes.nonzero[*b],
            ),
            Node::Div(a, b) | Node::GaugeDiv(a, b) => (
                nodes.defined[*a] && nodes.nonzero[*b],
                nodes.nonzero[*a] && nodes.nonzero[*b],
            ),
            Node::Neg(a) => (nodes.defined[*a], nodes.nonzero[*a]),
            Node::Sqrt(a) => (
                constant(*a).is_some_and(|x| *x >= Rational::zero()),
                constant(*a).is_some_and(|x| *x > Rational::zero()),
            ),
            Node::Angle(a, b) => (nodes.defined[*a] && nodes.defined[*b], false),
        };
        let index = nodes.entries.len();
        nodes.lookup.insert(node.clone(), index);
        nodes.entries.push(node);
        nodes.defined.push(defined);
        nodes.nonzero.push(nonzero);
        Expr {
            index,
            builder: self,
        }
    }

    pub(crate) fn r(&self, r: Rational) -> Expr<'_> {
        self.node(Node::Constant(r))
    }

    pub(crate) fn exact(&self, value: &Real) -> Expr<'_> {
        if let Some(value) = value.rational_ref() {
            return self.r(value.clone());
        }
        let mut nodes = self.0.borrow_mut();
        let index = nodes
            .exact
            .iter()
            .position(|other| other.same_definition(value))
            .unwrap_or_else(|| {
                let index = nodes.exact.len();
                nodes.exact.push(value.clone());
                index
            });
        drop(nodes);
        self.node(Node::Exact(index))
    }

    pub(crate) fn k(&self, k: i64) -> Expr<'_> {
        self.r(Rational::from_i64(k))
    }

    pub(crate) fn input(&self, i: usize) -> Expr<'_> {
        self.node(Node::Input(i))
    }

    pub(crate) fn finish(&self, outputs: &[Expr<'_>]) -> Program {
        let nodes = self.0.borrow();
        let source = &nodes.entries;
        let mut needed = vec![false; source.len()];
        for output in outputs {
            needed[output.index] = true;
        }
        let mut retained = 0;
        for i in (0..source.len()).rev() {
            if needed[i] {
                retained += 1;
                match source[i] {
                    Node::Add(a, b)
                    | Node::Mul(a, b)
                    | Node::Div(a, b)
                    | Node::GaugeDiv(a, b)
                    | Node::Angle(a, b) => {
                        needed[a] = true;
                        needed[b] = true;
                    }
                    Node::Neg(a) | Node::Sqrt(a) => needed[a] = true,
                    _ => {}
                }
            }
        }
        let mut indices = vec![0; source.len()];
        let mut nodes = Vec::with_capacity(retained);
        for (i, node) in source.iter().enumerate() {
            if needed[i] {
                indices[i] = nodes.len();
                nodes.push(match node {
                    Node::Add(a, b) => Node::Add(indices[*a], indices[*b]),
                    Node::Mul(a, b) => Node::Mul(indices[*a], indices[*b]),
                    Node::Div(a, b) => Node::Div(indices[*a], indices[*b]),
                    Node::GaugeDiv(a, b) => Node::GaugeDiv(indices[*a], indices[*b]),
                    Node::Neg(a) => Node::Neg(indices[*a]),
                    Node::Sqrt(a) => Node::Sqrt(indices[*a]),
                    Node::Angle(a, b) => Node::Angle(indices[*a], indices[*b]),
                    other => other.clone(),
                });
            }
        }
        let outputs = outputs.iter().map(|e| indices[e.index]).collect();
        Program {
            nodes: nodes.into_boxed_slice(),
            outputs,
            exact: self.0.borrow().exact.clone().into_boxed_slice(),
            center: OnceLock::new(),
            remainder: OnceLock::new(),
            gauss_remainder: OnceLock::new(),
            enclosures: Mutex::new(BTreeMap::new()),
        }
    }
}

impl Expr<'_> {
    pub(crate) fn gauge_div(self, rhs: Self) -> Self {
        self.builder.node(Node::GaugeDiv(self.index, rhs.index))
    }

    pub(crate) fn sqrt(self) -> Self {
        self.builder.node(Node::Sqrt(self.index))
    }

    /// The angle in `(0, pi)` with cosine `self` and sine `sine`.
    pub(crate) fn angle_to(self, sine: Self) -> Self {
        self.builder.node(Node::Angle(self.index, sine.index))
    }

    pub(crate) fn square(self) -> Self {
        self * self
    }
}

impl<'a> Add for Expr<'a> {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        self.builder.node(Node::Add(self.index, rhs.index))
    }
}
impl<'a> Sub for Expr<'a> {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        self + -rhs
    }
}
impl<'a> Mul for Expr<'a> {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        self.builder.node(Node::Mul(self.index, rhs.index))
    }
}
impl<'a> Div for Expr<'a> {
    type Output = Self;
    fn div(self, rhs: Self) -> Self {
        self.builder.node(Node::Div(self.index, rhs.index))
    }
}
impl Neg for Expr<'_> {
    type Output = Self;
    fn neg(self) -> Self {
        self.builder.node(Node::Neg(self.index))
    }
}

#[derive(Clone, Copy)]
pub(crate) enum Coefficients {
    All,
    Center,
    Remainder,
    GaussRemainder,
}

pub(crate) struct Program {
    nodes: Box<[Node]>,
    outputs: Box<[usize]>,
    exact: Box<[Real]>,
    center: OnceLock<Box<[u32]>>,
    remainder: OnceLock<Box<[u32]>>,
    gauss_remainder: OnceLock<Box<[u32]>>,
    // A panel evaluates every exact constant, and each enclosure walks its whole
    // definition, so keep them by working precision.
    enclosures: Mutex<BTreeMap<(u32, usize), Ball>>,
}

impl Program {
    pub(crate) fn is_rational(&self) -> bool {
        self.exact.is_empty()
    }

    pub(crate) fn outputs_len(&self) -> usize {
        self.outputs.len()
    }

    /// Whether the program reads an angle, which has no disk bound.
    pub(crate) fn has_angles(&self) -> bool {
        self.nodes
            .iter()
            .any(|node| matches!(node, Node::Angle(..)))
    }

    fn coefficient_plan(nodes: &[Node], outputs: &[usize], mask: u32) -> Box<[u32]> {
        let mut needed = vec![0; nodes.len()];
        for &output in outputs {
            needed[output] |= mask;
        }
        for i in (0..nodes.len()).rev() {
            let mask = needed[i];
            if mask == 0 {
                continue;
            }
            // Products need all lower input coefficients; quotient and root
            // recurrences additionally need their own complete lower prefix.
            let prefix = u32::MAX >> mask.leading_zeros();
            match nodes[i] {
                Node::Add(a, b) => {
                    needed[a] |= mask;
                    needed[b] |= mask;
                }
                Node::Mul(a, b) => {
                    needed[a] |= prefix;
                    needed[b] |= prefix;
                }
                Node::Div(a, b) | Node::GaugeDiv(a, b)
                    if matches!(&nodes[b], Node::Constant(_) | Node::Exact(_)) =>
                {
                    // A constant divisor has no nonzero higher coefficients.
                    // Keep its zeroth coefficient for the domain check.
                    needed[a] |= mask;
                    needed[b] |= 1;
                }
                Node::Div(a, b) | Node::GaugeDiv(a, b) => {
                    needed[i] = prefix;
                    needed[a] |= prefix;
                    needed[b] |= prefix;
                }
                Node::Sqrt(a) => {
                    needed[i] = prefix;
                    needed[a] |= prefix;
                }
                Node::Angle(a, b) => {
                    needed[i] = prefix;
                    needed[a] |= prefix;
                    needed[b] |= prefix;
                }
                Node::Neg(a) => needed[a] |= mask,
                Node::Constant(_) | Node::Exact(_) | Node::Input(_) => {}
            }
        }
        needed.into_boxed_slice()
    }

    fn enclosure(&self, index: usize, work: &mut Work) -> Checked<Ball> {
        let key = (work.precision, index);
        if let Some(known) = self
            .enclosures
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .get(&key)
        {
            work.charge()?;
            return Ok(known.clone());
        }
        let found = work.real(&self.exact[index])?;
        self.enclosures
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .insert(key, found.clone());
        Ok(found)
    }

    pub(crate) fn evaluate<const N: usize>(
        &self,
        input: &[[Ball; N]],
        coefficients: Coefficients,
        work: &mut Work,
    ) -> Checked<Vec<[Ball; N]>> {
        let masks =
            match coefficients {
                Coefficients::All => None,
                Coefficients::Center => Some(self.center.get_or_init(|| {
                    Self::coefficient_plan(
                        &self.nodes,
                        &self.outputs,
                        (0..ORDER)
                            .step_by(2)
                            .fold(0u32, |mask, k| mask | (1u32 << k)),
                    )
                })),
                Coefficients::GaussRemainder => Some(self.gauss_remainder.get_or_init(|| {
                    Self::coefficient_plan(&self.nodes, &self.outputs, 1u32 << gauss::ORDER)
                })),
                Coefficients::Remainder => Some(self.remainder.get_or_init(|| {
                    Self::coefficient_plan(&self.nodes, &self.outputs, 1u32 << ORDER)
                })),
            };
        let mut values: Vec<[Ball; N]> = Vec::with_capacity(self.nodes.len());
        for (index, node) in self.nodes.iter().enumerate() {
            work.dec.check_deadline()?;
            if let Node::Input(i) = node {
                values.push(input[*i].clone());
                continue;
            }
            let needed = |k: usize| masks.is_none_or(|masks| masks[index] & (1u32 << k) != 0);
            let mut value = work.zeros::<N>();
            match node {
                Node::Constant(r) => {
                    if needed(0) {
                        value[0] = work.rational(r)?;
                    }
                }
                Node::Exact(index) => value[0] = self.enclosure(*index, work)?,
                Node::Input(_) => unreachable!(),
                Node::Add(a, b) => {
                    for (k, coefficient) in value.iter_mut().enumerate() {
                        if needed(k) {
                            *coefficient = work.add(&values[*a][k], &values[*b][k])?;
                        }
                    }
                }
                Node::Neg(a) => {
                    for (k, coefficient) in value.iter_mut().enumerate() {
                        if needed(k) && !values[*a][k].is_exact_zero() {
                            work.charge()?;
                            *coefficient = -&values[*a][k];
                        }
                    }
                }
                Node::Mul(a, b) if a == b && N > 1 => {
                    let left = support(&values[*a]);
                    let right = left.reverse_bits();
                    let mut products: [Option<Ball>; N] = std::array::from_fn(|_| None);
                    for (k, coefficient) in value.iter_mut().enumerate() {
                        if !needed(k) {
                            continue;
                        }
                        let mut terms = left & (right >> (31 - k));
                        while terms != 0 {
                            let j = terms.trailing_zeros() as usize;
                            terms &= terms - 1;
                            let index = j.min(k - j);
                            if j == index {
                                products[index] =
                                    Some(work.mul_nonzero(&values[*a][j], &values[*a][k - j])?);
                            }
                            // Reuse products without reordering rounded additions.
                            if let Some(product) = &products[index] {
                                *coefficient = work.add(coefficient, product)?;
                            }
                        }
                    }
                }
                Node::Mul(a, b) if N == 1 => {
                    if needed(0) {
                        value[0] = work.mul(&values[*a][0], &values[*b][0])?;
                    }
                }
                Node::Mul(a, b) => {
                    let left = support(&values[*a]);
                    let right = support(&values[*b]).reverse_bits();
                    for (k, coefficient) in value.iter_mut().enumerate() {
                        if !needed(k) {
                            continue;
                        }
                        // Bit j is set exactly when both factors of the j-th
                        // term are nonzero. Visit them in the original order.
                        let mut terms = left & (right >> (31 - k));
                        while terms != 0 {
                            let j = terms.trailing_zeros() as usize;
                            terms &= terms - 1;
                            let product = work.mul_nonzero(&values[*a][j], &values[*b][k - j])?;
                            *coefficient = if coefficient.is_exact_zero() {
                                product
                            } else {
                                work.add(coefficient, &product)?
                            };
                        }
                    }
                }
                Node::Div(a, b) | Node::GaugeDiv(a, b) => {
                    if values[*b][0].contains_zero() {
                        return Err(if matches!(node, Node::GaugeDiv(..)) {
                            Stop::GaugeSplit
                        } else {
                            Stop::Split
                        });
                    }
                    if N == 1 {
                        value[0] = work.div(&values[*a][0], &values[*b][0])?;
                    } else if !values[*a].iter().all(Ball::is_exact_zero) {
                        let one = work.rational(&Rational::one())?;
                        let inverse = work.div(&one, &values[*b][0])?;
                        let order = values[*b]
                            .iter()
                            .rposition(|b| !b.is_exact_zero())
                            .unwrap_or(0);
                        for k in 0..N {
                            if !needed(k) {
                                continue;
                            }
                            let mut numerator = values[*a][k].clone();
                            for j in 1..=k.min(order) {
                                if !values[*b][j].is_exact_zero() && !value[k - j].is_exact_zero() {
                                    let product =
                                        work.mul_nonzero(&values[*b][j], &value[k - j])?;
                                    numerator = work.sub(&numerator, &product)?;
                                }
                            }
                            value[k] = work.mul(&numerator, &inverse)?;
                        }
                    }
                }
                Node::Sqrt(a) => {
                    value[0] = work.sqrt(&values[*a][0])?;
                    if value[0].contains_zero() {
                        return Err(Stop::Split);
                    }
                    if N > 1 {
                        let two = work.rational(&Rational::from_i64(2))?;
                        let denominator = work.mul(&two, &value[0])?;
                        let one = work.rational(&Rational::one())?;
                        let inverse = work.div(&one, &denominator)?;
                        let mut products: [Option<Ball>; N] = std::array::from_fn(|_| None);
                        for k in 1..N {
                            if !needed(k) {
                                continue;
                            }
                            let mut numerator = values[*a][k].clone();
                            for j in 1..k {
                                let index = j.min(k - j);
                                if j == index {
                                    products[index] = if !value[j].is_exact_zero()
                                        && !value[k - j].is_exact_zero()
                                    {
                                        Some(work.mul_nonzero(&value[j], &value[k - j])?)
                                    } else {
                                        None
                                    };
                                }
                                if let Some(product) = &products[index] {
                                    numerator = work.sub(&numerator, product)?;
                                }
                            }
                            value[k] = work.mul(&numerator, &inverse)?;
                        }
                    }
                }
                Node::Angle(a, b) => {
                    value[0] = angle(&values[*a][0], &values[*b][0], work)?;
                    if values[*b][0].contains_zero() {
                        return Err(Stop::Split);
                    }
                    // `sin g g' = -(cos g)'` gives each coefficient from its
                    // lower ones, with no composed arctangent to widen them.
                    for k in 1..N {
                        if !needed(k) {
                            continue;
                        }
                        let order = work.rational(&Rational::from_i64(k as i64))?;
                        let mut numerator = -&work.mul(&order, &values[*a][k])?;
                        for j in 1..k {
                            let weight = work.rational(&Rational::from_i64((k - j) as i64))?;
                            let term = work.mul(&values[*b][j], &value[k - j])?;
                            let term = work.mul(&weight, &term)?;
                            numerator = work.sub(&numerator, &term)?;
                        }
                        let denominator = work.mul(&order, &values[*b][0])?;
                        value[k] = work.div(&numerator, &denominator)?;
                    }
                }
            }
            values.push(value);
        }
        Ok(self.outputs.iter().map(|i| values[*i].clone()).collect())
    }

    /// The outputs at `input` with input `varying` set to each of `values`
    /// in turn, as [`Self::evaluate`] gives them one by one. Nodes that do
    /// not read the varying input are taken once.
    pub(crate) fn evaluate_varying(
        &self,
        input: &[Ball],
        varying: usize,
        values: &[Ball],
        work: &mut Work,
    ) -> Checked<Vec<Vec<Ball>>> {
        let mut depends = Vec::with_capacity(self.nodes.len());
        for node in self.nodes.iter() {
            depends.push(match node {
                Node::Input(i) => *i == varying,
                Node::Constant(_) | Node::Exact(_) => false,
                Node::Add(a, b)
                | Node::Mul(a, b)
                | Node::Div(a, b)
                | Node::GaugeDiv(a, b)
                | Node::Angle(a, b) => depends[*a] || depends[*b],
                Node::Neg(a) | Node::Sqrt(a) => depends[*a],
            });
        }
        let mut fixed: Vec<Option<Ball>> = Vec::with_capacity(self.nodes.len());
        for (index, node) in self.nodes.iter().enumerate() {
            work.dec.check_deadline()?;
            fixed.push(if depends[index] {
                None
            } else {
                Some(self.scalar(
                    node,
                    input,
                    |i| fixed[i].clone().expect("a fixed operand"),
                    work,
                )?)
            });
        }
        let mut found = Vec::with_capacity(values.len());
        for value in values {
            let mut point = input.to_vec();
            point[varying] = value.clone();
            let mut current: Vec<Option<Ball>> = fixed.clone();
            for (index, node) in self.nodes.iter().enumerate() {
                if !depends[index] {
                    continue;
                }
                work.dec.check_deadline()?;
                let ball = self.scalar(
                    node,
                    &point,
                    |i| current[i].clone().expect("an operand"),
                    work,
                )?;
                current[index] = Some(ball);
            }
            found.push(
                self.outputs
                    .iter()
                    .map(|output| current[*output].clone().expect("an output"))
                    .collect(),
            );
        }
        Ok(found)
    }

    /// One node at single values, as [`Self::evaluate`] computes it.
    fn scalar(
        &self,
        node: &Node,
        input: &[Ball],
        operand: impl Fn(usize) -> Ball,
        work: &mut Work,
    ) -> Checked<Ball> {
        Ok(match node {
            Node::Constant(r) => work.rational(r)?,
            Node::Exact(index) => self.enclosure(*index, work)?,
            Node::Input(i) => input[*i].clone(),
            Node::Add(a, b) => work.add(&operand(*a), &operand(*b))?,
            Node::Neg(a) => {
                let value = operand(*a);
                if value.is_exact_zero() {
                    value
                } else {
                    work.charge()?;
                    -&value
                }
            }
            Node::Mul(a, b) => work.mul(&operand(*a), &operand(*b))?,
            Node::Div(a, b) | Node::GaugeDiv(a, b) => {
                let divisor = operand(*b);
                if divisor.contains_zero() {
                    return Err(if matches!(node, Node::GaugeDiv(..)) {
                        Stop::GaugeSplit
                    } else {
                        Stop::Split
                    });
                }
                work.div(&operand(*a), &divisor)?
            }
            Node::Sqrt(a) => {
                let root = work.sqrt(&operand(*a))?;
                if root.contains_zero() {
                    return Err(Stop::Split);
                }
                root
            }
            Node::Angle(a, b) => {
                let sine = operand(*b);
                let value = angle(&operand(*a), &sine, work)?;
                if sine.contains_zero() {
                    return Err(Stop::Split);
                }
                value
            }
        })
    }

    pub(crate) fn point(
        &self,
        position: &[Ball; 3],
        extras: &[Ball],
        work: &mut Work,
    ) -> Checked<Vec<Ball>> {
        let mut input: Vec<[Ball; 1]> = position.iter().map(|b| [b.clone()]).collect();
        input.extend((0..3).map(|_| work.zeros()));
        input.extend(extras.iter().map(|b| [b.clone()]));
        Ok(self
            .evaluate(&input, Coefficients::All, work)?
            .into_iter()
            .map(|[value]| value)
            .collect())
    }

    pub(crate) fn panel(
        &self,
        piece: &TracePiece,
        a: &Rational,
        b: &Rational,
        work: &mut Work,
    ) -> Checked<Vec<Ball>> {
        let midpoint = (a + b).mul_pow2(-1);
        let center = work.rational(&midpoint)?;
        let range = work.interval(&a.clone().min(b.clone()), &a.clone().max(b.clone()))?;
        // Symmetric integration uses center orders 0, 2, ..., ORDER-2.
        // Only the whole-panel remainder needs the full order.
        let at_center = input::<{ ORDER - 1 }>(piece, &center, work)?;
        let on_range = input::<SIZE>(piece, &range, work)?;
        let center = self.evaluate(&at_center, Coefficients::Center, work)?;
        let range = self.evaluate(&on_range, Coefficients::Remainder, work)?;
        center
            .iter()
            .zip(&range)
            .map(|(c, r)| integrate(c, r, a, b, &midpoint, work))
            .collect()
    }

    /// As [`Self::panel`], for a caller that halves the panel itself where the trace has
    /// no enclosure over all of it.
    pub(crate) fn whole_panel(
        &self,
        piece: &TracePiece,
        a: &Rational,
        b: &Rational,
        work: &mut Work,
    ) -> Checked<Vec<Ball>> {
        let midpoint = (a + b).mul_pow2(-1);
        let range = work.interval(a, b)?;
        let jets = piece.taylor_about(&range, &midpoint, SIZE, work.dec)?;
        let [at_center, on_range] = jets.ok_or(Stop::Split)?;
        let at_center = inputs::<{ ORDER - 1 }>(&at_center, work)?;
        let on_range = inputs::<SIZE>(&on_range, work)?;
        let range = self.evaluate(&on_range, Coefficients::Remainder, work)?;
        let center = self.evaluate(&at_center, Coefficients::Center, work)?;
        center
            .iter()
            .zip(&range)
            .map(|(c, r)| integrate(c, r, a, b, &midpoint, work))
            .collect()
    }

    /// One panel of `x` from `a` to `b` of a program whose inputs are `cos t`
    /// and `sin t` for `t = pi x`.
    pub(crate) fn turning_panel(
        &self,
        a: &Rational,
        b: &Rational,
        work: &mut Work,
    ) -> Checked<Vec<Ball>> {
        let midpoint = (a + b).mul_pow2(-1);
        let center = work.rational(&midpoint)?;
        let range = work.interval(a, b)?;
        let at_center = turning::<{ ORDER - 1 }>(&center, work)?;
        let on_range = turning::<SIZE>(&range, work)?;
        let center = self.evaluate(&at_center, Coefficients::Center, work)?;
        let range = self.evaluate(&on_range, Coefficients::Remainder, work)?;
        center
            .iter()
            .zip(&range)
            .map(|(c, r)| integrate(c, r, a, b, &midpoint, work))
            .collect()
    }

    /// The same panel as a value range times its width.
    pub(crate) fn turning_rectangle(
        &self,
        a: &Rational,
        b: &Rational,
        work: &mut Work,
    ) -> Checked<Vec<Ball>> {
        let range = work.interval(a, b)?;
        let input = turning::<1>(&range, work)?;
        let width = work.rational(&(b - a))?;
        self.evaluate(&input, Coefficients::All, work)?
            .iter()
            .map(|j| work.mul(&j[0], &width))
            .collect()
    }

    /// Integrate a program whose sole input is the scalar parameter itself.
    /// The whole-panel Taylor coefficient encloses the complete remainder.
    pub(crate) fn parameter_panel(
        &self,
        a: &Rational,
        b: &Rational,
        rectangle: bool,
        work: &mut Work,
    ) -> Checked<Vec<Ball>> {
        let range = work.interval(a, b)?;
        if rectangle {
            let width = work.rational(&(b - a))?;
            return self
                .evaluate(&[[range]], Coefficients::All, work)?
                .iter()
                .map(|j| work.mul(&j[0], &width))
                .collect();
        }
        let midpoint = (a + b).mul_pow2(-1);
        let mut at_center = work.zeros::<{ ORDER - 1 }>();
        at_center[0] = work.rational(&midpoint)?;
        at_center[1] = work.rational(&Rational::one())?;
        let mut on_range = work.zeros::<SIZE>();
        on_range[0] = range;
        on_range[1] = work.rational(&Rational::one())?;
        let center = self.evaluate(&[at_center], Coefficients::Center, work)?;
        let range = self.evaluate(&[on_range], Coefficients::Remainder, work)?;
        center
            .iter()
            .zip(&range)
            .map(|(c, r)| integrate(c, r, a, b, &midpoint, work))
            .collect()
    }

    pub(crate) fn rectangle(
        &self,
        piece: &TracePiece,
        a: &Rational,
        b: &Rational,
        work: &mut Work,
    ) -> Checked<Vec<Ball>> {
        let range = work.interval(&a.clone().min(b.clone()), &a.clone().max(b.clone()))?;
        let coefficients = piece.taylor(&range, 1, work.dec)?;
        self.over_rectangle(&coefficients, a, b, work)
    }

    /// As [`Self::rectangle`], where the trace has an enclosure over all of the panel.
    pub(crate) fn whole_rectangle(
        &self,
        piece: &TracePiece,
        a: &Rational,
        b: &Rational,
        work: &mut Work,
    ) -> Checked<Vec<Ball>> {
        let range = work.interval(a, b)?;
        let middle = (a + b).mul_pow2(-1);
        let jets = piece.taylor_about(&range, &middle, 1, work.dec)?;
        let [_, coefficients] = jets.ok_or(Stop::Split)?;
        self.over_rectangle(&coefficients, a, b, work)
    }

    fn over_rectangle(
        &self,
        coefficients: &[[Ball; 3]],
        a: &Rational,
        b: &Rational,
        work: &mut Work,
    ) -> Checked<Vec<Ball>> {
        let mut input = Vec::with_capacity(6);
        for row in coefficients.iter().take(2) {
            for coefficient in row {
                input.push([coefficient.clone()]);
            }
        }
        let width = work.rational(&(b - a))?;
        self.evaluate(&input, Coefficients::All, work)?
            .iter()
            .map(|j| work.mul(&j[0], &width))
            .collect()
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn lifted_panel(
        &self,
        angular: &Program,
        piece: &TracePiece,
        a: &Rational,
        b: &Rational,
        start: &Ball,
        rectangle: bool,
        work: &mut Work,
    ) -> Checked<(Vec<Ball>, Ball)> {
        let midpoint = (a + b).mul_pow2(-1);
        let center_argument = work.rational(&midpoint)?;
        let range_argument = work.interval(&a.clone().min(b.clone()), &a.clone().max(b.clone()))?;
        let mut range_input = if rectangle {
            let coefficients = piece.taylor(&range_argument, 1, work.dec)?;
            coefficients
                .iter()
                .flat_map(|row| row.iter())
                .map(|b| {
                    let mut jet = work.zeros();
                    jet[0] = b.clone();
                    jet
                })
                .collect::<Vec<_>>()
        } else {
            input::<SIZE>(piece, &range_argument, work)?
        };
        let range_angular = angular
            .evaluate(&range_input, Coefficients::All, work)?
            .remove(0);
        let displacement = b - a;
        let offsets = work.interval(
            &displacement.clone().min(Rational::zero()),
            &displacement.clone().max(Rational::zero()),
        )?;
        let variation = work.mul(&range_angular[0], &offsets)?;
        let value_range = work.add(start, &variation)?;
        let mut angle_range = work.zeros();
        angle_range[0] = value_range;
        for k in 1..SIZE {
            let divisor = work.rational(&Rational::from_i64(k as i64))?;
            angle_range[k] = work.div(&range_angular[k - 1], &divisor)?;
        }
        range_input.push(angle_range);
        let coefficients = if rectangle {
            Coefficients::All
        } else {
            Coefficients::Remainder
        };
        let range = self.evaluate(&range_input, coefficients, work)?;
        if rectangle {
            let width = work.rational(&displacement)?;
            let increment = work.mul(&range_angular[0], &width)?;
            let end = work.add(start, &increment)?;
            let values = range
                .iter()
                .map(|j| work.mul(&j[0], &width))
                .collect::<Checked<_>>()?;
            return Ok((values, end));
        }
        let mut center_input = input::<SIZE>(piece, &center_argument, work)?;
        let center_angular = angular
            .evaluate(&center_input, Coefficients::All, work)?
            .remove(0);
        let increment = integrate(&center_angular, &range_angular, a, b, &midpoint, work)?;
        let half = integrate(
            &center_angular,
            &range_angular,
            a,
            &midpoint,
            &midpoint,
            work,
        )?;
        let mut angle_center = work.zeros();
        angle_center[0] = work.add(start, &half)?;
        for k in 1..SIZE {
            let divisor = work.rational(&Rational::from_i64(k as i64))?;
            angle_center[k] = work.div(&center_angular[k - 1], &divisor)?;
        }
        center_input.push(angle_center);
        let center = self.evaluate(&center_input, Coefficients::Center, work)?;
        let values = center
            .iter()
            .zip(&range)
            .map(|(c, r)| integrate(c, r, a, b, &midpoint, work))
            .collect::<Checked<_>>()?;
        Ok((values, work.add(start, &increment)?))
    }
}

fn input<const N: usize>(piece: &TracePiece, t: &Ball, work: &mut Work) -> Checked<Vec<[Ball; N]>> {
    // Piece 4's internal operations are excluded from the measurement work count.
    inputs(&piece.taylor(t, N, work.dec)?, work)
}

/// The positions and derivatives that a boundary form reads, from the trace's own
/// coefficients up to order `N`.
fn inputs<const N: usize>(coefficients: &[[Ball; 3]], work: &mut Work) -> Checked<Vec<[Ball; N]>> {
    let mut inputs = Vec::with_capacity(6);
    for (i, _) in coefficients[0].iter().enumerate() {
        inputs.push(std::array::from_fn(|k| coefficients[k][i].clone()));
    }
    for (i, _) in coefficients[0].iter().enumerate() {
        let mut derivative = work.zeros();
        for (k, coefficient) in derivative.iter_mut().enumerate() {
            let factor = work.rational(&Rational::from_i64((k + 1) as i64))?;
            *coefficient = work.mul(&coefficients[k + 1][i], &factor)?;
        }
        inputs.push(derivative);
    }
    Ok(inputs)
}

// Taylor coefficients of `cos(pi x)` and `sin(pi x)` about `x`, in `x`.
fn turning<const N: usize>(x: &Ball, work: &mut Work) -> Checked<Vec<[Ball; N]>> {
    let pi = work.pi()?;
    let t = work.mul(&pi, x)?;
    let mut cos = work.zeros::<N>();
    let mut sin = work.zeros::<N>();
    // A wide ball far from zero loses everything in a series about zero, so
    // the range goes through the addition formula about its own midpoint.
    let middle = work.rational(&t.mid())?;
    let reach = work.interval(&-t.rad(), &t.rad())?;
    let (near, across) = (reach.cos(), reach.sin());
    let (cosine, sine) = (middle.cos(), middle.sin());
    let [a, b] = [work.mul(&cosine, &near)?, work.mul(&sine, &across)?];
    cos[0] = work.sub(&a, &b)?;
    let [a, b] = [work.mul(&sine, &near)?, work.mul(&cosine, &across)?];
    sin[0] = work.add(&a, &b)?;
    for k in 1..N {
        let step = work.rational(&Rational::from_i64(k as i64))?;
        let step = work.div(&pi, &step)?;
        cos[k] = -&work.mul(&sin[k - 1], &step)?;
        sin[k] = work.mul(&cos[k - 1], &step)?;
    }
    Ok(vec![cos, sin])
}

fn integrate(
    center: &[Ball],
    range: &Jet,
    a: &Rational,
    b: &Rational,
    midpoint: &Rational,
    work: &mut Work,
) -> Checked<Ball> {
    let left = a - midpoint;
    let right = b - midpoint;
    let mut result = work.zero.clone();
    for (k, coefficient) in center.iter().enumerate().take(ORDER) {
        let power = i32::try_from(k + 1).unwrap();
        let factor = (right.pow(power).unwrap() - left.pow(power).unwrap())
            / Rational::from_i64(i64::from(power));
        let factor = work.rational(&factor)?;
        let term = work.mul(coefficient, &factor)?;
        result = work.add(&result, &term)?;
    }
    // ORDER is even, so the integral of the nonnegative remainder weight
    // multiplies the whole-range Taylor coefficient without changing its sign.
    let power = (ORDER + 1) as i32;
    let factor = (right.pow(power).unwrap() - left.pow(power).unwrap())
        / Rational::from_i64(i64::from(power));
    let factor = work.rational(&factor)?;
    let remainder = work.mul(&range[ORDER], &factor)?;
    let truncation = remainder.mid().abs() + remainder.rad();
    if truncation > result.hi() - result.lo() {
        work.quadrature_dominates = true;
    }
    work.add(&result, &remainder)
}

pub(crate) fn angle(cosine: &Ball, sine: &Ball, work: &mut Work) -> Checked<Ball> {
    if !cosine.contains_zero() {
        let ratio = work.div(sine, cosine)?;
        let angle = work.atan(&ratio)?;
        if cosine.hi() < Rational::zero() {
            let pi = work.pi()?;
            work.add(&angle, &pi)
        } else {
            Ok(angle)
        }
    } else if !sine.contains_zero() {
        let ratio = work.div(cosine, sine)?;
        let angle = work.atan(&ratio)?;
        let pi = work.pi()?;
        let two = work.rational(&Rational::from_i64(2))?;
        let half = work.div(&pi, &two)?;
        let half = if sine.hi() < Rational::zero() {
            let minus = work.rational(&Rational::from_i64(-1))?;
            work.mul(&half, &minus)?
        } else {
            half
        };
        work.sub(&half, &angle)
    } else {
        Err(Stop::Split)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn polynomial_square_and_positive_root_preserve_zero_coefficients() {
        let policy = BudgetPolicy::default();
        let dec = Decider::new(policy);
        let mut work = Work::new(&policy, 128, policy.max_work, &dec).unwrap();
        let builder = Builder::default();
        let x = builder.input(0);
        let program = builder.finish(&[x.square(), x.sqrt()]);
        // Input is (1 + t - t^3)^2. The outputs are its square and
        // its positive square root near t=0, through degree six.
        let input =
            [1, 2, 1, -2, -2, 0, 1].map(|n| Ball::from_rational(&Rational::from_i64(n), 128));
        let actual = program
            .evaluate(&[input], Coefficients::All, &mut work)
            .unwrap();
        for (row, expected) in [[1, 4, 6, 0, -11, -12, 2], [1, 1, 0, -1, 0, 0, 0]]
            .iter()
            .enumerate()
        {
            for (k, coefficient) in expected.iter().enumerate() {
                assert!(actual[row][k].contains(&Rational::from_i64(*coefficient)));
            }
        }
    }

    #[test]
    fn sparse_products_keep_convolution_order_and_budget() {
        let policy = BudgetPolicy::default();
        let dec = Decider::new(policy);
        let mut work = Work::new(&policy, 12, policy.max_work, &dec).unwrap();
        let mut reference = Work::new(&policy, 12, policy.max_work, &dec).unwrap();
        let builder = Builder::default();
        let (a, b) = (builder.input(0), builder.input(1));
        let program = builder.finish(&[a * b]);
        let inputs = [[1, 1, 0, -17, 0, 41, 0], [1, 0, 31, 0, -5, 0, 1]]
            .map(|row| row.map(|n| Ball::from_rational(&Rational::from_ratio(n, 13).unwrap(), 12)));
        let actual = program
            .evaluate(&inputs, Coefficients::All, &mut work)
            .unwrap();
        for (k, value) in actual[0].iter().enumerate() {
            let mut expected = reference.rational(&Rational::zero()).unwrap();
            for j in 0..=k {
                let product = reference.mul(&inputs[0][j], &inputs[1][k - j]).unwrap();
                expected = reference.add(&expected, &product).unwrap();
            }
            assert_eq!((value.mid(), value.rad()), (expected.mid(), expected.rad()));
        }
        assert_eq!(work.remaining(), reference.remaining());
    }

    #[test]
    fn an_angle_from_its_cosine_and_sine_is_the_angle() {
        let policy = BudgetPolicy::default();
        let dec = Decider::new(policy);
        let mut work = Work::new(&policy, 128, policy.max_work, &dec).unwrap();
        let builder = Builder::default();
        let program = builder.finish(&[builder.input(0).angle_to(builder.input(1))]);
        // With cos and sin of `t + h` as inputs, the output is `t + h` exactly.
        let t = Rational::from_ratio(3, 4).unwrap();
        let base = Ball::from_rational(&t, 128);
        let mut cos: [Ball; 9] = std::array::from_fn(|_| base.cos());
        let mut sin: [Ball; 9] = std::array::from_fn(|_| base.sin());
        for k in 1..9 {
            let step = Ball::from_rational(&Rational::from_i64(k as i64), 128);
            cos[k] = -&sin[k - 1].checked_div(&step).unwrap();
            sin[k] = cos[k - 1].checked_div(&step).unwrap();
        }
        let actual = program
            .evaluate(&[cos, sin], Coefficients::All, &mut work)
            .unwrap();
        assert!(actual[0][0].contains(&t));
        assert!(actual[0][1].contains(&Rational::one()));
        for coefficient in &actual[0][2..] {
            assert!(coefficient.contains(&Rational::zero()));
            assert!(coefficient.rad() < Rational::from_ratio(1, 1_000_000).unwrap());
        }
    }

    #[test]
    fn symmetric_panel_retains_the_signed_order_twenty_remainder() {
        let policy = BudgetPolicy::default();
        let dec = Decider::new(policy);
        let mut work = Work::new(&policy, 128, policy.max_work, &dec).unwrap();
        let center: [Ball; ORDER - 1] = std::array::from_fn(|k| {
            let coefficient = (k as i64 + 1) * if k % 2 == 0 { 1 } else { -1 };
            Ball::from_rational(&Rational::from_i64(coefficient), 128)
        });
        // The ten even center terms each integrate to 2 on [-1,1].
        // The order-20 term contributes +2 or -2, not a zero odd moment.
        for sign in [-1, 1] {
            let mut range = work.zeros();
            range[ORDER] = Ball::from_rational(&Rational::from_i64(sign * 21), 128);
            let value = integrate(
                &center,
                &range,
                &Rational::from_i64(-1),
                &Rational::one(),
                &Rational::zero(),
                &mut work,
            )
            .unwrap();
            assert!(value.contains(&Rational::from_i64(20 + sign * 2)));
        }
    }

    #[test]
    fn selected_coefficients_preserve_recurrence_and_constant_division() {
        let policy = BudgetPolicy::default();
        let dec = Decider::new(policy);
        let mut work = Work::new(&policy, 128, policy.max_work, &dec).unwrap();
        let builder = Builder::default();
        let x = builder.input(0);
        let program = builder.finish(&[x.sqrt(), builder.k(1) / x, x / builder.k(3)]);
        let one = Rational::one();
        let half = one.mul_pow2(-6);
        // x(t) = (1+t)^2. Its positive root integrates to 2h on [-h,h];
        // its reciprocal integrates to 1/(1-h) - 1/(1+h).
        let mut at_center = work.zeros::<{ ORDER - 1 }>();
        for (coefficient, value) in at_center.iter_mut().zip([1, 2, 1]) {
            *coefficient = work.rational(&Rational::from_i64(value)).unwrap();
        }
        let lower = &one - &half;
        let upper = &one + &half;
        let mut on_range = work.zeros::<SIZE>();
        on_range[0] = work
            .interval(&(&lower * &lower), &(&upper * &upper))
            .unwrap();
        on_range[1] = work
            .interval(&lower.mul_pow2(1), &upper.mul_pow2(1))
            .unwrap();
        on_range[2] = work.rational(&one).unwrap();
        let center = program
            .evaluate(&[at_center], Coefficients::Center, &mut work)
            .unwrap();
        let range = program
            .evaluate(&[on_range], Coefficients::Remainder, &mut work)
            .unwrap();
        let three = Rational::from_i64(3);
        let cubic = &(&half * &half) * &half;
        let quadratic_integral = &half.mul_pow2(1) + &(&cubic.mul_pow2(1) / &three);
        let expected = [
            half.mul_pow2(1),
            &half.mul_pow2(1) / &(&one - &(&half * &half)),
            &quadratic_integral / &three,
        ];
        for ((center, range), expected) in center.iter().zip(&range).zip(expected) {
            let value = integrate(
                center,
                range,
                &(-&half),
                &half,
                &Rational::zero(),
                &mut work,
            )
            .unwrap();
            assert!(value.contains(&expected));
            assert!(value.hi() - value.lo() < one.mul_pow2(-50));
        }
    }

    #[test]
    fn selected_remainders_do_not_erase_undefined_low_orders() {
        let policy = BudgetPolicy::default();
        let dec = Decider::new(policy);
        let mut work = Work::new(&policy, 128, policy.max_work, &dec).unwrap();
        let builder = Builder::default();
        let x = builder.input(0);
        for (expression, value) in [(builder.k(0) / x, 0), (x.sqrt(), -1)] {
            let program = builder.finish(&[expression]);
            let mut input = work.zeros::<SIZE>();
            input[0] = work.rational(&Rational::from_i64(value)).unwrap();
            assert!(matches!(
                program.evaluate(&[input], Coefficients::Remainder, &mut work),
                Err(Stop::Split)
            ));
        }
    }
}
