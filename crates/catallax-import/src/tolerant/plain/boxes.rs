//! The nearest point of a spline, with no place left out.
//!
//! A span of a spline lies inside the box around its control points, so the
//! box's distance is a bound on how near the span can come. The spans are
//! searched nearest box first, until the next box is farther than what was
//! found. Samples alone cannot say that: a thread of two hundred spans passes
//! close to a point many times between them.

use super::*;

/// The boxes of a spline's spans and, once a span is searched, points of it.
#[derive(Debug)]
pub(super) struct Boxes<T> {
    boxes: Vec<[V3; 2]>,
    samples: Vec<OnceLock<Vec<(T, V3)>>>,
}
impl<T: Copy> Boxes<T> {
    /// From the controls of each span, which carry their weight.
    pub(super) fn of<'a, S>(spans: impl Iterator<Item = S>, meter: &mut Meter) -> Self
    where
        S: Iterator<Item = &'a [f64; 4]>,
    {
        let mut boxes = Vec::new();
        for controls in spans {
            let mut around = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
            for control in controls {
                meter.add(12);
                for axis in 0..3 {
                    let at = control[axis] / control[3];
                    around[0][axis] = around[0][axis].min(at);
                    around[1][axis] = around[1][axis].max(at);
                }
            }
            boxes.push(around);
        }
        let samples = boxes.iter().map(|_| OnceLock::new()).collect();
        Self { boxes, samples }
    }
    /// The spans with how near each can come, nearest first.
    pub(super) fn order(&self, target: V3, meter: &mut Meter) -> Vec<(f64, usize)> {
        meter.add(16 * self.boxes.len());
        let mut order: Vec<(f64, f64, usize)> = self
            .boxes
            .iter()
            .enumerate()
            .map(|(span, [low, high])| {
                let out = std::array::from_fn(|axis| {
                    (low[axis] - target[axis])
                        .max(target[axis] - high[axis])
                        .max(0.0)
                });
                let middle =
                    std::array::from_fn(|axis| 0.5 * (low[axis] + high[axis]) - target[axis]);
                (norm(out), norm(middle), span)
            })
            .collect();
        // Of the boxes a point is inside, the one it is most inside.
        order.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
        order
            .into_iter()
            .map(|(near, _, span)| (near, span))
            .collect()
    }
    pub(super) fn unread(&self, span: usize) -> bool {
        self.samples[span].get().is_none()
    }
    /// Where to start in a span: its samples, in rows of the length given,
    /// that no neighbour is nearer than.
    pub(super) fn starts(
        &self,
        span: usize,
        row: usize,
        target: V3,
        sample: impl FnOnce() -> Vec<(T, V3)>,
        meter: &mut Meter,
    ) -> Vec<T> {
        let samples = self.samples[span].get_or_init(sample);
        meter.add(24 * samples.len());
        let near = samples
            .iter()
            .map(|(at, point)| (norm(sub(*point, target)), *at))
            .collect();
        nearest_starts(&[(row, near)], 1)
    }
}
impl Knots {
    /// The controls a span is made of.
    pub(super) fn window(&self, span: usize) -> std::ops::RangeInclusive<usize> {
        self.spans[span] - self.degree..=self.spans[span]
    }
    /// How many samples a span has.
    pub(super) fn each(&self) -> usize {
        (self.degree + 1).min(6)
    }
    /// Parameters spread over a span.
    pub(super) fn spread(&self, span: usize) -> impl Iterator<Item = f64> + use<> {
        let index = self.spans[span];
        let [low, high] = [self.knots[index], self.knots[index + 1]];
        let each = self.each();
        (0..each).map(move |part| low + (high - low) * (part as f64 + 0.5) / each as f64)
    }
}
