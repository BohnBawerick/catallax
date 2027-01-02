//! Bicubic heights over a plane, and the rows with which a fit finds them.

use super::{Axis, Knot};

const CUBIC: usize = 3;

/// Four points of Gauss on a span from -1 to 1, each with its weight.
const GAUSS: [(f64, f64); 4] = [
    (-0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
    (-0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
    (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
    (0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
];

/// One number for each of the 16 controls of a cell, the second direction fastest.
pub type CellRow = [f64; 16];

fn product(b: &[f64], c: &[f64]) -> CellRow {
    std::array::from_fn(|k| b[k / 4] * c[k % 4])
}

/// The cells that two cubic knot vectors cut a rectangle into. A cell is named by
/// the span it has in each direction.
#[derive(Clone, Copy, Debug)]
pub struct Cells<'a>([Axis<'a>; 2]);

impl<'a> Cells<'a> {
    /// `None` where one of the two is no cubic knot vector.
    pub fn new(knots: &'a [Vec<f64>; 2]) -> Option<Self> {
        let axis = |k: &'a [f64]| Axis::new(CUBIC, k, k.len().checked_sub(CUBIC + 1)?);
        Some(Self([axis(&knots[0])?, axis(&knots[1])?]))
    }
    fn taken(knots: &'a [Vec<f64>; 2]) -> Self {
        let axis = |k: &'a [f64]| Axis::taken(CUBIC, k, &[], k.len() - CUBIC - 1);
        Self([axis(&knots[0]), axis(&knots[1])])
    }
    /// How many controls there are each way.
    pub fn controls(&self) -> [usize; 2] {
        self.0.map(|axis| axis.count())
    }
    /// How many cells there are each way.
    pub fn count(&self) -> [usize; 2] {
        self.controls().map(|count| count - CUBIC)
    }
    /// The sides of the whole rectangle.
    pub fn size(&self) -> [f64; 2] {
        self.0.map(|axis| {
            let [low, high] = axis.domain();
            high - low
        })
    }
    /// The cell that holds a place.
    pub fn cell(&self, at: [f64; 2]) -> [usize; 2] {
        std::array::from_fn(|i| self.0[i].span(at[i], Knot::Starts))
    }
    /// The sides of a cell.
    pub fn sides(&self, cell: [usize; 2]) -> [f64; 2] {
        std::array::from_fn(|i| self.0[i].width(cell[i], cell[i] + 1))
    }
    /// The cell of a place, and the share each of its controls has in the height.
    pub fn row(&self, at: [f64; 2]) -> ([usize; 2], CellRow) {
        let cell = self.cell(at);
        let [b] = self.0[0].rows::<1>(cell[0], at[0]);
        let [c] = self.0[1].rows::<1>(cell[1], at[1]);
        (cell, product(&b, &c))
    }
    /// The same, with the shares in both slopes.
    pub fn row_and_slopes(&self, at: [f64; 2]) -> ([usize; 2], [CellRow; 3]) {
        let cell = self.cell(at);
        let [b, db] = self.0[0].rows::<2>(cell[0], at[0]);
        let [c, dc] = self.0[1].rows::<2>(cell[1], at[1]);
        (cell, [product(&b, &c), product(&db, &c), product(&b, &dc)])
    }
    /// The sum over the rectangle by four points of Gauss each way, `times` as much
    /// of it: gives each point's cell, place and weight, and the shares in the second
    /// derivatives, twice by the first, once by each, twice by the second.
    pub fn bends(&self, times: f64, mut take: impl FnMut([usize; 2], [f64; 2], f64, [CellRow; 3])) {
        let spans: [Vec<usize>; 2] = std::array::from_fn(|i| self.0[i].spans().collect());
        let rows: [Vec<_>; 2] = std::array::from_fn(|i| {
            let (axis, knots) = (&self.0[i], self.0[i].knots);
            let of = |&s: &usize| {
                let (a, b) = (knots[s], knots[s + 1]);
                GAUSS.map(|(x, _)| axis.rows::<3>(s, (a + b + x * (b - a)) / 2.0))
            };
            spans[i].iter().map(of).collect()
        });
        for (&p, across) in spans[0].iter().zip(&rows[0]) {
            for (&q, along) in spans[1].iter().zip(&rows[1]) {
                let [w, h] = self.sides([p, q]);
                let scale = times * w * h / 4.0;
                for (x, bx) in GAUSS.iter().zip(across) {
                    for (y, by) in GAUSS.iter().zip(along) {
                        let at = [
                            self.0[0].knots[p] + w * (1.0 + x.0) / 2.0,
                            self.0[1].knots[q] + h * (1.0 + y.0) / 2.0,
                        ];
                        let shares = [
                            product(&bx[2], &by[0]),
                            product(&bx[1], &by[1]),
                            product(&bx[0], &by[2]),
                        ];
                        take([p, q], at, scale * x.1 * y.1, shares);
                    }
                }
            }
        }
    }
}

/// A height over each place of a rectangle: a bicubic spline without weights.
#[derive(Clone, Debug, PartialEq)]
pub struct Heights {
    knots: [Vec<f64>; 2],
    /// Of the controls, one row after another along the second direction.
    values: Vec<f64>,
}

impl Heights {
    /// `None` where the knots are none, or none for so many controls.
    pub fn new(knots: [Vec<f64>; 2], values: Vec<f64>) -> Option<Self> {
        let [m, n] = Cells::new(&knots)?.controls();
        (values.len() == m * n).then_some(Self { knots, values })
    }
    /// The full knot vectors.
    pub fn knots(&self) -> &[Vec<f64>; 2] {
        &self.knots
    }
    /// The cells it has.
    pub fn cells(&self) -> Cells<'_> {
        Cells::taken(&self.knots)
    }
    /// Its controls with their places, a row for each along the first direction. A
    /// linear function's control is its value at the mean of the knots inside it.
    pub fn controls(&self) -> Vec<Vec<[f64; 3]>> {
        let [first, second] = self.cells().0;
        self.values
            .chunks(second.count)
            .enumerate()
            .map(|(i, row)| {
                row.iter()
                    .enumerate()
                    .map(|(j, z)| [first.mean(i), second.mean(j), *z])
                    .collect()
            })
            .collect()
    }
    /// The height at a place and its two slopes. Past its own knots it goes straight on.
    pub fn jet(&self, at: [f64; 2]) -> (f64, [f64; 2]) {
        let axes = self.cells().0;
        let inside: [f64; 2] = std::array::from_fn(|i| {
            let [low, high] = axes[i].domain();
            at[i].clamp(low, high)
        });
        let spans: [usize; 2] = std::array::from_fn(|i| axes[i].span(inside[i], Knot::Starts));
        let [b, db] = axes[0].rows::<2>(spans[0], inside[0]);
        let [c, dc] = axes[1].rows::<2>(spans[1], inside[1]);
        let (mut z, mut slope) = (0.0, [0.0; 2]);
        for i in 0..4 {
            let row = (spans[0] - 3 + i) * axes[1].count + spans[1] - 3;
            let (mut value, mut along) = (0.0, 0.0);
            for j in 0..4 {
                let h = self.values[row + j];
                value += c[j] * h;
                along += dc[j] * h;
            }
            z += b[i] * value;
            slope[0] += db[i] * value;
            slope[1] += b[i] * along;
        }
        for i in 0..2 {
            z += slope[i] * (at[i] - inside[i]);
        }
        (z, slope)
    }
    /// The second derivatives at a place: twice by the first direction, once by each,
    /// twice by the second. None past its own knots.
    pub fn bend(&self, at: [f64; 2]) -> [f64; 3] {
        let axes = self.cells().0;
        let past = |i: usize| {
            let [low, high] = axes[i].domain();
            at[i] < low || at[i] > high
        };
        if past(0) || past(1) {
            return [0.0; 3];
        }
        let spans: [usize; 2] = std::array::from_fn(|i| axes[i].span(at[i], Knot::Starts));
        let b = axes[0].rows::<3>(spans[0], at[0]);
        let c = axes[1].rows::<3>(spans[1], at[1]);
        let sum = |i: usize, j: usize| -> f64 {
            (0..16)
                .map(|k| {
                    let row = (spans[0] - 3 + k / 4) * axes[1].count + spans[1] - 3;
                    b[i][k / 4] * c[j][k % 4] * self.values[row + k % 4]
                })
                .sum()
        };
        [sum(2, 0), sum(1, 1), sum(0, 2)]
    }
    /// How unevenly it bends about a cell in each direction: how far the third
    /// derivative jumps to the next cells, as a height over this one. A cubic's own
    /// is one number, so the jump shows what a narrower cell would take up.
    pub fn uneven(&self, cell: [usize; 2]) -> [f64; 2] {
        let axes = self.cells().0;
        std::array::from_fn(|i| {
            let third = |span: usize| {
                let other = cell[1 - i];
                let line = |k: usize| -> [f64; 4] {
                    std::array::from_fn(|n| {
                        let (along, across) = (span - 3 + n, other - 3 + k);
                        let [r, c] = if i == 0 {
                            [along, across]
                        } else {
                            [across, along]
                        };
                        self.values[r * axes[1].count + c]
                    })
                };
                (0..4).map(|k| axes[i].last(span, &line(k))).sum::<f64>() / 4.0
            };
            let here = third(cell[i]);
            let mut jump = 0.0f64;
            if cell[i] > CUBIC {
                jump = jump.max((third(cell[i] - 1) - here).abs());
            }
            if cell[i] + 1 < axes[i].count {
                jump = jump.max((third(cell[i] + 1) - here).abs());
            }
            jump * axes[i].width(cell[i], cell[i] + 1).powi(3)
        })
    }
    /// The knots with these spans of each direction halved. They are given once each,
    /// the lowest first.
    pub fn halved(&self, spans: &[Vec<usize>; 2]) -> [Vec<f64>; 2] {
        std::array::from_fn(|i| {
            let mut knots = self.knots[i].clone();
            for &span in spans[i].iter().rev() {
                knots.insert(span + 1, (knots[span] + knots[span + 1]) / 2.0);
            }
            knots
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn uneven_knots() -> [Vec<f64>; 2] {
        [
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.5, 4.0, 4.0, 4.0, 4.0],
            vec![-1.0, -1.0, -1.0, -1.0, 0.5, 2.0, 2.0, 2.0, 2.0],
        ]
    }

    fn wavy() -> Heights {
        let values = (0..30).map(|i| f64::from(i * i % 11) - 4.0).collect();
        Heights::new(uneven_knots(), values).expect("30 controls")
    }

    #[test]
    fn a_plane_comes_back_from_the_places_of_its_controls() {
        let blank = Heights::new(uneven_knots(), vec![0.0; 30]).expect("30 controls");
        let plane = |x: f64, y: f64| 2.0 * x - 0.5 * y + 3.0;
        let places = blank.controls().concat();
        let values = places.iter().map(|[x, y, _]| plane(*x, *y)).collect();
        let heights = Heights::new(uneven_knots(), values).expect("30 controls");
        // Inside, and past the knots, where it goes straight on.
        for [x, y] in [[0.0, -1.0], [1.7, 0.9], [4.0, 2.0], [5.0, -3.0]] {
            let (z, [dx, dy]) = heights.jet([x, y]);
            assert!((z - plane(x, y)).abs() < 1e-13);
            assert!((dx - 2.0).abs() < 1e-13 && (dy + 0.5).abs() < 1e-13);
        }
    }

    #[test]
    fn slopes_and_bends_are_the_steps_of_the_heights() {
        let heights = wavy();
        let step = 1e-5;
        for [x, y] in [[0.4, -0.3], [1.7, 0.9], [3.2, 1.6]] {
            let (_, slope) = heights.jet([x, y]);
            let bend = heights.bend([x, y]);
            let ahead = [heights.jet([x + step, y]), heights.jet([x, y + step])];
            let behind = [heights.jet([x - step, y]), heights.jet([x, y - step])];
            let by = |a: f64, b: f64| (a - b) / (2.0 * step);
            for i in 0..2 {
                assert!((by(ahead[i].0, behind[i].0) - slope[i]).abs() < 1e-6);
                for (k, own) in [bend[i], bend[i + 1]].into_iter().enumerate() {
                    assert!((by(ahead[i].1[k], behind[i].1[k]) - own).abs() < 1e-5);
                }
            }
        }
        assert_eq!(heights.bend([4.1, 0.0]), [0.0; 3]);
    }

    #[test]
    fn rows_give_the_height_its_slopes_and_its_bends() {
        let heights = wavy();
        let cells = heights.cells();
        let sum = |cell: [usize; 2], row: &CellRow| -> f64 {
            let value = |k: usize| heights.values[(cell[0] - 3 + k / 4) * 5 + cell[1] - 3 + k % 4];
            row.iter().enumerate().map(|(k, x)| x * value(k)).sum()
        };
        let at = [1.7, 0.9];
        let (z, slope) = heights.jet(at);
        let (cell, row) = cells.row(at);
        assert!((sum(cell, &row) - z).abs() < 1e-12);
        let (cell, rows) = cells.row_and_slopes(at);
        for (row, own) in rows.iter().zip([z, slope[0], slope[1]]) {
            assert!((sum(cell, row) - own).abs() < 1e-12);
        }
        let mut area = 0.0;
        cells.bends(2.0, |cell, at, weight, rows| {
            area += weight;
            for (row, own) in rows.iter().zip(heights.bend(at)) {
                assert!((sum(cell, row) - own).abs() < 1e-10);
            }
        });
        assert!((area - 2.0 * 4.0 * 3.0).abs() < 1e-12);
    }

    #[test]
    fn a_cubic_is_even_and_a_halved_span_keeps_its_neighbours() {
        let knots = uneven_knots();
        let axis = Axis::new(3, &knots[0], 6).expect("knots");
        let line = [0.3, -1.0, 2.0, 0.7];
        let rows = axis.rows::<4>(4, 1.9);
        let third: f64 = rows[3].iter().zip(line).map(|(a, b)| a * b).sum();
        assert!((axis.last(4, &line) - third).abs() < 1e-12);

        let plain = Heights::new(knots, vec![1.0; 30]).expect("30 controls");
        assert_eq!(plain.uneven([4, 3]), [0.0; 2]);
        assert!(wavy().uneven([4, 3])[0] > 0.0);
        let [x, y] = plain.halved(&[vec![3, 5], vec![]]);
        assert_eq!(x[3..9], [0.0, 0.5, 1.0, 2.5, 3.25, 4.0]);
        assert_eq!(y, plain.knots()[1]);
    }
}
