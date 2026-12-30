//! How far the edges of a body are from its faces, as they were measured.
//!
//! The reader of a file and the check of a written result measure every edge
//! against its faces. This keeps what they found and measures nothing.

/// A gap and where it is.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Gap {
    /// The distance, with what binary64 loses in it.
    pub gap_mm: f64,
    /// A point of the body where it is that wide.
    pub at_mm: [f64; 3],
}

impl Gap {
    /// The wider of two, and of two alike the first.
    pub(crate) fn wider(self, other: Self) -> Self {
        if other.gap_mm > self.gap_mm {
            other
        } else {
            self
        }
    }
}

/// The widest gap between an edge and one of its faces.
#[derive(Clone, Debug, PartialEq)]
pub struct FaceGap {
    /// The face, by its name in the body.
    pub face: String,
    /// The widest gap over the whole edge.
    pub widest: Gap,
}

/// What was measured of one edge.
#[derive(Clone, Debug, PartialEq)]
pub struct EdgeGap {
    /// The edge, by its name in the body.
    pub edge: String,
    /// One for each face the edge joins. Empty where it was not measured, as on
    /// an edge of no length.
    pub faces: Vec<FaceGap>,
    /// The worse of the corners at its ends: how far one is from the curve's end or
    /// from a face. A corner that was put where its flats meet counts as far off as
    /// the file has it.
    pub corner: Option<Gap>,
}

impl EdgeGap {
    pub(crate) fn unmeasured(edge: &str) -> Self {
        Self {
            edge: edge.to_owned(),
            faces: Vec::new(),
            corner: None,
        }
    }
    /// Keeps the widest gap from a face, also where the edge is on it twice.
    pub(crate) fn meets(&mut self, face: &str, gap: Gap) {
        match self.faces.iter_mut().find(|known| known.face == face) {
            Some(known) => known.widest = known.widest.wider(gap),
            None => self.faces.push(FaceGap {
                face: face.to_owned(),
                widest: gap,
            }),
        }
    }
    pub(crate) fn ends(&mut self, gap: Gap) {
        self.corner = Some(self.corner.map_or(gap, |known| known.wider(gap)));
    }
}
