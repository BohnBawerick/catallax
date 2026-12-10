//! Appearance that exchange files attach to faces.

use catallax_numbers::Rational;

/// A face's colour and layer as an exchange file states them. A model does
/// not store appearance: readers return it by face key and writers take it
/// by face.
#[derive(Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
pub struct FaceStyle {
    /// Red, green and blue, each from 0 to 1.
    pub colour: Option<[Rational; 3]>,
    /// The layer's name. An IGES level is named by its number.
    pub layer: Option<String>,
}
