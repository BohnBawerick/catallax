//! The short texts a parsed document is made of.

/// Bytes a [`Text`] keeps in its own place.
const HELD: usize = 22;

/// A text that is kept in its own place when it is short.
///
/// Nearly every number, enumeration and type name of a document is, and a
/// large document has tens of millions of them. Each allocation costs 32 bytes
/// of memory at the least.
#[derive(Clone)]
pub(crate) enum Text {
    Held { length: u8, bytes: [u8; HELD] },
    Away(Box<str>),
}

impl Text {
    pub fn as_str(&self) -> &str {
        match self {
            Text::Held { length, bytes } => {
                std::str::from_utf8(&bytes[..usize::from(*length)]).expect("copied from a text")
            }
            Text::Away(text) => text,
        }
    }
}

impl From<&str> for Text {
    fn from(text: &str) -> Self {
        let mut bytes = [0; HELD];
        match bytes.get_mut(..text.len()) {
            Some(place) => {
                place.copy_from_slice(text.as_bytes());
                Text::Held {
                    length: text.len() as u8,
                    bytes,
                }
            }
            None => Text::Away(text.into()),
        }
    }
}

impl From<String> for Text {
    fn from(text: String) -> Self {
        if text.len() > HELD {
            Text::Away(text.into())
        } else {
            text.as_str().into()
        }
    }
}

impl From<Text> for String {
    fn from(text: Text) -> Self {
        match text {
            Text::Held { .. } => text.as_str().into(),
            Text::Away(text) => text.into(),
        }
    }
}

impl std::ops::Deref for Text {
    type Target = str;
    fn deref(&self) -> &str {
        self.as_str()
    }
}

impl PartialEq for Text {
    fn eq(&self, other: &Self) -> bool {
        self.as_str() == other.as_str()
    }
}
impl Eq for Text {}

impl PartialEq<str> for Text {
    fn eq(&self, other: &str) -> bool {
        self.as_str() == other
    }
}
impl PartialEq<&str> for Text {
    fn eq(&self, other: &&str) -> bool {
        self.as_str() == *other
    }
}

impl std::fmt::Debug for Text {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.as_str().fmt(f)
    }
}
impl std::fmt::Display for Text {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self)
    }
}

#[cfg(test)]
mod tests {
    use super::Text;

    #[test]
    fn a_text_reads_back_whole_on_either_side_of_the_held_length() {
        for text in [
            "",
            "T",
            "-0.123456789012345E-12",
            "-0.1234567890123456E-12",
            "é23456789012345678901",
            "é234567890123456789012",
            "B_SPLINE_CURVE_WITH_KNOTS",
        ] {
            for held in [Text::from(text), Text::from(text.to_owned())] {
                assert_eq!(held, text);
                assert_eq!(matches!(held, Text::Held { .. }), text.len() <= 22);
                assert_eq!(String::from(held), text);
            }
        }
    }

    #[test]
    fn a_parameter_takes_thirty_two_bytes() {
        assert_eq!(size_of::<Text>(), 24);
        assert_eq!(size_of::<super::super::Param>(), 32);
    }
}
