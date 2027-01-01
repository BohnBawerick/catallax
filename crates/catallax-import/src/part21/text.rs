//! The words of a Part 21 file, held in 16 bytes each.

use std::borrow::Borrow;
use std::fmt;
use std::ops::Deref;
use std::sync::Arc;

use catallax_numbers::Rational;

/// A type name or an enumeration value. One file uses a few hundred, so all places
/// share the letters of each.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct Name(Arc<str>);

/// A string.
#[derive(Clone, PartialEq, Eq, Default)]
pub(crate) struct Text(Box<str>);

macro_rules! text {
    ($kind:ident) => {
        impl $kind {
            pub fn as_str(&self) -> &str {
                self
            }
        }
        impl Deref for $kind {
            type Target = str;
            fn deref(&self) -> &str {
                &self.0
            }
        }
        impl From<&str> for $kind {
            fn from(text: &str) -> Self {
                Self(text.into())
            }
        }
        impl From<String> for $kind {
            fn from(text: String) -> Self {
                Self(text.into())
            }
        }
        impl PartialEq<str> for $kind {
            fn eq(&self, other: &str) -> bool {
                **self == *other
            }
        }
        impl PartialEq<&str> for $kind {
            fn eq(&self, other: &&str) -> bool {
                **self == **other
            }
        }
        impl fmt::Debug for $kind {
            fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                fmt::Debug::fmt(&**self, f)
            }
        }
        impl fmt::Display for $kind {
            fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                f.write_str(self)
            }
        }
    };
}
text!(Name);
text!(Text);

impl Borrow<str> for Name {
    fn borrow(&self) -> &str {
        self
    }
}

/// The characters a number is written with, each four bits.
const SIGNS: &[u8; 16] = b"0123456789.+-eE/";
/// The most of them that are held in place.
const HELD: usize = 28;

/// The text of a number, as the file writes it. Nearly every number has at most 28
/// characters and needs no memory of its own.
#[derive(Clone, PartialEq, Eq)]
pub(crate) struct Number(Digits);

#[derive(Clone, PartialEq, Eq)]
enum Digits {
    Held { count: u8, signs: [u8; HELD / 2] },
    Long(Box<Text>),
}

/// The text of a [`Number`], spelt out.
pub(crate) enum Spelt<'a> {
    Held([u8; HELD], usize),
    Long(&'a str),
}

impl Number {
    pub fn text(&self) -> Spelt<'_> {
        match &self.0 {
            Digits::Held { count, signs } => {
                let mut out = [0; HELD];
                for (at, sign) in out.iter_mut().enumerate() {
                    let two = signs[at / 2];
                    *sign = SIGNS[usize::from(if at % 2 == 0 { two >> 4 } else { two & 15 })];
                }
                Spelt::Held(out, usize::from(*count))
            }
            Digits::Long(text) => Spelt::Long(text),
        }
    }
    /// The number itself, or nothing where the text is not one.
    pub fn rational(&self) -> Option<Rational> {
        let text = self.text();
        // STEP writes `1.` and `1.E3`, without the digit after the point.
        let bare = text
            .find('.')
            .filter(|at| !text.as_bytes().get(at + 1).is_some_and(u8::is_ascii_digit));
        let Some(at) = bare else {
            return Rational::parse(&text).ok();
        };
        let (before, after) = text.split_at(at + 1);
        let mut whole = [0; HELD + 1];
        let Some(room) = whole.get_mut(..=text.len()) else {
            return Rational::parse(&format!("{before}0{after}")).ok();
        };
        room[..at + 1].copy_from_slice(before.as_bytes());
        room[at + 1] = b'0';
        room[at + 2..].copy_from_slice(after.as_bytes());
        Rational::parse(std::str::from_utf8(room).ok()?).ok()
    }
    /// How many characters it is written with.
    pub fn len(&self) -> usize {
        match &self.0 {
            Digits::Held { count, .. } => usize::from(*count),
            Digits::Long(text) => text.len(),
        }
    }
}

impl From<&str> for Number {
    fn from(text: &str) -> Self {
        let mut signs = [0; HELD / 2];
        let fits = text.len() <= HELD
            && text.bytes().enumerate().all(|(at, byte)| {
                let Some(sign) = SIGNS.iter().position(|sign| *sign == byte) else {
                    return false;
                };
                signs[at / 2] |= (sign as u8) << if at % 2 == 0 { 4 } else { 0 };
                true
            });
        Self(if fits {
            Digits::Held {
                count: text.len() as u8,
                signs,
            }
        } else {
            Digits::Long(Box::new(text.into()))
        })
    }
}

impl From<String> for Number {
    fn from(text: String) -> Self {
        text.as_str().into()
    }
}

impl Deref for Spelt<'_> {
    type Target = str;
    fn deref(&self) -> &str {
        match self {
            Self::Held(signs, count) => {
                std::str::from_utf8(&signs[..*count]).expect("the signs of a number are ASCII")
            }
            Self::Long(text) => text,
        }
    }
}

impl fmt::Debug for Number {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Debug::fmt(&*self.text(), f)
    }
}

#[cfg(test)]
mod tests {
    use super::super::Param;
    use super::*;

    #[test]
    fn a_number_reads_back_as_it_was_written() {
        for text in [
            "0",
            "-1.",
            "+12",
            "1.49753705358300012e-12",
            "2.5E+03",
            "-7/3",
            "",
            "1234567890.123456789012345678",
            "12345678901234567890123456789",
            "-123456789012345678901234567890/7",
        ] {
            let number = Number::from(text);
            assert_eq!(&*number.text(), text);
            assert_eq!(number.len(), text.len());
            assert_eq!(
                matches!(number.0, Digits::Long(_)),
                text.len() > HELD,
                "{text}"
            );
        }
    }

    #[test]
    fn a_parameter_takes_24_bytes() {
        assert_eq!(std::mem::size_of::<Param>(), 24);
    }
}
