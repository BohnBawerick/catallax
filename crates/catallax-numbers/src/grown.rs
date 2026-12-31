//! A list that only grows, and whose copies share what they had in common.

use std::fmt;
use std::ops::Index;
use std::sync::Arc;

use im::Vector;

use crate::Refusal;
use crate::transfer::{Codec, Reader, Registry, Writer};

/// An append-only list. A copy shares every entry the list had, and each of the two
/// then grows on its own. While nothing shares it, the list holds its entries side by
/// side and takes no more room than they need: most models are one small body.
#[derive(Clone)]
pub struct Grown<T: Clone> {
    base: Arc<Vec<T>>,
    // What was added while a copy shared the base.
    more: Vector<T>,
}

impl<T: Clone> Default for Grown<T> {
    fn default() -> Self {
        Self {
            base: Arc::default(),
            more: Vector::new(),
        }
    }
}

impl<T: Clone> Grown<T> {
    /// Adds an entry at the end.
    pub fn push(&mut self, value: T) {
        match Arc::get_mut(&mut self.base) {
            Some(base) => {
                if !self.more.is_empty() {
                    base.extend(std::mem::take(&mut self.more));
                }
                base.push(value);
            }
            // An empty base holds nothing worth sharing.
            None if self.base.is_empty() && self.more.is_empty() => {
                self.base = Arc::new(vec![value]);
            }
            None => self.more.push_back(value),
        }
    }

    /// The entry at a position, if there is one.
    pub fn get(&self, index: usize) -> Option<&T> {
        match index.checked_sub(self.base.len()) {
            None => self.base.get(index),
            Some(index) => self.more.get(index),
        }
    }

    /// Number of entries.
    pub fn len(&self) -> usize {
        self.base.len() + self.more.len()
    }

    /// Whether there is no entry.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The entries in order.
    pub fn iter(&self) -> impl Iterator<Item = &T> {
        self.base.iter().chain(&self.more)
    }

    /// The entries from a position on.
    pub fn since(&self, from: usize) -> impl Iterator<Item = &T> {
        let base = self.base.len();
        self.base[from.min(base)..]
            .iter()
            .chain(self.more.iter().skip(from.saturating_sub(base)))
    }
}

impl<T: Clone> Index<usize> for Grown<T> {
    type Output = T;
    fn index(&self, index: usize) -> &T {
        self.get(index).expect("an entry of the list")
    }
}

impl<T: Clone> FromIterator<T> for Grown<T> {
    fn from_iter<I: IntoIterator<Item = T>>(entries: I) -> Self {
        Self {
            base: Arc::new(entries.into_iter().collect()),
            more: Vector::new(),
        }
    }
}

impl<T: Clone + fmt::Debug> fmt::Debug for Grown<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_list().entries(self.iter()).finish()
    }
}

impl<T: Codec + Clone> Codec for Grown<T> {
    fn write(&self, writer: &mut Writer) -> Result<(), Refusal> {
        writer.charge(self.len())?;
        self.len().write(writer)?;
        self.iter().try_for_each(|entry| entry.write(writer))
    }
    fn read(reader: &mut Reader<'_>) -> Result<Self, Refusal> {
        Ok(Vec::<T>::read(reader)?.into_iter().collect())
    }
    fn register(registry: &mut Registry) {
        registry.add::<T>();
    }
}

#[cfg(test)]
mod tests {
    use super::Grown;

    #[test]
    fn copies_share_what_they_had_and_grow_on_their_own() {
        let mut list: Grown<usize> = (0..3).collect();
        let mut copy = list.clone();
        list.push(3);
        copy.push(30);
        copy.push(31);
        assert_eq!(list.iter().copied().collect::<Vec<_>>(), [0, 1, 2, 3]);
        assert_eq!(copy.iter().copied().collect::<Vec<_>>(), [0, 1, 2, 30, 31]);
        for from in 0..7 {
            let tail: Vec<_> = copy.iter().copied().skip(from).collect();
            assert_eq!(copy.since(from).copied().collect::<Vec<_>>(), tail);
        }
        drop(list);
        copy.push(32);
        assert_eq!(
            copy.iter().copied().collect::<Vec<_>>(),
            [0, 1, 2, 30, 31, 32]
        );
        assert_eq!((copy[2], copy[3], copy[5], copy.get(6)), (2, 30, 32, None));
    }
}
