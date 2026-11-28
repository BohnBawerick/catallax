//! Saved views: a named camera and the items it shows (CAx-IF PMI
//! recommended practices 4.1, section 9.4).

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::Rational;

/// A saved view of the part's manufacturing information.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct SavedView {
    /// The view's name, unique within the part.
    pub name: String,
    /// Where the view is seen from.
    pub camera: Camera,
    /// The names of the items whose callouts the view shows, by
    /// [`super::Item::id`]. A name is never rebound to another item.
    pub items: Vec<String>,
}

/// A camera as `camera_model_d3` and `view_volume` state it, in part
/// millimetres (section 9.4.2.6).
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct Camera {
    /// The eye: the projection point.
    pub eye: [Rational; 3],
    /// The direction of view, from the eye towards the target. Not a length.
    pub direction: [Rational; 3],
    /// The screen's up direction, square to `direction`. Not a length.
    pub up: [Rational; 3],
    /// The distance from the eye to the view plane through the target.
    pub distance: Rational,
    /// The width and height of the view window on that plane.
    pub window: [Rational; 2],
    /// A central (perspective) rather than a parallel projection.
    pub perspective: bool,
}

/// Unique view names in order: the first of each authored name keeps it, and
/// a repeat takes `name (n)` with the lowest free `n` from 2 that no authored
/// or earlier name holds. Fallback names are assigned after authored names.
#[doc(hidden)]
pub fn unique_view_names<'n>(
    bases: impl Iterator<Item = (&'n str, &'n str, bool)> + Clone,
) -> Vec<String> {
    allocate_view_names(bases, || {})
}

fn allocate_view_names<'n>(
    bases: impl Iterator<Item = (&'n str, &'n str, bool)> + Clone,
    mut probe: impl FnMut(),
) -> Vec<String> {
    let mut reserved: BTreeSet<String> = bases
        .clone()
        .filter(|(_, _, authored)| *authored)
        .map(|(name, _, _)| name.to_owned())
        .collect();
    let mut seen = BTreeSet::new();
    let mut next = BTreeMap::<&str, usize>::new();
    let mut names = vec![String::new(); bases.clone().count()];
    for authored in [true, false] {
        for (index, (base, suffix_base, is_authored)) in bases.clone().enumerate() {
            if authored != is_authored {
                continue;
            }
            let first = if authored {
                seen.insert(base)
            } else {
                reserved.insert(base.to_owned())
            };
            if first {
                names[index] = base.to_owned();
                continue;
            }
            let suffix = next.entry(suffix_base).or_insert(2);
            names[index] = loop {
                let name = format!("{suffix_base} ({suffix})");
                *suffix += 1;
                probe();
                if reserved.insert(name.clone()) {
                    break name;
                }
            };
        }
    }
    names
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn many_blank_models_are_named_in_linear_work() {
        let count = 4000;
        let mut probes = 0;
        let names = allocate_view_names((0..count).map(|_| ("", "PMI", true)), || probes += 1);
        assert_eq!(probes, count - 1);
        assert_eq!(names.iter().collect::<BTreeSet<_>>().len(), count);
        assert_eq!(names[count - 1], format!("PMI ({count})"));
    }
}
