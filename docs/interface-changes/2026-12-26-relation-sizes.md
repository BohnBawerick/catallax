## 2026-12-26: a clash or a clearance of unknown size

Pieces: application queries (`catallax_app::queries`, `catallax_app::assembly`)

Change: `BodyRelation::Clash::overlap` and `BodyRelation::Clear::gap` are `Option<Enclosure>`. `None` says that the solids overlap, or are apart, for certain, and that the size is not known. A range is a size where it is no wider than its lower end, so where it leaves no more open than it proves. Before, a clash proved by a small ball inside both solids gave a range such as 0.0012 to 4,056 mm³, and a caller could show either end as the volume.

`BodyRelation::Clear` also has `at_least`, a distance the solids are proven to keep. It is always there and always positive. Where `gap` is known it is the gap's lower end.

Why: a number that says nothing must not be shown as a measurement.

Migration: a match on `BodyRelation` takes the size from `Some`. For `None` it shows the clash or the clearance and says that the size is not known. A check against a wanted clearance reads `at_least`, which must not be shown as the gap. The mark `measure.accuracy-not-reached` stays on such an answer. `relation_agreement` takes a B-rep clearance of unknown size and a clear field answer as agreed, and keeps the size unknown.
