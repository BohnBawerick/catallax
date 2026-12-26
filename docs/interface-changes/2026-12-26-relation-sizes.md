## 2026-12-26: a clash or a clearance of unknown size

Pieces: application queries (`catallax_app::queries`)

Change: `BodyRelation::size` gives the overlap volume or the gap as a number to show, or `None` where the solids overlap, or are apart, for certain and the size is not known. A range is a size where it is no wider than its lower end, so where it leaves no more open than it proves. A clash proved by a small ball inside both solids can have a range such as 0.0012 to 4,056 mm³, and neither end is its volume.

`BodyRelation` keeps its variants and its fields `overlap` and `gap`, with the ranges they had. Their ends are proven bounds.

Why: a number that says nothing must not be shown as a measurement.

Migration: a caller that shows a number takes it from `size`, and for `None` shows the clash or the clearance and says that the size is not known. A check against a wanted clearance goes on comparing with the ends of the range. Once SolidDraft shows `size`, reading `overlap` and `gap` as measurements goes: the two fields become one range of proven bounds.
