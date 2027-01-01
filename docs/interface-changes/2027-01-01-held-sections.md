# A section of a body that is exact only within a tolerance

`catallax_app::queries::section_solid` answers for such a body as it does for an exact
one: a closed body on the side against the normal, its cap faces named
`SectionSource::Cap`, and every other face and edge traced to the body it came from. The
cut is the one the edit steps use, so the result states tolerances of its own.

A body is cut this way when its model holds a tolerance for it or a face of it is a fitted
surface, and also where the exact cut has no construction for a surface pair.

`catallax_import::tolerant::edit::halve` is new. It cuts a body of a model by a tool and
says which face and edge each of the result's came from.
