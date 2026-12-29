# What opens, looks out of its material

29 December 2026. A check of made parts named 32 answers far from the truth that passed as right. Ten of them were wrong. The other 22 were right, and the true number they were held to was not.

## The true numbers, by formula

| Part | Formula | Kernel | Was held to |
| --- | ---: | ---: | ---: |
| A leaning prism over a closed spline, less a bore of 1.7 mm | 1,266.923 | 1,266.923 | 1,209.133 |
| The same prism with every wall moved out by 0.8 mm | 2,095.194 | 2,095.194 | 2,179.208 |

The first is the area of the outline times the height, less the length of each line of the bore inside the outline, summed over the bore by the rule of Gauss with 160 places each way. The second is the section square to the walls, moved out by 0.8 mm (its area, its girth times 0.8 and a circle of 0.8), times the length of the walls. The numbers the parts were held to came from OpenCASCADE's integration over the same spline walls.

## Causes

| Root cause | Class | What holds now |
| --- | --- | --- |
| The faces of a body are told apart from its material by lines through it, and that needs a body that closes. A body that closes only once it is sewn was asked before it was sewn, and never again until it was weighed | every surface model or solid whose faces share no edge in the file | It is asked again after sewing, and turned as its faces lie |
| Where the faces allow two solids and the marks of the file contradict each other, the body was named as not sure and used all the same. An edit wrote its marks so that they agree, and the doubt was gone with a wrong volume in its place | every ball or ring face without a seam in a file with a wrong mark | It opens as surfaces and no edit takes it |
| A line turned about an axis that it crosses covers its plane twice, with the other side up on each half. The half was left to where a search ended | every profile without a turn of its own that is folded over the axis: a line square to it, a parabola or a hyperbola about its own axis, a piece of a curve that is the same on both sides | The surface is that of the half the profile starts on. Of two halves of one length it is the one its parameter grows on |
| The writer told its own reader the range of each edge in the curve's parameter. The reader counts a parabola by its height over the axis, which is the focal distance times two for one | every result of an edit with a parabola for an edge | The range is told as the reader counts it |
| A circle narrower than a hundred-thousandth of its surface was drawn as a pole that rounding has left open, whether or not the face has an edge there | every face with a real rim that narrow, of one edge or of several | A stretch of the boundary that comes back to where it began is as wide as it is |

A closed profile, such as an ellipse turned about its own axis, gives every point twice as well, and a writer may mean the other half: OpenCASCADE does for an egg. Where the marks do not agree as the surface is read and all of them do with the other half, that half is meant. So three sound eggs cut along their axis are solids: 508.938 and 54.600 mm3 by formula, 591.387 by OpenCASCADE. Which half a surface has is said in one place, by the reader of the file's numbers, and the model takes it from there.

The third showed only since the marks of a file are put right as it is read. Before, the same wrong normal was read and did no harm.

## The guard

Whatever a cause may be, a closed body that holds no volume, or less than none, is not given out: the written result is weighed coarsely as it is read back, and a drawing that is whole and closed is summed. Each refuses with its reason. No sign is turned. The work of weighing is given back, so no step is lost for being looked at, and a body whose faces were all copied from the one before is not weighed again.

What it does not see: a result that takes more than a twentieth of a request to weigh coarsely, a drawing with a face left out, and a body thinner than the chords it is drawn with.
