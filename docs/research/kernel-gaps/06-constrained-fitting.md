# Fitting surfaces together under relations

## What was read

Frank Curd Langbein, "Beautification of Reverse Engineered Geometric Models", PhD thesis, Cardiff University, June 2003. Read in part: chapter 4. Algorithms 4.1 (`select`) and 4.2 (`enforce`) were read, and the priority formula (4.1). Section 4.4, the numerical solve and the rebuild, was not read. Chapter 3 (detecting regularities) and chapter 5 (the degrees-of-freedom test) were not read.

Langbein, Marshall and Martin, Computer-Aided Design 36(3):261-278, 2004, was not obtained. The request returned HTTP 403. This note does not claim the journal text matches the thesis.

Benko, Kos, Varady, Andor and Martin, "Constrained fitting in reverse engineering", Computer Aided Geometric Design 19(3):173-205, 2002. Not read. The request returned HTTP 403. No step is taken from it. The simultaneous fit of a chosen constraint system is the part that paper is cited for. This note does not invent that algebra.

## The problem

A file written from floating-point numbers has each face slightly off its neighbours. Pushing one face through its own vertices moves the corners the next face was going to meet. The relations are on the body: one axis, a right angle, a tangency, a face through a given corner. The fit moves every selected surface at once, by as little as the relations allow, inside the error the file states. A relation that cannot be kept stays as a tolerance.

## The method

The relations are the input. Detecting them from a cloud is chapter 3 and was not read. Take as R the relations the file already nearly states: cylinders on one axis to the last digit, planes almost perpendicular, a vertex almost on a face. How they are proposed is outside this note. Which subset to enforce is the part that was read.

Each regularity becomes constraints on cells. Constraints with the same constants on the same objects are one constraint. Different constants on the same objects contradict and become a selection rule.

Algorithm 4.1, `select(R, T)`, T the constraints of the topology already present:

1. Build the constraint graph with `init_solvability(R)` and a priority in [0, 1] for each regularity.
2. `init_selection` marks regularities active or inactive. Algorithm 4.2 enforces one rule: of the regularities that violate it, deactivate the set whose highest priority is the smaller, then reactivate anything that deactivation frees, and recheck rules already enforced. A rejected high-priority regularity can free a lower one. Do not delete the inactive ones yet.
3. Add every topological constraint to the selected set S. Call `solvable` as each is added so the graph records it. The contract, which is what was read: `solvable(G, S, u)` says whether S with u added is still solvable, and it does not solve the system. Chapter 5, which defines the test, was not read. The thesis notes that a purely numerical test may skip the call on the topological constraints.
4. While an active regularity remains, take the highest-priority one whose dependencies are selected. Add each of its constraints if `solvable` agrees. If one fails, reject the regularity: undo the constraints just added, drop regularities that depend on it, mark it inactive, and run `check_selection`. If all were added, mark it selected.
5. Report the selected set.

Priority compares. It is not a score to sum. Equation (4.1) is a weighted average of three numbers in [0, 1]: how accurately the regularity already holds, how desirable that instance is, and a floor by type. The average is multiplied by how common the type is, also in [0, 1]. The three weights add to 1. The thesis uses 3/6, 2/6 and 1/6 as an example. Higher priority wins a direct conflict. The algorithm does not maximise the sum. Users may drop low-priority or large-error regularities before selection.

Section 4.4 solves the selected system and rebuilds the model. It was not read, so this note does not describe the solver, the parameterisation or the convergence test. The selection hands a solver three things: a constraint set the degrees-of-freedom test accepted, the original geometry as the start, and the file's stated error as the largest move allowed.

The representations and the distance approximations inside the iteration are Benko, Kos, Varady, Andor and Martin's paper. It was not read. This note does not supply a substitute solver. The contract on whatever solver is read next: move every selected surface together, refuse a move past the file's stated error, and if a relation cannot be met, drop it and run `select` again. Fitting one surface at a time is the procedure being replaced.

What `select` rejected is not enforced. Those faces keep the tolerance of the gap that remains, under the validity test of [the tolerant-solid note](02-tolerant-validity.md).

## What it guarantees, and where it fails

Each selected constraint was added only when the test said the system stayed solvable, and a contradictory pair was reduced by priority. The thesis is explicit that this is not a maximum-weight subset. A different priority changes which side of a conflict wins. They say functions that rank small error above large error tend to agree, and that the constants exist so a user can predict a change. They do not prove the selected set is the design intent.

A wrong `solvable` accepts a system with no solution or rejects one that has. The undo step keeps one bad constraint from sticking. It does not repair a test that returns the wrong Boolean.

The solve can still fail inside a system the test accepted, because the test is combinatorial and the geometry may not meet the constraints inside the allowed movement. That failure drops the regularity and selects again.

Relations that are never proposed are never selected. The gap there keeps a tolerance. That is the outcome of the algorithm.

## Cost

Selection walks the regularities in priority order. Each constraint is one solvability query, and a rejection walks the rules. The thesis describes the query as a degrees-of-freedom test on the graph, cheaper than solving. No operation count was read. The solve runs on the selected system once, not once per face. A rejection costs another solve.

## How OpenCASCADE does it

No 7.9.3 file read for this note fits several surfaces under stated relations. The Boolean tools consume tolerances. `IntTools_FaceFace` intersects the surfaces it is given. A beautify step would change those surfaces before a Boolean sees them.

## What it would replace

`crates/catallax-import/src/build/refit.rs` moves one face at a time. A flat goes through its vertices. A cylinder's axis and squared radius move so its vertices lie on it. A miss on a rebuilt edge refuses the solid. Each face must move less than the file's tolerance and less than a tenth of the smallest edge or radius. Relations between faces are not variables.

`crates/catallax-import/src/repair.rs`, `refit`, is the planar case. A curved face returns "curved gaps are outside the first path".

`crates/catallax-import/src/tolerant/opened/repair.rs` rewrites one body's definition after a strict build has refused, one recorded change at a time. Those are single edits, not a simultaneous fit.

`crates/catallax-import/src/recognize.rs` is the STEP reader (`read_step`). It is not a fitter, and this method does not replace it. Relations it parsed are the input R.

## Sources

- Langbein, F. C. Beautification of Reverse Engineered Geometric Models. PhD thesis, Cardiff University, June 2003. Chapter 4, read in part. The 2004 paper was not obtained.
- Benko, Kos, Varady, Andor and Martin. Computer Aided Geometric Design 19(3):173-205, 2002. Not read.
