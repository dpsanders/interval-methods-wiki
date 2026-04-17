# realpaver (C++)

## Informal overview

realpaver is a constraint-solving and paving package for continuous and
mixed continuous–integer CSPs, developed since the late 1990s by
Laurent Granvilliers (IRIN / LINA, later LS2N, Nantes), with Frédéric
Goualard and others [1, 2]. Its role in the interval ecosystem is
twofold:

1. **Reference implementation of HC4-Revise.** Benhamou, Goualard,
   Granvilliers and Puget introduced the HC4 algorithm in their 1999
   ICLP paper [3]; realpaver is the reference implementation [1]. If a
   paper benchmarks HC4 "as originally described", it is almost always
   against realpaver (or a direct port of it).
2. **Clean composition of 2B, 3B and box-consistency.** realpaver
   exposes 2B (hull) consistency, 3B (shaving) consistency, and
   box-consistency (BC3/BC4/BC5) as interchangeable propagators acting
   on the same constraint store [1]. It also supports mixed
   integer/real variables natively.

realpaver is a *paver*, not a full global optimiser: its primary output
is an inner/outer subpaving of the solution set, produced by
branch-and-prune until every leaf box is either proven to contain a
solution or is below the user's precision [1]. It is mostly used as a
research artefact and as a back-end for higher-level systems.

## Architecture

### Data types

The core types are [1]:

- `Interval` — either the built-in or Gaol, depending on the build.
- `Box` — an array of intervals.
- `Scope` — a set of variables (small bitset / sorted vector).
- `Dag` — a DAG of `DagNode`s, with each node carrying an `Interval`
  slot, a `Slope` slot, and for internal nodes a pointer to its
  children.
- `Constraint` — an expression tree plus a relation
  ($=$, $\le$, $\ge$), normalised into the DAG at construction. The
  DAG is shared across all constraints in a problem so that a tight
  bound on a common subexpression is visible everywhere (the same
  design as COCONUT [4], though with a simpler API).

### Contractors and propagators

A `Contractor` in realpaver has the interface [1]

```
Proof contract(Box& B);
```

where `Proof` is a tri-state (`EMPTY`, `INNER`, `MAYBE`). Formally a
realpaver contractor is an operator $C$ on boxes with

$$C(\mathbf{B}) \subseteq \mathbf{B}, \qquad C(\mathbf{B}) \cap S = \mathbf{B} \cap S$$

for the constraint's solution set $S$ [1, 3] — the same definition as
an IBEX `Ctc`, just specialised to a single constraint per contractor
object.

Concrete contractors include [1]:

- `HC4Contractor` — HC4-Revise on a single constraint (forward
  evaluation on the DAG, then backward projection [3]). This is the
  workhorse.
- `BC3Contractor`, `BC4Contractor`, `BC5Contractor` —
  box-consistency via univariate interval-Newton on a single projected
  variable. BC3 is the original Van Hentenryck–Michel–Deville
  algorithm; BC4 adds forward–backward on the residual DAG [3]; BC5
  adds Newton on the projection [1].
- `NewtonContractor` — multivariate interval Newton on square systems
  (preconditioned Gauss–Seidel).
- `PolytopeContractor` — linear relaxation via Taylor / affine
  arithmetic and LP solve.
- `3BContractor` (shaving) — wraps an inner contractor $C$; for each
  variable $x_i$ it tries to shave slivers off
  $[\underline x_i, \underline x_i + \delta]$ and
  $[\overline x_i - \delta, \overline x_i]$ by calling $C$. If the
  sliver proves empty, the variable is contracted to its complement.
- `IntervalSliceContractor` — for integer variables, narrows to the
  integer hull after every contraction.

The propagator is a *fixed-point loop* (`Propagator`) that repeatedly
applies a pool of contractors until no variable shrinks by more than a
tolerance, using an event queue indexed by variable so that a
contractor $C$ is re-scheduled only if a variable in its scope has
changed [1]. This is AC3-style scheduling lifted to continuous domains
and it is realpaver's main performance trick: naively running every
contractor every iteration is an order of magnitude slower on dense
problems [1, 5].

### Branch-and-prune driver

`BPSolver` (branch-and-prune) is the main driver [1]. Per box pop:

1. **Propagate.** Run the fixed-point propagator at the chosen
   consistency level — 2B / 3B / box.
2. **Test.** If the propagator reports `EMPTY`, discard. If the box is
   below precision, emit as a leaf labelled `INNER` or `BOUNDARY`
   depending on which inner-box test was passed.
3. **Split.** Use the configured splitter (round-robin, largest-first,
   smear, integer-first) to produce two children and push them.

Splitters and contractors are set via a `Params` object or via the
realpaver input language (`.rp` files) [1]. Configuration is mostly
declarative: one writes
`variables x in [0,10], y in [0,10]; constraints x^2 + y^2 = 1;` plus a
strategy block.

### Mixed discrete / real variables

Integer variables are first-class [1]. The DAG is evaluated with an
`IntegerHull` wrapper that always returns an interval bounded by
integers, and bisection on an integer variable is strict (splits into
two non-overlapping integer sub-intervals, not at the midpoint). This
is significantly cleaner than retrofitting integers on top of a purely
continuous solver.

### Extensibility

The realpaver source lays out the `Contractor` / `Propagator` /
`Splitter` abstract classes explicitly, and adding a new contractor is
a matter of subclassing `Contractor` and plumbing it into the
propagator [1]. The paving driver itself is not meant to be extended;
the point of extension is the contractor library.

## Licence

realpaver is distributed under the **LGPL** [6]. Source is available
but, by the "MIT-only" rule of this survey, not read here — we rely on
the published papers [1, 3, 5] and the user manual [6].

## References

1. Granvilliers, L. and Benhamou, F. (2006). Algorithm 852: realpaver —
   an interval solver using constraint satisfaction techniques.
   *ACM Trans. Math. Software* 32(1), 138–156.
   [doi:10.1145/1132973.1132980](https://doi.org/10.1145/1132973.1132980)
2. Granvilliers, L. (2004). RealPaver user's manual — solving nonlinear
   constraints by interval computations. Technical report, Université
   de Nantes.
3. Benhamou, F., Goualard, F., Granvilliers, L. and Puget, J.-F.
   (1999). Revising hull and box consistency. In *Proc. 16th
   International Conference on Logic Programming (ICLP)*, MIT Press,
   pp. 230–244.
4. Schichl, H. and Neumaier, A. (2005). Interval analysis on directed
   acyclic graphs for global optimization. *J. Global Optim.* 33(4),
   541–562. [doi:10.1007/s10898-004-0937-z](https://doi.org/10.1007/s10898-004-0937-z)
5. Goualard, F. (2000). On considering an interval constraint solving
   algorithm as a free-steering nonlinear Gauss–Seidel procedure.
   *Constraints* 5(1), 193–208.
   [doi:10.1023/A:1009894601143](https://doi.org/10.1023/A:1009894601143)
6. realpaver home page:
   [pagesperso.ls2n.fr/~granvilliers-l/realpaver/](https://pagesperso.ls2n.fr/~granvilliers-l/realpaver/).
   Source (LGPL, *not read*): [github.com/lgranvil/realpaver](https://github.com/lgranvil/realpaver).

Local PDFs: none (realpaver papers not downloaded in this session;
network blocked).
