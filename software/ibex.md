# IBEX (C++)

## Informal overview

IBEX ("Interval-Based EXplorer") is a C++ library for constraint processing
over the reals, developed since 2007 by Gilles Chabert and Luc Jaulin, with
major contributions from Gilles Trombettoni, Ignacio Araya, Bertrand Neveu,
Jordan Ninin, and others at the École des Mines de Nantes, INRIA Sophia
Antipolis, and LIRMM Montpellier. Two command-line end-user tools ship with
it: **IbexSolve** (enclose every solution of a square or well-constrained
system $f(x) = 0,\, g(x) \le 0$) and **IbexOpt** (rigorously solve
$\min f(x)$ s.t. $g(x) \le 0,\, h(x) = 0$ with certified global lower and
upper bounds). Its notability comes from three places:

1. **Contractor programming.** IBEX operationalised the idea, earlier
   argued by Benhamou, Goualard, Granvilliers and Puget in the HC4 paper
   [4] and formalised by Chabert and Jaulin in their 2009 AIJ article
   [1], that the right abstraction for constraint solving is a
   *contractor* — an operator $C : \mathbb{IR}^n \to \mathbb{IR}^n$ with
   $C(\mathbf{X}) \subseteq \mathbf{X}$ and
   $C(\mathbf{X}) \supseteq \mathbf{X} \cap S$ for a declared solution
   set $S$ — and that the user should *compose* contractors (union,
   intersection, fixed point, q-intersection, disjunction) the way one
   composes functions in a functional language [1].
2. **Separators and paving.** The constraint-on-sets extension (`Sep`)
   handles $x \in S$ and $x \notin S$ symmetrically, which is what lets
   IBEX produce inner and outer paved approximations of feasible sets
   (used in robotics and SLAM, where Jaulin's group wants "guaranteed"
   sets rather than a single solution) [1].
3. **Optimizer architecture.** IbexOpt couples the contractor layer with
   a convex-relaxation layer (X-Newton / affine arithmetic / Taylor-based
   linear underestimators [5, 6]) and an upper-bounding layer
   (feasible-point heuristics certified by inflation). Trombettoni et al.
   [2] report that IbexOpt matched or improved on BARON on a subset of
   the COCONUT benchmark where interval methods have structural
   advantages (monotonic functions, few variables, wide initial box).

IBEX is distributed under the **LGPL v3** [7], which is why this survey
works only from the published papers, the online documentation, and the
user manual — no source reading.

## Architecture

### Core data types

At the bottom is a set-based interval type `Interval` and an interval
vector / matrix pair `IntervalVector` / `IntervalMatrix`. These wrap
either Gaol or Filib++ depending on the build configuration (historically
IBEX used Profil/BIAS too; modern builds favour Gaol or Filib++ for
IEEE-1788 compliance) [7]. Above this sits an expression DAG: a
`Function` object is parsed from symbolic source (either Minibex syntax
or programmatic construction through a `Variable` / `ExprNode` API),
compiled to an evaluation DAG, and exposes `eval`, `gradient`,
`jacobian`, `hansen_matrix` (slope matrices), and forward-backward
propagation primitives [1, 7].

### Contractors

`Ctc` is the abstract base. Its single virtual method is

```
void contract(IntervalVector& x);
```

which shrinks `x` in place [1]. Every contractor in the library implements
this interface; the compositional operators are themselves `Ctc`
subclasses that hold pointers to child contractors. A contractor $C$
must satisfy the two defining properties

$$C(\mathbf{X}) \subseteq \mathbf{X}, \qquad C(\mathbf{X}) \supseteq \mathbf{X} \cap S,$$

i.e. contractance and completeness with respect to the declared solution
set $S$ [1]. The library ships, among others:

- **CtcFwdBwd** — HC4-Revise [4] on a single `NumConstraint`. This is the
  workhorse for equality and inequality constraints on a factorable
  expression DAG: forward interval evaluation, then backward projection
  of the output interval through each operator.
- **CtcHC4** — outer fixed-point loop over a list of `CtcFwdBwd`, cycling
  until no interval has shrunk by more than a relative threshold
  `ratio` — "HC4 consistency" on a CSP [4].
- **CtcAcid** and **CtcCID** — ACID (Adaptive Constructive Interval
  Disjunction) and plain CID / 3BCID [3]. The shaving cost is adaptive:
  ACID monitors the gain from each variable and prunes its shaving list
  dynamically. The key design choice is that shaving is itself a
  contractor, built over an *inner* HC4 contractor passed in at
  construction — so shaving-strength varies by swapping the inner
  contractor.
- **CtcNewton** and **CtcKrawczyk** — interval Newton and Krawczyk on
  $f(x) = 0$ systems, using the precompiled Jacobian from `Function`.
- **CtcPolytopeHull** — builds a linear relaxation of the system (via
  X-Newton, AF2 affine arithmetic, or a Taylor-based LP [2, 5]) and
  contracts each variable by solving $2n$ LPs at the hull of the
  polytope. Used mostly by IbexOpt.
- **CtcQInter** — the q-intersection contractor. Given $k$ contractors
  $C_1, \dots, C_k$, it returns the smallest box containing every point
  in at least $q$ of the contracted images. This is how IBEX handles
  outliers in robot localisation ("tolerate up to $k - q$ erroneous
  measurements") and is a direct implementation of the Jaulin–Walter
  relaxed intersection [1].
- **CtcCompo / CtcUnion / CtcFixPoint** — sequential composition, union,
  and outer fixed-point ($C$ applied until the width stops shrinking) [1].

Because every primitive is a `Ctc`, a user constructs an arbitrarily
complex solver as an expression tree of contractors and hands the root
to the main driver.

### The contractor factory in IbexSolve / IbexOpt

Rather than asking the user to wire the contractor tree by hand, the
front ends use a `DefaultSolver` / `DefaultOptimizer` *factory* that
inspects the parsed system and chooses a default tree [7]. For IbexSolve
the default is roughly

$$C_{\mathrm{root}} \;=\; \mathrm{HC4} \;;\; \mathrm{Acid}(\mathrm{HC4}) \;;\; \mathrm{Newton}_{\text{preconditioned, square only}}$$

composed via `CtcCompo` and wrapped in a fixed-point. IbexOpt adds a
polytope-hull contractor on the extended system $(x, z)$ with
$z \ge f(x)$ where $z$ is the objective:

$$C_{\mathrm{opt}} \;=\; \mathrm{HC4} \;;\; \mathrm{Acid}(\mathrm{HC4}) \;;\; \text{X-Newton-LP} \;;\; \text{MonotonicityAnalysis}$$

[2]. The factory exposes every ingredient as a knob on the command line
and a setter in the C++ API (`--relax-ratio`, `--eps-contract`,
`--bisection=…`, `--trace`) [7], which is the main extension point: users
are expected to subclass `DefaultSolver` and override the factory
methods, not to hack the branch-and-bound driver.

### Separators

`Sep` is a parallel abstraction for *set* constraints [1]. A separator
contains an *inner* and an *outer* contractor:
`Sep::separate(X_in, X_out)` fills `X_in` with points known to satisfy
the constraint and `X_out` with points known to violate it. The ops
`SepInter`, `SepUnion`, `SepNot`, `SepQInter` compose separators the way
`Ctc` operators compose contractors. Paver routines (`Set`, `SetIbex`)
use separators to produce inner/outer subpavings of a set defined by a
quantified formula [1].

### Bisectors

`Bsc` is the abstract bisector. Implementations include `RoundRobinBsc`,
`LargestFirst` (on absolute or relative width), `SmearSumRelative`
(Kearfott/Hansen smear heuristic using the Jacobian), and `LSmear`
(Trombettoni) [7]. Bisectors are passed to the solver / optimiser
explicitly; the factory picks `SmearSumRelative` as default for
optimisation because it correlates bisection choice with local
nonlinearity.

### Branch-and-bound driver (Solver and Optimizer)

`Solver` is a generic paver: it maintains a stack (DFS) or priority
queue of boxes, applies the root contractor, checks a `CellLimit` /
`CellCostFunction`, bisects with the `Bsc`, and pushes children [7]. The
termination test is either "box is an $\varepsilon$-solution" (validated
by `Newton` for square systems), or "box is declared pending" if the
contractor made no progress and the box is too small to bisect. Output
is a list of $\varepsilon$-boxes labelled `SOLUTION` (unique solution
proven) / `BOUNDARY` / `UNKNOWN`.

`Optimizer` adds the objective dimension [2]. It keeps a dynamic
incumbent $\mathrm{loup}$ (lowest upper bound on the objective) and a
priority queue of cells sorted by $\mathrm{lb}(f(\mathbf{X}))$. Each
iteration:

1. Pop the cell with smallest lower bound.
2. Run the root contractor — crucially, including the "objective cut"
   contractor $f(x) \le \mathrm{loup}$, which prunes subtrees that
   cannot improve the incumbent.
3. Run the upper-bounding step: `LoupFinder` tries to produce a feasible
   point in $\mathbf{X}$ (inner-polytope heuristics, midpoint, random
   sampling) and if successful certifies it with an inflation-based
   proof of feasibility, updating $\mathrm{loup}$.
4. Bisect and push children.

Termination is
$\mathrm{loup} - \mathrm{ceil} \le \varepsilon_{\mathrm{rel}} \cdot |\mathrm{loup}|$
where $\mathrm{ceil}$ is the minimum lower bound over pending cells — a
certified relative gap on the global minimum [2]. Multiple `LoupFinder`
strategies (`LoupFinderDefault`, `LoupFinderInHC4`, `LoupFinderProbing`)
are stackable.

### Extension points

IBEX's published design invites three ways to extend [1, 7]:

1. **New contractor**: inherit `Ctc`, implement `contract`. The new
   contractor participates in every compositional operator automatically.
2. **New bisector / cell-cost / loup-finder**: inherit the relevant
   abstract class and pass to the driver.
3. **Replace the factory**: subclass `DefaultSolver` or
   `DefaultOptimizer`, override `ctc()`, `bsc()`, `cell_limit()`. This is
   the seam for experimenting with a new algorithmic pipeline without
   touching the main loop.

The explicit separation between *engine* (the B&B driver, which has no
knowledge of any specific contractor) and *strategy* (the factory that
assembles contractors) is the architectural lesson an interval-optimiser
library ought to copy.

## Licence

LGPL v3 [7]. Redistribution is permitted, but dynamic linking only keeps
the user's code free of the copyleft; static linking pulls LGPL
obligations in. This is why IBEX is popular as a *library* in robotics
research but rarely vendored into proprietary codebases.

## References

1. Chabert, G. and Jaulin, L. (2009). Contractor programming.
   *Artificial Intelligence* 173(11), 1079–1100.
   [doi:10.1016/j.artint.2009.03.002](https://doi.org/10.1016/j.artint.2009.03.002)
2. Trombettoni, G., Araya, I., Neveu, B. and Chabert, G. (2011). Inner
   regions and interval linearizations for global optimization. In
   *Proc. AAAI* 25, 99–104.
3. Neveu, B., Trombettoni, G. and Araya, I. (2015). Adaptive
   Constructive Interval Disjunction: algorithms and experiments.
   *Constraints* 20(4), 452–467.
   [doi:10.1007/s10601-015-9180-3](https://doi.org/10.1007/s10601-015-9180-3)
4. Benhamou, F., Goualard, F., Granvilliers, L. and Puget, J.-F. (1999).
   Revising hull and box consistency. In *Proc. 16th International
   Conference on Logic Programming (ICLP)*, MIT Press, pp. 230–244.
5. Ninin, J., Messine, F. and Hansen, P. (2015). A reliable affine
   relaxation method for global optimization. *4OR* 13(3), 247–277.
   [doi:10.1007/s10288-014-0269-0](https://doi.org/10.1007/s10288-014-0269-0)
6. Araya, I., Trombettoni, G. and Neveu, B. (2010). Exploiting
   monotonicity in interval constraint propagation. In *Proc. AAAI* 24,
   9–14.
7. IBEX project — home page [www.ibex-lib.org/](http://www.ibex-lib.org/), documentation
   [www.ibex-lib.org/doc/index.html](http://www.ibex-lib.org/doc/index.html), source (LGPL v3, *not
   read*) [github.com/ibex-team/ibex-lib](https://github.com/ibex-team/ibex-lib).

Local PDFs: none (IBEX papers not downloaded in this session; network
blocked).
