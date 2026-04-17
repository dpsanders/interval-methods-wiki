# Interval methods for global optimization and nonlinear solving — wiki

A literature survey covering **45 pages, ~535 KB** of notes on interval-based
methods for global optimization and rigorous solving of nonlinear systems.
Each page is written twice: an **informal** overview aimed at someone who
knows a little interval arithmetic and wants to understand what the method
*does*, followed by a **detailed** section covering the actual mathematics,
pseudocode, and sharp edges. Every page ends with a numbered bibliography,
and every substantive claim in the body carries an inline `[n]` citation.

Math is rendered in LaTeX (`$...$` inline, `$$...$$` display), so the pages
display correctly with any GitHub or MathJax-based markdown renderer.

This wiki is preparation for implementing the algorithms in Julia. The 31
open-access preprints used as primary sources are listed with direct PDF
links in [`references.md`](references.md); per-page bibliographies also
include DOIs for paywalled publications.

**Source-reading rule (for the implementation phase).** We only read source
code for projects released under the MIT licence — JuliaIntervals packages
in particular. For LGPL/other projects (IBEX, Realpaver, GlobSol, Gloptlab,
COCONUT) we worked from documentation and published descriptions. This
matters most for IBEX, whose contractor design informs the structure of the
[contractors/](contractors/) section but whose source was never opened.


## Implementation plan

A concrete phased plan — audits the existing JuliaIntervals packages, proposes the three core abstractions (inclusion forms, contractors, interval-Newton operators), and lays out seven milestones with exit tests, critical files, and benchmarks: [IMPLEMENTATION_PLAN.md](IMPLEMENTATION_PLAN.md).

## Sections

### Foundations
- [Interval arithmetic primer](foundations/interval-arithmetic.md)
- [Inclusion functions and dependency](foundations/inclusion-functions.md)
- [Convergence orders for inclusion forms](foundations/convergence-orders.md)

### Inclusion forms (how to enclose f(X))
- [Natural extension](inclusion-forms/natural-extension.md)
- [Mean-value form and centered forms](inclusion-forms/mean-value-form.md)
- [Slopes (Krawczyk–Neumaier, Rump)](inclusion-forms/slopes.md)
- [Taylor models (Berz–Makino)](inclusion-forms/taylor-models.md)
- [Affine arithmetic (Stolfi–de Figueiredo)](inclusion-forms/affine-arithmetic.md)
- [Bernstein form for polynomials](inclusion-forms/bernstein-form.md)

### Interval Newton family (solving f(x) = 0)
- [Interval Newton (univariate and multivariate)](interval-newton/interval-newton.md)
- [Krawczyk operator](interval-newton/krawczyk.md)
- [Hansen–Sengupta operator](interval-newton/hansen-sengupta.md)
- [Interval Gauss–Seidel with preconditioning](interval-newton/gauss-seidel.md)
- [Existence, uniqueness, and ε-inflation](interval-newton/existence-uniqueness.md)

### Contractors (IBEX-inspired framework)
- [Contractor algebra: semantics and composition](contractors/contractor-algebra.md)
- [HC4-Revise (forward–backward on expression DAGs)](contractors/hc4-revise.md)
- [BoxNarrow / Box consistency](contractors/box-consistency.md)
- [2B, 3B, kB consistency (shaving)](contractors/shaving-consistency.md)
- [Mohc (monotonic HC4)](contractors/mohc.md)
- [ACID and CID (adaptive / constructive interval disjunction)](contractors/acid-cid.md)
- [Constraint propagation as fixed point](contractors/fixed-point.md)

### Global optimization
- [Moore–Skelboe branch-and-bound](global-optimization/moore-skelboe.md)
- [Hansen's algorithm](global-optimization/hansen.md)
- [Kearfott's GlobSol framework](global-optimization/kearfott-globsol.md)
- [Monotonicity test](global-optimization/monotonicity-test.md)
- [Concavity / non-convexity test](global-optimization/concavity-test.md)
- [Upper-bound improvement via local search](global-optimization/upper-bound-heuristics.md)
- [Box selection strategies](global-optimization/box-selection.md)
- [Constrained optimization (Fritz John / KKT)](global-optimization/constrained.md)

### Relaxations and bounding
- [McCormick envelopes](relaxations/mccormick.md)
- [αBB convex underestimators](relaxations/alpha-bb.md)
- [Reformulation–Linearization (RLT)](relaxations/rlt.md)
- [Linear relaxation via affine arithmetic](relaxations/affine-linearization.md)

### Cluster problem
- [What the cluster problem is](cluster-problem/overview.md)
- [Theoretical bounds (Kearfott, Du–Kearfott, Neumaier)](cluster-problem/theory.md)
- [Remedies: higher-order forms, verification, Schöbel–Scholz](cluster-problem/remedies.md)

### Software
- [IBEX (C++)](software/ibex.md)
- [GlobSol (Fortran 95)](software/globsol.md)
- [COCONUT environment](software/coconut.md)
- [realpaver](software/realpaver.md)
- [ALIAS](software/alias.md)
- [JuliaIntervals / IntervalOptimisation.jl](software/juliaintervals.md)
- [Library comparison](software/comparison.md)

### Global references
- [references.md](references.md)
