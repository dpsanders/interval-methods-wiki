# JuliaIntervals

## Informal overview

JuliaIntervals is a loose federation of Julia packages — all under the
[JuliaIntervals GitHub organisation](https://github.com/JuliaIntervals)
and all MIT-licensed — curated by David P. Sanders (UNAM / MIT) and
Luis Benet (UNAM), with a large cast of contributors [1, 5]. The four
packages relevant to this survey are

- **IntervalArithmetic.jl** — the backing arithmetic, IEEE-1788-2015
  "set-based" flavour [3], with decorations [1].
- **IntervalRootFinding.jl** — verified multi-root enclosure via
  Newton / Krawczyk / Hansen–Sengupta plus branch-and-bisect [2].
- **IntervalOptimisation.jl** — Moore-Skelboe branch-and-bound global
  optimisation [1].
- **TaylorModels.jl** — Berz–Makino Taylor models (order-$k$ polynomial
  plus interval remainder [7, 8]) built on TaylorSeries.jl [5].

Because every one of these is MIT-licensed [1, 2, 4, 5], we are allowed
to — and do — describe their module structure directly from source
inspection, not just from the published papers.

The ecosystem's notability is different from IBEX's or GlobSol's:

1. **Multiple-dispatch-first design.** The arithmetic is written as
   Julia operator methods on a single `Interval{T}` struct [1], so the
   entire Julia language (ForwardDiff, StaticArrays, LinearAlgebra,
   DiffEq, …) operates on intervals for free by multiple dispatch.
   This is the defining architectural difference from IBEX, realpaver
   and ALIAS, which all have to build their own expression DAG to get
   derivatives and matrices.
2. **Standards compliance.** IntervalArithmetic.jl aims at
   IEEE-1788-2015 conformance [3], exposes the decorated interval type,
   and uses `RoundDown` / `RoundUp` directionals from Julia's
   `Rounding` module to preserve outward rounding on every elementary
   operation.
3. **It is small.** Each package is a few thousand lines. The code is
   readable and the abstractions thin, which makes it a natural
   jumping-off point for the "future Julia implementation" this wiki
   is preparing for.

## Architecture

### IntervalArithmetic.jl

Core type (as of the 0.22 / `@exact` redesign [1]):

```julia
struct Interval{T <: AbstractFloat}
    bareinterval::BareInterval{T}
    decoration::Decoration
    isguaranteed::Bool
end
```

where `BareInterval{T}` stores the endpoints $(\underline{x}, \overline{x})$
and `Decoration` is the IEEE-1788 tag ($\texttt{com}$, $\texttt{dac}$,
$\texttt{def}$, $\texttt{trv}$, $\texttt{ill}$) [3]. Binary operations
dispatch on two intervals, compute the bare arithmetic with
$\mathrm{RoundDown}$ on the lower endpoint and $\mathrm{RoundUp}$ on the
upper (so that $[\underline{x+y}, \overline{x+y}]$ rigorously encloses
$\{x+y : x \in \mathbf{X},\, y \in \mathbf{Y}\}$), and propagate the
decoration through the IEEE-1788 decorated-arithmetic rules [3].
Operations against non-guaranteed intervals (those constructed from
floats without a literal or `@exact` sanitisation) set the
`isguaranteed` bit to false and the output decoration to `NG` ("not
guaranteed"), propagating the taint [1].

Module layout (top-level `src/`) [1]:

- `intervals/` — the bare and decorated interval types, construction
  macros (`@interval`, `interval`), arithmetic ($+$, $-$, $\cdot$, $/$),
  elementary transcendentals ($\exp$, $\log$, $\sin$, …), and set
  operations (`intersect_interval`, `hull`, `isempty_interval`).
- `matmul.jl` / linear-algebra glue — enables `A * B` on
  `Matrix{Interval}`.
- `decorations.jl` — Decoration lattice and propagation tables from
  IEEE-1788 §8 [3].
- `display.jl` — parameterised printing (`setdisplay(:full |
  :midpoint | :standard)`).

Extension is not an object-oriented hierarchy; the idiomatic way to
extend the arithmetic is Julia's *method extension*: define a new
function `f(::Interval)` in a downstream package and it is picked up
by every algorithm that calls `f` polymorphically. This is what lets
ForwardDiff.jl [6], which was written with no knowledge of interval
arithmetic, compute interval gradients — its `Dual{T, V}` composes
with `V = Interval{Float64}` automatically.

### IntervalRootFinding.jl

Purpose: enclose all zeros of $f : \mathbb{R}^n \to \mathbb{R}^n$ inside
a box $\mathbf{X}$ [2].

Top-level entry points are

- `roots(f, X, method = Newton)` — returns a `Vector{Root{T}}` where
  each `Root` carries a box and a status (`:unique`, `:unknown`,
  `:empty`).
- methods supplied: `Newton`, `Krawczyk`, `Bisection`, and their
  "slope" variants.

The driver is a depth-first bisection with a per-iteration contractor
applied [2]. Each method is a struct implementing a callable that maps
$(f, \mathbf{X}) \mapsto (\mathbf{X}_{\mathrm{new}}, \text{status})$.
The top-level `branch_and_prune` loop in `src/roots.jl` is about forty
lines: pop a box, apply the contractor, push children if status is
`:unknown` and width is above tolerance.

Derivative handling is exclusively AD: `ForwardDiff.jacobian(f, X)` [6]
produces the interval Jacobian used by Newton / Krawczyk. No expression
DAG exists — the chain rule is Julia's multiple dispatch over `Dual`
carrying intervals. This is the architectural difference from IBEX,
where Jacobians are produced by compiling an expression DAG.

Extension: write a new struct implementing the contractor callable,
pass it as `method = MyContractor`. The driver does not know about
Newton specifically.

### IntervalOptimisation.jl

Purpose: find the certified global minimum of
$f : \mathbb{R}^n \to \mathbb{R}$ over a box, with a rigorous lower
bound and a feasible upper bound [1].

The single top-level entry point is `minimise(f, X; tol)`, returning a
tuple `(minimum_interval::Interval, minimisers::Vector{IntervalBox})`.
The implementation in `src/optimise.jl` is a straight Moore-Skelboe
B&B:

- Priority queue (`DataStructures.BinaryMinHeap`) of
  $(\mathrm{lb}, \mathbf{X})$ pairs, ordered by lower bound on $f$.
- Loop: pop the smallest-$\mathrm{lb}$ box; if
  $\mathrm{lb} > f_{\mathrm{ub}}$, discard; if
  $\mathrm{wid}(\mathbf{X}) < \mathrm{tol}$, collect it as a
  minimiser candidate; otherwise bisect the widest coordinate and push
  children.
- $f_{\mathrm{ub}}$ is tightened by evaluating $\sup f(\mathrm{mid}(\mathbf{X}))$
  on every visited box — no separate local search, no KKT verification.

IntervalOptimisation.jl's public API is small and its internals are
minimal (roughly 150 lines). Everything beyond vanilla Moore-Skelboe —
the monotonicity test, the concavity test, interval Newton on the
gradient, Krawczyk for cluster-defeating verification — is *not*
provided, and has to be built either in the user's code or in a
successor package. The [`interval_optimization.jl`](../../interval_optimization.jl)
in this repository's root is a worked example of that pattern: it
stays in user-land and attaches Krawczyk-on-$\nabla f$ verification to
Moore-Skelboe.

This spartan design is deliberate: IntervalOptimisation.jl is meant as
an example-plus-skeleton, not as IBEX's rival. For the "future Julia
implementation" this wiki is preparing for, the lesson is that the
branch-and-bound driver should be factored out as a function taking
$(\text{lower\_bound}, \text{upper\_bound}, \text{contractor}, \text{bisector})$
callables, so that the monotonicity test / Krawczyk / KKT verification
can be slotted in without rewriting the queue.

### TaylorModels.jl

Purpose: rigorous Taylor models of order $k$ — a floating-point
polynomial $p(x)$ in $x - x_0$ plus an interval remainder $\Delta$
such that

$$f(x) \in p(x - x_0) + \Delta \qquad \text{for all } x \in \mathbf{X}$$

[4, 7, 8].

Built on **TaylorSeries.jl** [5], which provides the floating-point
`Taylor1` and `TaylorN` types with automatic differentiation via
recursive coefficient formulas. TaylorModels.jl adds the remainder
bound: elementary operations on a `TaylorModel1` or `TaylorModelN`
compose the polynomial parts by truncated polynomial arithmetic and
the remainders by the usual Taylor-model rules [7, 8].

Module layout [4]:

- `src/TaylorModel1.jl` and `src/TaylorModelN.jl` — the univariate and
  multivariate types.
- `src/arithmetic.jl` — $+$, $-$, $\cdot$ on TMs.
- `src/functions.jl` — elementary functions, each with a hand-coded
  remainder bound derived from the Lagrange form.
- `src/integration.jl` — definite integration of a TM in one variable.
- `src/bounds.jl` — range bounding (`evaluate`, `bound_taylor`), which
  is one of the main consumers of TMs in global optimisation: use a TM
  to enclose $f$ on a box more tightly than the natural extension.
- `src/shrink_wrapping.jl` and `src/flowpipes.jl` — the more advanced
  use case (verified ODE integration with Taylor-model flow-pipes).

For global optimisation, the interesting hook is `bound_taylor_model`,
which any of the above solvers can call instead of the natural
extension to get a tighter lower bound on $f(\mathbf{X})$.

### Cross-package extension story

The Julia ecosystem does not need a `Contractor` class hierarchy
because every function on intervals is already a first-class citizen.
A user building a new solver composes:

- `IntervalArithmetic.Interval{Float64}` as the numeric backbone [1],
- `ForwardDiff.gradient` / `.jacobian` for AD [6],
- the relevant bits of IntervalRootFinding.jl (Krawczyk, Newton) [2],
- `TaylorModels.bound_taylor_model` for tight bounds [4],
- a hand-written Moore-Skelboe driver (50 lines) or
  `IntervalOptimisation.minimise` for the skeleton [1].

The repository file
[`interval_optimization.jl`](../../interval_optimization.jl) at the
project root is one such stack: mean-value form + Krawczyk on
$\nabla f$ + Moore-Skelboe, written in ~400 lines with no framework
overhead (MIT-licensed as part of this repository). The price paid for
this flexibility is the absence of a standard DAG, so techniques that
*need* the DAG (HC4-Revise, shared-subexpression contraction, symbolic
reformulation) are not directly available — they would have to be
built on top of Symbolics.jl or MathOptInterface.

## Licences (verified)

Each of the four packages carries an **MIT "Expat"** licence in its
repository root (`LICENSE.md`) [1, 2, 4, 5]. Source inspection is
therefore permitted, and the structural descriptions above reflect the
code as of late 2024 / early 2025.

- IntervalArithmetic.jl: MIT, copyright 2014–present David P. Sanders.
- IntervalRootFinding.jl: MIT.
- IntervalOptimisation.jl: MIT.
- TaylorModels.jl: MIT.
- TaylorSeries.jl (dependency): MIT.

## References

1. Sanders, D. P., Benet, L. and contributors. `IntervalArithmetic.jl`
   and `IntervalOptimisation.jl`, JuliaIntervals organisation, 2014–
   present. [github.com/JuliaIntervals/IntervalArithmetic.jl](https://github.com/JuliaIntervals/IntervalArithmetic.jl),
   [github.com/JuliaIntervals/IntervalOptimisation.jl](https://github.com/JuliaIntervals/IntervalOptimisation.jl). MIT
   licence.
2. JuliaIntervals. `IntervalRootFinding.jl`.
   [github.com/JuliaIntervals/IntervalRootFinding.jl](https://github.com/JuliaIntervals/IntervalRootFinding.jl). MIT.
3. IEEE Standard 1788-2015, *IEEE Standard for Interval Arithmetic*,
   IEEE Computer Society, 2015.
   [standards.ieee.org/standard/1788-2015.html](https://standards.ieee.org/standard/1788-2015.html)
4. Benet, L., Sanders, D. P. and contributors. `TaylorModels.jl`,
   JuliaIntervals. [github.com/JuliaIntervals/TaylorModels.jl](https://github.com/JuliaIntervals/TaylorModels.jl).
   MIT.
5. Benet, L. and Sanders, D. P. (2019). TaylorSeries.jl: Taylor
   expansions in one and several variables in Julia. *Journal of Open
   Source Software* 4(36), 1043. [doi:10.21105/joss.01043](https://doi.org/10.21105/joss.01043).
   Source: [github.com/JuliaDiff/TaylorSeries.jl](https://github.com/JuliaDiff/TaylorSeries.jl). MIT.
6. Revels, J., Lubin, M. and Papamarkou, T. (2016). Forward-mode
   automatic differentiation in Julia. *arXiv:1607.07892*.
   [github.com/JuliaDiff/ForwardDiff.jl](https://github.com/JuliaDiff/ForwardDiff.jl). MIT.
7. Makino, K. and Berz, M. (1996). Remainder differential algebras
   and their applications. In *Computational Differentiation: Techniques,
   Applications, and Tools*, SIAM, pp. 63–74.
8. Berz, M. and Makino, K. (1998). Verified integration of ODEs and
   flows using differential algebraic methods on high-order Taylor
   models. *Reliable Computing* 4(4), 361–369.
   [doi:10.1023/A:1024467732637](https://doi.org/10.1023/A:1024467732637)
9. Revol, N. and Théveny, P. (2013). Numerical reproducibility and
   parallel computations: issues for interval algorithms. *IEEE
   Trans. Computers* 63(8), 1915–1924.
   [doi:10.1109/TC.2013.94](https://doi.org/10.1109/TC.2013.94)
10. JuliaIntervals home page and tutorials:
    [juliaintervals.github.io/](https://juliaintervals.github.io/).

