# Implementation plan

This document is the implementation plan for the algorithms surveyed in the wiki at `/Users/davidsanders/Dropbox/code/intervals/wiki/`. It is not a from-scratch proposal. JuliaIntervals has a working, registered ecosystem; the demo file `/Users/davidsanders/Dropbox/code/intervals/interval_optimization.jl` already realises one concrete slice of the wiki (Moore–Skelboe plus Krawczyk plus an HC4 hook). The job here is to consolidate what exists, factor out the abstractions the wiki argues for, and fill in the methods the wiki describes but the codebase does not yet have.

The plan is written against the local checkouts under `/Users/davidsanders/Dropbox/packages/`. Packages whose local `src/` is empty (IntervalContractors, IntervalRootFinding, TaylorModels, IntervalOptimisation) are treated as black boxes whose GitHub state I cannot read directly; where I refer to them I say "verify against the published source" rather than inventing function signatures.

## 1. Principles

**Rigor first, speed second.** Every code path in scope must terminate with a mathematically justified enclosure, existence certificate, or explicit `:unknown`. No heuristic may silently discard a valid enclosure. Where the wiki marks a test as rigorous only under a side condition (for example the midpoint-Hessian positive-definiteness used in `moore_skelboe_krawczyk` — see the note in that function and in `cluster-problem/remedies.md`), the implementation must either upgrade to the rigorous version or label the result as "candidate, not verified". The IEEE-1788 decoration system is the vehicle for this. Nothing in the stack should drop a decoration unless the operation genuinely re-certifies the result.

**Composability.** The wiki's organising idea, most explicit in `contractors/contractor-algebra.md`, is Chabert–Jaulin's observation that the objects are contractors, inclusion forms, and separators, and the operations on them are intersection, union, composition, and fixed-point closure. Every piece of code below is designed so that the user writes algorithms by building algebraic combinations of these objects, rather than by calling a monolithic solver with a bag of keyword arguments. This is what distinguishes a library from a script.

**Leverage what exists.** `IntervalArithmetic.jl` 1.0 is stable, IEEE-1788 correct, and already handles numtype configuration, rounding modes, decorations, and three autodiff extensions. `IntervalBoxes.jl` 0.3 provides `IntervalBox`, `bisect`, `mince`, and the `⊆/⊓/⊔` set algebra. `IntervalConstraintProgramming.jl` already has two parallel contractor stacks (the Symbolics-code-generation path in `src/contractor.jl`, and a newer shared-DAG path in `src/dag/`). `ReversePropagation.jl` provides the HC4-Revise engine proper. `IntervalRootFinding.jl` and `TaylorModels.jl` live on GitHub. The plan does not replace any of these — it fills gaps, unifies interfaces, and promotes abstractions that currently leak across package boundaries.

**Clear type dispatch.** The demo file shows the style: small concrete types, multiple dispatch, no keyword-argument switch statements. The plan pushes that into every new abstraction it introduces. Where Julia's existing ecosystem already has a good abstract type (e.g. `AbstractVector{<:Interval}`), we reuse it; where the wiki calls for something new (inclusion forms, interval-Newton operators), we introduce a small abstract type and dispatch on it.

**Reproducible benchmarks.** Every acceleration claim in the wiki is a claim about box counts, wall-clock time, or cluster cardinality on a known test suite (Hansen's, COCONUT, SIAM-100-digit, Himmelblau, Rastrigin, Griewank). A claim in a paper is useful; a claim in a `benchmarks/` directory with committed `Manifest.toml` and a CI job is enforceable. Every milestone below has a benchmark as its exit test.

## 2. Current state of the ecosystem

This section is an honest audit, package by package, of what I can see locally. It sets up everything below.

### IntervalArithmetic.jl (`/Users/davidsanders/Dropbox/packages/IntervalArithmetic/`)

Version 1.0.6 per `Project.toml`. Exports the IEEE-1788 set-based `Interval{T}` type with decorations, `BareInterval{T}`, the full `interval(a, b)` / `bareinterval(a, b)` constructor family, correct-rounding arithmetic backed by `CRlibm` and `CoreMath`, and configuration via `IntervalArithmetic.configure`. Package extensions for `LinearAlgebra`, `ForwardDiff`, `DiffRules`, `RecipesBase`, `SparseArrays`, and `Arblib` are already in place. `Piecewise`, `Domain`, and `Constant` are exported for piecewise-defined functions. There is no gap here relative to the wiki's `foundations/` section. Everything downstream should depend on this as-is.

One small thing worth flagging: `Base.isequal` is deliberately not defined on `Interval` (noted in the ICP source where `x ∈ y` cannot be registered symbolically for that reason). Any new contractor/inclusion-form abstractions must respect this and avoid relying on hash-consing over intervals.

### IntervalBoxes.jl (`/Users/davidsanders/Dropbox/packages/IntervalBoxes/`)

Version 0.3.1. Provides `IntervalBox{N, T, I}` backed by `SVector`, with `bisect(X, α=0.49609375)` that splits the widest coordinate (the 0.49609375 bias is to avoid splitting exactly at a representable point), `×` for Cartesian product, `⊆`, `⊓`, `⊔`, `mid`, `diam`, `hull`, `setdiff`, `isinterior`, `isempty`, `zero`, and `symmetric_box`. `mince` is commented out. `Makie` and `Plots` extensions exist for plotting. The `IntervalBox` is thus adequate for everything the wiki expects of "boxes".

The one gap that matters for the plan is that most of the demo code uses `Vector{Interval{Float64}}`, not `IntervalBox`. The reason is probably convenience (mutation, `copy`, iteration), but it means the downstream branch-and-bound driver will need to be parameterised over the box type. I return to this in §3.

### IntervalConstraintProgramming.jl (`/Users/davidsanders/Dropbox/packages/IntervalConstraintProgramming/`)

This is the package with the most duplication relative to the wiki, and it is where most of the consolidation work lives.

It currently exports `Contractor`, `Separator`, `Model`, `ConstraintProblem`, `pave`, `separator`, `constraint`, `@constraint`, plus the DAG-based alternatives `DAGContractor`, `DAGSeparator`, `SharedDAG`, `CompiledDAG`, `add_expression!`, `compile`. There are two fully parallel implementations of the same contractor algebra:

- `src/contractor.jl` + `src/set_operations.jl` — the classical code-generation path. `Contractor(ex, vars)` calls `ReversePropagation.forward_backward_contractor(ex, vars)`, which generates a `@eval`'d closure. This is the path exercised by the `contractor` keyword argument in `moore_skelboe_krawczyk`. The comment there about `invokelatest` — that the first call throws a `MethodError` because the contractor is emitted in a newer world age than the caller — is a direct tax on the code-generation design.

- `src/dag/nodes.jl`, `src/dag/propagate.jl`, `src/dag/contractor.jl`, `src/dag/build.jl`, `src/dag/compile.jl` — a purer, allocation-heavier DAG interpreter. `SharedDAG` holds `VariableNode`, `ConstantNode`, `OperationNode`, and a dictionary `node_cache` for common-subexpression merging across constraints. `propagate!` runs forward-then-backward with a convergence test on width shrinkage. This path does not suffer from the world-age problem.

`pave.jl` contains three distinct `pave` methods (on `AbstractContractor`, on `AbstractSeparator`, and on `Vector{IntervalBox}`), plus `Paving{N,T}` with `inner`, `boundary`, `ϵ`. The implementations are slightly divergent in their treatment of `setdiff` and their termination criteria.

The gap: neither path exposes anything like the Chabert–Jaulin *algebra* described in `contractors/contractor-algebra.md` — there is no first-class intersection, union, composition, restriction, or fixed-point combinator. The current `Separator` is a concrete struct whose behaviour is hard-coded in its constructor; the wiki's design calls for an `AbstractSeparator` with explicit `C_in`/`C_out` components and algebraic operations on them.

There is also no box-consistency (BoxNarrow), no 2B/3B/kB shaving, no Mohc, no ACID or CID — the wiki devotes four pages to these in `contractors/` and none of them are in the current code.

### IntervalContractors.jl (`/Users/davidsanders/Dropbox/packages/IntervalContractors/`)

Local checkout is empty (all `src/*.jl` files are zero bytes). GitHub holds the actual code: the reverse-mode primitives `plus_rev`, `mul_rev`, `div_rev`, `power_rev`, `sin_rev`, `log_rev`, etc., indexed by the `reverse_operations` table that `IntervalConstraintProgramming.jl` imports at the module top. Do not propose moving or renaming these — they are the leaves of the contractor tree, and `ReversePropagation.jl` already depends on them.

### ReversePropagation.jl (`/Users/davidsanders/Dropbox/packages/ReversePropagation/`)

Exports `gradient`, `forward_backward_contractor`, `SSAFunction`. Implements the HC4-Revise engine on top of `Symbolics.jl` + `SymbolicUtils.jl`: `cse_equations` produces an SSA form, `forward_backward_code` interleaves forward `Assignment`s with reverse `rev(...)` calls indexed by the `binary_functions` / `unary_functions` tables, and `forward_backward_contractor` emits a runtime `@eval`'d closure. The design is correct; the `@eval` at call time is the source of the `invokelatest` requirement in the demo code.

The gap that matters: HC4 is implemented, but the wiki's `contractors/hc4-revise.md` discusses the DAG variant with common-subexpression sharing across multiple constraints as a first-class feature. That is what the new `src/dag/` path in ICP tries to do. The two implementations should eventually converge on a single engine — either the code-generation path gains DAG-level sharing, or the DAG path gains a compilation step for speed. I return to this in M3.

### IntervalRootFinding.jl (`/Users/davidsanders/Dropbox/packages/IntervalRootFinding/`)

Local checkout is empty — `src/newton.jl`, `src/krawczyk.jl`, `src/contractors.jl`, `src/branch_and_bound.jl`, `src/slopes.jl`, `src/newton1d.jl`, `src/quadratic.jl`, `src/linear_eq.jl`, `src/root_object.jl`, `src/roots.jl` are all zero bytes. The package on GitHub exports (per its historic API, verify against `IntervalRootFinding.jl/src/roots.jl`) the `Root` type, `roots`, `Bisection`, `Newton`, `Krawczyk`, `Slope`, and `GaussSeidel` contractor wrappers. The wiki pages `interval-newton/{interval-newton,krawczyk,hansen-sengupta,gauss-seidel,existence-uniqueness}.md` describe a uniform family of four operators (Newton, Krawczyk, Hansen–Sengupta, Gauss–Seidel) with pluggable preconditioners that the current package does not fully expose.

The demo file duplicates what `IntervalRootFinding.jl` should own: `krawczyk_step`, `krawczyk_contract`, the ε-inflation fallback, the `:unique/:contracted/:no_zero/:singular` status enum. That duplication is the first thing the plan will remove.

### TaylorModels.jl / IntervalOptimisation.jl

Neither has a local checkout. Per the references (`wiki/references.md` bullets in §JuliaIntervals), `TaylorModels.jl` provides order-$k$ Taylor models for the `inclusion-forms/taylor-models.md` page, and `IntervalOptimisation.jl` provides the published Moore–Skelboe. Assume both are usable; verify the exports against their GitHub sources before committing to function signatures.

### `interval_optimization.jl` demo

490 lines. Implements:

- `mean_value_form(f, X)` and `mean_value_form_naive(f, X)` — the fast single-Dual-pass version is a notable win and should be promoted to a library.
- `enclosure(f, X)` = natural ∩ mean-value. Exactly what the wiki recommends as the base case.
- `moore_skelboe` — plain B&B returning every leaf for cluster study.
- `krawczyk_step` and `krawczyk_contract` — Krawczyk with ε-inflation fallback for boundary-seated zeros, with the `:no_zero/:unique/:contracted/:singular` status enum.
- `moore_skelboe_krawczyk` — the accelerated branch-and-bound. Once Krawczyk certifies uniqueness, the box is moved to `verified` and no longer bisected. Optional HC4 hook via the `contractor` keyword. The `krawczyk_diam_cutoff` parameter is the pragmatic observation that Hessian computation is wasted on wide boxes.
- `cluster_boxes` — coordinate-wise-overlap union-find for post-hoc cluster analysis.
- `hull_of` — `foldl`-style hull of a box list.
- `run_benchmarks`, `run_cluster_demo`, `run_rosenbrock_demo`.

This is already a usable single-file library. The plan's job is to refactor it into the ecosystem without losing any of it.

## 3. Target architecture

The ecosystem should expose four abstract types, each carrying a small interface contract, and three driver-level constructions that combine them.

### 3.1 `AbstractInclusionForm`

Currently, the demo's `enclosure` function is `intersect_interval(f(X), mean_value_form(f, X))`. The user picks the form by picking the function; there is no first-class object to pass around. The wiki's `inclusion-forms/` directory has six distinct forms — natural extension, mean-value, centered/Baumann, slopes, Taylor models, affine arithmetic, Bernstein — and nothing in the current code expresses that these are members of a family.

Proposal:

```julia
abstract type AbstractInclusionForm end
struct NaturalExtension <: AbstractInclusionForm end
struct MeanValueForm{C}  <: AbstractInclusionForm; center::C; end
struct BaumannForm       <: AbstractInclusionForm end
struct CenteredForm{G}   <: AbstractInclusionForm; grad::G; end
struct SecondOrderMeanValueForm <: AbstractInclusionForm end
struct TaylorModelForm{N} <: AbstractInclusionForm; order::Val{N}; end
struct AffineForm        <: AbstractInclusionForm end
struct BernsteinForm{K}  <: AbstractInclusionForm end
struct IntersectionForm{Fs <: Tuple} <: AbstractInclusionForm; forms::Fs; end
enclose(f, X, ::AbstractInclusionForm) = ...   # dispatch
enclose(f, X, F::IntersectionForm) = foldl(intersect_interval, (enclose(f, X, g) for g in F.forms); init=entireinterval())
```

`enclose(f, X, NaturalExtension())` is `f(X)`. `enclose(f, X, MeanValueForm(mid))` is the demo's fast mean-value form. `enclose(f, X, IntersectionForm((NaturalExtension(), MeanValueForm(mid))))` is what `enclosure` currently does. Baumann is a single rewrite of §3 of the wiki's `mean-value-form.md`; slopes, Taylor models, affine arithmetic, and Bernstein each already have an implementation point (slopes in `IntervalRootFinding.jl/src/slopes.jl`, Taylor models in `TaylorModels.jl`, the others do not exist yet and become their own milestones).

Where does this live? It cannot sit inside `IntervalArithmetic.jl` (that package is the foundational type; it has no business knowing about gradient-based inclusion forms). It cannot sit in `IntervalBoxes.jl` either (that package is pure geometry). The natural home is a new, thin package `InclusionForms.jl` whose only job is to own the abstract type and the small hierarchy of concrete forms, and to host the `enclose` methods for each. `MeanValueForm` and `BaumannForm` depend on `ForwardDiff` (as a package extension, matching the pattern in `IntervalArithmetic.jl`); `TaylorModelForm` depends on `TaylorModels.jl` (extension); `AffineForm` depends on a new `AffineArithmetic.jl` (see M6); `BernsteinForm` depends on a new `Bernstein.jl` or lives inside a polynomial-specific package.

The benefit of the separate package is that every downstream solver (root-finders, optimisers, pavers) takes an `AbstractInclusionForm` parameter and dispatches; swapping from natural extension to Taylor models is a one-line change at the call site, and adding a new form does not require touching any solver.

### 3.2 `AbstractContractor` and the contractor algebra

`IntervalConstraintProgramming.jl` already has an `AbstractContractor` type (see `src/contractor.jl`), but nothing enforces an interface beyond "callable on a box". The wiki's `contractor-algebra.md` is explicit about what the interface should be:

```julia
abstract type AbstractContractor end
contract(C::AbstractContractor, X::IntervalBox) :: IntervalBox
# Combinators:
struct IntersectionContractor{Cs} <: AbstractContractor; cs::Cs; end
struct UnionContractor{Cs}        <: AbstractContractor; cs::Cs; end
struct CompositionContractor{Cs}  <: AbstractContractor; cs::Cs; end
struct RestrictionContractor{C,Y} <: AbstractContractor; c::C; box::Y; end
struct FixedPointContractor{C}    <: AbstractContractor; c::C; atol; rtol; maxiter; end
Base.:∘(C1::AbstractContractor, C2::AbstractContractor) = CompositionContractor((C1, C2))
Base.:∩(C1::AbstractContractor, C2::AbstractContractor) = IntersectionContractor((C1, C2))
Base.:∪(C1::AbstractContractor, C2::AbstractContractor) = UnionContractor((C1, C2))
fixpoint(C; atol=0, rtol=1e-3, maxiter=100) = FixedPointContractor(C, atol, rtol, maxiter)
```

The fixed-point closure $C^\ast$ is a decorator, not a contractor-internal loop, exactly as the wiki argues.

Does this merge into `IntervalContractors.jl`, `IntervalConstraintProgramming.jl`, or a new `Contractors.jl`? The answer is that `IntervalContractors.jl` owns the *reverse primitives* (`plus_rev` etc.) and should keep that role. `IntervalConstraintProgramming.jl` owns the *constructors* that build contractors from Symbolics expressions. What is missing is a root package that owns the *algebra*. The cleanest solution is to extract the abstract type and combinators into a new minimal package `Contractors.jl`, depended on by both `IntervalConstraintProgramming.jl` and `IntervalRootFinding.jl`. The former then provides `Contractor(ex, vars)` (HC4-Revise), `BoxNarrow(ex, var, ε)`, `Shaving(C, k)` (2B/3B/kB), `Mohc(...)`, `ACID(...)`; the latter provides `NewtonContractor`, `KrawczykContractor`, `HansenSenguptaContractor`, `GaussSeidelContractor` as `AbstractContractor` subtypes. Both sides return objects of the same type and the combinators work uniformly.

An alternative is to promote `IntervalConstraintProgramming.jl` to that root role. This is appealing in that nothing depends on `IntervalConstraintProgramming.jl` downstream yet, so broadening it is low-risk, but the name is misleading (the user may well want contractor algebra without CLP) and the package already has two internal representations. I prefer the extraction into `Contractors.jl`; renaming `IntervalConstraintProgramming.jl`'s internal module and letting it re-export works too.

Whichever route is chosen, the two parallel code paths inside the current `IntervalConstraintProgramming.jl` — code-generation via `ReversePropagation.jl` vs. `SharedDAG` interpreter — are a problem. Long-term only one should survive. The DAG path is easier to maintain and has no world-age issue; the code-generation path is faster once the first `invokelatest` tax is paid. M3 treats this as an explicit convergence.

### 3.3 Interval-Newton operator family

The wiki devotes five pages (`interval-newton/{interval-newton,krawczyk,hansen-sengupta,gauss-seidel,existence-uniqueness}.md`) to what is fundamentally one family of operators: Newton, Krawczyk, Hansen–Sengupta, Gauss–Seidel, each a fixed-point map on interval vectors that takes a Jacobian enclosure, a preconditioner, and a centre and returns a tighter box. The demo file implements one member (Krawczyk, `grad f = 0`) explicitly. `IntervalRootFinding.jl` historically exports the whole family but with three near-duplicated code paths.

Proposal: a single abstract operator type living in (evolved) `IntervalRootFinding.jl`,

```julia
abstract type AbstractIntervalNewtonOperator end
struct NewtonOperator{P}         <: AbstractIntervalNewtonOperator; precond::P; end
struct KrawczykOperator{P}       <: AbstractIntervalNewtonOperator; precond::P; end
struct HansenSenguptaOperator{P} <: AbstractIntervalNewtonOperator; precond::P; end
struct GaussSeidelOperator{P}    <: AbstractIntervalNewtonOperator; precond::P; end

# Pluggable preconditioners: Chapter in Kearfott 1990, 1991, 2005
abstract type AbstractPreconditioner end
struct InverseMidpointPreconditioner <: AbstractPreconditioner end
struct SPreconditioner{k} <: AbstractPreconditioner; k::Val{k}; end
struct PivotingPreconditioner <: AbstractPreconditioner end

step(op::AbstractIntervalNewtonOperator, f, ∇f, X, c) :: Tuple{IntervalBox, Symbol}
```

with `step` returning a tightened box together with the status symbol (`:no_zero`, `:unique`, `:contracted`, `:singular`) exactly as in the demo. `contract` wraps `step` into a `FixedPointContractor`-style iteration with the ε-inflation fallback. The demo's `krawczyk_contract` and its inflation escalation become the reference for `contract(::KrawczykOperator, ...)`.

Where this lives: evolve `IntervalRootFinding.jl` in place. Do not create `IntervalNewton.jl`. The historic package name is known to users, `AbstractIntervalNewtonOperator` is a refactor of its internals rather than a new public surface, and the public `roots(f, X, method)` entry point is exactly where dispatch on `::AbstractIntervalNewtonOperator` belongs. Foldable into `Contractors.jl` only via the `AbstractContractor <: Any` lattice — each operator wrapped by `RootContractor(op, f, ∇f) :: AbstractContractor`.

### 3.4 Branch-and-bound driver

This is where the demo speaks most clearly. `moore_skelboe_krawczyk` has, in 140 lines, the skeleton that all interval global optimisers follow: a binary heap keyed by lower bound, an incumbent, a contraction step, a verification step, a splitting step, and a pruning step. Every one of the wiki's accelerators (monotonicity test, concavity test, upper-bound heuristics, Hansen, Kearfott) is a drop-in for one of these five steps.

Proposal: a parameterised driver living in `IntervalOptimisation.jl` (evolved in place),

```julia
struct BranchAndBoundConfig{F,S,C,U,V,B}
    form::F            # ::AbstractInclusionForm
    select::S          # ::AbstractBoxSelector     (lower-bound-first, oldest-first, widest-first)
    contract::C        # ::AbstractContractor      (Identity, HC4, Krawczyk, Hansen-Sengupta, ACID, ...)
    upper_bound::U     # ::AbstractUpperBoundHeuristic  (midpoint, local Newton, Optim.jl, ...)
    verify::V          # ::AbstractVerifier        (Krawczyk on ∇f=0, Schichl-Neumaier exclusion region)
    split::B           # ::AbstractSplittingRule   (widest-coordinate, Ratz rule C, lsmear)
    tol::Float64
    maxiter::Int
end

struct BranchAndBoundResult{N,T}
    verified_global  :: Vector{Tuple{IntervalBox{N,T}, Interval{T}}}
    verified_all     :: Vector{Tuple{IntervalBox{N,T}, Interval{T}}}
    unverified       :: Vector{Tuple{IntervalBox{N,T}, Interval{T}}}
    fub              :: Float64
    stats            :: NamedTuple
end

minimise(f, X0::IntervalBox, cfg::BranchAndBoundConfig)
```

The demo's `moore_skelboe` corresponds to `BranchAndBoundConfig(IntersectionForm((NaturalExtension(), MeanValueForm(mid))), BestLowerBoundFirst(), IdentityContractor(), MidpointUpperBound(), NoVerification(), WidestCoordinate(), tol, maxiter)`; the demo's `moore_skelboe_krawczyk` is the same with `KrawczykContractor` plugged into `contract` and `verify`. This is the "scope" argument for the driver refactor — the demo already *is* this driver, just with every slot inlined.

Hansen's algorithm (`global-optimization/hansen.md`) is another configuration: monotonicity-test contractor ∩ concavity-test contractor ∩ Krawczyk contractor, plus a local-search upper bound. Kearfott's GlobSol is yet another (preconditioned Gauss–Seidel contractor, Kearfott's pivoting preconditioner, Kearfott's box-splitting rule). Each becomes a config, not a whole new function.

### 3.5 Automatic differentiation

The demo uses `ForwardDiff.Dual` for gradients and `ForwardDiff.hessian` for Hessians. The wiki's inclusion-forms section needs three distinct AD levels:

- **First-order scalar AD** (ForwardDiff) is right for mean-value form, Krawczyk operator, and Newton operator. The demo's single-pass seeded-`Dual` trick (`mean_value_form`, ~1 ForwardDiff call instead of n) should be extracted as a reusable helper in `InclusionForms.jl`.
- **Second-order AD** is right for second-order mean-value forms and for the positive-definiteness check in `moore_skelboe_krawczyk`. `ForwardDiff.hessian` over interval inputs already works (the demo calls it directly), though the `@exact` comment in the demo notes the `iszero` ambiguity that the NG decoration sidesteps.
- **Taylor-series AD** (TaylorSeries.jl) is right for Taylor models and for slopes of analytic functions. `TaylorModels.jl` is the delivery vehicle; do not reimplement.

The rule is: ForwardDiff where you want a Jacobian or gradient of an interval-valued function; TaylorSeries/TaylorModels where you want a polynomial model of known degree with remainder bound; never mix.

### 3.6 Decorations and rigour

IEEE-1788 decorations (`com`, `dac`, `def`, `trv`, `ill`) propagate through every arithmetic operation in `IntervalArithmetic.jl` 1.0 by construction. The only place in the stack where we routinely lose them is at the boundary with ForwardDiff (where the `iszero` check on `Dual`s intermediates can downgrade `com` to `dac` or `trv` unnecessarily) and at user boundaries where `@exact` is applied.

Proposal: at every solver boundary (`minimise`, `roots`, `pave`), the returned `Interval` carries its natural decoration. At no point does the library silently upgrade a decoration. The `BranchAndBoundResult` struct should carry the *decoration of the reported enclosure* as metadata, and users relying on rigour should be told to inspect it. The wiki's `foundations/interval-arithmetic.md` has the justification; the implementation is "pass the decoration through, don't strip it".

## 4. Phased roadmap

Seven milestones. Each carries an exit test, not just a deliverable.

### M1. Promote the demo to a library kernel (2 weeks)

Scope. Extract `mean_value_form`, `enclosure`, `cluster_boxes`, `hull_of`, and the `BoxEntry{N}` heap container from `interval_optimization.jl` into `IntervalOptimisation.jl`, with no new abstractions yet. Goal: the demo file becomes ten lines that call into the library.

Deliverables. In `IntervalOptimisation.jl`:
- `src/mean_value.jl` with `mean_value_form(f, X)` (fast single-Dual version) and `mean_value_form_naive(f, X)`.
- `src/enclosure.jl` with `enclosure(f, X)` = natural ∩ mean-value (this is the `enclose` method for the default `IntersectionForm`).
- `src/cluster.jl` with `cluster_boxes(boxes)` and `hull_of(boxes)`.
- Re-exports via `IntervalOptimisation.jl`.

Dependencies. None beyond existing packages.

Effort. 2 weeks (mostly tests and docstrings; the code is done).

Exit test. `interval_optimization.jl` becomes a 30-line script that calls `IntervalOptimisation.mean_value_form` and friends, and `run_benchmarks()` / `run_cluster_demo()` / `run_rosenbrock_demo()` produce bit-identical output to the current file.

### M2. Unified interval-Newton operator family (3 weeks)

Scope. Replace the three historically-duplicated Newton/Krawczyk/HS/GS code paths in `IntervalRootFinding.jl` with the `AbstractIntervalNewtonOperator` interface described in §3.3. Include the ε-inflation fallback from the demo's `krawczyk_contract` as a reusable `inflate_and_retry` helper. Add the `AbstractPreconditioner` hierarchy with `InverseMidpointPreconditioner` (default) and a stub for `PivotingPreconditioner` and `SPreconditioner`.

Deliverables. In `IntervalRootFinding.jl`:
- `src/operators.jl` defining `AbstractIntervalNewtonOperator`, the four concrete subtypes, and `step(op, f, ∇f, X, c, C)`.
- `src/preconditioners.jl` with `AbstractPreconditioner` and `build_preconditioner(::AbstractPreconditioner, Jmid)`.
- `src/contract.jl` with `contract(op, f, ∇f, X; ε_inflation=true, maxit=30)` — the pattern from the demo's `krawczyk_contract` including the `(eps, absmin)` escalation table verbatim.
- Update `src/roots.jl` to dispatch `roots(f, X, op::AbstractIntervalNewtonOperator)` on the new operator hierarchy. Verify against `IntervalRootFinding.jl/src/roots.jl` in GitHub before committing to the public entry-point name.

Dependencies. M1 done; no other blocking.

Effort. 3 weeks. Most of the time is in getting test parity with the historic `Krawczyk()` and `Newton()` contractors (there is a corpus of test cases in `IntervalRootFinding.jl/test/`).

Exit test. The historic `IntervalRootFinding.jl` test suite passes unchanged (via a thin adapter that turns old `Krawczyk()` into `KrawczykOperator(InverseMidpointPreconditioner())`), *and* the Moore–Skelboe-plus-Krawczyk demo in `interval_optimization.jl` can be rewritten to use `IntervalRootFinding.contract(KrawczykOperator(), ∇f, ∇²f, X)` in place of `krawczyk_contract(f, X)` with bit-identical cluster counts on the Himmelblau demo.

### M3. Contractor algebra package and DAG consolidation (4 weeks)

Scope. Extract `AbstractContractor`, the four combinators (`∩`, `∪`, `∘`, restriction), and `fixpoint` into a new `Contractors.jl`. Make `IntervalConstraintProgramming.jl` depend on it and re-export. Collapse the two parallel contractor implementations (code-generation via `ReversePropagation.jl`; DAG interpreter in `src/dag/`) to one: the DAG interpreter becomes the reference implementation, and the code-generation path becomes an optional `compile(dag)` that emits the fast closure only once, after the DAG has been fully assembled — sidestepping the `invokelatest` tax because compilation happens at user-request time, not at solver-invocation time.

Deliverables.
- New package `Contractors.jl` with `src/Contractors.jl`, `src/algebra.jl`, `src/fixpoint.jl`, `src/identity.jl`.
- `IntervalConstraintProgramming.jl` src refactored: `src/contractor.jl` becomes a thin DAG-backed `Contractor <: AbstractContractor`; `src/dag/` stays as the engine; the HC4-Revise expression compilation path via `ReversePropagation.forward_backward_contractor` moves behind a `compile(::SharedDAG)` method that returns a closure the user can call without `invokelatest`.
- `src/separator.jl` becomes `Separator(C_in, C_out)`, a pair of `AbstractContractor`s, with the algebra rederived on that pair as described in `contractor-algebra.md` §"Why this matters for a Julia API".

Dependencies. M2 is not strictly required but useful because `IntervalRootFinding.jl` operators will be wrapped as contractors.

Effort. 4 weeks. The bulk is the DAG/codegen convergence and the migration of the existing `pave(X, C::AbstractContractor)` call sites to the new algebra.

Exit test. The ICP `pave` examples (`IntervalConstraintProgramming/examples/*`) run unchanged. Separator algebra examples in the README (the ellipses demo) produce identical `inner`/`boundary` pavings. A new test exercises `fixpoint(C1 ∩ C2)(X)` and verifies it equals `C1(C2(C1(C2(...(X)))))` iterated to convergence.

### M4. InclusionForms.jl — the polymorphic enclosure layer (2 weeks)

Scope. Create `InclusionForms.jl` as described in §3.1. First-order coverage: `NaturalExtension`, `MeanValueForm`, `BaumannForm`, `IntersectionForm`. Package extension for `ForwardDiff` covers the gradient-based forms; the `SecondOrderMeanValueForm`, `TaylorModelForm`, `AffineForm`, `BernsteinForm` are stubs that raise `NotImplementedError` until their milestones land.

Deliverables.
- New package `InclusionForms.jl` with `enclose(f, X, form)` dispatch and the six concrete types.
- `InclusionFormsForwardDiffExt.jl` implementing `enclose` for `MeanValueForm` and `BaumannForm`. The `MeanValueForm` implementation is the demo's fast single-Dual-pass version.
- Rewire `IntervalOptimisation.jl` to take an `AbstractInclusionForm` parameter, defaulting to `IntersectionForm((NaturalExtension(), MeanValueForm(mid)))`.

Dependencies. M1.

Effort. 2 weeks.

Exit test. Replace the hardcoded `enclosure(f, X)` call in `moore_skelboe` and `moore_skelboe_krawczyk` with `enclose(f, X, form)` where `form` defaults to the intersection. Bit-identical cluster counts on Himmelblau and Rosenbrock; wall-clock time within 5% of the pre-refactor demo. A Baumann-centre variant (`BaumannForm()`) gives tighter enclosures than midpoint on the `x(1-x)` example from the wiki's `mean-value-form.md`.

### M5. Branch-and-bound driver refactor (3 weeks)

Scope. Replace the monolithic `moore_skelboe_krawczyk` with the parameterised driver in §3.4. The demo's existing function becomes a wrapper around `minimise(f, X0, cfg)` with a specific `BranchAndBoundConfig`.

Deliverables. In `IntervalOptimisation.jl`:
- `src/driver.jl` with `BranchAndBoundConfig`, `BranchAndBoundResult`, and `minimise(f, X0, cfg)`.
- `src/selectors.jl` with `BestLowerBoundFirst`, `OldestFirst`, `WidestFirst`, each `<: AbstractBoxSelector`.
- `src/splitting.jl` with `WidestCoordinate` (current default), `RatzRuleC` (from `global-optimization/box-selection.md` §Rule C), and `Lsmear` stub (Araya–Neveu 2018).
- `src/upper_bound.jl` with `MidpointUpperBound`, `LocalNewtonUpperBound`, and an `OptimJlUpperBound` extension behind `Optim.jl`.
- `src/verifiers.jl` with `NoVerification`, `KrawczykCriticalPointVerifier`, `SchichlNeumaierExclusionRegion`.
- Presets: `moore_skelboe_config()`, `hansen_config()`, `kearfott_globsol_config()`, each a factory that returns a `BranchAndBoundConfig`.

Dependencies. M1–M4.

Effort. 3 weeks.

Exit test. The demo's `moore_skelboe(f, X0)` is now `minimise(f, X0, moore_skelboe_config(; tol))`, the demo's `moore_skelboe_krawczyk(f, X0)` is `minimise(f, X0, hansen_config(; tol))`, and both return `BranchAndBoundResult` with the same leaf counts and verified box counts as the pre-refactor demo on Himmelblau, Rosenbrock, extended Rosenbrock at `n=2,5,10,20`, and Griewank 2-D.

### M6. New inclusion forms and contractors (6 weeks)

Scope. Populate the currently-stub members of `InclusionForms.jl` and `IntervalConstraintProgramming.jl`:

- **Slopes** (`inclusion-forms/slopes.md`). Krawczyk–Neumaier slopes by operator overloading on a `Slope{T}` type, plus an `enclose(f, X, SlopeForm(c))` method. Verify whether `IntervalRootFinding.jl/src/slopes.jl` already has a `Slope` type before reinventing.
- **Affine arithmetic** (`inclusion-forms/affine-arithmetic.md`, `relaxations/affine-linearization.md`). Stolfi–de Figueiredo affine forms. A new small package `AffineArithmetic.jl` with `AffineForm{T}` and arithmetic ops. `enclose(f, X, AffineForm())` via operator overloading.
- **Bernstein form** (`inclusion-forms/bernstein-form.md`). Polynomials only, degree-elevation algorithm from Garloff 1986. A new `BernsteinForm{K}` in `InclusionForms.jl` with a polynomial-only dispatch.
- **Box consistency and shaving** (`contractors/box-consistency.md`, `contractors/shaving-consistency.md`). `BoxNarrow(ex, var, ε)` via univariate interval Newton on each variable at a time. `Shaving(C, k)` for 2B/3B/kB consistency as compositions over `RestrictionContractor`s.
- **Mohc** (`contractors/mohc.md`). Araya–Trombettoni–Neveu monotonic HC4. A new `MohcContractor(ex, vars)` that extends the existing DAG pipeline.
- **ACID / CID** (`contractors/acid-cid.md`). Constructive interval disjunction as a higher-order combinator.

Deliverables. File-level scope per bullet; see §5.

Dependencies. M1–M5.

Effort. 6 weeks, comfortably parallelisable by inclusion form / contractor.

Exit test. A common benchmark driver produces a table of cluster sizes and wall-clock times for each of `{Natural, MeanValue, Baumann, Slope, TaylorModel-2, Bernstein}` × `{HC4, BoxNarrow, 3B, Mohc, ACID}` on the Himmelblau, Rastrigin-10, and COCONUT `ex2_1_1` / `ex7_1_4` problems. Slope and Taylor-2 cluster counts match the theoretical $O(1)$ prediction of `cluster-problem/remedies.md`.

### M7. Verification and exclusion regions (3 weeks)

Scope. Implement Schichl–Neumaier exclusion regions (`cluster-problem/remedies.md` §3, and `pdfs/schichl-neumaier-2005-exclusion-regions.pdf`) so that a verified box suppresses *every* overlapping candidate, not just the same-coordinate cluster. Also implement Miranda and Borsuk existence tests for the cases where Krawczyk uniqueness fails. Integrate both as `AbstractVerifier` implementations in the M5 driver.

Deliverables. In `IntervalRootFinding.jl`:
- `src/verification.jl` with `schichl_neumaier_exclusion(X, x_verified, ∇²f)` returning an exclusion box.
- `src/miranda.jl`, `src/borsuk.jl` for the alternative existence tests.
- `SchichlNeumaierExclusionRegion <: AbstractVerifier` hooks into the driver.

Dependencies. M2, M5.

Effort. 3 weeks.

Exit test. On a problem with dense minimisers (e.g. Rastrigin-2 over $[-5.12, 5.12]^2$ with 121 near-degenerate local minima), the cluster count after M7 is strictly smaller than after M5 alone, and each verified box is certified unique within its Schichl–Neumaier region.

## 5. Critical files

| Milestone | Files created or substantially modified |
|---|---|
| M1 | `IntervalOptimisation/src/mean_value.jl` (new), `.../src/enclosure.jl` (new), `.../src/cluster.jl` (new), `interval_optimization.jl` (thinned to a demo driver) |
| M2 | `IntervalRootFinding/src/operators.jl` (new), `.../src/preconditioners.jl` (new), `.../src/contract.jl` (new), `.../src/roots.jl` (refactored), `.../src/krawczyk.jl` + `newton.jl` + `newton1d.jl` (absorbed into `operators.jl`) |
| M3 | `Contractors/src/Contractors.jl` (new), `.../src/algebra.jl` (new), `.../src/fixpoint.jl` (new), `IntervalConstraintProgramming/src/contractor.jl` (rewritten on top of `Contractors`), `.../src/dag/compile.jl` (gains `compile(::SharedDAG)`) |
| M4 | `InclusionForms/src/InclusionForms.jl` (new), `.../src/mean_value.jl`, `.../src/baumann.jl`, `.../ext/InclusionFormsForwardDiffExt.jl` |
| M5 | `IntervalOptimisation/src/driver.jl` (new), `.../src/selectors.jl`, `.../src/splitting.jl`, `.../src/upper_bound.jl`, `.../src/verifiers.jl`, `.../src/presets.jl` |
| M6 | `InclusionForms/src/slopes.jl`, `.../src/bernstein.jl`, `AffineArithmetic/src/AffineArithmetic.jl` (new package), `IntervalConstraintProgramming/src/box_narrow.jl`, `.../src/shaving.jl`, `.../src/mohc.jl`, `.../src/acid.jl` |
| M7 | `IntervalRootFinding/src/verification.jl`, `.../src/miranda.jl`, `.../src/borsuk.jl`, `IntervalOptimisation/src/verifiers.jl` (extended) |

Cross-cutting: the `interval_optimization.jl` demo stays, but every milestone strips more inlined code out of it. By M7 it should be about 80 lines demonstrating seven configurations.

## 6. Testing and benchmark strategy

The wiki points at four benchmark families, and every one of them needs a machine-readable form in the repo.

**Directory layout.**

```
benchmarks/
  problems/
    himmelblau.jl         # the 2D f=0 four-minimum case from the demo
    rosenbrock.jl         # 2D and extended Rosenbrock at n=2,5,10,20,50
    rastrigin.jl          # highly multimodal, 2D and 10D
    griewank.jl           # 2D and 10D
    siam100.jl            # the ten SIAM 100-digit problems with published answers
    hansen_standard/      # the 40 test problems from Hansen 1992 app. C
    coconut/              # COCONUT library (subset; fetch via script)
  drivers/
    run.jl                # dispatches over Problem × Config, writes JSON
  results/
    baseline.json         # reference numbers from the current demo
    m1.json, m2.json, ... # per-milestone snapshots
  scripts/
    fetch_coconut.sh      # pulls the COCONUT test library
    verify_siam100.jl     # each answer with 100 correct digits via INTLAB-style verifier
```

**Metric per problem per config.** A JSON record with: iterations, processed boxes, pruned boxes, verified box count, cluster count, upper bound, width of reported enclosure, wall-clock time, Krawczyk contract/unique/noroot counts, HC4 applied count and mean shrink, peak memory. This is exactly the `stats` tuple already produced by `moore_skelboe_krawczyk`, extended.

**CI matrix.** One GitHub Actions job per package, running on Julia `1.10`, `1.11`, and `nightly`. For the benchmark package, a weekly scheduled run (not on PR; too expensive) that runs the full matrix and commits the JSON to a `benchmarks/results/` branch. PR runs only touch a tiny subset (Himmelblau, Rosenbrock 2D, Rastrigin 2D) with a 30-second timeout per configuration, as a smoke test.

**Comparison against INTLAB's `verifynlss`.** Not automatable (INTLAB is MATLAB), but a manual comparison sheet documented in `benchmarks/intlab_comparison.md` for a fixed set of nonlinear systems, updated at each major milestone.

## 7. Risks and mitigations

**Cluster problem regressions.** Every refactor that touches the inclusion form or the verification step risks blowing up the cluster count on the Himmelblau-style degenerate cases, because the interplay between the mean-value intersection and the Krawczyk uniqueness test is surprisingly tight (see the demo's `krawczyk_diam_cutoff` heuristic). Mitigation: the benchmark JSON schema includes the cluster count per config, and each milestone's exit test is "cluster count within 5% of baseline". Regressions fail CI, not code review.

**Numerical reproducibility across BLAS and across `IntervalRounding`.** The `configure_matmul` option and the Rump matrix-multiplication mode mean results can differ bit-for-bit between fast-mode and slow-mode on the same input. Mitigation: the benchmark driver explicitly pins `IntervalArithmetic.configure(; matmul=:slow, rounding=:correct)` on every CI run; a separate `matmul=:fast` run is informational only.

**API surface creep.** Introducing `AbstractInclusionForm`, `AbstractContractor`, `AbstractIntervalNewtonOperator`, `AbstractPreconditioner`, `AbstractBoxSelector`, `AbstractUpperBoundHeuristic`, `AbstractVerifier`, `AbstractSplittingRule` is seven new abstract types. That is a lot of vocabulary for users to learn. Mitigation: every solver entry point ships with a sensible default config (e.g. `minimise(f, X0)` with no third argument uses `moore_skelboe_config()`), so the user who does not care about the algebra does not see it. The abstractions are for power users and are documented in a single `docs/architecture.md` page that mirrors §3 of this plan.

**Breaking downstream packages.** `IntervalConstraintProgramming.jl` already has two internal implementations, and collapsing them in M3 will touch every ICP user. Mitigation: keep `src/contractor.jl`'s public surface (`Contractor(ex, vars)`, `Separator(...)`, `pave(X, S)`) bit-compatible; only the internals change. Bump ICP minor version, not major. If the DAG route cannot match the code-generation route on a specific benchmark within 2x, keep the code-generation route available via a `backend=:codegen` keyword.

**Maintainer bandwidth.** Seven milestones at a combined ~23 weeks of single-developer effort is ambitious. Mitigation: M1, M2, M4 are small, independent, and shippable on their own; they deliver most of the user-facing value. M3 is the expensive one and can be deferred if needed without blocking M5 (the driver can keep using the existing ICP public surface for one cycle). M6 and M7 are independent across their sub-bullets and can be prioritised by user demand.

**Julia world-age issues recurring.** The `invokelatest` comment in the demo is a direct symptom of the Symbolics/ReversePropagation code-generation approach. If the M3 consolidation does not fully eliminate runtime `@eval`, the problem will resurface in M5 (where the driver passes a user-built `Contractor` through a long dispatch chain). Mitigation: the M3 `compile` step must produce a concrete function type that the driver can inline; the DAG interpreter path is always available as a fallback if that fails.

## 8. Deprecations and migration notes

**Nothing is being deleted in this plan.** Every package currently registered stays registered. The deprecations are all internal.

- `IntervalConstraintProgramming.jl` ≥ next minor version: `src/contractor.jl` retains the public `Contractor(ex, vars)` constructor but the internals route through the new `Contractors.jl` algebra. No user-facing deprecation warning is necessary. Manifest pin for existing users: `IntervalConstraintProgramming = "< currentmajor+1"` until M3 ships.

- `IntervalRootFinding.jl` ≥ next minor version: the historic `Krawczyk()` / `Newton()` / `GaussSeidel()` struct types are retained as zero-argument constructors that expand to `KrawczykOperator(InverseMidpointPreconditioner())` etc. A `Base.depwarn` on the old constructors, with a three-version grace period, is polite but not strictly necessary.

- `IntervalOptimisation.jl` ≥ next major version: the public API grows a `minimise(f, X0, cfg)` method, and the legacy `minimise(f, X0; kw...)` keyword-argument form is retained but routed through the new driver with `kw...` translated into a `BranchAndBoundConfig`. This is strictly additive.

- New packages `Contractors.jl`, `InclusionForms.jl`, `AffineArithmetic.jl`. Registered in the Julia General registry; no user-visible breakage. `IntervalConstraintProgramming.jl` and `IntervalRootFinding.jl` take the new packages as direct dependencies.

**Version-bump summary.** M1 = `IntervalOptimisation` minor. M2 = `IntervalRootFinding` minor. M3 = `Contractors` 0.1.0, `IntervalConstraintProgramming` minor. M4 = `InclusionForms` 0.1.0, `IntervalOptimisation` minor. M5 = `IntervalOptimisation` major (the new config API). M6 = `InclusionForms` minor, `IntervalConstraintProgramming` minor, `AffineArithmetic` 0.1.0. M7 = `IntervalRootFinding` minor, `IntervalOptimisation` minor.

## Summary

The JuliaIntervals ecosystem already has, in the working demo and the existing packages, roughly 80% of what the wiki surveys. The plan is not "implement interval methods"; it is "refactor what exists around three abstractions (inclusion forms, contractors, interval-Newton operators), fill in the half-dozen missing algorithms from the wiki, and wire everything through one parameterised branch-and-bound driver." Seven milestones, ~23 developer-weeks, no destructive changes to existing APIs. The demo file `interval_optimization.jl` is the yardstick at every step: if a refactor breaks its output on Himmelblau, the refactor is wrong.
