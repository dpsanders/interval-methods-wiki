# Mean value form, Krawczyk operator, and Moore--Skelboe global optimization
# with IntervalArithmetic.jl.
#
# Contents
#   * mean_value_form / mean_value_form_naive
#       Mean value form of f : R^n -> R.  The fast version uses a single
#       ForwardDiff.Dual pass to compute the directional derivative
#       grad(f)(X) . (X - c) in one shot; the naive version builds the full
#       interval gradient with ForwardDiff.gradient and dots it with X - c.
#   * enclosure
#       natural extension intersected with the mean value form.
#   * moore_skelboe
#       Plain branch-and-bound with bisection on the widest coordinate.
#       Returns *all* surviving leaf boxes so the "cluster problem" can be
#       inspected directly.
#   * krawczyk_step / krawczyk_contract
#       Interval Newton-style Krawczyk operator on grad f = 0, producing
#       contraction, existence-of-root, and uniqueness certificates.
#   * moore_skelboe_krawczyk
#       Branch-and-bound enhanced with Krawczyk.  When Krawczyk proves that
#       a box contains a unique critical point the box is moved to a
#       verified list and *no longer bisected* -- this is what defeats the
#       cluster problem.
#   * cluster_boxes
#       Union-find over boxes (two boxes are "in the same cluster" iff they
#       overlap in every coordinate).

using IntervalArithmetic
using ForwardDiff
using ForwardDiff: Dual, Tag, value, partials
using DataStructures
using LinearAlgebra
using BenchmarkTools
using Printf

# =========================================================================
# Mean value forms
# =========================================================================

"""
    mean_value_form(f, X)

`f(c) + grad(f)(X) . (X - c)` computed by a single ForwardDiff.Dual pass.
Each coordinate's partial is seeded with `X[i] - c[i]`, so the chain rule
delivers the directional derivative directly -- no full gradient is ever
materialised, so the cost is roughly one interval evaluation of `f`.
"""
function mean_value_form(f, X::AbstractVector{<:Interval})
    c  = mid.(X)
    ci = interval.(c)
    fc = f(ci)
    d  = X .- ci

    T  = typeof(Tag(f, eltype(X)))
    dx = [Dual{T}(X[i], d[i]) for i in eachindex(X)]
    r  = f(dx)

    return fc + partials(r)[1]
end

"""
    mean_value_form_naive(f, X)

Same mean value form built by first materialising the full interval
gradient via `ForwardDiff.gradient` (chunked, O(n) extra work) and then
dotting it with `X - c`.
"""
function mean_value_form_naive(f, X::AbstractVector{<:Interval})
    c  = mid.(X)
    ci = interval.(c)
    fc = f(ci)
    g  = ForwardDiff.gradient(f, X)
    d  = X .- ci
    return fc + sum(g .* d)
end

"""
    enclosure(f, X)

Intersection of natural interval extension with the mean value form.
"""
enclosure(f, X::AbstractVector{<:Interval}) =
    intersect_interval(f(X), mean_value_form(f, X))

# =========================================================================
# Basic Moore--Skelboe (returns all leaves so we can study clustering)
# =========================================================================

struct BoxEntry{N}
    lb::Float64
    box::Vector{Interval{Float64}}
end

"""
    moore_skelboe(f, X0; tol, maxiter)

Branch-and-bound minimisation of `f : R^n -> R` over `X0` using the
mean-value-intersected-with-natural-extension lower bound and bisection
of the widest coordinate.  Returns `(leaves, fub, stats)` where `leaves`
is every box with width below `tol` that was not pruned.  No Krawczyk,
so clustering near minimisers is retained -- this is the version that
exhibits the cluster problem.
"""
function moore_skelboe(f, X0::AbstractVector{<:Interval};
                       tol::Float64 = 1e-6, maxiter::Int = 500_000)
    n   = length(X0)
    lb0 = inf(enclosure(f, X0))
    heap = BinaryHeap(Base.By(e -> e.lb), [BoxEntry{n}(lb0, collect(X0))])

    fub = sup(f(interval.(mid.(X0))))
    leaves   = Tuple{Vector{Interval{Float64}}, Interval{Float64}}[]
    iters    = 0
    processed = 0
    pruned    = 0

    while !isempty(heap) && iters < maxiter
        iters += 1
        e = pop!(heap)
        lb, X = e.lb, e.box
        if lb > fub
            pruned += 1
            continue
        end
        if maximum(diam.(X)) < tol
            push!(leaves, (X, enclosure(f, X)))
            continue
        end

        i  = argmax(diam.(X))
        mi = mid(X[i])
        X1 = copy(X); X1[i] = interval(inf(X[i]), mi)
        X2 = copy(X); X2[i] = interval(mi, sup(X[i]))
        for Xn in (X1, X2)
            processed += 1
            fXn = enclosure(f, Xn)
            lbn = inf(fXn)
            fc  = sup(f(interval.(mid.(Xn))))
            fc < fub && (fub = fc)
            if lbn <= fub
                push!(heap, BoxEntry{n}(lbn, Xn))
            else
                pruned += 1
            end
        end
    end
    while !isempty(heap)
        e = pop!(heap)
        e.lb <= fub && push!(leaves, (e.box, enclosure(f, e.box)))
    end
    stats = (iterations = iters, processed = processed, pruned = pruned,
             upper = fub, leaves = length(leaves))
    return leaves, fub, stats
end

# =========================================================================
# Krawczyk operator on grad f = 0
# =========================================================================

"""
    krawczyk_step(f, X)

One Krawczyk step applied to `grad f = 0` on box `X`.

Returns `(Xnew, status)` with
* `:no_zero`     -- `K(X) ∩ X = empty`, so `grad f` has no zero in `X`.
* `:unique`      -- `K(X) ⊂ interior(X)`, proving a unique zero in `X`.
* `:contracted`  -- `K(X) ∩ X` is a strict sub-box of `X` but not strictly inside.
* `:singular`    -- midpoint Hessian was singular; no progress.
"""
function krawczyk_step(f, X::AbstractVector{<:Interval})
    n  = length(X)
    c  = mid.(X); ci = interval.(c)
    gc = ForwardDiff.gradient(f, ci)
    H  = ForwardDiff.hessian(f, X)
    Hm = mid.(H)
    local C
    try
        C = inv(Hm)
    catch
        return X, :singular
    end

    d    = X .- ci
    Ieye = Matrix{Float64}(LinearAlgebra.I, n, n)
    Km   = ci .- C * gc .+ (Ieye .- C * H) * d

    Xnew = [intersect_interval(X[i], Km[i]) for i in 1:n]
    if any(isempty_interval, Xnew)
        return Xnew, :no_zero
    end
    strict = all(i -> inf(Km[i]) > inf(X[i]) && sup(Km[i]) < sup(X[i]), 1:n)
    return Xnew, strict ? :unique : :contracted
end

"""
    inflate(X, eps; absmin=0.0)

Epsilon-inflation: widen each component of `X` by a relative amount `eps`
together with an absolute floor `absmin`.  The absolute floor matters
when the box has been contracted to near-machine-precision with a zero
on its boundary -- pure relative inflation cannot then push the
boundary far enough away for Krawczyk's strict-inclusion test to pass.
"""
function inflate(X::AbstractVector{<:Interval}, eps::Float64; absmin::Float64 = 0.0)
    [let m = mid(X[i]), r = radius(X[i]),
         pad = max(r * (1 + eps), r + absmin)
         interval(m - pad, m + pad)
     end for i in eachindex(X)]
end

"""
    krawczyk_contract(f, X; maxit=30, tol=1e-14)

Iterate Krawczyk until width stagnates, width < tol, or the box is
proven to contain no zero.  After the main loop, if uniqueness hasn't
been certified and the box has converged, try an epsilon-inflation
step: if `K(inflated(X)) ⊂ interior(inflated(X))`, the original `X`
is proven to contain a unique zero of `grad f`.

Returns `(X, status, unique_proven::Bool)`.
"""
function krawczyk_contract(f, X::AbstractVector{<:Interval};
                           maxit::Int = 30, tol::Float64 = 1e-14)
    unique_proven = false
    prev = maximum(diam.(X))
    for _ in 1:maxit
        Xnew, st = krawczyk_step(f, X)
        if st == :no_zero
            return Xnew, :no_zero, false
        end
        if st == :singular
            return X, :singular, unique_proven
        end
        st == :unique && (unique_proven = true)
        X = Xnew
        w = maximum(diam.(X))
        (w < tol || prev - w <= 1e-15) && break
        prev = w
    end

    # Epsilon-inflation fallback to certify uniqueness on tight boxes,
    # including those pinched against the domain boundary by bisection
    # (absolute floor pushes a coordinate's edge off a boundary-seated zero).
    if !unique_proven
        for (eps, absmin) in ((1e-3, 0.0), (1e-2, 0.0), (1e-1, 0.0),
                               (1e-1, 1e-12), (1.0, 1e-10), (1.0, 1e-8))
            Xi = inflate(X, eps; absmin = absmin)
            _, st2 = krawczyk_step(f, Xi)
            if st2 == :unique
                unique_proven = true
                break
            end
        end
    end

    return X, unique_proven ? :unique : :contracted, unique_proven
end

# =========================================================================
# Moore--Skelboe with Krawczyk
# =========================================================================

"""
    moore_skelboe_krawczyk(f, X0; tol, maxiter)

Branch-and-bound with the Krawczyk operator applied to `grad f = 0`
before any bisection.  The invariant used to defeat the cluster problem
is: *once Krawczyk certifies that a box holds a unique critical point,
contract it with repeated Krawczyk steps and never bisect it again.*

Returns `(verified_global, all_verified, unverified, stats)`.

`verified_global` is the subset of `all_verified` whose f-enclosure is
consistent with the global minimum within tolerance.  A box is considered
a verified minimiser when Krawczyk proves uniqueness *and* the midpoint
Hessian is positive definite.  (Positive-definiteness here is tested on
the midpoint Hessian, which is rigorous only at the verified point -- a
fully interval-rigorous PD test would add a second verification step.)
"""
function moore_skelboe_krawczyk(f, X0::AbstractVector{<:Interval};
                                tol::Float64 = 1e-6, maxiter::Int = 500_000,
                                progress_every::Int = 0,
                                krawczyk_diam_cutoff::Float64 = 0.25,
                                contractor = nothing)
    # `krawczyk_diam_cutoff` skips the Krawczyk step (and its expensive interval
    # Hessian) on boxes whose widest coordinate exceeds this value -- on wide
    # boxes the operator almost never contracts and almost never proves
    # uniqueness, so the Hessian compute is usually wasted.  Bisection alone
    # narrows the box until it re-enters Krawczyk's regime.
    n   = length(X0)
    lb0 = inf(enclosure(f, X0))
    heap = BinaryHeap(Base.By(e -> e.lb), [BoxEntry{n}(lb0, collect(X0))])
    fub = sup(f(interval.(mid.(X0))))

    verified   = Tuple{Vector{Interval{Float64}}, Interval{Float64}}[]
    unverified = Tuple{Vector{Interval{Float64}}, Interval{Float64}}[]

    iters = 0; kraw_contracts = 0; kraw_uniques = 0
    kraw_noroot = 0; kraw_skipped = 0; bisections = 0; pruned = 0
    hc4_applied = 0; hc4_empty = 0; hc4_total_rel_shrink = 0.0
    t0 = time_ns()

    while !isempty(heap) && iters < maxiter
        iters += 1
        if progress_every > 0 && iters % progress_every == 0
            elapsed = (time_ns() - t0) / 1e9
            @printf "    [%6.1fs] iter=%d  queue=%d  fub=%+.6e  verified=%d  kraw_unique=%d\n" elapsed iters length(heap) fub length(verified) kraw_uniques
            flush(stdout)
        end
        e = pop!(heap)
        lb, X = e.lb, e.box
        if lb > fub
            pruned += 1
            continue
        end

        # Optional HC4 pass (IntervalConstraintProgramming): contract `X` using
        # the constraint f(x) ≤ fub.  On polynomial objectives this routinely
        # pays for itself; on functions with steep rational terms (e.g. LJ
        # with 1/u^6) the natural extension is too loose for it to do much.
        if contractor !== nothing
            Xc = collect(contractor(X, interval(-Inf, fub)))
            if any(isempty_interval, Xc)
                hc4_empty += 1
                pruned += 1
                continue
            end
            before = sum(diam.(X))
            after  = sum(diam.(Xc))
            if before > 0
                hc4_total_rel_shrink += max(0.0, (before - after) / before)
            end
            hc4_applied += 1
            X = Xc
        end

        # Skip Krawczyk on wide boxes -- the Hessian compute rarely pays off
        # until bisection has narrowed the box into Krawczyk's contraction regime.
        if maximum(diam.(X)) > krawczyk_diam_cutoff
            kraw_skipped += 1
            Xk   = X
            uniq = false
        else
            Xk, st, uniq = krawczyk_contract(f, X)
            if st == :no_zero
                kraw_noroot += 1
                continue
            end
            kraw_contracts += 1
        end

        if uniq
            kraw_uniques += 1
            fXk = enclosure(f, Xk)
            fc  = sup(f(interval.(mid.(Xk))))
            fc < fub && (fub = fc)
            H   = ForwardDiff.hessian(f, Xk)
            ispd = try isposdef(Symmetric(mid.(H))) catch; false end
            if ispd && inf(fXk) <= fub
                push!(verified, (Xk, fXk))
            end
            continue   # never bisect a verified box
        end

        if maximum(diam.(Xk)) < tol
            push!(unverified, (Xk, enclosure(f, Xk)))
            continue
        end

        # Prune with refreshed enclosure on the contracted box
        fXk = enclosure(f, Xk)
        lbk = inf(fXk)
        fc  = sup(f(interval.(mid.(Xk))))
        fc < fub && (fub = fc)
        if lbk > fub
            pruned += 1
            continue
        end

        # Bisect widest coordinate of contracted Xk
        i  = argmax(diam.(Xk))
        mi = mid(Xk[i])
        X1 = copy(Xk); X1[i] = interval(inf(Xk[i]), mi)
        X2 = copy(Xk); X2[i] = interval(mi, sup(Xk[i]))
        for Xn in (X1, X2)
            bisections += 1
            fXn = enclosure(f, Xn)
            lbn = inf(fXn)
            fcn = sup(f(interval.(mid.(Xn))))
            fcn < fub && (fub = fcn)
            if lbn <= fub
                push!(heap, BoxEntry{n}(lbn, Xn))
            else
                pruned += 1
            end
        end
    end

    # Filter verified down to candidates consistent with the global minimum
    slack = 10eps() * max(1.0, abs(fub)) + tol
    global_verified = filter(e -> inf(e[2]) <= fub + slack, verified)

    stats = (iterations = iters, bisections = bisections, pruned = pruned,
             kraw_contracts = kraw_contracts, kraw_uniques = kraw_uniques,
             kraw_noroot = kraw_noroot, kraw_skipped = kraw_skipped,
             hc4_applied = hc4_applied, hc4_empty = hc4_empty,
             hc4_mean_rel_shrink = hc4_applied > 0 ? hc4_total_rel_shrink / hc4_applied : 0.0,
             upper = fub,
             verified = length(verified),
             global_verified = length(global_verified),
             unverified = length(unverified))

    return global_verified, verified, unverified, stats
end

# =========================================================================
# Cluster analysis
# =========================================================================

"""
    cluster_boxes(boxes)

Union-find over a vector of boxes.  Two boxes are in the same cluster
iff they overlap in every coordinate.  Returns a vector of index lists,
one per cluster.
"""
function cluster_boxes(boxes::Vector{<:AbstractVector{<:Interval}})
    n = length(boxes)
    parent = collect(1:n)
    function find(i)
        while parent[i] != i
            parent[i] = parent[parent[i]]
            i = parent[i]
        end
        return i
    end
    for i in 1:n, j in (i+1):n
        overlap = all(k -> !isempty_interval(intersect_interval(boxes[i][k], boxes[j][k])), eachindex(boxes[i]))
        if overlap
            ri, rj = find(i), find(j)
            ri != rj && (parent[ri] = rj)
        end
    end
    groups = Dict{Int, Vector{Int}}()
    for i in 1:n
        r = find(i)
        push!(get!(groups, r, Int[]), i)
    end
    return collect(values(groups))
end

"Hull (coordinate-wise min/max) of a list of boxes."
function hull_of(boxes::Vector{<:AbstractVector{<:Interval}})
    n = length(first(boxes))
    [interval(minimum(inf(b[i]) for b in boxes),
              maximum(sup(b[i]) for b in boxes)) for i in 1:n]
end

# =========================================================================
# Standard test functions
# =========================================================================

# Note: `@exact` would drop the "_NG" decoration from computed enclosures,
# but it breaks `ForwardDiff.hessian` on interval boxes that straddle zero
# (the internal `iszero` check becomes an ambiguous interval comparison).
# The NG decoration is cosmetic; correctness of bounds is unaffected.
rosen(x)  = (x[1] - 1)^2 + 100 * (x[2] - x[1]^2)^2
himmel(x) = (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
extended_rosen(x) = sum((x[i] - 1)^2 + 100 * (x[i+1] - x[i]^2)^2 for i in 1:length(x)-1)

# =========================================================================
# Demo
# =========================================================================

function run_benchmarks()
    println("=" ^ 72)
    println("Mean value form: fast (single Dual pass) vs naive (full gradient)")
    println("=" ^ 72)
    for n in (2, 5, 10, 20, 50)
        f = extended_rosen
        Xn = [interval(-1.5, 1.5) for _ in 1:n]
        # sanity: identical enclosures
        @assert isequal_interval(mean_value_form(f, Xn), mean_value_form_naive(f, Xn))
        t_fast  = @belapsed mean_value_form($f, $Xn)       samples=200 evals=1
        t_naive = @belapsed mean_value_form_naive($f, $Xn) samples=200 evals=1
        @printf "n = %3d   fast = %8.2f us   naive = %8.2f us   speedup = %5.2fx\n" n (t_fast*1e6) (t_naive*1e6) (t_naive / t_fast)
    end
end

function run_cluster_demo(; tol = 1e-6)
    println()
    println("=" ^ 72)
    println("Cluster problem: 2-D Himmelblau, four global minima, f*=0")
    println("=" ^ 72)

    X0 = [interval(-5.0, 5.0), interval(-5.0, 5.0)]

    # Plain Moore--Skelboe
    t_plain = @elapsed leaves, fub_p, sp = moore_skelboe(himmel, X0; tol = tol)
    plain_boxes = [b for (b, _) in leaves]
    clusters_plain = cluster_boxes(plain_boxes)
    @printf "plain M--S: %d iterations, %d leaf boxes, %d clusters, %.3fs\n" sp.iterations sp.leaves length(clusters_plain) t_plain
    @printf "  cluster sizes (boxes per minimiser): %s\n" string(sort(length.(clusters_plain); rev=true))
    for (k, cl) in enumerate(sort(clusters_plain, by = c -> -length(c)))
        h = hull_of([plain_boxes[i] for i in cl])
        @printf "   cluster %d (%3d boxes): hull = %s\n" k length(cl) string(h)
    end

    # Moore--Skelboe + Krawczyk
    t_kraw = @elapsed gv, allv, unv, sk =
        moore_skelboe_krawczyk(himmel, X0; tol = tol)
    verified_boxes = [b for (b, _) in gv]
    clusters_kraw = cluster_boxes(verified_boxes)
    @printf "\nM--S + Krawczyk: %d iterations, %d verified global, %d unverified, %.3fs\n" sk.iterations sk.global_verified sk.unverified t_kraw
    @printf "  Krawczyk: %d contracts, %d uniqueness certificates, %d no-root excludes\n" sk.kraw_contracts sk.kraw_uniques sk.kraw_noroot
    @printf "  cluster sizes per minimiser: %s\n" string(sort(length.(clusters_kraw); rev=true))
    for (k, (b, fb)) in enumerate(sort(gv, by = e -> mid(e[1][1])))
        @printf "   min %d: x ∈ (%s, %s)    f ∈ %s    width ≈ %.2e\n" k string(b[1]) string(b[2]) string(fb) maximum(diam.(b))
    end

    @printf "\nCluster reduction: %d  ->  %d boxes  (%.1fx fewer)\n" sp.leaves sk.global_verified (sp.leaves / max(1, sk.global_verified))
end

function run_rosenbrock_demo(; tol = 1e-8)
    println()
    println("=" ^ 72)
    println("2-D Rosenbrock (unique global min at (1,1), f*=0)")
    println("=" ^ 72)
    X0 = [interval(-2.0, 2.0), interval(-2.0, 3.0)]
    t_plain = @elapsed leaves, fub_p, sp = moore_skelboe(rosen, X0; tol = tol)
    plain_boxes = [b for (b, _) in leaves]
    cp = cluster_boxes(plain_boxes)
    @printf "plain M--S: %d iterations, %d leaf boxes, %d clusters, %.3fs\n" sp.iterations sp.leaves length(cp) t_plain
    t_kraw = @elapsed gv, _, _, sk = moore_skelboe_krawczyk(rosen, X0; tol = tol)
    verified_boxes = [b for (b, _) in gv]
    cg = cluster_boxes(verified_boxes)
    @printf "M--S+Krawczyk: %d iterations, %d verified boxes  =>  %d distinct minima, %.3fs\n" sk.iterations sk.global_verified length(cg) t_kraw
    for cl in cg
        h = hull_of([verified_boxes[i] for i in cl])
        @printf "  distinct min (%d verified box(es)): x ∈ (%s, %s)\n" length(cl) string(h[1]) string(h[2])
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_benchmarks()
    run_cluster_demo()
    run_rosenbrock_demo()
end
