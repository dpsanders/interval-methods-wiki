# Moore–Skelboe branch-and-bound

## Informal overview

Moore–Skelboe is the oldest interval algorithm for unconstrained global
minimisation of a continuous function $f : \mathbb{R}^n \to \mathbb{R}$
over an initial box $\mathbf{X}_0$ [1, 2]. It is a priority-queue
branch-and-bound. Every live box $\mathbf{X}$ carries the lower bound
$\underline{F}(\mathbf{X}) = \inf F(\mathbf{X})$, where $F$ is any
inclusion function for $f$ (natural extension, mean-value form, Taylor
model, ...). At each step, pop the box with the smallest
$\underline{F}$ — that is the only box that can still contain the
global minimiser — split it along one coordinate, evaluate $F$ on each
child, and push the children back on the queue. A running upper bound
$\overline{f}$ is maintained by evaluating $f$ at a point inside every
processed box (typically the midpoint); any box whose lower bound
exceeds $\overline{f}$ is pruned. Termination is by width-tolerance on
the leading box or by stagnation of $\overline{f}$. With no
accelerators, the method is rigorous but slow: on functions with
multiple minima of equal value, it produces a *cluster* of
$O(\varepsilon^{-k})$ boxes around each minimiser, which is
the cluster problem [6, 7]. Every more sophisticated interval global
optimiser (Hansen, Kearfott, IBEX, GlobSol) is this algorithm plus
accelerators [3, 4, 5, 8].

## Detailed treatment

### Data structures

The algorithm maintains a priority queue $L$ of pairs
$(\underline{F}, \mathbf{X})$ keyed by $\underline{F}$, plus a scalar
$\overline{f}$ (best known upper bound on $f^* = \inf_{\mathbf{x} \in
\mathbf{X}_0} f(\mathbf{x})$). Optionally a second list of *finalised*
boxes whose width is below the working tolerance. See `moore_skelboe`
in
`/Users/davidsanders/Dropbox/code/intervals/interval_optimization.jl`
for a reference implementation using `DataStructures.BinaryHeap`.

### Core loop

```
push (inf F(X0), X0) onto L
fub <- sup f(mid X0)
while L nonempty:
    (lb, X) <- pop_min(L)
    if lb > fub:            break        # Skelboe's stopping rule
    if width(X) < tol:      record X as a final leaf and continue
    split X on a coordinate i -> (X_1, X_2)
    for Y in (X_1, X_2):
        lb_Y <- inf F(Y)
        fc_Y <- sup f(mid Y)
        fub  <- min(fub, fc_Y)
        if lb_Y <= fub:
            push (lb_Y, Y) onto L
```

The "pop the minimum lower bound" rule is the one Skelboe (1974) [1]
advocated for univariate rational $f$. Moore's 1976 generalisation
[2] keeps the same queue order but uses $f$ on a general
$\mathbb{R}^n$ box; the monotone update of $\overline{f}$ and the
$\underline{F} > \overline{f}$ pruning test are Moore's additions.

### Correctness

Because $F$ is an inclusion function, $f(\mathbf{X}) \subseteq
F(\mathbf{X})$, hence $f^* \geq \inf F(\mathbf{X})$ for every live
$\mathbf{X}$ at any point during the run. On termination either $L$
is empty (every candidate pruned) or the leading box $\mathbf{X}$ has
$\inf F(\mathbf{X}) \geq \overline{f} - \text{tol}$ and
$\sup f(\mathrm{mid} \mathbf{X}) \leq \overline{f}$, so
$f^* \in [\overline{f} - \text{tol}, \overline{f}]$. Any enclosure of
$f^*$ returned is rigorous provided the inclusion $F$ and the midpoint
evaluation are computed with outward-rounded interval arithmetic [9].

### Box selection

In the priority-queue form, "best lower bound first" is *forced* by the
heap. Alternatives such as oldest-first (breadth-first; a FIFO) or
largest-width-first are surveyed in Csendes–Pintér (1993) [10] and
Ratz–Csendes (1995) [11]. See the companion pages
[`box-selection.md`](box-selection.md) and
`../cluster-problem/overview.md` for how this choice affects the
number of boxes generated.

### Subdivision direction

Moore's original rule is "split the coordinate with largest
$\mathrm{diam}(\mathbf{X}_i)$" [2]. Alternatives — most notably
Rule C of Ratz (1992) [12], which splits the coordinate maximising
$\mathrm{diam}(G_i(\mathbf{X})) \cdot \mathrm{diam}(\mathbf{X}_i)$
— are covered in [`box-selection.md`](box-selection.md).

### Inclusion function quality

Moore–Skelboe is a *framework*, not a specific algorithm. The inclusion
function $F$ determines the convergence order:

- Natural extension: linear (order 1) in $\mathrm{diam}(\mathbf{X})$
  for most $f$, but dominated by dependency on expressions with
  repeated variables [9].
- Mean-value form: quadratic (order 2) about the midpoint for $C^1$
  functions [9, 13].
- Taylor model of order $k$: order $k + 1$ [14].

See `../inclusion-forms/natural-extension.md` and
`../inclusion-forms/mean-value-form.md`.

### Termination and stopping criteria

Three rules are common [4]:

1. Width tolerance: stop when $\mathrm{diam}(\mathbf{X}) <
   \varepsilon_X$ for every live box.
2. Function tolerance: stop when $\overline{f} - \min_{\mathbf{X} \in
   L} \underline{F}(\mathbf{X}) < \varepsilon_f$.
3. Iteration/time budget: a safety valve.

Hansen (1992) [4] recommends combining (1) and (2) with a small
absolute floor on $\varepsilon_f$ to prevent thrashing near a minimiser
where $F(\mathbf{X})$ is sharp but $\overline{f}$ equals
$\underline{F}$ to machine precision.

### Complexity and the cluster problem

In the worst case Moore–Skelboe explores
$O(\varepsilon^{-n})$ boxes in $n$-dimensional space, simply
because that is how many boxes of diameter $\varepsilon$ fit in
$\mathbf{X}_0$. Pruning via $\overline{f}$ helps only if $f$ has a
unique minimum and the inclusion order of $F$ exceeds 1.

The *cluster problem* [6, 7, 8]: near every global minimiser the
inclusion $F(\mathbf{X})$ cannot separate $f^*$ from
$\inf F(\mathbf{X})$ any better than the excess width of $F$. For a
natural extension (linear convergence) this means every box within
$O(\varepsilon^{1/2})$ of the minimiser survives; the number
of such boxes scales as $O(\varepsilon^{-n/2})$. A
mean-value form (quadratic convergence) cuts this to
$O(1)$ boxes per minimiser — i.e. a small cluster that does
not blow up [8]. Higher-order forms (Taylor models, slopes) or
verification steps (interval Newton / Krawczyk on $\nabla f = 0$)
collapse the cluster to a single box per minimiser [5, 8]. See
`../cluster-problem/theory.md` for the precise statements and the book
sections in Hansen (1992, ch. 12) [4] and Kearfott (1996, ch. 5) [5].

### Relation to subsequent algorithms

Moore–Skelboe is the *skeleton* every later interval optimiser shares.
The accelerators layered on top are:

- **Monotonicity test** — if $0 \notin (\nabla f(\mathbf{X}))_i$ for
  some $i$, the minimum on $\mathbf{X}$ lies on a face [3]; see
  `monotonicity-test.md`.
- **Non-convexity / concavity test** — if the Hessian is not
  positive-semidefinite-compatible on $\mathbf{X}$, no interior
  minimum [3]; see `concavity-test.md`.
- **Interval Newton / Krawczyk on $\nabla f = 0$** — to find and
  verify critical points [4, 5]; see `../interval-newton/krawczyk.md`.
- **Upper-bound improvement** — a local optimiser started from
  $\mathrm{mid} \mathbf{X}$ to sharpen $\overline{f}$; see
  `upper-bound-heuristics.md`.
- **Constraint propagation** — narrowing $\mathbf{X}$ by evaluating
  first-order KKT or feasibility conditions [8]; see
  `../contractors/`.

Hansen's algorithm (`hansen.md`) and Kearfott's GlobSol
(`kearfott-globsol.md`) are the two canonical "full" instantiations
[4, 5, 15].

### Pseudocode summary (Moore, 1976)

```
input:  f, X0, tol
L  <- { (inf F(X0), X0) }
fub <- f(mid X0).sup
while L nonempty:
    (lb, X) <- extract_min L
    if fub - lb < tol: return [lb, fub]
    (X1, X2) <- bisect X on widest coordinate
    for Y in (X1, X2):
        lbY <- inf F(Y)
        fub <- min(fub, sup f(mid Y))
        if lbY <= fub: insert (lbY, Y) into L
return [extract_min L . lb, fub]
```

## References

1. **Skelboe, S. (1974)**. "Computation of rational interval
   functions." *BIT Numerical Mathematics* **14**(1), 87–95.
   Introduces the priority-queue form for univariate rational $f$.
   DOI: https://doi.org/10.1007/BF01933121

2. **Moore, R. E. (1976)**. "On computing the range of values of a
   rational function of $n$ variables over a bounded region."
   *Computing* **16**, 1–15.
   DOI: https://doi.org/10.1007/BF02241980
   Generalises Skelboe to $\mathbb{R}^n$, adds midpoint upper-bound
   pruning.

3. **Hansen, E. R. (1980)**. "Global optimization using interval
   analysis — the multi-dimensional case." *Numerische Mathematik*
   **34**, 247–270. First extension with monotonicity and concavity
   tests.
   DOI: https://doi.org/10.1007/BF01396702

4. **Hansen, E. R., and Walster, G. W. (2003/2004)**. *Global
   Optimization Using Interval Analysis*, 2nd ed. Marcel Dekker.
   Chapter 12 is the definitive exposition of Moore–Skelboe with all
   Hansen-era accelerators. ISBN 978-0-8247-4059-7.

5. **Kearfott, R. B. (1996)**. *Rigorous Global Search: Continuous
   Problems*. Kluwer Academic Publishers. Chapter 5 treats
   unconstrained Moore–Skelboe with Newton-style acceleration; the
   GlobSol architecture is in later chapters.
   DOI: https://doi.org/10.1007/978-1-4757-2495-0

6. **Du, K., and Kearfott, R. B. (1994)**. "The cluster problem in
   multivariate global optimization." *Journal of Global Optimization*
   **5**(3), 253–265. DOI: https://doi.org/10.1007/BF01096455
   Local PDF: `https://interval.louisiana.edu/preprints/multcluster.pdf`.

7. **Kearfott, R. B., and Du, K. (1994)**. "The cluster problem in
   global optimization: the univariate case." *Computing Supplementum*
   **9**, 117–127. [[preprint]](https://interval.louisiana.edu/preprints/multcluster.pdf)

8. **Neumaier, A. (2004)**. "Complete search in continuous global
   optimization and constraint satisfaction." *Acta Numerica* **13**,
   271–369. Survey that places Moore–Skelboe in context with spatial
   branch-and-bound and DC methods; §15 on the cluster problem.
   DOI: https://doi.org/10.1017/S0962492904000194
   Local PDF: `http://arnold-neumaier.at/ms/glopt03.pdf`.

9. **Moore, R. E. (1979)**. *Methods and Applications of Interval
   Analysis*. SIAM Studies in Applied Mathematics.
   Book-length treatment; chapter 6 covers branch-and-bound.
   DOI: https://doi.org/10.1137/1.9781611970906

10. **Csendes, T., and Pintér, J. (1993)**. "The impact of accelerating
    tools on the interval subdivision algorithm for global
    optimization." *European Journal of Operational Research*
    **65**(3), 314–320.
    DOI: https://doi.org/10.1016/0377-2217(93)90071-T

11. **Ratz, D., and Csendes, T. (1995)**. "On the selection of
    subdivision directions in interval branch-and-bound methods for
    global optimization." *Journal of Global Optimization* **7**(2),
    183–207. DOI: https://doi.org/10.1007/BF01097060

12. **Ratz, D. (1992)**. *Automatische Ergebnisverifikation bei
    globalen Optimierungsproblemen*. PhD thesis, Universität
    Karlsruhe. Rule C (smear-based subdivision) in full generality.

13. **Ratschek, H., and Rokne, J. (1988)**. *New Computer Methods for
    Global Optimization*. Ellis Horwood / Wiley. Earliest
    textbook-level treatment; chapters 3–5 analyse Moore–Skelboe
    convergence.

14. **Makino, K., and Berz, M. (2003)**. "Taylor models and other
    validated functional inclusion methods." *International Journal of
    Pure and Applied Mathematics* **4**(4), 379–456.

15. **Kearfott, R. B. (2009)**. "GlobSol user guide." Technical
    report, University of Louisiana at Lafayette.
    Local PDF: `https://interval.louisiana.edu/preprints/GlobSol-user-guide-preprint.pdf`.
