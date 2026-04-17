# Hansen's algorithm

## Informal overview

Eldon Hansen's algorithm (1980 [1], revised through the Hansen–Walster
2003 book [2]) is the first "full" interval global optimiser and still
the canonical one for unconstrained problems. It is Moore–Skelboe
[3, 4] plus a stacked set of accelerators applied to every box before
bisection. The accelerators are, in order: (1) an interval evaluation
of $f$ with mean-value lower bound for pruning; (2) a monotonicity
test — if the interval gradient $\nabla F(\mathbf{X})$ has a component
that does not contain zero, the minimiser is on the corresponding face
and the interior is discarded [1]; (3) a non-convexity test — if the
interval Hessian $H(\mathbf{X})$ fails a positive-semidefinite check,
no interior local minimum can be in $\mathbf{X}$ and the box is either
reduced or split [1]; (4) an interval Newton (or Krawczyk, or
Hansen–Sengupta [5]) step applied to $\nabla f = 0$ to narrow, prove
uniqueness, or eliminate; (5) a local line-search or BFGS pass from
$\operatorname{mid} \mathbf{X}$ to sharpen the upper bound
$\overline{f}$. Boxes that survive all five are bisected and pushed
back on the queue. The effect is that most boxes are eliminated
without bisection, so the cluster problem is defeated and run-times
come within small constants of local optimisers on smooth problems
[6, 7].

## Detailed treatment

### Notation

- $f : \mathbb{R}^n \to \mathbb{R}$, twice continuously differentiable,
  with inclusion functions $F$, $\mathbf{G} = \nabla F$ (an
  $n$-vector of inclusions), and $H$ (an $n \times n$ interval matrix
  enclosing the Hessian $\nabla^2 f$).
- $\mathbf{X}$ is the current box, $\mathbf{c} = \operatorname{mid}
  \mathbf{X}$, $\overline{f}$ the running upper bound on $f^* =
  \inf_{\mathbf{x} \in \mathbf{X}_0} f(\mathbf{x})$.
- All arithmetic is outward-rounded interval arithmetic [8].

### The per-box pipeline

Hansen (1992, §9.1; Hansen–Walster 2003, §12.4) [2] processes each
popped box through the following steps in order. Each step either
discards the box, shrinks it, or passes it on.

**Step 1 — lower bound pruning.**
Compute $F(\mathbf{X})$ (natural extension intersected with mean-value
form). If $\inf F(\mathbf{X}) > \overline{f}$, discard. Otherwise keep
$\underline{F} = \inf F(\mathbf{X})$.

**Step 2 — midpoint sampling (upper bound).**
Compute $\sup f(\operatorname{mid} \mathbf{X})$ with outward-rounded
arithmetic; update $\overline{f} \leftarrow \min(\overline{f}, \sup
f(\operatorname{mid} \mathbf{X}))$. See `upper-bound-heuristics.md`.

**Step 3 — monotonicity test.**
Evaluate the interval gradient $\mathbf{G}(\mathbf{X})$. For each $i$:

- If $\inf G_i(\mathbf{X}) > 0$, $f$ is strictly increasing in $x_i$
  on $\mathbf{X}$, so the minimiser satisfies $x_i = \inf X_i$:
  contract $X_i$ to a point.
- If $\sup G_i(\mathbf{X}) < 0$, similarly contract $X_i$ to its
  upper endpoint.

If the box contains a boundary face of $\mathbf{X}_0$, the pointed
coordinate belongs to that face; the search continues on the face.
Otherwise no interior stationary point can be in $\mathbf{X}$, so the
box is eliminated. See `monotonicity-test.md` for the boundary
bookkeeping.

**Step 4 — non-convexity / concavity test.**
Compute $H(\mathbf{X})$. Two usable tests [1, 2]:

- *Diagonal test* (cheap): if $\sup H_{ii}(\mathbf{X}) < 0$ for any
  $i$, $f$ is concave in $x_i$ on $\mathbf{X}$, so no interior
  minimum; box can be replaced by its two faces in $x_i$.
- *Gerschgorin-type* or *symmetric enclosure* test: if
  $H(\mathbf{X})$ cannot be positive semidefinite (there is no PSD
  matrix in $H(\mathbf{X})$), no interior minimum.

See `concavity-test.md`.

**Step 5 — interval Newton / Krawczyk on $\nabla f = 0$.**
Apply one step of a preconditioned interval Newton — Hansen (1992)
uses Hansen–Sengupta [5] — to the nonlinear system
$\nabla f(\mathbf{x}) = 0$ on $\mathbf{X}$:

$$
N(\mathbf{X}) = \mathbf{c} - C \, \nabla f(\mathbf{c}) + (I - C \, H(\mathbf{X}))(\mathbf{X} - \mathbf{c}),
\qquad \mathbf{X}' = \mathbf{X} \cap N(\mathbf{X}).
$$

Possible outcomes:

- $\mathbf{X}' = \varnothing$: no stationary point in $\mathbf{X}$;
  discard.
- $N(\mathbf{X})$ strictly inside $\mathbf{X}$: a unique stationary
  point exists in $\mathbf{X}$ [8, 9]. Combined with step 4's PSD test
  on $H(\mathbf{X}')$ this certifies a *unique local minimum*. If
  $\sup F(\mathbf{X}') < \overline{f}$, update $\overline{f} \leftarrow
  \sup F(\mathbf{X}')$, and keep $\mathbf{X}'$ as a verified
  minimiser (never bisected again).
- Otherwise $\mathbf{X}'$ is a contracted box; iterate the Newton
  step until stagnation.

See `../interval-newton/hansen-sengupta.md`.

**Step 6 — upper-bound sharpening via local descent.**
From $\mathbf{c} = \operatorname{mid} \mathbf{X}'$, run a few steps of
a floating-point local optimiser (steepest descent with a trust
region, BFGS, or Nelder–Mead on $f$). If the local run finds a point
$\mathbf{x}^*$ feasible in $\mathbf{X}_0$ with
$\sup f(\mathbf{x}^*) < \overline{f}$, update $\overline{f}$. This
single operation, advocated by Hansen (1992, §9.4) [4], can reduce the
total box count by orders of magnitude by enabling aggressive pruning
in step 1 of subsequent boxes. See `upper-bound-heuristics.md`.

**Step 7 — bisection.**
If no earlier step has discarded or pinned the box, bisect the
coordinate $i$ that maximises Ratz's criterion
$\operatorname{diam}(G_i(\mathbf{X})) \cdot \operatorname{diam}(X_i)$
[10, 11], and push each half back on the queue. See
`box-selection.md`.

### The outer loop

```
L  <- priority queue ordered by lb
fub <- sup f(mid X0)
insert (inf F(X0), X0) in L

while L nonempty:
    (lb, X) <- extract_min L
    if lb > fub - eps: break
    apply steps 1..6 -> either discard, pin as verified, or (shrunk) X'
    if pinned as verified minimiser: store and continue
    bisect X' (step 7) and push both halves
return fub, list of verified minimisers, list of candidate minimisers
```

### What each accelerator buys

Hansen (1992, Tables 9.1–9.4) [4] and Csendes–Pintér (1993, Table 2)
[12] give ablation numbers on standard test suites (Levy No. 3 and 5,
Goldstein–Price, Branin, Rosenbrock, Six-hump camel). Rough orders of
magnitude, with Moore–Skelboe as the baseline:

- Monotonicity test alone: 2–10x fewer boxes [12].
- Non-convexity test alone: 1.5–3x [12].
- Interval Newton on $\nabla f$: 5–100x (critical on multi-minimum
  problems) [12].
- Local-descent upper-bound: 2–50x, and qualitatively essential for
  problems where the midpoint happens to lie on a ridge [2].
- All together: 100–10000x fewer boxes than plain Moore–Skelboe,
  depending on the function [2, 12].

### The "Hansen box" and the "working list"

Hansen maintains two lists:

- $L$: the working priority queue, keyed by lower bound on $f$.
- $U$: a list of *verified minimiser boxes* — boxes that Step 5
  proved to contain a unique stationary point that Step 4 certified as
  a local minimum, with $\sup F(\mathbf{X}) < \overline{f} +
  \varepsilon$.

At termination, $U$ is the set of candidate global minimisers. The
*global* minimiser is (one of) the boxes in $U$ whose $F$ enclosure's
infimum equals the best $\overline{f}$ to within tolerance. Multiple
global minima (e.g. Himmelblau, four minima with $f^* = 0$) are
returned as distinct verified boxes. See `cluster_boxes` in
`/Users/davidsanders/Dropbox/code/intervals/interval_optimization.jl`
for how to group overlapping verified boxes by connected component.

### Constrained extensions

Hansen–Walster (2003, ch. 14) [2] extends the unconstrained algorithm
to inequality-constrained problems by replacing $\nabla f = 0$ with
the Fritz John conditions and adding a feasibility contractor for
each constraint. See `constrained.md`.

### Relation to Kearfott / GlobSol

Kearfott's GlobSol (`kearfott-globsol.md`) [13] was designed
independently and has a different emphasis: it treats the problem as
a constrained KKT-root-finding problem from the start and uses
$\varepsilon$-box peeling at the boundary. The unconstrained core is
nearly the same five-step pipeline as Hansen, but the order and the
interval Newton variant (GlobSol uses a preconditioned interval
Gauss–Seidel on the normal equations) differ [14].

### Sharp edges

- **Dependency in $\nabla f$.** The gradient is an expression in
  $\mathbf{x}$; if written naively it suffers dependency (e.g.
  $\nabla f = (2 x_1 - 2)^3$ computed by natural extension
  overestimates [9]). Use forward-mode automatic differentiation so
  that $\mathbf{G}(\mathbf{X})$ is evaluated on the *same* interval
  operations as $F(\mathbf{X})$, keeping dependency within a single
  forward pass.

- **Hessian cost.** $H(\mathbf{X})$ costs $O(n^2)$ interval
  operations per box; on $n > 50$ Hansen's pipeline becomes
  memory-bound. Several authors [5, 7, 15] advocate skipping the
  Hessian tests above some $n_0$, relying entirely on the gradient +
  Newton step.

- **Ill-conditioned Hessian preconditioner.** Step 5 fails as
  `:singular` when $\operatorname{mid} H(\mathbf{X})$ is non-invertible.
  Standard remedy is an $\varepsilon$-inflation fallback (Rump 1983)
  [16] or a Hansen–Sengupta sweep in place of Krawczyk [5]. See
  `../interval-newton/existence-uniqueness.md`.

- **Upper-bound heuristic non-rigour.** The local-descent step uses
  plain floating-point; it is not rigorous *inside the local
  optimiser*, but the final $\overline{f}$ evaluation at the candidate
  point $\mathbf{x}^*$ must use outward-rounded interval arithmetic
  to remain a valid upper bound [2, 6].

## References

1. **Hansen, E. R. (1980)**. "Global optimization using interval
   analysis — the multi-dimensional case." *Numerische Mathematik*
   **34**, 247–270. First publication of the monotonicity +
   non-convexity + Newton step combination.
   DOI: https://doi.org/10.1007/BF01396702

2. **Hansen, E. R., and Walster, G. W. (2003/2004)**. *Global
   Optimization Using Interval Analysis*, 2nd ed. Marcel Dekker.
   Updated edition including Sun's XSC extensions and constrained
   problems; chapters 12 (unconstrained) and 14 (constrained) are
   definitive. ISBN 978-0-8247-4059-7.

3. **Skelboe, S. (1974)**. "Computation of rational interval
   functions." *BIT Numerical Mathematics* **14**(1), 87–95.
   DOI: https://doi.org/10.1007/BF01933121

4. **Moore, R. E. (1976)**. "On computing the range of values of a
   rational function of $n$ variables over a bounded region."
   *Computing* **16**, 1–15.
   DOI: https://doi.org/10.1007/BF02241980

5. **Hansen, E. R., and Sengupta, S. (1981)**. "Bounding solutions of
   systems of equations using interval analysis." *BIT* **21**,
   203–211. The Hansen–Sengupta operator.
   DOI: https://doi.org/10.1007/BF01933164

6. **Neumaier, A. (2004)**. "Complete search in continuous global
   optimization and constraint satisfaction." *Acta Numerica* **13**,
   271–369. §§4, 12–15 survey Hansen's algorithm in the
   branch-and-bound framework.
   DOI: https://doi.org/10.1017/S0962492904000194
   Local PDF: `http://arnold-neumaier.at/ms/glopt03.pdf`.

7. **Kearfott, R. B. (1996)**. *Rigorous Global Search: Continuous
   Problems*. Kluwer. Chapters 5 and 6 for the unconstrained and
   constrained algorithms respectively.
   DOI: https://doi.org/10.1007/978-1-4757-2495-0

8. **Moore, R. E. (1979)**. *Methods and Applications of Interval
   Analysis*. SIAM.
   DOI: https://doi.org/10.1137/1.9781611970906

9. **Neumaier, A. (1990)**. *Interval Methods for Systems of
   Equations*. Cambridge University Press.

10. **Ratz, D. (1992)**. *Automatische Ergebnisverifikation bei
    globalen Optimierungsproblemen*. PhD thesis, Universität Karlsruhe.

11. **Ratz, D., and Csendes, T. (1995)**. "On the selection of
    subdivision directions in interval branch-and-bound methods for
    global optimization." *Journal of Global Optimization* **7**(2),
    183–207. DOI: https://doi.org/10.1007/BF01097060

12. **Csendes, T., and Pintér, J. (1993)**. "The impact of
    accelerating tools on the interval subdivision algorithm for
    global optimization." *European Journal of Operational Research*
    **65**(3), 314–320. Quantitative ablation of each Hansen
    accelerator on a test suite.
    DOI: https://doi.org/10.1016/0377-2217(93)90071-T

13. **Kearfott, R. B. (2009)**. "GlobSol user guide." Technical
    report, University of Louisiana at Lafayette.
    Local PDF: `https://interval.louisiana.edu/preprints/GlobSol-user-guide-preprint.pdf`.

14. **Kearfott, R. B. (1996)**. "Interval computations, rigour and
    non-rigour in deterministic continuous global optimization."
    *Interval Methods in Mathematical Programming.*
    Local PDF: `https://interval.louisiana.edu/preprints/interval-methods-in-mathematical-programming.pdf`.

15. **Markót, M. C., and Schichl, H. (2014)**. "Bound constrained
    interval global optimization in the COCONUT Environment." *Journal
    of Global Optimization* **60**(4), 751–776.
    DOI: https://doi.org/10.1007/s10898-013-0139-x

16. **Rump, S. M. (1983)**. "Solving algebraic problems with high
    accuracy." In *A New Approach to Scientific Computation*, Academic
    Press, 51–120. Introduces $\varepsilon$-inflation.
