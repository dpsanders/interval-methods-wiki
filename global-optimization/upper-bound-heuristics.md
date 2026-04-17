# Upper-bound heuristics

## Informal overview

In branch-and-bound, the pruning rule "discard any box with $\inf
F(\mathbf{X}) > \overline{f}$" only works if $\overline{f}$ — the
best known upper bound on the global minimum $f^* =
\inf_{\mathbf{x} \in \mathbf{X}_0} f(\mathbf{x})$ — is tight. A loose
$\overline{f}$ means many boxes survive that shouldn't [1, 2].
Getting $\overline{f}$ sharp is therefore the single biggest lever on
runtime, and essentially every serious interval optimiser invests
compute in it. The cheapest move is to evaluate $f$ at the midpoint
of every processed box and take $\overline{f} \leftarrow
\min(\overline{f}, \sup f(\operatorname{mid} \mathbf{X}))$. Stronger
moves are to run a point-based local descent (steepest descent + line
search, BFGS, Nelder–Mead, CG) for a few iterations starting from
$\operatorname{mid} \mathbf{X}$, accepting the result as a feasible
candidate if the final objective improves on $\overline{f}$ [2, 3].
Csendes' GLOBAL method [4] goes further — it runs a *complete* local
search from every "promising" midpoint, filters by clustering, and
uses the local minima to drive branching. The sharpened
$\overline{f}$ then cascades: subsequent lower-bound pruning becomes
aggressive, the number of live boxes drops, and the whole tree
shrinks [1, §13].

## Detailed treatment

### The pruning rule

Running invariants during Moore–Skelboe:

- $\overline{f}$ is an upper bound on $f^*$: every value in
  $\overline{f}$ is achievable by some feasible point, computed with
  outward-rounded arithmetic.
- For every $\mathbf{X}$ in the live queue, $\inf F(\mathbf{X})
  \leq f^*$.

Prune $\mathbf{X}$ whenever $\inf F(\mathbf{X}) > \overline{f}$: any
interior point of $\mathbf{X}$ has $f(\mathbf{x}) \geq \inf
F(\mathbf{X}) > \overline{f} \geq f^*$, so $\mathbf{x}$ cannot be a
global minimiser [5].

### Tactic 1 — midpoint evaluation

After every bisection and before (or after) pushing $\mathbf{X}$ on
the queue, compute $\sup f(\operatorname{mid} \mathbf{X})$ and update
$\overline{f} \leftarrow \min(\overline{f}, \sup
f(\operatorname{mid} \mathbf{X}))$. Cost: one interval evaluation of
$f$ at a point. This must use outward-rounded arithmetic; using plain
floating-point and rounding down would corrupt the invariant [5, 6].

Every implementation does this; it is the baseline.

### Tactic 2 — local descent from the midpoint

For boxes large enough to plausibly contain a minimum but small enough
that a local optimiser can converge, launch a few steps of a
floating-point local optimiser from $\operatorname{mid} \mathbf{X}$
[2, 3]:

- **BFGS or limited-memory BFGS.** A handful of line-search steps
  with gradient computed in floating-point; terminate at either
  gradient-norm tolerance or iteration cap (say 20). Works on $C^1$
  problems [7].
- **Nelder–Mead.** Derivative-free; robust to noisy / non-smooth
  objectives. Useful as a fallback.
- **Steepest descent with trust region.** Safer on ill-conditioned
  problems where BFGS updates become singular.

The point $\mathbf{x}^*$ returned by the local run must lie in
$\mathbf{X}_0$ (the original box) and satisfy any constraints,
otherwise the returned $f$ value is not a valid upper bound. Project
back onto $\mathbf{X}_0$ (clip) before evaluating.

Evaluate $f_c = \sup f(\text{interval}(\mathbf{x}^*))$ with outward
rounding and update $\overline{f} \leftarrow \min(\overline{f}, f_c)$.

Hansen–Walster (2003, §12.5.2) [3] recommends running this heuristic
on every box whose width exceeds a threshold (e.g. $0.01 \cdot
\operatorname{diam}(\mathbf{X}_0)$), and not running it at all for
very small boxes (where the midpoint is already a minimum to machine
precision).

### Tactic 3 — Csendes' GLOBAL (clustering + local search)

Csendes et al. (2008) [4] ship a non-interval reference design,
GLOBAL, that is a template for the upper-bound side of interval
optimisers:

1. Sample $N$ points in $\mathbf{X}_0$ (Latin-hypercube or uniform).
2. Run a local optimiser from each sample; collect final points.
3. Cluster the sample + local-results by a distance threshold to
   avoid duplicate work.
4. Return the best cluster's minimum as $\overline{f}$.

A rigorous interval optimiser runs GLOBAL at most once at the start,
takes its best local minimum as the initial $\overline{f}$, then
proceeds with Moore–Skelboe. This is what Markót–Schichl's COCONUT
pipeline does [8].

### Tactic 4 — mid-box gradient step

A middle ground between tactics 1 and 2: compute $\nabla
f(\operatorname{mid} \mathbf{X})$ and take one step along $-\nabla
f(\operatorname{mid} \mathbf{X})$ with a fixed fraction of the box
diameter. Evaluate $f$ at the stepped point. Cheap; improves
$\overline{f}$ often enough to beat pure midpoint sampling on
problems with long valleys (Rosenbrock).

### Tactic 5 — keep the best-ever candidate

Maintain a point $\mathbf{x}_{\text{best}}$ with
$f(\mathbf{x}_{\text{best}}) \leq \overline{f}$. Whenever a new
candidate has a lower value, update both. On termination, report
$\mathbf{x}_{\text{best}}$ together with the verified enclosure from
the branch-and-bound tree.

### How $\overline{f}$ quality controls pruning rate

Let $f^* = 0$ WLOG. A Moore–Skelboe with inclusion-form order $p$
(so $F(\mathbf{X}) = f(\mathbf{X}) +
O(\operatorname{diam}(\mathbf{X})^p)$) prunes every box of
width $w$ exceeding $(\overline{f} / C)^{1/p}$ for some constant $C$
[1, 9]. If $\overline{f} = \varepsilon_{\text{ub}}$ (how sharp our
upper bound is), only boxes with $w < (\varepsilon_{\text{ub}} /
C)^{1/p}$ survive. The volume of those survivors is
$O(\varepsilon_{\text{ub}}^{n/p})$ in $n$ dimensions.
Consequence: a 10× improvement in $\overline{f}$ cuts the number of
surviving boxes by $10^{n/p}$ — two orders of magnitude in $n = 2$
with a linear inclusion form, and growing rapidly with $n$.

This explains why upper-bound improvement dominates runtime on
high-dimensional problems [1, 9].

### Rigour considerations

Upper-bound improvement must not use non-rigorous arithmetic at the
point where it updates $\overline{f}$ [3, 5]:

- Internal steps of the local optimiser may be plain floating-point
  — they are just producing a candidate point.
- The *final* evaluation $f(\mathbf{x}^*)$ that updates
  $\overline{f}$ must be done with outward-rounded interval
  arithmetic: $\overline{f} \leftarrow \min(\overline{f}, \sup
  f(\text{interval}(\mathbf{x}^*)))$.
- The candidate point $\mathbf{x}^*$ must be checked for feasibility
  ($\mathbf{x}^* \in \mathbf{X}_0$, any constraints active) with
  interval arithmetic before its value is trusted [6].

Without these safeguards a single mis-rounded evaluation of
$f(\mathbf{x}^*)$ that undershoots the true value can reject the
genuine global minimiser — breaking rigour.

### Implementation notes

In the user's `moore_skelboe_krawczyk` (see
`/Users/davidsanders/Dropbox/code/intervals/interval_optimization.jl`)
the upper bound is updated only by tactic 1 (midpoint evaluation).
Adding a single L-BFGS call per surviving box, using `Optim.jl`
(MIT-licensed) or a hand-rolled line search, should yield a 5–50×
reduction in box count on multi-minimum problems [3]. Care: restrict
the local search to $\mathbf{X}_0$, and feed its result through
$\sup f(\text{interval}.(\mathbf{x}^*))$.

### Interaction with box selection

If box selection is "best lower bound first", a sharp $\overline{f}$
makes the queue shrink fast because many pending boxes immediately
fail $\underline{F} \leq \overline{f}$. If box selection is "largest
width first", $\overline{f}$ improvements matter less because the
algorithm is bisecting the widest box regardless [10]. See
`box-selection.md`.

### Sharp edges

- **Local search in a non-feasible direction.** A BFGS step from
  $\operatorname{mid} \mathbf{X}$ can leave $\mathbf{X}_0$
  (especially on bound-constrained problems). Project or clip before
  evaluating.

- **Non-smooth $f$.** Nelder–Mead beats gradient-based methods on
  non-differentiable objectives. But the interval branch-and-bound
  itself requires $f$ smooth enough for its inclusion form;
  upper-bound heuristics on non-smooth $f$ should use direct search.

- **Cost at small box widths.** At $\operatorname{diam}(\mathbf{X})
  < 10^{-4}$, the midpoint is already effectively the minimum to
  machine precision; further local search is wasted. Cap the
  local-descent tactic by box width.

## References

1. **Neumaier, A. (2004)**. "Complete search in continuous global
   optimization and constraint satisfaction." *Acta Numerica* **13**,
   271–369. §13 "The role of local optimization" covers upper-bound
   heuristics in the complete-search context.
   DOI: https://doi.org/10.1017/S0962492904000194
   Local PDF: `http://arnold-neumaier.at/ms/glopt03.pdf`.

2. **Kearfott, R. B. (1996)**. *Rigorous Global Search: Continuous
   Problems*. Kluwer. §5.4 covers the interaction between upper-bound
   quality and pruning rate.
   DOI: https://doi.org/10.1007/978-1-4757-2495-0

3. **Hansen, E. R., and Walster, G. W. (2003/2004)**. *Global
   Optimization Using Interval Analysis*, 2nd ed. Marcel Dekker.
   §12.5.2 covers upper-bound sharpening by local descent.
   ISBN 978-0-8247-4059-7.

4. **Csendes, T., Pál, L., Sendín, J. O. H., and Banga, J. R. (2008)**.
   "The GLOBAL optimization method revisited." *Optimization Letters*
   **2**(4), 445–454. The reference design for midpoint-seeded local
   search. DOI: https://doi.org/10.1007/s11590-007-0072-3

5. **Moore, R. E. (1979)**. *Methods and Applications of Interval
   Analysis*. SIAM.
   DOI: https://doi.org/10.1137/1.9781611970906

6. **Neumaier, A., and Shcherbina, O. (2004)**. "Safe bounds in
   linear and mixed-integer linear programming." *Mathematical
   Programming* **99**(2), 283–296. Outward-rounded evaluation to
   keep $\overline{f}$ a true upper bound.
   DOI: https://doi.org/10.1007/s10107-003-0433-3
   Local PDF: `http://arnold-neumaier.at/ms/mip.pdf`.

7. **Nocedal, J., and Wright, S. J. (2006)**. *Numerical
   Optimization*, 2nd ed. Springer. Reference for the floating-point
   local methods (BFGS, Nelder–Mead, line searches) typically used
   here.

8. **Markót, M. C., and Schichl, H. (2014)**. "Bound constrained
   interval global optimization in the COCONUT Environment." *Journal
   of Global Optimization* **60**(4), 751–776.
   DOI: https://doi.org/10.1007/s10898-013-0139-x

9. **Kearfott, R. B. (1991)**. "An interval branch and bound
   algorithm for bound constrained optimization problems." *Journal
   of Global Optimization* **2**, 259–280.
   DOI: https://doi.org/10.1007/BF00121900
   Local PDF: `https://interval.louisiana.edu/preprints/1991-bound-constrained.pdf`.

10. **Csendes, T., and Pintér, J. (1993)**. "The impact of
    accelerating tools on the interval subdivision algorithm for
    global optimization." *European Journal of Operational Research*
    **65**(3), 314–320.
    DOI: https://doi.org/10.1016/0377-2217(93)90071-T

### Cross-references

- `moore-skelboe.md` — the BnB framework within which this runs.
- `hansen.md` — upper-bound heuristic as step 6.
- `box-selection.md` — how box order interacts with $\overline{f}$
  quality.
