# Constrained global optimization

## Informal overview

The interval-rigorous treatment of constraints moves the heart of the
algorithm from "find interior minimisers of $f$" to "solve the
first-order optimality system rigorously". Both Hansen's [1] and
Kearfott's [2] books use the *Fritz John* conditions (which subsume
the KKT conditions without requiring any constraint qualification):
the joint system in $(\mathbf{x}, u_0, \mathbf{u}, \mathbf{v})$ of
gradient-of-Lagrangian equals zero, complementarity $u_i
g_i(\mathbf{x}) = 0$, and multiplier non-negativity plus a
normalisation. The Fritz John box is then the target of interval
Newton / Gauss–Seidel, exactly as $\nabla f = 0$ was for the
unconstrained case [3, 4]. On top of this, three machinery layers are
bolted on: (1) a feasibility contractor that evaluates
$g_i(\mathbf{X})$ and discards boxes with $\inf g_i(\mathbf{X}) > 0$
[5]; (2) an active-set logic that marks each $g_i$ as inactive,
active-on-boundary, or undetermined, and feeds the active ones to the
Newton system; (3) handling of the boundary itself, either by
*peeling* off $\varepsilon$-thick slabs (Kearfott, GlobSol) [2] or by
introducing *slack variables* (Hansen–Walster) [1]. The end result is
a rigorous constrained minimiser returned as one or more verified
boxes, possibly accompanied by $\varepsilon$-boxes where the problem
is tangent to an active constraint [2].

## Detailed treatment

### Problem formulation

$$
\begin{aligned}
\min \quad      & f(\mathbf{x}) \\
\text{s.t.} \quad & g_i(\mathbf{x}) \leq 0, \quad i = 1, \ldots, m, \\
                & h_j(\mathbf{x}) = 0, \quad j = 1, \ldots, p, \\
                & \mathbf{x} \in \mathbf{X}_0 \quad \text{(simple bounds)}.
\end{aligned}
$$

with $f, g_i, h_j \in C^2$. The unconstrained case is $m = p = 0$.

### Fritz John conditions

A point $\mathbf{x}$ is a minimum only if there exist multipliers
$(u_0, \mathbf{u}, \mathbf{v})$ with $u_0 \geq 0$, $\mathbf{u} \geq 0$,
$(u_0, \mathbf{u}, \mathbf{v}) \neq 0$, such that [6]:

$$
\begin{aligned}
\text{(FJ1)} \quad & u_0 \nabla f(\mathbf{x}) + \sum_i u_i \nabla g_i(\mathbf{x}) + \sum_j v_j \nabla h_j(\mathbf{x}) = 0, \\
\text{(FJ2)} \quad & u_i g_i(\mathbf{x}) = 0 \quad \text{for } i = 1, \ldots, m \quad \text{(complementarity)}, \\
\text{(FJ3)} \quad & h_j(\mathbf{x}) = 0 \quad \text{for } j = 1, \ldots, p, \\
\text{(FJ4)} \quad & u_0 + \sum_i u_i + \sum_j |v_j| = 1 \quad \text{(normalisation)}.
\end{aligned}
$$

$u_0 = 0$ flags a *degenerate* constraint configuration
(Mangasarian–Fromovitz failure). KKT is the special case where a
constraint qualification ensures $u_0 > 0$ so the normalisation can
be set to $u_0 = 1$ [7].

Hansen–Walster (2003, ch. 14) [1] uses FJ throughout so that no
constraint qualification is needed — the algorithm works on any
feasible set. Kearfott (1996, ch. 6) [2] does the same.

### The joint box

The algorithm's state is now a box in $\mathbb{R}^{n + 1 + m + p}$:

$$
\mathbf{Y} = \mathbf{X} \times [0, 1]_{u_0} \times [0, 1]^m_{\mathbf{u}} \times [-1, 1]^p_{\mathbf{v}},
$$

with $\mathbf{X} \subset \mathbf{X}_0$. Bisection proceeds on
$\mathbf{Y}$ rather than on $\mathbf{X}$ alone, but smart
implementations bisect only *free* components of $\mathbf{y}$ —
coordinates of $\mathbf{x}$ that are not pinned by active
constraints, and multipliers that are not pinned by complementarity
[2].

### Feasibility contractor

For every $i$:

- $\inf g_i(\mathbf{X}) > 0$: infeasible; discard $\mathbf{Y}$.
- $\sup g_i(\mathbf{X}) < 0$: $g_i$ is *strictly inactive* on
  $\mathbf{X}$; by complementarity $u_i = 0$, pin the multiplier
  coordinate.
- $0 \in g_i(\mathbf{X})$: activity undetermined; continue
  processing.

For every $j$:

- $0 \notin h_j(\mathbf{X})$: infeasible; discard.
- $0 \in h_j(\mathbf{X})$: feasible-compatible; keep.

This pass runs *before* the Newton step and is often the single most
effective pruner on heavily constrained problems [5, 8].

### Active-set logic

Each constraint is tagged at each box [2]:

- *Inactive*: $\sup g_i(\mathbf{X}) < 0$. Drop the FJ term for $i$;
  multiplier pinned to $0$.
- *Active*: $\sup g_i(\mathbf{X}) = 0$ within tolerance — the
  manifold $g_i = 0$ is inside $\mathbf{X}$. Include in FJ with $u_i$
  free.
- *Undetermined*: $0 \in g_i(\mathbf{X})$ but neither strictly
  inside nor on boundary. Peeling / splitting is needed.

### Interval Newton on the Fritz John system

Write the Fritz John residual as $\mathbf{F}_{\mathrm{FJ}}(\mathbf{y})
= 0$ with $\mathbf{y} = (\mathbf{x}, u_0, \mathbf{u}, \mathbf{v})$. A
preconditioned interval Gauss–Seidel (Hansen–Sengupta [9]) step on
$\mathbf{Y}$:

$$
K(\mathbf{Y}) = \mathbf{c} - C \, \mathbf{F}_{\mathrm{FJ}}(\mathbf{c}) + (I - C \, \mathbf{J}_{\mathrm{FJ}}(\mathbf{Y}))(\mathbf{Y} - \mathbf{c}),
\qquad \mathbf{Y}' = \mathbf{Y} \cap K(\mathbf{Y}),
$$

where $\mathbf{J}_{\mathrm{FJ}}(\mathbf{Y})$ is the Fritz John
Jacobian enclosure and $C$ the inverse of $\operatorname{mid}
\mathbf{J}_{\mathrm{FJ}}(\mathbf{Y})$. Outcomes and actions are the
same as in the unconstrained case (see `hansen.md` step 5 and
`../interval-newton/hansen-sengupta.md`), with the addition that a
*reduced Hessian* PD test (on the tangent space to the active
constraints) certifies a local minimum rather than a saddle or
maximum [2].

### Peeling (Kearfott)

When $0 \in g_i(\mathbf{X})$ and neither strictly inside nor on the
boundary of $\mathbf{X}_0$, GlobSol splits $\mathbf{X}$ along $g_i$
[2, §6.5]:

- $\mathbf{X}_{\text{peel}} = \mathbf{X} \cap \{g_i(\mathbf{x}) \in
  [-\varepsilon, 0]\}$ — a thin slab along the active boundary,
  treated as an equality in the FJ system.
- $\mathbf{X}_{\text{int}} = \mathbf{X} \cap \{g_i(\mathbf{x}) \leq
  -\varepsilon\}$ — now strictly inactive for $g_i$.

The thickness $\varepsilon$ is chosen as a small fraction of
$\operatorname{diam}(\mathbf{X})$ (typical $10^{-6}$). The peeled
slab is pushed onto an *$\varepsilon$-box list* and processed
recursively at the new active-set state. See `kearfott-globsol.md`.

### Slack variables (Hansen–Walster)

Replace $g_i(\mathbf{x}) \leq 0$ by $g_i(\mathbf{x}) + s_i = 0$, $s_i
\geq 0$, expanding dimension by $m$ [1]. All constraints become
equalities; peeling is not needed. Cost: the Newton step now runs in
$\mathbb{R}^{n + m}$, which is $O(m^3)$ more expensive per
box but simpler.

### Initial bounds on multipliers

Before any Newton step the multiplier box is $[0, 1]^{m + 1}$ for
$(u_0, \mathbf{u})$ and $[-1, 1]^p$ for $\mathbf{v}$ (the FJ
normalisation gives a bounded simplex) [2]. A tighter initial
multiplier box can often be derived from the problem structure (e.g.
Lagrangian scaling), and is worth doing for large $m$.

### Upper-bound heuristic for constrained problems

The local descent step (see `upper-bound-heuristics.md`) must produce
*feasible* candidates. Standard practice: run SQP (Byrd–Omojokun,
CFSQP) from $\operatorname{mid} \mathbf{X}$, projecting onto
$\mathbf{X}_0$, and accept the result only if constraint residuals
satisfy $\sup g_i(\mathbf{x}^*) \leq 0$ and $|h_j(\mathbf{x}^*)| \leq
\text{tol}$ with outward-rounded arithmetic [10]. Infeasible points
contribute nothing to $\overline{f}$.

### Termination

- Priority queue empties — rare in practice; means no feasible
  minimiser exists.
- Each remaining box has $\overline{f} - \underline{F} < \text{tol}$.
- Verified KKT box list contains at least one entry whose
  $F(\mathbf{X})$ is within $\text{tol}$ of $\overline{f}$.

Output:

- $\overline{f}$: rigorous upper bound on $f^*$.
- List of verified Fritz John boxes (unique FJ point, local minimum
  certified).
- List of $\varepsilon$-boxes (boundary-tangent candidates that could
  not be reduced below tolerance) [2].

### GlobSol / COCONUT pipeline summary

Per box $\mathbf{Y}$ in the queue [1, 2, 8]:

```
1. Feasibility contractor (evaluate g_i(X), h_j(X)).
2. Activity tagging + multiplier complementarity contraction.
3. Monotonicity test (on free coordinates of x).
4. Concavity / reduced Hessian test.
5. Interval Newton on the Fritz John system.
6. Upper-bound via local SQP / CFSQP.
7. Peel active-but-undetermined constraints (or use slack variables).
8. Bisection along a smear-based coordinate of Y.
```

This is essentially Hansen (ch. 14) [1] and Kearfott (ch. 6) [2],
with minor differences in step 7.

### Hansen–Walster's variant

Hansen–Walster (2003) [1] adds:

- Explicit *"sure feasibility"* certificates — boxes where $\sup
  g_i(\mathbf{X}) < 0$ for *all* $i$ are tagged as strictly feasible
  and subsequent processing can assume KKT (not just FJ).
- A *sharpening* pass using interval Gauss–Seidel on an augmented
  system including box bounds $\inf X_{0,i} - x_i \leq 0$.

### Kearfott's variant

Kearfott (1996) [2] and Kearfott (2006) [11] add:

- Rigorous *existence-of-feasible-point* test: before committing to
  a peeled slab, verify that the equality-constrained system it
  induces actually has a root via interval Newton's strict-inclusion
  test.
- Tangent-space bound tightening for the reduced Hessian.
- Perturbation-to-feasibility for problems where a strictly feasible
  interior point is needed (Kearfott 2012) [12].

### Implementation notes (JuliaIntervals)

IntervalOptimisation.jl (MIT) currently implements only the
unconstrained path. A constrained port would need:

1. A `ForwardDiff`-based joint-system Jacobian builder for FJ.
2. A `LinearAlgebra`-based interval Gauss–Seidel (or reuse the
   existing Krawczyk).
3. A feasibility contractor layer — or, equivalently, the HC4-Revise
   pass from a contractor library (see
   `../contractors/hc4-revise.md`).
4. Either peeling or slack-variable logic; slack-variable is simpler
   to implement in Julia and more portable [1].

### Sharp edges

- **$u_0 = 0$ degeneracy.** The Fritz John system becomes
  underdetermined; the preconditioner's conditioning collapses.
  GlobSol handles this by detecting the case and switching to a
  *constraint-only* Newton, which proves the feasible set is locally
  a manifold [2].

- **Constraint redundancy.** Two redundant constraints create a
  linearly dependent Jacobian at every point; the multiplier box
  contains a line of degenerate FJ points. Detection: check if
  $\operatorname{rank}(\operatorname{mid}
  \mathbf{J}_{\mathrm{FJ}}(\mathbf{Y})) < \text{full}$ and, if so,
  symbolically merge constraints before continuing [13].

- **Tangency.** If $f$'s minimum lies tangent to an active
  constraint manifold, the $\varepsilon$-box has irreducible width
  along the tangent direction. This is a property of the problem,
  not the algorithm — the $\varepsilon$-box is the correct output
  [2].

- **Rigorous feasibility certificates.** Domes and Neumaier [14]
  develop a dedicated interval contractor that certifies the
  existence of feasible points in general equality- and
  inequality-constrained systems without requiring a constraint
  qualification, complementing Kearfott's (2006) [11] test.

- **Non-smooth constraints.** The FJ system assumes $C^1$ constraint
  gradients; for non-smooth $g_i$ use the Clarke subdifferential
  extension [15] or reformulate via smoothing.

## References

1. **Hansen, E. R., and Walster, G. W. (2003/2004)**. *Global
   Optimization Using Interval Analysis*, 2nd ed. Marcel Dekker.
   Chapter 14 is the canonical reference. ISBN 978-0-8247-4059-7.

2. **Kearfott, R. B. (1996)**. *Rigorous Global Search: Continuous
   Problems*. Kluwer. Chapter 6 covers the constrained algorithm
   with peeling.
   DOI: https://doi.org/10.1007/978-1-4757-2495-0

3. **Hansen, E. R., and Sengupta, S. (1981)**. "Bounding solutions
   of systems of equations using interval analysis." *BIT* **21**,
   203–211. DOI: https://doi.org/10.1007/BF01933164

4. **Neumaier, A. (1990)**. *Interval Methods for Systems of
   Equations*. Cambridge University Press.

5. **Schichl, H., and Neumaier, A. (2005)**. "Interval analysis on
   directed acyclic graphs for global optimization." *Journal of
   Global Optimization* **33**(4), 541–562.
   DOI: https://doi.org/10.1007/s10898-005-0937-x
   Local PDF: `http://arnold-neumaier.at/ms/dag.pdf`.

6. **John, F. (1948)**. "Extremum problems with inequalities as
   subsidiary conditions." In *Studies and Essays: Courant
   Anniversary Volume*, 187–204. Interscience. Historical source of
   the Fritz John conditions.

7. **Kuhn, H. W., and Tucker, A. W. (1951)**. "Nonlinear
   programming." *Proc. 2nd Berkeley Symp. on Math. Stat. and
   Prob.*, 481–492.

8. **Markót, M. C., and Schichl, H. (2014)**. "Bound constrained
   interval global optimization in the COCONUT Environment."
   *Journal of Global Optimization* **60**(4), 751–776. Modern
   integration of the constrained BnB with contractor-based
   feasibility propagation.
   DOI: https://doi.org/10.1007/s10898-013-0139-x

9. **Kearfott, R. B. (2009)**. "GlobSol user guide." Technical
   report, University of Louisiana at Lafayette.
   Local PDF: `https://interval.louisiana.edu/preprints/GlobSol-user-guide-preprint.pdf`.

10. **Neumaier, A. (2004)**. "Complete search in continuous global
    optimization and constraint satisfaction." *Acta Numerica*
    **13**, 271–369. §13 constrained local search; §§14, 22 on
    COCONUT.
    DOI: https://doi.org/10.1017/S0962492904000194
    Local PDF: `http://arnold-neumaier.at/ms/glopt03.pdf`.

11. **Kearfott, R. B. (2006)**. "On proving existence of feasible
    points in equality-constrained optimization problems."
    *Mathematical Programming* **107**, 155–173.
    DOI: https://doi.org/10.1007/s10107-005-0638-8

12. **Kearfott, R. B. (2012)**. "An interval method for bounding
    level sets of parameter-dependent systems via
    perturb-to-feasibility."
    Local PDF: `https://interval.louisiana.edu/preprints/2012-perturb-to-feasibility.pdf`.

13. **Domes, F., and Neumaier, A. (2012)**. "Rigorous filtering
    using linear relaxations." *Journal of Global Optimization*
    **53**(3), 441–473.
    Local PDFs: `http://arnold-neumaier.at/ms/rig.pdf`,
    `http://arnold-neumaier.at/ms/linearcsp.pdf`.

14. **Domes, F., and Neumaier, A.**. "Rigorous verification of
    feasibility."
    Local PDF: `http://arnold-neumaier.at/ms/feas.pdf`.

15. **Schichl, H., Markót, M. C., and Neumaier, A. (2014)**.
    "Exclusion regions for optimization problems." *Journal of
    Global Optimization* **59**(2–3), 569–595.
    Local PDFs: `http://arnold-neumaier.at/ms/exclopt.pdf`,
    `http://arnold-neumaier.at/ms/excl.pdf`,
    `http://arnold-neumaier.at/ms/excl.pdf`.

### Cross-references

- `hansen.md` — the unconstrained core that this extends.
- `kearfott-globsol.md` — the integrated GlobSol architecture.
- `monotonicity-test.md` — the modified interior/boundary handling
  for constrained problems.
- `../contractors/hc4-revise.md` — constraint propagation via
  expression-DAG contraction.
- `../interval-newton/hansen-sengupta.md` — the Newton variant used
  on the FJ system.

### Local PDFs

- `http://arnold-neumaier.at/ms/glopt03.pdf`
- `http://arnold-neumaier.at/ms/dag.pdf`
- `http://arnold-neumaier.at/ms/exclopt.pdf`
- `http://arnold-neumaier.at/ms/feas.pdf`
- `http://arnold-neumaier.at/ms/rig.pdf`
- `http://arnold-neumaier.at/ms/linearcsp.pdf`
- `https://interval.louisiana.edu/preprints/2012-perturb-to-feasibility.pdf`
- `https://interval.louisiana.edu/preprints/big_constrai.pdf`
- `https://interval.louisiana.edu/preprints/constrai.pdf`
