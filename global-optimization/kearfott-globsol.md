# Kearfott's GlobSol framework

## Informal overview

GlobSol is R. Baker Kearfott's Fortran 95 implementation of the
rigorous constrained global optimiser whose theory is laid out in
Kearfott's 1996 book *Rigorous Global Search: Continuous Problems*
[1]. GlobSol is distributed under the Boost license [2]. Its defining
design choice is to treat every problem — even unconstrained — as a
*Fritz John system* from the start [1, §5.2]. Instead of bisecting on
the box of decision variables only, GlobSol bisects on the joint box
$(\mathbf{x}, u_0, \mathbf{u}, \mathbf{v})$ (decision variables,
Lagrange multipliers for inequalities and equalities, and a
non-negative multiplier on the objective), and applies a preconditioned
interval Newton (Hansen–Sengupta [3] or interval Gauss–Seidel) to the
Fritz John equations. Inequality constraints are handled via
*peeling*: if the current box contains the boundary $g_i(\mathbf{x}) =
0$, the algorithm splits off an $\varepsilon$-thick slab along the
boundary and recursively treats it as an equality [1, §6.5]. The
boundary slab, once narrowed, is kept as an *$\varepsilon$-box*: a
small box rigorously guaranteed to enclose a minimiser candidate but
possibly wider than the inner tolerance because of tangency. All of
this makes GlobSol significantly more complex than Hansen's algorithm
[4], but it handles constraints without reformulation and gives
strong existence proofs for minimisers on the boundary [5] — a pattern
most other rigorous solvers have since copied.

## Detailed treatment

### Problem formulation

GlobSol addresses the standard form [2]

$$
\begin{aligned}
\min \quad      & f(\mathbf{x}) \\
\text{s.t.} \quad & g_i(\mathbf{x}) \leq 0, \quad i \in I, \\
                & h_j(\mathbf{x}) = 0, \quad j \in E, \\
                & \mathbf{x} \in \mathbf{X}_0,
\end{aligned}
$$

with $f, g_i, h_j$ twice continuously differentiable. The unconstrained
case is a special case with $I = E = \varnothing$.

### Fritz John formulation

Rather than reasoning about $f$ and constraints separately, GlobSol
solves the *Fritz John system* [1, §5.2, §6.1]:

$$
\begin{aligned}
u_0 \nabla f(\mathbf{x}) + \sum_i u_i \nabla g_i(\mathbf{x}) + \sum_j v_j \nabla h_j(\mathbf{x}) &= 0, \\
u_i g_i(\mathbf{x}) &= 0 \quad \text{(complementarity)}, \\
u_i &\geq 0, \\
h_j(\mathbf{x}) &= 0, \\
(u_0, \mathbf{u}, \mathbf{v}) &\neq 0.
\end{aligned}
$$

Kearfott (1996, §5.2) [1] uses the Fritz John rather than KKT form
because Fritz John does not need a constraint qualification, so it is
usable on any feasible set. Normalisation of
$(u_0, \mathbf{u}, \mathbf{v})$ is needed to remove the
scale-invariance; GlobSol uses $u_0 + \sum_i u_i + \sum_j |v_j| = 1$,
which is linear and interval-friendly.

The joint unknown is
$\mathbf{y} = (\mathbf{x}, u_0, \mathbf{u}, \mathbf{v}) \in
\mathbb{R}^{n + 1 + |I| + |E|}$.

### Core loop

A single box $\mathbf{Y} = \mathbf{X} \times U_0 \times \mathbf{U}
\times \mathbf{V}$ is processed as follows [1, ch. 5–6]:

1. *Feasibility / infeasibility test.*
   For each $i$: if $\inf g_i(\mathbf{X}) > 0$, the box is
   infeasible; discard. If $\sup g_i(\mathbf{X}) < 0$, the constraint
   is strictly inactive and its multiplier $U_i$ contracts to $0$ by
   complementarity.

2. *Objective lower bound.*
   Compute $F(\mathbf{X})$; if $\inf F(\mathbf{X}) > \overline{f}$
   and complementarity implies $u_0 > 0$, discard.

3. *Monotonicity test on $f$ — but restricted.*
   Only coordinates of $\mathbf{x}$ interior to every active
   constraint's feasible region may be monotonicity-eliminated. See
   `monotonicity-test.md` and `constrained.md`.

4. *Interval Newton on the Fritz John system.*
   Apply a preconditioned interval Gauss–Seidel (or Hansen–Sengupta
   [3]) to the joint Fritz John equations on $\mathbf{Y}$. The
   preconditioner is the inverse of the midpoint Jacobian of the
   Fritz John system, computed once per box. Outcomes:
     - empty: no Fritz John point; discard.
     - Strictly inside: verified unique Fritz John point. Combined
       with a positive-semidefinite-on-tangent-space test (reduced
       Hessian), this certifies a verified local minimiser [5].
     - Otherwise: contracted $\mathbf{Y}'$.

5. *Peeling (boundary handling).*
   If a constraint $g_i$ has $0 \in g_i(\mathbf{X})$, the box
   straddles the boundary $g_i(\mathbf{x}) = 0$. GlobSol performs
   *peeling* [1, §6.5]: split $\mathbf{X}$ into
     - $\mathbf{X}_{\text{peel}} = \mathbf{X} \cap \{g_i(\mathbf{x})
       \in [-\varepsilon, 0]\}$ — a thin slab along the active
       boundary;
     - $\mathbf{X}_{\text{int}} = \mathbf{X} \cap \{g_i(\mathbf{x})
       \leq -\varepsilon\}$ — the strict interior.
   $\mathbf{X}_{\text{peel}}$ is added to a separate list of
   $\varepsilon$-boxes (boundary-tangent candidates).
   $\mathbf{X}_{\text{int}}$ is continued through the pipeline with
   $g_i$ treated as inactive. See `constrained.md` for the active-set
   logic.

6. *Local search (upper bound).*
   From a feasible midpoint, a floating-point local SQP or penalty
   method is run for a few steps; if it terminates at a feasible
   $\mathbf{x}^*$, $\overline{f}$ is updated by $\sup
   f(\mathbf{x}^*)$. GlobSol historically used CFSQP and, optionally,
   LANCELOT [2].

7. *Bisection.*
   The box component with largest *smear* (Kearfott's version of
   Ratz's rule [6], adapted to the Fritz John Jacobian) is bisected.

8. *Termination.*
   Either the priority queue empties or every remaining box has
   $\overline{f} - \underline{F} < \text{tol}$. The output is a list
   of verified Fritz John boxes plus a list of $\varepsilon$-boxes
   along active boundaries [2].

### $\varepsilon$-boxes

An $\varepsilon$-box is a narrow region along an active constraint
boundary whose width cannot be reduced below $\varepsilon$ because the
problem is tangent there (interval Newton cannot strictly-include a
root on a manifold of codimension $< n$) [1, §6.5]. GlobSol returns
these as "boundary-candidate" boxes: guaranteed to contain a
minimiser if one exists, but with width reflecting the tangent
direction rather than numerical slack.

### Peeling vs. slack-variable formulation

Two ways to treat inequalities:

- **Peeling** (Kearfott) [1]: keep $g_i(\mathbf{x}) \leq 0$ literal;
  split boxes into active/inactive slabs. Simple, but leaves the
  $\varepsilon$-box wart.
- **Slack variables** (Hansen–Walster) [4]: replace
  $g_i(\mathbf{x}) \leq 0$ with $g_i(\mathbf{x}) + s_i = 0$, $s_i
  \geq 0$, and process a larger but purely equality-constrained
  system. Avoids peeling but increases dimension and often
  conditioning.

GlobSol uses peeling [1]; ALIAS and IBEX use mixtures;
Hansen–Walster (2003) [4] advocates slack variables for smooth
problems.

### Active-set logic

For each constraint at each box GlobSol maintains one of four flags
[1, §6.3]:

- **inactive**: $\sup g_i(\mathbf{X}) < 0$. Drop from Fritz John
  equations.
- **active-on-interior**: $0 \in g_i(\mathbf{X})$ but the manifold
  $g_i = 0$ intersects $\mathbf{X}$'s interior. Peeling applies.
- **active-on-face**: the manifold coincides with a face of the
  initial bound box $\mathbf{X}_0$. Handled by standard interval
  Newton on a lower-dimensional face.
- **undetermined**: $0 \in g_i(\mathbf{X})$ but activity cannot be
  decided yet; defer.

### Implementation notes

GlobSol is Fortran 95 with the INTLIB_90 interval library [2, 7].
Kearfott's user guide [2] documents the CDLVAR / CDLLHS type system
used to describe objectives and constraints, and the text-format "box
data file" (DT1) that carries the search region and tolerances.
Source is distributed from Kearfott's homepage under the Boost
license; per this wiki's licensing rule we rely on the book and
published papers for the algorithmic description rather than reading
the source.

### Sharp edges

- **Dimension inflation.** The joint $(\mathbf{x}, \mathbf{u},
  \mathbf{v})$ box can have dimension 2–3x that of $\mathbf{x}$
  alone, and interval Newton cost scales as $O(d^3)$.
  GlobSol therefore prunes multipliers aggressively via
  complementarity before the Newton step [1, §6.4].

- **Scaling of $u_0$.** The Fritz John $u_0 = 0$ case (degenerate
  constraints) is a known pathology — the preconditioner becomes
  singular. GlobSol detects this via a condition-number heuristic
  and switches to KKT (assuming a constraint qualification) on the
  suspect box [1, §6.4].

- **Peeling depth.** Recursively peeling can generate arbitrarily
  many $\varepsilon$-boxes near a vertex of the feasible region.
  Kearfott (1996, §6.5) [1] caps peeling depth and merges adjacent
  $\varepsilon$-boxes.

- **Existence of feasible points.** Before committing to a peeled
  equality slab, GlobSol verifies that the induced
  equality-constrained system actually has a root via the
  strict-inclusion test of the interval Newton operator [5].

## References

1. **Kearfott, R. B. (1996)**. *Rigorous Global Search: Continuous
   Problems*. Kluwer Academic Publishers, Nonconvex Optimization and
   its Applications vol. 13.
   DOI: https://doi.org/10.1007/978-1-4757-2495-0
   Chapters 5 (unconstrained) and 6 (constrained).

2. **Kearfott, R. B. (ca. 2009)**. "GlobSol user guide." Technical
   report, University of Louisiana at Lafayette. Describes
   installation, the Fortran 95 problem-description format
   (CDLVAR / CDLLHS / CDLINEQ / CDLEQ), the DT1 box-data file, and
   uses the INTLIB_90 interval library. States that GlobSol is
   distributed under the Boost license.
   Local PDF: `https://interval.louisiana.edu/preprints/GlobSol-user-guide-preprint.pdf`.

3. **Hansen, E. R., and Sengupta, S. (1981)**. "Bounding solutions of
   systems of equations using interval analysis." *BIT* **21**,
   203–211. DOI: https://doi.org/10.1007/BF01933164

4. **Hansen, E. R., and Walster, G. W. (2003/2004)**. *Global
   Optimization Using Interval Analysis*, 2nd ed. Marcel Dekker.
   ISBN 978-0-8247-4059-7.

5. **Kearfott, R. B. (2006)**. "On proving existence of feasible
   points in equality-constrained optimization problems."
   *Mathematical Programming* **107**, 155–173.
   DOI: https://doi.org/10.1007/s10107-005-0638-8
   Existence-proof step used before the Fritz John Newton iteration.

6. **Ratz, D., and Csendes, T. (1995)**. "On the selection of
   subdivision directions in interval branch-and-bound methods for
   global optimization." *Journal of Global Optimization* **7**(2),
   183–207. DOI: https://doi.org/10.1007/BF01097060

7. **Kearfott, R. B., and Novoa III, M. (1990)**. "Algorithm 681:
   INTBIS, a portable interval Newton/bisection package." *ACM
   Transactions on Mathematical Software* **16**, 152–157. Precursor
   to GlobSol's root-finding core.
   DOI: https://doi.org/10.1145/79505.79509

8. **Neumaier, A. (2004)**. "Complete search in continuous global
   optimization and constraint satisfaction." *Acta Numerica* **13**,
   271–369. Survey including GlobSol; §§5–6 contrast Kearfott's and
   Hansen's approaches.
   DOI: https://doi.org/10.1017/S0962492904000194
   Local PDF: `http://arnold-neumaier.at/ms/glopt03.pdf`.

9. **Kearfott, R. B. (2003)**. "An overview of the GlobSol package
   for verified global optimization." *Computing* **72**, 181–193.
   Local PDFs: `https://interval.louisiana.edu/preprints/2003_symbolic_analysis_of_GO.pdf`,
   `https://interval.louisiana.edu/preprints/validated_global_optimization_search_comparisons.pdf`.

10. **Kearfott, R. B. (1991)**. "An interval branch and bound
    algorithm for bound constrained optimization problems."
    *Journal of Global Optimization* **2**, 259–280.
    DOI: https://doi.org/10.1007/BF00121900
    Local PDF: `https://interval.louisiana.edu/preprints/1991-bound-constrained.pdf`.

11. **Kearfott, R. B. (2010)**. "Interval computations, rigour and
    non-rigour in deterministic continuous global optimization."
    *Optimization Methods and Software* **26**(2), 259–279.
    Local PDFs: `https://interval.louisiana.edu/preprints/2010-alternative-GO-paradigm.pdf`,
    `https://interval.louisiana.edu/preprints/interval-methods-in-mathematical-programming.pdf`.

### Software link

- Page on GlobSol: `../software/globsol.md`.

### Local PDFs

- `https://interval.louisiana.edu/preprints/GlobSol-user-guide-preprint.pdf`
- `https://interval.louisiana.edu/preprints/2003_symbolic_analysis_of_GO.pdf`
- `https://interval.louisiana.edu/preprints/2010-alternative-GO-paradigm.pdf`
- `https://interval.louisiana.edu/preprints/validated_global_optimization_search_comparisons.pdf`
- `https://interval.louisiana.edu/preprints/1991-bound-constrained.pdf`
- `https://interval.louisiana.edu/preprints/big_constrai.pdf`
- `https://interval.louisiana.edu/preprints/constrai.pdf`
- `https://interval.louisiana.edu/preprints/2012-perturb-to-feasibility.pdf`
- `https://interval.louisiana.edu/preprints/interval-methods-in-mathematical-programming.pdf`
- `http://arnold-neumaier.at/ms/glopt03.pdf`
