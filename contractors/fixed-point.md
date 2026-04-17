# Constraint propagation as a fixed point

*The AC3 work queue, adapted for interval CSPs. Where HC3, HC4, and
HC4-Newton fit in.*

## Informal overview

A numerical CSP is a constraint network: variables, constraints, and the
"mentions" relation between them [1]. Propagating interval contractors
through such a network is, algorithmically, an AC3-style iteration — a work
queue of (constraint, variable) pairs that might yet yield a
contraction [1, 2].

The fixed point of running contractors over a constraint network to
stability is:

1. **Well-defined.** Boxes form a complete lattice under inclusion; each
   contractor is reductive, so the sequence of iterates converges in the
   Hausdorff sense on boxes [3].

2. **Reached efficiently by AC3.** Only re-visit a constraint when some
   variable it mentions has been tightened since the last visit [1]. This
   avoids the $O(m^2)$ naive double-loop and gives amortised linear
   behaviour per "true" contraction event.

3. **Terminated in floating point by an $\varepsilon$ criterion.** Exact
   fixed points are rarely reached in floating-point arithmetic; practice
   is to stop when the relative width reduction per iteration falls below
   a tolerance [4, §14].

The classical algorithms HC3, HC4, and HC4-Newton are all AC3-driven fixed
points of a specific revise operator [2, 5, 6]:

- **HC3:** decompose every constraint into ternary primitives
  ($z = x + y$, $z = x \cdot y$, $z = f(x)$ for each unary $f$), add fresh
  "projection" variables, and propagate only primitive projections [6, 7].
  Linear but with heavy constant factors due to temporary variables.

- **HC4:** work on the original expression DAG directly, using the
  HC4-Revise forward–backward algorithm as the revise operator [2]. Same
  fixed point, smaller constant, no auxiliary variables.

- **HC4-Newton:** HC4 plus an interval Newton contractor invoked when HC4
  stalls [8]. The Newton contractor is not per-constraint but system-wide
  (multivariate), so it does not fit the pure AC3 schema — it is invoked as
  a separate post-processor each time HC4 reaches its own fixed point [8, 9].

## Detailed treatment

### The constraint network view

A CSP is $(V, D, C)$ with:

- $V = \{x_1, \ldots, x_n\}$ — variables;
- $D = \mathbb{IR}^n$ — box domains, initially $\mathbf{X} = \mathbf{X}_1 \times \cdots \times \mathbf{X}_n$;
- $C = \{c_1, \ldots, c_m\}$ — constraints, each with a
  $\mathrm{vars}(c_j) \subseteq V$ mentioning subset.

Given a per-constraint contractor $\mathrm{Revise}(c, \mathbf{X})$
(HC4-Revise [2], BoxNarrow [5], Mohc [10], ...) the global contractor is the
fixed point of iterated revision [3].

### AC3 for interval CSPs

    procedure Propag(C = {c_1,...,c_m}, X):
        Q := {(c_j, i) : j = 1..m, i ∈ vars(c_j)}     # initial work set
        while Q ≠ ∅:
            pick and remove (c, i) from Q
            X_old := X
            X := Revise(c, X)
            if X = ∅: return ∅
            for each variable x_k s.t. X_k ⊂ (X_old)_k:   # strictly tighter
                for each constraint c' ≠ c with x_k ∈ vars(c'):
                    Q := Q ∪ {(c', k)}
        return X

Two common variants of the work queue [1, 2]:

- **Constraint-level revise.** $\mathrm{Revise}(c, \mathbf{X})$ revises
  constraint $c$ across *all* its variables; the queue is $\{c : c \in C\}$
  and re-enqueue happens on any variable tightening. Simpler; what HC4
  usually implements [2].
- **(constraint, variable) pairs.** Finer granularity, used when $\mathrm{Revise}$
  is BoxNarrow (which is naturally per-variable) [5].

### Termination and stopping criteria

The iteration always terminates in exact arithmetic because the sequence of
boxes is strictly decreasing under $\subset$ and there are only finitely
many distinct floating-point boxes in a given precision [3, 4].

In practice one stops on:

- $w(\mathbf{X}_k^{\mathrm{new}}) \ge (1 - \delta)\, w(\mathbf{X}_k^{\mathrm{old}})$
  for every $k$ — the box did not contract by more than a fraction $\delta$
  this pass. IBEX's default $\delta \approx 0.01$ [11].
- Empty-box detection ($\mathbf{X} = \varnothing$) — the CSP is inconsistent
  on the current box; the solver can prune the search branch [4, §14].
- An upper bound on iterations, as a safety net.

Neumaier [4, §14] stresses that "from a practical point of view, it is not
advisable to apply the available rules until the fixed point is reached",
because frequently the first few reductions are substantial and later ones
only reduce the box by tiny fractions. The stopping ratio $\delta$ interacts
with solver-wide progress: too tight and propagation burns cycles for
marginal gain; too loose and downstream contractors (Mohc [10], 3B [12]) may
be starved of the input they need. IBEX exposes this as a tunable [11].

### HC3 vs HC4

HC3 (Benhamou [7]; Older and Vellino [6]) predates HC4 and decomposes every
constraint into ternary primitives. For example, $x^2 + y = z$ introduces a
fresh $t_1$ with the primitive constraint $t_1 = x^2$, leaving the original
as $t_1 + y = z$.

Then propagate only on primitives. Each primitive projection is *exact* (no
expression-level dependency problem), so HC3 achieves the same hull
consistency as HC4 in exact arithmetic [2, 13]. In floating-point, HC3 can
be very slightly tighter because each primitive uses a small, fixed number
of operations with controlled rounding.

HC4 avoids auxiliary variables by working directly on the expression
DAG [2, 14]. The HC4-Revise forward–backward captures the same information
as the HC3 primitive cascade with lower overhead and (usually) less memory.
For implementations with mature operator libraries, HC4 is the dominant
choice; HC3 is mostly of historical interest.

### HC4-Newton

Pure HC4 cannot exploit global information across multiple constraints —
each constraint is revised independently [2]. A multivariate interval Newton
(Krawczyk or Hansen–Sengupta) does use global information, because its
Jacobian couples all variables [9].

HC4-Newton is the contractor

$$
\mathrm{HC4\text{-}Newton} \;:=\; \bigl(\mathrm{fixpoint}(\mathrm{HC4}, \mathrm{ratio} = \delta) \circ \mathrm{CtcNewton}\bigr)^{\ast},
$$

— apply HC4 to its own near-fixed-point, then one step of multivariate
Newton, and repeat until neither tightens [8]. Newton contracts best near
isolated solutions where its Jacobian is well-conditioned; HC4 contracts
best when constraints are far from each other's feasible sets. Composing
them gives the "workhorse" propagator in IBEX's `DefaultSolver` [11].

Interaction with the fixed-point loop:

    procedure HC4_Newton(C, X):
        loop:
            X_old := X
            X := Propag(C, X)                     # HC4 to fixpoint
            if X = ∅: return ∅
            X := Newton(C, X)                     # one pass (or fixpoint) of Newton
            if X = ∅: return ∅
            if w(X) > (1-δ) w(X_old): break       # no further progress
        return X

The outer loop is a *contractor over contractors* and uses the same
`fixpoint` combinator as the HC4 inner loop. In the Chabert–Jaulin
algebra [3] it is literally $(\mathrm{HC4} \circ \mathrm{Newton})^{\ast}$.

### Termination conditions revisited

For a contractor $C = C_1 \circ C_2$, $C^\ast$ can fail to converge in
finitely many steps even in exact arithmetic if $C$ has a fixed point
$\mathbf{X}^\ast$ that is a *chain limit* — a strictly decreasing sequence
of boxes with intersection $\mathbf{X}^\ast$ [3]. With rational arithmetic
and finite precision this is not an issue, but with symbolic arithmetic
(e.g. `Rational{BigInt}`) it can be, and the stopping criterion is
load-bearing.

Neumaier gives a classic slow-convergence example: the pair of constraints
$x_1 + x_2 = 0$ and $x_1 - q x_2 = 0$ with $q \in {]0, 1[}$ has a unique
fixed point, but simple reduction reduces the volume in each step only by a
factor of $q$ [4, §14]. For $q$ close to one, this is very inefficient
compared to, say, a linear programming relaxation, which gives the result
immediately.

### Contractor-algebra view of the fixed point

Chabert and Jaulin's $C^\ast$ is the fixed-point combinator [3]. Propag is
the fixed point of the intersection contractor $\bigcap_j C_{c_j}$ using an
efficient revise-on-change schedule [2]. Algebraically,

$$
\mathrm{Propag}(C_1, \ldots, C_m) \;=\; \left(\,C_1 \cap C_2 \cap \cdots \cap C_m\,\right)^{\ast}.
$$

The $\ast$ is the fixpoint; the $\cap$ is the intersection combinator [3].
The AC3 queue [1] is an implementation of the "$\cap$ then $\ast$" operator;
semantically it is indistinguishable from naive nested iteration.

### API implications for Julia

A clean Julia design separates:

- `revise(C, X)` — one pass of a contractor, no iteration. The user-facing
  functor.
- `fixpoint(C; ratio=0.01, maxiter=∞)` — higher-order combinator that wraps
  any contractor in an iteration loop with a stopping criterion. Returns a
  contractor [3].
- `propagate(Cs; ratio=0.01)` — an AC3 scheduler over a collection of
  contractors, exploiting the "revise on dependent-variable change"
  rule [1, 2]. This is the specialised efficient implementation of
  `fixpoint(intersect(Cs...))`.
- `compose(C1, C2)`, `intersect(C1, C2)`, `union(C1, C2)`, `restrict(C, Y)`
  — the algebra [3].

This mirrors IBEX's architecture (`CtcFixPoint`, `CtcPropag`, `CtcCompo`,
`CtcUnion`, `CtcInter`) [11] while making the higher-order combinators look
like Julia functions rather than C++ class hierarchies.

### Pitfalls

- **Revise-queue bookkeeping.** The "re-enqueue on variable change" logic
  is finicky; an off-by-one (failing to re-enqueue the constraint just
  revised) can prevent termination or, worse, lead to incorrect fixed
  points [1, 2]. Unit-test with tiny CSPs whose fixed points are known by
  hand.
- **Floating-point non-termination.** Two constraints each contracting the
  same variable by $\varepsilon$ in alternation can loop forever in theory.
  The `ratio` cutoff is a safety mechanism; do not omit it [4, §14].
- **Order-dependence.** AC3 with FIFO and AC3 with LIFO reach the same
  fixed point but may take different iteration counts [1]. Document your
  choice and expose it as a tunable.
- **Composition with strong contractors.** Putting a BoxNarrow inside an
  AC3 loop is nearly always worse than running HC4 to fixpoint, then
  BoxNarrow as a post-processor [2, 5]. The algebra lets you express
  either; only one is efficient.

## References

1. Mackworth, A. K. (1977). *Consistency in networks of relations.*
   Artificial Intelligence 8(1):99–118. Introduces AC3.
2. Benhamou, F., Goualard, F., Granvilliers, L. and Puget, J.-F. (1999).
   *Revising hull and box consistency.* In *Proc. ICLP*, pp. 230–244, MIT
   Press. HC4.
3. Chabert, G. and Jaulin, L. (2009). *Contractor programming.* Artificial
   Intelligence 173(11):1079–1100. Puts the fixed-point loop in the
   contractor algebra.
4. Neumaier, A. (2004). *Complete search in continuous global optimization
   and constraint satisfaction.* Acta Numerica 13:271–369, §14 "Constraint
   propagation". Cambridge University Press. In particular the slow
   convergence example $x_1 + x_2 = 0$, $x_1 - q x_2 = 0$.
   **Local PDF:** `http://arnold-neumaier.at/ms/glopt03.pdf`.
5. Benhamou, F., McAllester, D. and Van Hentenryck, P. (1994).
   *CLP(Intervals) revisited.* In *Proc. ILPS*, pp. 124–138, MIT Press.
   BoxNarrow and box consistency.
6. Older, W. and Vellino, A. (1993). *Constraint arithmetic on real
   intervals.* In F. Benhamou and A. Colmerauer (eds.), *Constraint Logic
   Programming: Selected Research*, MIT Press. The origin of
   interval AC3-style propagation.
7. Benhamou, F. (1995). *Interval constraint logic programming.* In A.
   Podelski (ed.), *Constraint Programming: Basics and Trends*, LNCS 910,
   pp. 1–21, Springer.
8. Van Hentenryck, P., Michel, L. and Deville, Y. (1997). *Numerica: A
   Modeling Language for Global Optimization.* MIT Press. Combines HC
   propagation with interval Newton.
9. Kearfott, R. B. (1996). *Rigorous Global Search: Continuous Problems.*
   Kluwer Academic. Reference for Krawczyk / Hansen–Sengupta Newton
   operators.
10. Araya, I., Trombettoni, G. and Neveu, B. (2010). *Exploiting
    monotonicity in interval constraint propagation.* In *Proc. AAAI 2010*,
    pp. 9–14.
11. IBEX user manual, *CtcPropag* and *CtcFixPoint* sections.
    http://www.ibex-lib.org/doc/contractor.html
12. Lhomme, O. (1993). *Consistency techniques for numeric CSPs.* In *Proc.
    IJCAI*, pp. 232–238. Morgan Kaufmann.
13. Collavizza, H., Delobel, F. and Rueher, M. (1999). *Comparing partial
    consistencies.* Reliable Computing 5(3):213–228.
14. Schichl, H. and Neumaier, A. (2005). *Interval analysis on directed
    acyclic graphs for global optimization.* J. Global Optimization
    33(4):541–562.
    **Local PDF:** `http://arnold-neumaier.at/ms/dag.pdf`.
15. Granvilliers, L. and Benhamou, F. (2006). *Algorithm 852: RealPaver — an
    interval solver using constraint satisfaction techniques.* ACM TOMS
    32(1):138–156. RealPaver's propagation architecture.
