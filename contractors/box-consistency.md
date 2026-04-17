# BoxNarrow and Box consistency

*One variable at a time, univariate interval Newton to shave away infeasible
ends.*

## Informal overview

HC4-Revise processes a constraint as an expression tree and suffers from the
dependency problem whenever a variable occurs more than once [1]. **Box
consistency** is an alternative definition of local consistency that
sidesteps this by asking, for one variable $x_i$ at a time: is there a value
$a \in \mathbf{X}_i$ such that the constraint $c(\mathbf{x})$, with every
other variable replaced by its full interval, could be satisfied when
$x_i = a$? [2, 3].

If no such $a$ exists in the neighbourhood of the lower endpoint of
$\mathbf{X}_i$, shave the lower endpoint. Repeat from the upper end. The tool
used to decide "could be satisfied" is **univariate interval Newton** on the
*projection* constraint

$$
c_i(x_i) \;:=\; f_c\bigl(\mathbf{X}_1, \ldots, \mathbf{X}_{i-1}, x_i, \mathbf{X}_{i+1}, \ldots, \mathbf{X}_n\bigr) \ni 0,
$$

i.e., the function obtained by freezing all other variables to their current
intervals [1, 2]. Even though $c_i$ is a relation between $x_i$ and an
interval-valued image, the univariate Newton iteration on it is well-defined
and cheap, and gives a contractor — `BoxNarrow` — that is strictly stronger
than HC4-Revise on multi-occurrence constraints [1].

Because each variable is processed independently with its own univariate
solver, the dependency problem for that variable's occurrences is folded into
the interval evaluation of $c_i$ once, without the pessimism cascading
through the DAG. That is why box consistency can be tighter than hull
consistency even when using the same natural-extension interval arithmetic
underneath [1, 4].

The algorithm and the *box consistency* terminology are due to Benhamou,
McAllester and Van Hentenryck [2]. The operational form — `BoxNarrow` — was
refined by Van Hentenryck, Michel and Deville in *Numerica* [3] and
rephrased by Benhamou et al. in the 1999 paper that introduced HC4 [1].

## Detailed treatment

### Box consistency, formally

Let $c(x_1, \ldots, x_n)$ be a numerical constraint and
$\mathbf{X} = \mathbf{X}_1 \times \cdots \times \mathbf{X}_n$ a box. Define
the **$i$-th projection**
$c^{(i)}_{\mathbf{X}} : \mathbb{IR} \to \{\text{true}, \text{false}, \text{unknown}\}$
by

$$
c^{(i)}_{\mathbf{X}}(a) \;:=\; [c]\bigl(\mathbf{X}_1, \ldots, \mathbf{X}_{i-1}, \{a\}, \mathbf{X}_{i+1}, \ldots, \mathbf{X}_n\bigr),
$$

where $[c](\cdot)$ is the natural-extension interval evaluation of $c$ on its
arguments and we ask whether the resulting interval contains $0$ (for
equalities) or intersects $(-\infty, 0]$ (for inequalities) [2, 3].

$\mathbf{X}$ is **box-consistent** with respect to $c$ and coordinate $i$ iff
$c^{(i)}_{\mathbf{X}}(\underline{x_i}) \in \{\text{true}, \text{unknown}\}$
and $c^{(i)}_{\mathbf{X}}(\overline{x_i}) \in \{\text{true}, \text{unknown}\}$,
where $\underline{x_i}, \overline{x_i}$ denote the lower and upper endpoints
of $\mathbf{X}_i$ [2]. That is, neither endpoint of $\mathbf{X}_i$ has been
*proved* infeasible by natural extension when other variables range over
their full intervals. $\mathbf{X}$ is *box-consistent* if it is
box-consistent for every coordinate and every constraint.

Box consistency is **strictly stronger** than hull consistency for
multi-occurrence constraints, and coincides with hull consistency when every
variable occurs at most once [1, 4]. The strength comes from the fact that
$c^{(i)}_{\mathbf{X}}(a)$ uses a *thin* $\{a\}$ interval for $x_i$, so the
dependency problem for $x_i$'s occurrences vanishes — all occurrences
collapse onto the same point [1].

### BoxNarrow: univariate Newton on the projection

The **BoxNarrow** contractor for constraint $c$ and variable $x_i$
proceeds [1]:

    procedure BoxNarrow(c, i, X):
        a := lower(X_i)                           # lower endpoint
        X_i := shave_left(c, i, X, a)
        if X_i = ∅: return ∅
        b := upper(X_i)                           # upper endpoint (possibly new)
        X_i := shave_right(c, i, X, b)
        return X with coordinate i set to X_i

where `shave_left` pushes the lower bound rightward as long as univariate
Newton proves infeasibility near it, and symmetrically for `shave_right`.

The heart of shaving is a single **univariate interval Newton step** on
$c^{(i)}_{\mathbf{X}}$. For an equation, the step is

$$
a' \;:=\; \operatorname{mid}(a) \;-\; \frac{[c](a)}{[c'](\mathbf{X}_i, i)},
$$

where [5]:

- $\operatorname{mid}(a)$ is the midpoint (a thin interval at the centre of
  the current interval for $a$);
- $[c](a)$ is the natural extension of $c$ with $x_i = a$ and other variables
  at their full intervals;
- $[c'](\mathbf{X}_i, i)$ is the natural extension of the partial derivative
  $\partial c / \partial x_i$ over the entire $\mathbf{X}_i$ (and full
  intervals for the other variables);
- the division is **extended interval division**, producing up to two
  disjoint intervals if $0 \in [c'](\mathbf{X}_i, i)$ [6].

For left-shaving:

- Take a narrow *probing* interval at the left end of $\mathbf{X}_i$, say
  $\mathbf{A} = [\underline{x_i}, \underline{x_i} + \delta]$ with $\delta$ a
  small fraction of $w(\mathbf{X}_i)$ [1].
- Run one Newton step on $\mathbf{A}$. The result $\mathbf{A}'$ is either:
  - empty — the probe is certifiably infeasible; discard it and move the
    lower bound rightward to the right endpoint of $\mathbf{A}$;
  - disjoint from $\mathbf{A}$ — same, infeasible at the probe, shift;
  - non-empty inside $\mathbf{A}$ — cannot prove infeasibility; stop shaving.
- Repeat until either we cannot prove infeasibility or $\mathbf{X}_i$ is
  empty.

In practice the Benhamou–McAllester–Van Hentenryck formulation uses a
**linear bisection on the endpoint** — bisect the probe, run Newton, keep
halving until either infeasibility is proved on a big enough slice or the
slice is smaller than a user-set $\varepsilon$ [2]. The 1999 Benhamou et al.
reformulation presents this as running univariate Newton to a
quasi-fixed-point on the sub-box $[\underline{x_i}, \underline{x_i} + \delta]$
rather than on the full $\mathbf{X}_i$ [1].

### Relationship to HC4 and the trade-off

- **Strength.** Box consistency $\supset$ hull consistency (strictly, on
  multi-occurrence constraints) [1, 4].
- **Per-call cost.** HC4-Revise is far cheaper than BoxNarrow: one
  forward-backward DAG pass versus many univariate Newton iterations per
  variable [1, 7].
- **Memory.** Both $O(|E|)$ for the DAG plus $O(n)$ for the box.
- **Dependency problem.** BoxNarrow evaluates with $\{a\}$ for the target
  variable, which *eliminates* dependency on that variable; HC4-Revise can
  only mitigate it via Mohc or DAG sharing [8, 9].

In IBEX [10] the two are combined: `CtcHC4` for cheap first-pass propagation,
followed by `CtcBoxNarrow` to tighten the hard constraints. The `CtcCompo`
combinator from the contractor algebra is the standard way to express
this [11].

### Interactions with the contractor algebra

$\mathrm{BoxNarrow}(c, i)$ is a contractor for
$\{\,\mathbf{x} : c(\mathbf{x}) \text{ holds}\,\}$ in the Chabert–Jaulin
sense [11]: $C(\mathbf{X}) \subseteq \mathbf{X}$ by construction, and
$\mathbf{X} \cap S \subseteq C(\mathbf{X})$ because the only points shaved
are those provably infeasible by natural extension. It is monotone (shaving
a larger box can only go further) and thin-preserving (a thin box at a
feasible point is unchanged), but it is generally *not idempotent* —
repeated applications can tighten again after intervening contractors change
the other variables [1, 11].

Iterating BoxNarrow over all $(c, i)$ pairs to a fixed point is exactly the
**box consistency** enforcement algorithm [1, 2]. Its fixed point is the
interval hull of the box-consistent subbox of $\mathbf{X}$. Note that unlike
HC4 with an AC3 queue, the iteration here benefits *little* from a smart
revision queue, because BoxNarrow on $(c, i)$ is affected by tightening of
*any* other variable that appears in $c$. The queue discipline in practice
is: revise $(c, i)$ whenever any $\mathbf{X}_j$, $j \ne i$, in $c$ has
changed [1].

### Practical pitfalls

- **Derivative availability.** BoxNarrow requires $\partial c / \partial x_i$.
  In IBEX this comes from a symbolic differentiation of the expression
  DAG [10]. A Julia implementation can use ForwardDiff.jl on the
  interval-valued evaluator, or lift the symbolic derivative out of the DAG,
  as done in the DAG interval-analysis framework of Schichl and
  Neumaier [12].

- **Extended division and bifurcation.** When $0 \in [c']$ the Newton step
  bifurcates [6]. For shaving this is benign — if one branch is empty, shift;
  if both branches are non-empty, stop shaving (cannot prove infeasibility).

- **Shaving step size.** Too small a $\delta$ means many slow iterations; too
  large means Newton rarely proves infeasibility. IBEX uses a ratio
  parameter (default $0.1$ of $w(\mathbf{X}_i)$) with an $\varepsilon$
  cap [10]; Neumaier [13, §14] suggests "perhaps try to shave away 10% of
  the length of an interval" as the canonical heuristic.

- **Higher-order roots.** Near a multiple root the derivative interval
  straddles zero and Newton cannot prove infeasibility [5]. BoxNarrow stops
  cleanly in this case; the tightening of multiple roots is delegated to
  shaving (3B) or to a global solver's bisection.

- **Multivariate generalisation.** A single multivariate Newton on the whole
  box is a different contractor, `CtcNewton` [5]. It is cheaper to apply once
  but weaker for shaving because it does not use the full thin-variable
  substitution. The two are usually combined.

## References

1. Benhamou, F., Goualard, F., Granvilliers, L. and Puget, J.-F. (1999).
   *Revising hull and box consistency.* In *Proc. International Conference on
   Logic Programming (ICLP)*, pp. 230–244, MIT Press.
2. Benhamou, F., McAllester, D. and Van Hentenryck, P. (1994).
   *CLP(Intervals) revisited.* In *Proc. International Logic Programming
   Symposium (ILPS)*, pp. 124–138, MIT Press.
3. Van Hentenryck, P., Michel, L. and Deville, Y. (1997). *Numerica: A
   Modeling Language for Global Optimization.* MIT Press. Box consistency
   and BoxNarrow are presented in Chapters 3–4.
4. Collavizza, H., Delobel, F. and Rueher, M. (1999). *Comparing partial
   consistencies.* Reliable Computing 5(3):213–228.
5. Kearfott, R. B. (1996). *Rigorous Global Search: Continuous Problems.*
   Kluwer Academic.
6. Hickey, T., Ju, Q. and van Emden, M. H. (2001). *Interval arithmetic:
   from principles to implementation.* Journal of the ACM 48(5):1038–1068.
7. Granvilliers, L. and Benhamou, F. (2006). *Algorithm 852: RealPaver — an
   interval solver using constraint satisfaction techniques.* ACM TOMS
   32(1):138–156.
8. Araya, I., Trombettoni, G. and Neveu, B. (2010). *Exploiting monotonicity
   in interval constraint propagation.* In *Proc. AAAI 2010*, pp. 9–14.
9. Schichl, H. and Neumaier, A. (2005). *Interval analysis on directed
   acyclic graphs for global optimization.* J. Global Optimization
   33(4):541–562.
   **Local PDF:** `http://arnold-neumaier.at/ms/dag.pdf`.
10. IBEX user manual, *Box consistency* section.
    http://www.ibex-lib.org/doc/contractor.html
11. Chabert, G. and Jaulin, L. (2009). *Contractor programming.* Artificial
    Intelligence 173(11):1079–1100.
12. Schichl, H. and Neumaier, A. (2005). As above.
13. Neumaier, A. (2004). *Complete search in continuous global optimization
    and constraint satisfaction.* Acta Numerica 13:271–369, §14. Cambridge
    University Press.
    **Local PDF:** `http://arnold-neumaier.at/ms/glopt03.pdf`.
