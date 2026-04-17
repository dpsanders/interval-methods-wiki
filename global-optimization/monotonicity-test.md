# Monotonicity test

## Informal overview

The monotonicity test is the cheapest and most powerful accelerator in
any interval global optimiser [1, 2, 3]. For a smooth $f : \mathbb{R}^n
\to \mathbb{R}$, if the interval gradient enclosure $G_i(\mathbf{X})$
has $\inf G_i(\mathbf{X}) > 0$ or $\sup G_i(\mathbf{X}) < 0$, then $f$
is strictly monotone in coordinate $x_i$ across all of $\mathbf{X}$,
so the minimum over $\mathbf{X}$ lies on one of the two faces $x_i =
\inf X_i$ or $x_i = \sup X_i$. If that face lies in the *interior* of
the initial search box $\mathbf{X}_0$, it cannot host an interior
minimum of $f$ and the entire box is discarded — at the cost of one
interval-gradient evaluation. When the face belongs to the boundary
of $\mathbf{X}_0$ the box is contracted to that face (a
lower-dimensional sub-box) and processing continues. In practice this
one test eliminates ~90% of boxes on well-behaved problems and is
responsible for most of Hansen-style algorithms' sub-linear empirical
cost [4]. A slope-based variant (replacing the gradient with a slope
matrix through $\operatorname{mid} \mathbf{X}$) tightens the test in
regions where the gradient has large dependency [5, 6]. The catch is
that it does nothing where the gradient contains zero — precisely
where minimisers live — so the test must be combined with interval
Newton to finish [3].

## Detailed treatment

### Setup

Let $f : \mathbf{X}_0 \subset \mathbb{R}^n \to \mathbb{R}$ be $C^1$,
and $\mathbf{G} : \mathbb{IR}^n \to \mathbb{IR}^n$ an interval
enclosure of $\nabla f$. For a current box $\mathbf{X} \subset
\mathbf{X}_0$:

$$
\mathbf{G}(\mathbf{X}) = (G_1(\mathbf{X}), \ldots, G_n(\mathbf{X}))
\supseteq \{ \nabla f(\mathbf{x}) : \mathbf{x} \in \mathbf{X} \}.
$$

### Component-wise test

For each $i \in \{1, \ldots, n\}$ [1]:

- If $\inf G_i(\mathbf{X}) > 0$, then $\partial_i f(\mathbf{x}) > 0$
  everywhere on $\mathbf{X}$, so the minimum over $\mathbf{X}$ has
  $x_i = \inf X_i$.
- If $\sup G_i(\mathbf{X}) < 0$, the minimum has $x_i = \sup X_i$.
- Otherwise ($0 \in G_i(\mathbf{X})$): no information.

After applying the test, replace $X_i$ with the point $\inf X_i$ or
$\sup X_i$ respectively.

### Interior vs. boundary

Define the *active-on-$\mathbf{X}_0$ face* predicate: does the pinned
endpoint of $X_i$ coincide with the boundary of $\mathbf{X}_0$ in
coordinate $i$?

- **If the pinned endpoint coincides with $\mathbf{X}_0$'s boundary**,
  the reduced box is still a candidate region for a minimum of $f$
  over $\mathbf{X}_0$ (now constrained to the boundary face).
  Continue the algorithm on the reduced box. This captures
  boundary-seated minima.

- **If the pinned endpoint lies in the open interior of
  $\mathbf{X}_0$**, no interior stationary point of $f$ exists
  anywhere in $\mathbf{X}$: the gradient does not vanish on
  $\mathbf{X}$, and the minimum over $\mathbf{X}$ lies on a face that
  is itself interior to $\mathbf{X}_0$ and therefore not a candidate
  for the global minimum over $\mathbf{X}_0$. Discard $\mathbf{X}$
  entirely.

This asymmetry makes the test so productive on unconstrained problems:
most boxes have at least one coordinate with non-zero-containing
gradient that is *not* on $\mathbf{X}_0$'s boundary, so most boxes
are eliminated outright [2, 3].

### Pseudocode

```
function monotonicity_test(G, X, X0):
    for i in 1..n:
        if inf G_i(X) > 0:
            if inf X_i > inf X0_i:         # pinned to interior of X0
                return :discard
            X_i <- inf X_i                 # collapse to face of X0
        elif sup G_i(X) < 0:
            if sup X_i < sup X0_i:
                return :discard
            X_i <- sup X_i
    return X
```

The reduced box has fewer "free" coordinates; subsequent bisection and
Newton steps operate on this lower-dimensional object. Implementations
typically mark the pinned coordinates and restrict the Hessian, Newton
step, and upper-bound search to the free subspace [3].

### Tightness vs. enclosure quality

The test fires iff $0 \notin G_i(\mathbf{X})$. The sharper
$G_i(\mathbf{X})$ is, the more often the test fires. Good practice:

- Build $\mathbf{G}$ via forward-mode automatic differentiation on the
  interval arithmetic, so that $G_i(\mathbf{X})$ is evaluated from the
  *same interval program* as $F(\mathbf{X})$. This avoids
  re-introducing dependency and makes $G_i(\mathbf{X})$ as tight as
  $F(\mathbf{X})$ [3, 7].
- For expressions where the gradient's natural extension still shows
  pessimism (common when $f$ has many repeated variables), compute
  the gradient via the mean-value form around $\operatorname{mid}
  \mathbf{X}$; this requires the Hessian and is expensive but much
  tighter [7].
- Use slope bounds [5, 6] — see `../inclusion-forms/slopes.md`.

### Slope-based version

Instead of $G_i(\mathbf{X}) = (\nabla f)(\mathbf{X})$, use a *slope
matrix* $S(\mathbf{X}, \mathbf{c})$ satisfying

$$
f(\mathbf{x}) - f(\mathbf{c}) = S(\mathbf{x}, \mathbf{c}) \cdot (\mathbf{x} - \mathbf{c}) \qquad \text{for all } \mathbf{x} \in \mathbf{X},
$$

(Krawczyk–Neumaier slope [5], computed by interval-AD on an
accumulated slope expression). Then $0 \notin S_i(\mathbf{X},
\mathbf{c})$ implies $f$ monotone in $x_i$ over $\mathbf{X}$. Slopes
typically beat gradients by a factor of 2–4 on polynomials [5, 7], but
their AD cost is higher; many implementations use gradients
throughout and add a slope-based pass only on boxes that refuse to
contract.

### Interaction with interval Newton

The monotonicity test never fires on a box that contains a stationary
point ($0 \in G_i(\mathbf{X})$ for every $i$). Therefore: run the
monotonicity test *before* any Newton step. A box that survives
monotonicity might contain a stationary point and is handed to
interval Newton (Krawczyk, Hansen–Sengupta, or Gauss–Seidel) on
$\nabla f = 0$ [3, 8]. See `../interval-newton/krawczyk.md` and
`hansen.md` for the sequencing.

### Boundary monotonicity for constrained problems

When constraints $g_j(\mathbf{x}) \leq 0$ are present, the test is
modified: $\inf G_i(\mathbf{X}) > 0$ implies the minimum on
$\mathbf{X}$ lies at $x_i = \inf X_i$, *provided that face is
feasible*. A feasibility check via $\sup g_j(\mathbf{X} \cap \{x_i =
\inf X_i\}) \leq 0$ is needed before collapsing [3, §6.2.3].
See `constrained.md`.

### Implementation in the user's code

The user's `moore_skelboe_krawczyk` (see
`/Users/davidsanders/Dropbox/code/intervals/interval_optimization.jl`)
does not yet include a monotonicity test; it relies purely on Krawczyk
on $\nabla f = 0$. Adding the test between the pop and the Krawczyk
call would further reduce the box count on problems like Rosenbrock
where $\nabla f$ restricted to $x_2 = \operatorname{mid} X_2$ is often
sign-definite well away from $(1,1)$.

### Sharp edges

- **Zero on the boundary.** If $\inf G_i(\mathbf{X}) = 0$ exactly (a
  stationary point seated on $\mathbf{X}$'s boundary), the test
  marginally fails. Widen $X_i$ slightly before the Newton step to
  "see" the root, or accept that the box is a candidate and hand it
  to Newton.

- **Near-singular Hessian.** If $H(\mathbf{X})$ is nearly singular, an
  AD'd $\mathbf{G}(\mathbf{X})$ may still contain zero in every
  coordinate even for boxes far from any minimum. The concavity /
  non-convexity test (`concavity-test.md`) catches these.

- **High dimension.** The test needs one gradient evaluation per box;
  in large $n$ this can dominate. Hansen (1992) [2] suggests testing
  only a *subset* of coordinates per box, rotating which subset is
  tested.

## References

1. **Hansen, E. R. (1980)**. "Global optimization using interval
   analysis — the multi-dimensional case." *Numerische Mathematik*
   **34**, 247–270. Introduces the multi-dimensional monotonicity
   test. DOI: https://doi.org/10.1007/BF01396702

2. **Hansen, E. R., and Walster, G. W. (2003/2004)**. *Global
   Optimization Using Interval Analysis*, 2nd ed. Marcel Dekker.
   §12.4.2 gives the definitive statement including boundary
   handling. ISBN 978-0-8247-4059-7.

3. **Kearfott, R. B. (1996)**. *Rigorous Global Search: Continuous
   Problems*. Kluwer. §5.3.2 for the unconstrained statement; §6.2.3
   for the constrained version (feasibility check on the pinned face).
   DOI: https://doi.org/10.1007/978-1-4757-2495-0

4. **Csendes, T., and Pintér, J. (1993)**. "The impact of accelerating
   tools on the interval subdivision algorithm for global
   optimization." *European Journal of Operational Research*
   **65**(3), 314–320. Ablation numbers showing monotonicity alone
   gives 2–10x fewer boxes.
   DOI: https://doi.org/10.1016/0377-2217(93)90071-T

5. **Krawczyk, R., and Neumaier, A. (1985)**. "Interval slopes for
   rational functions and associated centered forms." *SIAM Journal
   on Numerical Analysis* **22**, 604–616.
   DOI: https://doi.org/10.1137/0722037

6. **Ratschek, H., and Rokne, J. (1988)**. *New Computer Methods for
   Global Optimization*. Ellis Horwood / Wiley. §3.4 covers the test
   in both gradient and slope form.

7. **Neumaier, A. (1990)**. *Interval Methods for Systems of
   Equations*. Cambridge University Press. §§2.4, 5.5 on slopes vs.
   gradient enclosures.

8. **Neumaier, A. (2004)**. "Complete search in continuous global
   optimization and constraint satisfaction." *Acta Numerica* **13**,
   271–369. §§12–14 place the test in the contractor framework.
   DOI: https://doi.org/10.1017/S0962492904000194
   Local PDF: `http://arnold-neumaier.at/ms/glopt03.pdf`.

### Cross-references

- `../contractors/hc4-revise.md` — HC4-Revise as a more general
  implementation of monotonicity-style propagation.
- `../inclusion-forms/slopes.md` — slopes vs. gradients.
- `hansen.md` — monotonicity as step 3 of Hansen's pipeline.
