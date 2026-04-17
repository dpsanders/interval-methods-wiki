# Inclusion functions and dependency

## Informal overview

An **inclusion function** for $f : D \subseteq \mathbb{R}^n \to \mathbb{R}^m$
is any map $\mathbf{F}$ sending a box $\mathbf{x} \subseteq D$ to an interval
vector with $f(\mathbf{x}) \subseteq \mathbf{F}(\mathbf{x})$. The page focusses
on the two structural properties every implementer cares about: **inclusion
isotonicity** ($\mathbf{x} \subseteq \mathbf{y} \Rightarrow \mathbf{F}(\mathbf{x}) \subseteq \mathbf{F}(\mathbf{y})$)
and the **dependency problem** (the same variable evaluated symbolically
versus via independent intervals yields different widths). The familiar
failure mode is $x - x = 0$ versus $\mathbf{X} - \mathbf{X} = [-w, w]$ where
$w = \operatorname{wid}(\mathbf{X})$: interval arithmetic has no algebraic
identities past $\mathbf{X} + (-\mathbf{X}) \supseteq 0$ [1, 3].
Decorations (IEEE-1788) are the bookkeeping device that tracks whether an
evaluation was everywhere defined, continuous, or bounded — without them a
verified solver cannot tell "$f([-1, 1])$ is $[0, 1]$" from "$f$ is undefined
somewhere in $[-1, 1]$" [5].

## Detailed treatment

### Definitions

An **inclusion function** $\mathbf{F}$ for $f : D \to \mathbb{R}^m$ satisfies

$$f(\mathbf{x}) = \{f(x) : x \in \mathbf{x} \cap D\} \;\subseteq\; \mathbf{F}(\mathbf{x}) \qquad \text{for all boxes } \mathbf{x}.$$

If in addition $\mathbf{x} \subseteq \mathbf{y} \Rightarrow \mathbf{F}(\mathbf{x}) \subseteq \mathbf{F}(\mathbf{y})$,
$\mathbf{F}$ is **inclusion isotonic** (Moore's term [1]; also *monotonic* in
some sources). Natural extension, mean-value form, slopes, Taylor models and
Bernstein forms are all inclusion isotonic on their natural domain. Inclusion
isotonicity is what makes branch-and-bound correct: subdividing a box can
only *tighten* the bound.

A stronger property: $\mathbf{F}$ is **thin** at $x$ if
$\mathbf{F}([x, x]) = [f(x), f(x)]$. For transcendentals this requires $f(x)$
to be computed to tightest rounding; for rationals it is automatic. The
Moore–Strother theorem (Moore 1966 [1]; Neumaier 1990 §2.1 [4]) states that
for a rational $f$, if $\mathbf{F}$ is the natural extension,

$$q(\mathbf{F}(\mathbf{x}), f(\mathbf{x})) = O(\operatorname{wid}(\mathbf{x}))$$

where $q$ is the Hausdorff distance. This is the baseline *first-order*
convergence; mean-value and slope forms deliver second order.

### The dependency problem

Interval arithmetic on expressions treats each occurrence of a variable as an
independent unknown. Writing $\mathbf{X} = [-1, 1]$, we have:

| expression          | range         | natural extension |
|---------------------|---------------|-------------------|
| $x - x$             | $\{0\}$       | $[-2, 2]$         |
| $x \cdot (1 - x)$   | $[0, 2]$      | $[-2, 2]$         |
| $x^2 - x$           | $[-1/4, 2]$   | $[-2, 2]$         |
| $(x - 1)^2 - 1$     | $[-1/4, 2]$   | $[-1, 3]$         |

The last row is the payoff from *Horner-like rearrangement*: the
overestimation in natural extension is bounded by the number of independent
occurrences, so rewriting to minimise multi-occurrence helps. The polynomial
$x^2 - x = x(x - 1)$ has two occurrences; $(x - \tfrac{1}{2})^2 - \tfrac{1}{4}$
has one (plus a constant term) and is tight.

General rule (Neumaier 1990 §2.2 [4]): if $f$ is a rational expression with
each variable occurring exactly once, natural extension is sharp. Otherwise
some form of correlation tracking is required — mean-value (see mean-value
form page), slopes (see slopes page), affine arithmetic (see affine-arithmetic
page), or Bernstein (see bernstein-form page).

### Decorations (IEEE-1788-2015 §8)

Every computed interval carries a monotone-decreasing decoration drawn from
the totally ordered set [5]

$$\texttt{com} \;\succ\; \texttt{dac} \;\succ\; \texttt{def} \;\succ\; \texttt{trv} \;\succ\; \texttt{ill}$$

with semantics (relative to the evaluation of $f$ on the input box):

- $\texttt{com}$ (**common**): $f$ is defined, continuous, and the enclosure
  is bounded; the input is a bounded non-empty box.
- $\texttt{dac}$ (**defined & continuous**): $f$ is defined and continuous on
  the whole input box; result may be unbounded.
- $\texttt{def}$ (**defined**): $f$ is defined everywhere on the input box
  (may be discontinuous, e.g. $\operatorname{sign}$).
- $\texttt{trv}$ (**trivial**): no guarantee; the enclosure is valid but
  nothing is known about definedness.
- $\texttt{ill}$ (**ill-formed**): a prior input was NaI (not-an-interval)
  and the result is poisoned.

The propagation rule is: the decoration of $\mathbf{F}(\mathbf{x})$ is the min
of the input decorations and the decoration intrinsic to the last operation
(e.g. $\sqrt{[-1, 4]} = [0, 2]$ carries at best $\texttt{trv}$ because
$\sqrt{\phantom{x}}$ is not defined on all of $[-1, 4]$; $\log([0, 1])$
carries at best $\texttt{dac}$ because $\log$ is defined but unbounded). A
boundary case: $1 / [-1, 1]$ is $[-\infty, +\infty]$ with decoration
$\texttt{trv}$.

Why an implementer cares: Krawczyk-style existence proofs require the
evaluation to carry $\texttt{def}$ or better at every intermediate step. A
$\texttt{trv}$ on $\mathbf{F}'(\mathbf{x})$ invalidates the existence
conclusion even if the numeric result looks fine.

### NaI (not-an-interval)

Distinct from $\emptyset$. An explicit poison value that propagates through
every operation, used to represent "the user asked for an interval from an
invalid input" (e.g. $[3, 2]$). In IEEE-1788 NaI has decoration $\texttt{ill}$
[5].

### Inclusion isotonicity and range vs enclosure

The *range* $f(\mathbf{x})$ is always inclusion isotonic in $\mathbf{x}$. An
inclusion function may fail to be inclusion isotonic if it is assembled
incorrectly, most commonly by using a mean-value expansion whose center
depends discontinuously on the box. Baumann's optimal center (see mean-value
form page) is inclusion isotonic; $\operatorname{mid}(\mathbf{x})$ is not
*strictly* isotonic for multi-variate expansions with non-convex derivative
enclosures but the resulting form still is, because isotonicity is a property
of the *output* not the center.

### Composition

If $\mathbf{F}_1 \supseteq f_1$ and $\mathbf{F}_2 \supseteq f_2$ are inclusion
isotonic, then $\mathbf{F}_2 \circ \mathbf{F}_1 \supseteq f_2 \circ f_1$ and
the composition is inclusion isotonic. This is why chain rule computations
for slopes and Taylor models are correct: each component is isotonic, the
composed operator inherits it.

### Convergence order

Let $\mathbf{X}_0$ be an initial box, and let $\mathbf{X}_k$ be the
subdivision of $\mathbf{X}_0$ into $2^{kn}$ boxes of width
$\operatorname{wid}(\mathbf{X}_0)/2^k$. Let

$$E_k = \max_j q(\mathbf{F}(\mathbf{x}_{k,j}), f(\mathbf{x}_{k,j}))$$

be the worst overestimation. An inclusion function has **order $\alpha$
convergence** if $E_k = O(\operatorname{wid}(\mathbf{x})^\alpha)$. Standard
results (Neumaier 1990 §2 [4]; Alefeld–Herzberger 1983 §5 [3]):

| form                            | order                       |
|---------------------------------|-----------------------------|
| Natural extension               | 1                           |
| Mean-value                      | 2                           |
| Centered / slopes               | 2                           |
| Baumann-optimal center          | 2 with optimal constant     |
| Taylor model of order $k$       | $k + 1$                     |
| Bernstein form (polynomial)     | 2 (and exact at vertices)   |

See the convergence-orders page for the precise statements.

### Pseudocode: evaluating an expression DAG with decorations

```
function eval(node, env):
    if node is constant c:
        return (Interval(c, c), com)
    if node is variable i:
        return (env[i], com if env[i] bounded nonempty else dac)
    if node is op(children):
        (vals, decos) = unzip(eval(c, env) for c in children)
        X = apply_interval_op(op, vals)
        d_intrinsic = intrinsic_decoration(op, vals)      # e.g. def for sqrt if ∀ inputs ≥ 0
        return (X, min(decos ∪ {d_intrinsic}))
```

### Sharp edges

- **Decorations in libraries vary.** JuliaIntervals' `IntervalArithmetic.jl`
  supports decorations; Julia `Base.Interval` and many ad-hoc libraries do
  not. If you rely on existence proofs, verify your library honours
  $\texttt{trv}$.
- **Expression rewriting is not optional.** Common subexpression elimination
  plus Horner rearrangement cuts the dependency overestimation by an
  expression-dependent factor, often an order of magnitude for polynomials.
- **Range-strictness.** Libraries that claim $f(\mathbf{X}) = \text{range}$-strictness
  for monotonic elementary functions only deliver it if the endpoints are
  correctly-rounded; faithful rounding adds one ulp and breaks sharpness.
- **Division-by-zero-containing.** $1/[-1, 1]$ extended to $[-\infty, \infty]$
  has decoration $\texttt{trv}$; extended to two half-lines (*extended/cset
  arithmetic*) it is $\texttt{def}$ but needs set-valued arithmetic. Choose
  one convention and stick with it — mixing leads to false existence proofs.

## References

1. R. E. Moore, *Interval Analysis*, Prentice-Hall, 1966. (canonical; no
   authorised online copy.)
2. R. E. Moore, R. B. Kearfott, M. J. Cloud, *Introduction to Interval
   Analysis*, SIAM, 2009. https://doi.org/10.1137/1.9780898717716
3. G. Alefeld, J. Herzberger, *Introduction to Interval Computations*,
   Academic Press, 1983. ISBN 978-0120498208.
4. A. Neumaier, *Interval Methods for Systems of Equations*, CUP, 1990,
   §2.1–§2.4.
5. IEEE Std 1788-2015 §8 (decorations).
   https://standards.ieee.org/ieee/1788/4431/
6. N. T. Hayes, "Introduction to the IEEE Standard 1788-2015 for Interval
   Arithmetic", SCAN 2016 tutorial. http://grouper.ieee.org/groups/1788/
7. R. B. Kearfott, "Interval Computations: Introduction, Uses, and Resources",
   *Euromath Bulletin* 2 (1996). https://interval.louisiana.edu/preprints/
8. N. Revol, "Introduction to the IEEE 1788-2015 standard for interval
   arithmetic", NSV workshop slides (2017).
   https://hal.inria.fr/hal-01579743
