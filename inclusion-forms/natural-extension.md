# Natural extension

## Informal overview

The natural extension $\mathbf{F}$ of an arithmetic expression $f$ is obtained
by replacing every variable with its interval, every constant with a thin
interval, and every operation with the corresponding interval operation [1].
It is the simplest inclusion function and the baseline against which
everything else is compared. It is order-1 convergent in box width, is
inclusion isotonic, and it exposes *dependency overestimation* every time a
variable appears more than once. The canonical failure mode is
$f(x) = x(1 - x)$ on $[0, 1]$: range $[0, \tfrac{1}{4}]$, natural extension
$[0, 1] \cdot [0, 1] = [0, 1]$. The fix is either to rearrange the expression
to reduce multi-occurrence (Horner, completing the square, CSE on a DAG) [5]
or to use a higher-order form (mean-value, slopes, Bernstein, Taylor model).
The *implementation* cost is dominated by the interval operation count,
roughly $3\times$ the scalar cost per op on a correctly rounded machine.

## Detailed treatment

### Definition

Let $f : D \subseteq \mathbb{R}^n \to \mathbb{R}$ be given as an expression
tree whose internal nodes are drawn from a set of *elementary* operations
$\mathbf{E} = \{+, -, \cdot, /, \operatorname{pow}_{\text{int}}, \sqrt{\phantom{x}}, \exp, \log, \sin, \cos, \ldots\}$,
and whose leaves are either variables $x_i$ or constants. Let $\square$
denote the interval version of each operation (e.g. $+_\square$ is interval
addition). The **natural extension** $\mathbf{F}$ of $f$ is the map assigning
to each box $\mathbf{x}$ the result of evaluating $f$ with every $\circ$
replaced by $\circ_\square$ and every leaf replaced by the interval
$\mathbf{x}_i$ (variable) or $[c, c]$ (constant).

**Theorem (Moore's Fundamental Theorem, 1966 [1]).** If $f$ is rational (no
transcendentals, no division by a zero-containing interval) and the natural
extension $\mathbf{F}(\mathbf{x})$ exists (no division by zero-containing
intermediate),

$$f(\mathbf{x}) \subseteq \mathbf{F}(\mathbf{x})$$

and $\mathbf{F}$ is inclusion isotonic:
$\mathbf{x} \subseteq \mathbf{y} \Rightarrow \mathbf{F}(\mathbf{x}) \subseteq \mathbf{F}(\mathbf{y})$.
For transcendental elementary functions, the same conclusion holds provided
each elementary function's interval counterpart is range-strict on the input
box.

### Algorithm

```
function natural_extension(expr, env):
    match expr:
        case Const(c):           return Interval(c, c)
        case Var(i):             return env[i]
        case UnaryOp(op, child):
            a = natural_extension(child, env)
            return interval_op(op, a)
        case BinaryOp(op, l, r):
            A = natural_extension(l, env)
            B = natural_extension(r, env)
            return interval_op(op, A, B)
```

Operating on a DAG rather than a tree lets you cache subexpressions and cut
the operation count; it does *not* reduce dependency overestimation because
the correlation information is thrown away at each node.

### Dependency analysis

Let $f(x) = p(x) / q(x)$ with $x \in \mathbb{R}^n$. If every variable $x_i$
appears at most once in the expression tree (*single-use expression*, SUE),
then

$$\mathbf{F}(\mathbf{x}) = f(\mathbf{x}) \qquad \text{(tight, i.e. equal to the range).}$$

This is the classical single-use criterion [3, 5] and is the reason symbolic
rearrangement matters: factoring $x^2 + x = x(x + 1)$ changes an SUE into a
two-occurrence expression and *worsens* the natural extension (!), while
factoring $x^2 - 2x + 1 = (x - 1)^2$ turns a three-occurrence expression
into an SUE.

For a polynomial $p$ of degree $d$ in one variable, Horner evaluation

$$p(x) = c_0 + x(c_1 + x(c_2 + \cdots + x \cdot c_d))$$

has $d$ variable occurrences; naive expansion
$c_0 + c_1 x + c_2 x^2 + \cdots$ has $d(d+1)/2$ via repeated squaring.
Horner's overestimation is $O(d \cdot \operatorname{wid}(\mathbf{x}))$;
naive is $O(d^2 \cdot \operatorname{wid}(\mathbf{x}))$. For a generic
polynomial without special structure (no complete-square factorisation) this
factor-of-$d$ is the best you can do without a smarter form (Bernstein,
Taylor model).

### Convergence order

Moore's theorem [1]: $q(\mathbf{F}(\mathbf{x}), f(\mathbf{x})) = O(\operatorname{wid}(\mathbf{x}))$
for rational $f$. The constant depends on the number of occurrences and the
magnitudes of the subexpressions. For an SUE the constant is 0. For
$f(x) = x - x$, $\mathbf{F}(\mathbf{x}) = [-w, w]$ with
$w = \operatorname{wid}(\mathbf{x})$, so constant 2 and exact order 1.

### Worked examples

**Example 1 — $f(x) = x^2 - x$ on $\mathbf{x} = [0, 1]$**, true range
$[-\tfrac{1}{4}, 1]$.

- Naive: $\mathbf{x} \cdot \mathbf{x} - \mathbf{x} = [0, 1] - [0, 1] = [-1, 1]$.
  Excess $\tfrac{3}{4}$ on the left.
- Factored $x(x - 1)$: $\mathbf{x} \cdot (\mathbf{x} - 1) = [0, 1] \cdot [-1, 0] = [-1, 0]$.
  Excess $\tfrac{3}{4}$ on the right — different, still bad.
- Completed square $(x - \tfrac{1}{2})^2 - \tfrac{1}{4}$: SUE, tight.
  $[0, \tfrac{1}{4}]^2 - \tfrac{1}{4} = [0, \tfrac{1}{4}] - \tfrac{1}{4} = [-\tfrac{1}{4}, 0]$.
  Still not the full range because the formula reaches max at the endpoint
  $x = 0$ or $x = 1$, not inside $[0, 1]$. Recompute:
  $(0 - \tfrac{1}{2})^2 - \tfrac{1}{4} = 0$;
  $(1 - \tfrac{1}{2})^2 - \tfrac{1}{4} = 0$. True max at the endpoints is 0,
  true min at $x = \tfrac{1}{2}$ is $-\tfrac{1}{4}$. Range
  $[-\tfrac{1}{4}, 0]$, matching the completed-square natural extension. Tight.

**Example 2 — $f(x, y) = x^2 + xy + y^2$ on
$\mathbf{x} = [-1, 1]$, $\mathbf{y} = [-1, 1]$**, range $[0, 3]$.

- Naive: $[-1, 1]^2 + [-1, 1] \cdot [-1, 1] + [-1, 1]^2 = [0, 1] + [-1, 1] + [0, 1] = [-1, 3]$.
- Factored $(x + y/2)^2 + 3y^2/4$: $(x + y/2) \in [-1.5, 1.5]$, squared
  $[0, 2.25]$; $3y^2/4 \in [0, 0.75]$; sum $[0, 3]$. Tight.

Rewriting is hard to automate in general; McCormick envelopes and
reformulation-linearisation attempt a principled version for polynomial
expressions.

### Where natural extension is the right choice

- *Single-use* expressions (rare in practice but e.g. polynomials after
  Horner's on a box that doesn't straddle a root).
- When width is already near machine epsilon: dependency overestimation is
  $O(w)$ with a modest constant, rounding overestimation is $O(\mathrm{ulp})$,
  and for small $w$ the two are comparable.
- As a *baseline* in a branch-and-bound: one free evaluation per box that
  discards obvious candidates before you pay for mean-value or Bernstein.

### Sharp edges

- **Power operator.** $\mathbf{X}^2$ is *not* $\mathbf{X} \cdot \mathbf{X}$:
  the former is $[\operatorname{mig}(\mathbf{X})^2, \operatorname{mag}(\mathbf{X})^2]$
  if $0 \notin \mathbf{X}$, else $[0, \operatorname{mag}(\mathbf{X})^2]$; the
  latter is $[-\operatorname{mag}(\mathbf{X})^2, \operatorname{mag}(\mathbf{X})^2]$
  for $0 \in \mathbf{X}$. Always provide a dedicated integer power.
- **Division by a zero-containing interval.** Natural extension isn't defined;
  either return $[-\infty, \infty]$ with decoration $\texttt{trv}$, or split
  into $\mathbf{X} / \mathbf{Y}_+$ and $\mathbf{X} / \mathbf{Y}_-$ (extended
  interval division; INTLAB, JuliaIntervals do this).
- **Correlated rounds.** For $\mathbf{X} + \mathbf{Y} + \mathbf{Z}$ evaluated
  left-to-right with outward rounding, the accumulated rounding is
  $2\,\mathrm{ulp}$ outward; right-to-left is the same. But
  $\mathbf{X} - \mathbf{X}$ computed as $\mathbf{X} + (-\mathbf{X})$ is
  $[-2w - 2\,\mathrm{ulp}, 2w + 2\,\mathrm{ulp}]$, not $0$. No order of
  evaluation saves you from dependency.
- **Trig on wide intervals.** $\sin(\mathbf{x})$ with
  $\operatorname{wid}(\mathbf{x}) > 2\pi$ is $[-1, 1]$, correct but
  uninformative. Range width drops to $O(w)$ only once $w < \pi$. Many
  libraries special-case the case-split around multiples of $\pi/2$.

## References

1. R. E. Moore, *Interval Analysis*, Prentice-Hall, 1966. (The fundamental
   theorem is Chapter 3.)
2. R. E. Moore, R. B. Kearfott, M. J. Cloud, *Introduction to Interval
   Analysis*, SIAM, 2009, §6. https://doi.org/10.1137/1.9780898717716
3. A. Neumaier, *Interval Methods for Systems of Equations*, CUP, 1990, §2.1.
4. G. Alefeld, J. Herzberger, *Introduction to Interval Computations*,
   Academic Press, 1983, §5.
5. H. Ratschek, J. Rokne, *Computer Methods for the Range of Functions*, Ellis
   Horwood, 1984. (Definitive treatment of range bounds; covers SUE and
   Horner.)
