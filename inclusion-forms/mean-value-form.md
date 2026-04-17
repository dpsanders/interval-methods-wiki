# Mean-value form and centered forms

## Informal overview

The mean-value form is the cheapest order-2 inclusion: bound $f(\mathbf{x})$
by $f(c) + \mathbf{F}'(\mathbf{x}) \cdot (\mathbf{x} - c)$ for some center
$c \in \mathbf{x}$ and any enclosure $\mathbf{F}'$ of the derivative on
$\mathbf{x}$ [2]. The page covers three axes: *choice of center* (midpoint,
endpoint, Baumann optimum [1]), *choice of derivative bound* (natural
extension of $f'$, forward-mode AD, slope — which crosses into the slopes
page), and *multivariate generalisation* (Taylor-mean-value with gradient row
+ remainder row, or Hessian-based second-order mean-value). The failure mode
is that the center should sit where the true extremum is — and at a
stationary point of $f$, $\mathbf{F}'(\mathbf{x}) \ni 0$ and the enclosure
degenerates to natural extension. The Baumann center picks $c$ to minimise
the worst-case bound, which is the lightest fix [1]; slopes fix it more
thoroughly at the price of a different numerical object (see slopes page).

## Detailed treatment

### Univariate mean-value form

For $f : \mathbb{R} \to \mathbb{R}$, $C^1$ on $\mathbf{x}$, by the mean-value
theorem for every $x \in \mathbf{x}$ there exists $\xi = \xi(x, c)$ between
$x$ and $c$ such that

$$f(x) = f(c) + f'(\xi)(x - c).$$

Taking any inclusion $\mathbf{F}'(\mathbf{x}) \supseteq f'(\mathbf{x})$ gives
the **mean-value form**

$$\mathbf{F}_m(\mathbf{x}, c) = f(c) + \mathbf{F}'(\mathbf{x}) \cdot (\mathbf{x} - c).$$

For any $c \in \mathbf{x}$,
$f(\mathbf{x}) \subseteq \mathbf{F}_m(\mathbf{x}, c)$. Note $f(c)$ is a *thin*
interval (widened only by the rounding of the evaluation of $f$ at the point
$c$).

**Convergence order.** For $C^2$ functions,
$q(\mathbf{F}_m(\mathbf{x}, c), f(\mathbf{x})) = O(\operatorname{wid}(\mathbf{x})^2)$
for any fixed-center rule $c = c(\mathbf{x})$ that is Lipschitz in the
endpoints (e.g. $c = \operatorname{mid}(\mathbf{x})$). Krawczyk–Nickel (1982)
gave the first proof [2].

### Choice of center

Baumann (1988) [1] derived the *optimal* center for the mean-value form by
separately optimising the upper and lower endpoints. Writing
$\mathbf{F}'(\mathbf{x}) = [a, b]$ with $a \leq b$:

- If $a \geq 0$: $f$ is non-decreasing on $\mathbf{x}$, use
  $c = \underline{\mathbf{x}}$ (lower endpoint) for the minimum and
  $c = \overline{\mathbf{x}}$ for the maximum.
- If $b \leq 0$: symmetric.
- If $a < 0 < b$ (the interesting case, $\mathbf{x}$ straddles a stationary
  point):

  $$\begin{aligned}
  c_{\text{low}}  &= \frac{b \cdot \underline{\mathbf{x}} - a \cdot \overline{\mathbf{x}}}{b - a} \qquad \text{(minimises the lower endpoint of } \mathbf{F}_m\text{)}, \\
  c_{\text{high}} &= \frac{a \cdot \underline{\mathbf{x}} - b \cdot \overline{\mathbf{x}}}{a - b} \qquad \text{(minimises the upper endpoint)}.
  \end{aligned}$$

  So the *Baumann-optimal* mean-value enclosure is the intersection of two
  one-sided mean-value forms with *different* centers.

**Theorem (Baumann 1988 [1]).** The Baumann choice yields the tightest
possible mean-value enclosure: any other center gives an enclosure with lower
endpoint no higher and upper endpoint no lower.

The formulas generalise to multivariate via a vertex-style argument on each
component of the gradient; Baumann (1988) §3 [1]. In practice one uses the
Baumann center component-wise if the gradient components are available
separately.

**Heuristic midpoint center $c = \operatorname{mid}(\mathbf{x})$.** The most
common choice by far. Still order-2, constant a small factor ($\leq 2$) worse
than Baumann in the straddling case. Prefer midpoint when $f$ is a black box
(no sign information on the derivative) and you cannot afford two
evaluations; prefer Baumann when you evaluate $\mathbf{F}'$ first anyway.

### Multivariate mean-value form

For $f : \mathbb{R}^n \to \mathbb{R}$, $C^1$:

$$\mathbf{F}_m(\mathbf{x}, c) = f(c) + \nabla \mathbf{F}(\mathbf{x}) \cdot (\mathbf{x} - c) \qquad \text{[scalar output]}$$

where $\nabla \mathbf{F}(\mathbf{x}) = (\mathbf{F}_{,1}(\mathbf{x}), \ldots, \mathbf{F}_{,n}(\mathbf{x}))$
is an enclosure of the gradient. For $\mathbf{f} : \mathbb{R}^n \to \mathbb{R}^m$,
use the Jacobian $\mathbf{J}_F(\mathbf{x})$:

$$\mathbf{F}_m(\mathbf{x}, c) = \mathbf{f}(c) + \mathbf{J}_F(\mathbf{x}) \cdot (\mathbf{x} - c).$$

Evaluating $(\mathbf{x} - c)$ coordinate-wise gives an interval vector; the
product $\mathbf{J}_F(\mathbf{x}) \cdot (\mathbf{x} - c)$ is a standard
interval matrix-vector multiplication. The result has order-2 excess width.

For Krawczyk-style operators, this same form with a preconditioner appears:

$$K(\mathbf{x}, c) = c - C \cdot \mathbf{f}(c) + (I - C \cdot \mathbf{J}_F(\mathbf{x})) \cdot (\mathbf{x} - c)$$

where $C$ is a point approximation to $\mathbf{J}_F(c)^{-1}$. The Krawczyk
operator is a *contractor*, not just a range bound — see
interval-newton/krawczyk.

### Second-order (Taylor) mean-value form

For $C^2$ functions with Hessian enclosure $\mathbf{H}_F(\mathbf{x})$:

$$\mathbf{F}_{m2}(\mathbf{x}, c) = f(c) + \nabla f(c)^\top (\mathbf{x} - c) + \tfrac{1}{2} (\mathbf{x} - c)^\top \mathbf{H}_F(\mathbf{x}) (\mathbf{x} - c).$$

This is order 3 at a regular point, order 2 at a stationary point. The term
$\nabla f(c)^\top (\mathbf{x} - c)$ is a *thin* gradient times an interval
(wider than the linear mean-value), while the Hessian term has squared width.
At a stationary point $\nabla f(c) \approx 0$ so the form collapses to
$f(c) + \tfrac{1}{2} (\mathbf{x} - c)^\top \mathbf{H}_F(\mathbf{x}) (\mathbf{x} - c)$,
still order 2 but with a smaller constant than the first-order form.

### Pseudocode

```
function mvform(f, df, X, c):
    # Univariate, c ∈ X, df is an inclusion of f' on X
    fc = f(Interval(c, c))
    return fc + df(X) * (X - c)

function mvform_mv(f, jac, X, c):
    # 𝐟 : ℝⁿ → ℝᵐ, c ∈ ℝⁿ, jac(X) is m×n interval matrix
    return f(c) + jac(X) * (X - c)

function baumann_center(a, b, xlo, xhi):
    if a ≥ 0:   return (xlo, xhi)    # (c_low, c_high) for min, max
    if b ≤ 0:   return (xhi, xlo)
    clow  = (b*xlo − a*xhi) / (b − a)
    chigh = (a*xlo − b*xhi) / (a − b)
    return (clow, chigh)

function mvform_baumann(f, df, X):
    a, b = df(X).lo, df(X).hi
    clow, chigh = baumann_center(a, b, X.lo, X.hi)
    lo = (f(clow) + df(X) * (X - clow)).lo
    hi = (f(chigh) + df(X) * (X - chigh)).hi
    return Interval(lo, hi)
```

### Worked example

$f(x) = x^2$ on $\mathbf{x} = [-1, 1]$, true range $[0, 1]$,
$f'(\mathbf{x}) = [-2, 2]$.

- Natural extension: $\mathbf{x}^2 = [0, 1]$ — already tight (special-cased).
- $\mathbf{x} \cdot \mathbf{x} = [-1, 1]$ — naive multiplication loses
  information.
- Mean-value at $c = 0$ (midpoint):
  $f(0) + [-2, 2] \cdot ([-1, 1] - 0) = 0 + [-2, 2] = [-2, 2]$.
  *Worse* than natural! Mean-value at a stationary point degenerates.
- Baumann: $a = -2$, $b = 2$,
  $c_{\text{low}} = (2 \cdot (-1) - (-2) \cdot 1)/4 = 0$,
  $c_{\text{high}} = ((-2) \cdot (-1) - 2 \cdot 1)/(-4) = 0$. Same as midpoint
  here (symmetric).
- Slopes at $c = 0$: $s(x, 0) = (x^2 - 0)/(x - 0) = x \in [-1, 1]$, so
  $f(0) + [-1, 1] \cdot [-1, 1] = [-1, 1]$ — better than mean-value, still
  not tight.
- Natural $\mathbf{x}^2$ with proper integer power special-case: tight
  $[0, 1]$. The moral is: use the right primitive first, then the right form.

Contrast on $f(x) = x(1 - x)$ on $\mathbf{x} = [0, 1]$, range
$[0, \tfrac{1}{4}]$:

- Natural: $[0, 1] \cdot [0, 1] = [0, 1]$. Width 1, excess $\tfrac{3}{4}$.
- Mean-value at $c = \tfrac{1}{2}$:
  $f(\tfrac{1}{2}) + (1 - 2\mathbf{x}) \cdot (\mathbf{x} - \tfrac{1}{2}) = \tfrac{1}{4} + [-1, 1] \cdot [-\tfrac{1}{2}, \tfrac{1}{2}] = \tfrac{1}{4} + [-\tfrac{1}{2}, \tfrac{1}{2}] = [-\tfrac{1}{4}, \tfrac{3}{4}]$.
  Excess $\tfrac{1}{2}$. Order 2 asymptotically but not yet obviously better
  at this width.
- Mean-value on half: $\mathbf{x} = [\tfrac{1}{4}, \tfrac{3}{4}]$,
  $c = \tfrac{1}{2}$:
  $\tfrac{1}{4} + [-\tfrac{1}{2}, \tfrac{1}{2}] \cdot [-\tfrac{1}{4}, \tfrac{1}{4}] = \tfrac{1}{4} + [-\tfrac{1}{8}, \tfrac{1}{8}] = [\tfrac{1}{8}, \tfrac{3}{8}]$.
  True range $[\tfrac{3}{16}, \tfrac{1}{4}]$. Excess $\tfrac{1}{8}$. Halving
  the box quartered the excess — order 2 confirmed.

### Centered forms beyond mean-value

The generic **centered form** at $c$ for analytic $f$:

$$\mathbf{F}_c(\mathbf{x}, c) = f(c) + (\mathbf{x} - c) \cdot \mathbf{G}(\mathbf{x}, c),$$

with $\mathbf{G}$ an inclusion of $[f(x) - f(c)] / (x - c)$. The quotient
$g(x, c) = (f(x) - f(c))/(x - c)$ is the *slope* at $c$; when $\mathbf{G}$ is
the natural extension of the symbolic slope expression we recover the
Krawczyk–Neumaier slope form. When $\mathbf{G}$ is the natural extension of
$f'$ we recover the mean-value form. Slopes are always sharper:
$\mathbf{G}_{\text{slope}}(\mathbf{x}) \subseteq \mathbf{G}_{\text{mv}}(\mathbf{x})$
by the mean-value inequality.

### Sharp edges

- **Degeneracy at stationary points.** If $\mathbf{F}'(\mathbf{x}) \ni 0$,
  $\mathbf{F}_m(\mathbf{x}, c)$ has width $\geq \operatorname{wid}(\mathbf{x})$,
  which is first-order. Baumann and slopes mitigate but do not eliminate
  this: slopes remove *one* power of $\operatorname{wid}$ relative to
  mean-value at stationary points (Neumaier 1990 §2.4.4 [4]).
- **Evaluating $f(c)$ with interval rounding.** If
  $c = \operatorname{mid}(\mathbf{x})$ is not representable, $f(c)$ becomes
  an interval of width $O(\mathrm{ulp})$, which is a second-order *machine*
  error that can corrupt tight enclosures at high-precision. Use exact
  arithmetic on $c$ when building the representation (e.g. $c \in \mathbb{F}$
  forced).
- **Intersection with natural extension.** The centered form sometimes gives
  a *larger* enclosure than natural extension for wide boxes (see $x^2 - x$
  above at $\operatorname{wid} = 1$). Always take the intersection:
  $\mathbf{F}(\mathbf{x}) = \mathbf{F}_n(\mathbf{x}) \cap \mathbf{F}_m(\mathbf{x})$.
- **Baumann vs midpoint cost.** Baumann needs *two* point evaluations of $f$
  (at $c_{\text{low}}$ and $c_{\text{high}}$), midpoint needs one. The
  gradient enclosure $\mathbf{F}'(\mathbf{x})$ is reused. In
  branch-and-bound, Baumann pays off once $\operatorname{wid}(\mathbf{x})$
  is below a regime-dependent threshold (empirically $\sim 1.0$ on
  well-scaled problems) [1].
- **Directed centers for bounds.** To bound *just* the upper endpoint of
  $f(\mathbf{x})$, only $c_{\text{high}}$ is needed — skip the symmetric
  evaluation. Solvers that use mean-value only to prune via
  $\overline{\mathbf{F}}_m < f_{\text{best}}$ do exactly this.

## References

1. E. Baumann, "Optimal centered forms", *BIT* 28 (1988), 80–87.
   https://doi.org/10.1007/BF01934696
2. R. Krawczyk, K. Nickel, "Die zentrische Form in der Intervallarithmetik,
   ihre quadratische Konvergenz und ihre Inklusionsisotonie", *Computing*
   28 (1982), 117–137. https://doi.org/10.1007/BF02241740
3. R. E. Moore, R. B. Kearfott, M. J. Cloud, *Introduction to Interval
   Analysis*, SIAM, 2009, §6. https://doi.org/10.1137/1.9780898717716
4. A. Neumaier, *Interval Methods for Systems of Equations*, CUP, 1990, §2.3
   and §2.4.
5. E. Caprani, K. Madsen, "Mean value forms in interval analysis",
   *Computing* 25 (1980), 147–154. https://doi.org/10.1007/BF02242001
6. H. Ratschek, J. Rokne, *Computer Methods for the Range of Functions*,
   Ellis Horwood, 1984.
