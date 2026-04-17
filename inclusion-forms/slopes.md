# Slopes (Krawczyk–Neumaier, Rump)

## Informal overview

A **slope** at a point $c$ is any interval $\mathbf{S}(\mathbf{x}, c)$
containing the set $\{ (f(x) - f(c))/(x - c) : x \in \mathbf{x}, x \neq c \}$
(and the one-sided limit at $c$). It plays the same role in centered forms
as the derivative in mean-value forms, but it is *always at least as tight* —
$\mathbf{S}(\mathbf{x}, c) \subseteq \mathbf{F}'(\mathbf{x})$ — and crucially,
if $c = x^*$ is a zero of $f'$, the slope enclosure no longer straddles
zero-width-collapse: $\mathbf{S}$ is *not* the derivative, it is a secant
bracket. Krawczyk–Neumaier (1985) gave the first systematic rules for
rational functions [1]; Rump (1996, 2001) cast slopes as a tuple-valued
arithmetic that can be implemented with operator overloading [2, 3]. The
sharp edge is that slopes need *two* arguments (a value interval and a slope
interval), so the arithmetic is on pairs; and second-order slopes need
*three* (value, slope-at-$c$, second-slope-at-$c$, $\tilde{c}$) with a
subtlety about where the second anchor lives.

## Detailed treatment

### Definition

Let $f : D \subseteq \mathbb{R}^n \to \mathbb{R}$ be continuous,
$\mathbf{x} \subseteq D$, $c \in \mathbf{x}$. A **slope** for $f$ on
$\mathbf{x}$ at $c$ is any interval vector $\mathbf{s} \in \mathbb{IR}^n$
such that

$$f(x) \in f(c) + \mathbf{s} \cdot (x - c) \qquad \text{for all } x \in \mathbf{x}.$$

Equivalently, defining

$$s_f(x, c) = \begin{cases} (f(x) - f(c))/(x - c), & x \neq c, \\ f'(c), & x = c \text{ (if } f \text{ differentiable at } c\text{)}, \end{cases}$$

any $\mathbf{s} \supseteq s_f(\mathbf{x}, c)$ is a slope. Note $s_f$ need not
be continuous at $c$; it need only exist.

### Slope arithmetic (univariate)

Carry a *pair* $(\mathbf{F}, \mathbf{S})$ meaning "enclosure of $f$'s value
and enclosure of the slope of $f$ at $c$". For $x$: pair $(\mathbf{x}, 1)$.
For a constant $k$: pair $([k, k], 0)$.

$$\begin{aligned}
(\mathbf{F}, \mathbf{S}) + (\mathbf{G}, \mathbf{T}) &= (\mathbf{F} + \mathbf{G},\; \mathbf{S} + \mathbf{T}) \\
(\mathbf{F}, \mathbf{S}) - (\mathbf{G}, \mathbf{T}) &= (\mathbf{F} - \mathbf{G},\; \mathbf{S} - \mathbf{T}) \\
(\mathbf{F}, \mathbf{S}) \cdot (\mathbf{G}, \mathbf{T}) &= (\mathbf{F} \cdot \mathbf{G},\; \mathbf{S} \cdot \mathbf{G}_c + \mathbf{F} \cdot \mathbf{T}) \qquad [\mathbf{G}_c \text{ is the value of } \mathbf{G} \text{ at } c] \\
(\mathbf{F}, \mathbf{S}) / (\mathbf{G}, \mathbf{T}) &= (\mathbf{F}/\mathbf{G},\; (\mathbf{S} - \mathbf{T} \cdot \mathbf{F}/\mathbf{G}) / \mathbf{G}_c) \qquad [\text{if } 0 \notin \mathbf{G}]
\end{aligned}$$

The trick is that the product's slope uses $\mathbf{G}_c = \mathbf{G}|_{\{c\}}$
— the *point* value of the right factor at the anchor $c$, not its interval
enclosure. To make this work, you also carry
$\mathbf{F}_c = \mathbf{F}|_{\{c\}}$ through every operation. So the real
state is a triple $(\mathbf{F}_c, \mathbf{F}, \mathbf{S})$:

$$\begin{aligned}
(\mathbf{F}_c, \mathbf{F}, \mathbf{S}) \otimes (\mathbf{G}_c, \mathbf{G}, \mathbf{T}) &= (\mathbf{F}_c \cdot \mathbf{G}_c,\; \mathbf{F} \cdot \mathbf{G},\; \mathbf{S} \cdot \mathbf{G}_c + \mathbf{F} \cdot \mathbf{T}) \\
(\mathbf{F}_c, \mathbf{F}, \mathbf{S}) \oplus (\mathbf{G}_c, \mathbf{G}, \mathbf{T}) &= (\mathbf{F}_c + \mathbf{G}_c,\; \mathbf{F} + \mathbf{G},\; \mathbf{S} + \mathbf{T})
\end{aligned}$$

For elementary functions $\varphi$:

$$\varphi((\mathbf{F}_c, \mathbf{F}, \mathbf{S})) = (\varphi(\mathbf{F}_c),\; \varphi(\mathbf{F}),\; \mathbf{S} \cdot \Phi(\mathbf{F}, \mathbf{F}_c))$$

where $\Phi(\mathbf{F}, \mathbf{F}_c)$ is a slope enclosure for $\varphi$ on
the range $\mathbf{F}$ at the point $\mathbf{F}_c$. Typical rules
(Krawczyk–Neumaier 1985 §3 [1]; Rump 1996 §5 [2]):

- $\exp$: $\Phi = \exp((\mathbf{F} + \mathbf{F}_c)/2)$ is NOT tight in
  general; use

  $$\Phi = \text{hull}\Bigl(\tfrac{\exp(\underline{\mathbf{F}}) - \exp(\mathbf{F}_c)}{\underline{\mathbf{F}} - \mathbf{F}_c},\; \tfrac{\exp(\overline{\mathbf{F}}) - \exp(\mathbf{F}_c)}{\overline{\mathbf{F}} - \mathbf{F}_c}\Bigr)$$

  (handling the degenerate case $\underline{\mathbf{F}} = \mathbf{F}_c$ by
  $\exp(\underline{\mathbf{F}})$ directly).
- $x^n$, $n \in \mathbb{N}$:
  $\Phi(\mathbf{X}, c) = \sum_{k=0}^{n-1} \mathbf{X}^{n-1-k} \cdot c^k$
  (polynomial identity), which is a **finite** symbolic formula and is tight
  in exact arithmetic.
- $\log$, $\sqrt{\phantom{x}}$: piecewise-defined slopes on monotonic pieces;
  case-split at $\mathbf{F}_c$ if needed.

The value-and-slope arithmetic is the core of INTLAB's `slope` class (Rump
[2]) and of JuliaIntervals' `TaylorSeries`/`IntervalSlopes`-style
implementations.

### Multivariate slopes

For $\mathbf{f} : \mathbb{R}^n \to \mathbb{R}^m$, a slope matrix
$\mathbf{S}(\mathbf{x}, c) \in \mathbb{IR}^{m \times n}$ satisfies

$$\mathbf{f}(x) \in \mathbf{f}(c) + \mathbf{S}(\mathbf{x}, c) \cdot (x - c) \qquad \text{for all } x \in \mathbf{x}.$$

Two constructions:

1. **Row-by-row with frozen predecessors** (Krawczyk–Neumaier [1]): compute
   the slope of $f_1$ at $c$ using $c$ throughout; compute the slope of
   $f_2$ using $(x_1 \leftarrow x_1, x_2 \leftarrow c_2, \ldots, x_n \leftarrow c_n)$
   for the partial derivative in $x_1$, etc.; proceed sequentially. This
   gives a *triangular* slope matrix in a natural sense and is what Rump
   calls the "slope based preconditioner" [3].

2. **Automatic differentiation-style**: for each input variable $x_i$, carry
   an $i$-th slope entry; propagate via the chain rules above. Equivalent
   to forward-mode AD with slope arithmetic in place of interval arithmetic.

### Centered form via slopes

$$\mathbf{F}_s(\mathbf{x}, c) = f(c) + \mathbf{S}(\mathbf{x}, c) \cdot (\mathbf{x} - c).$$

**Theorem (Krawczyk–Neumaier 1985 [1]).**
$\mathbf{F}_s(\mathbf{x}, c) \subseteq \mathbf{F}_m(\mathbf{x}, c)$ (slope
form is at least as tight as mean-value). Equality when $f$ is linear. Order
2 convergence.

A consequence: when using slopes in a Krawczyk operator, the contraction
holds even at points where the Jacobian is not invertible but the slope is
— extending the existence and uniqueness guarantees. This is the key reason
Rump's INTLAB `verifynlss` uses slopes rather than derivatives [3].

### Second-order slopes

A **second-order slope** captures the next Taylor coefficient. Definition
(Kolev 1997 [5]; Schichl–Neumaier 2005 [6]): intervals
$\mathbf{s}_1, \mathbf{s}_2$ and anchors $c, \tilde{c}$ such that

$$f(x) \in f(c) + \mathbf{s}_1 \cdot (x - c) + \mathbf{s}_2 \cdot (x - c)(x - \tilde{c})$$

for all $x \in \mathbf{x}$, where typically $\tilde{c} = c$. The extra term
reduces the overestimation at stationary points: at a simple minimum $x^*$,
$\mathbf{s}_1 \ni 0$ but $\mathbf{s}_2 \not\approx 0$, and the quadratic term
dominates.

**Rump formulation.** Carry a *quadruple* $(f(c), f'(c), s_1, s_2)$ per node
(INTLAB `slope2`). Propagation rules are the Taylor-series multiplication
rules truncated to order 2 in $(x - c)$ plus appropriate
remainder-in-the-quadratic-term bookkeeping. See Rump (1996) §6 [2] and
Schichl–Neumaier (2005) [6].

Convergence: at a regular point,
$q(\mathbf{F}_{s2}(\mathbf{x}, c), f(\mathbf{x})) = O(\mathrm{wid}(\mathbf{x})^3)$
— order 3. At a stationary point, $O(\mathrm{wid}(\mathbf{x})^2)$
with a *better* constant than first-order slopes. See the convergence-orders
page.

### Pseudocode: univariate slope arithmetic

```
struct Slope:
    c_val   :: Interval    # f(c), point evaluation (thin)
    range   :: Interval    # F(X), range enclosure on X
    slope   :: Interval    # S(X, c), slope enclosure

function Slope_var(X, c):
    return Slope(Interval(c), X, Interval(1))

function Slope_const(k):
    return Slope(Interval(k), Interval(k), Interval(0))

function mul(A, B):
    return Slope(
        c_val = A.c_val * B.c_val,
        range = A.range * B.range,
        slope = A.slope * B.c_val + A.range * B.slope   # "left interval, right point" form
    )

# Note: there are two correct conventions for the product slope,
#   S_product = S_A · G_c + F · S_B     (used above)
#   S_product = S_A · G + F_c · S_B
# The first keeps one operand point-valued; both enclose the true slope.
# Rump 1996 proves convention 1 is (weakly) tighter.
```

### Worked example

$f(x) = x \cdot (1 - x)$ on $\mathbf{x} = [0, 1]$, $c = \tfrac{1}{2}$.

- Derivative enclosure: $f'(\mathbf{x}) = 1 - 2\mathbf{x} = [-1, 1]$.
- Slope: $s_f(x, \tfrac{1}{2}) = (x(1-x) - \tfrac{1}{4})/(x - \tfrac{1}{2}) = \tfrac{1}{2} - x$,
  so $\mathbf{s}(\mathbf{x}, \tfrac{1}{2}) = [-\tfrac{1}{2}, \tfrac{1}{2}]$.
  Tighter than derivative (half as wide).
- Slope form:
  $\tfrac{1}{4} + [-\tfrac{1}{2}, \tfrac{1}{2}] \cdot [-\tfrac{1}{2}, \tfrac{1}{2}] = \tfrac{1}{4} + [-\tfrac{1}{4}, \tfrac{1}{4}] = [0, \tfrac{1}{2}]$.
- Mean-value form:
  $\tfrac{1}{4} + [-1, 1] \cdot [-\tfrac{1}{2}, \tfrac{1}{2}] = [-\tfrac{1}{4}, \tfrac{3}{4}]$.

Slope form's width $\tfrac{1}{2}$, mean-value $\tfrac{3}{4}$; both contain
the true range $[0, \tfrac{1}{4}]$, both order 2, slope has a smaller
constant.

### Sharp edges

- **Anchor precision.** $c$ should be *representable*: otherwise $f(c)$ is
  already an interval and the "thin" value entry is not thin. The
  propagation rules above assume `c_val` is thin or nearly so.
- **Two-sided optimal centers.** Like Baumann for mean-value, there is an
  analogous optimal $c$ for slope forms; it is rarely computed, and the
  usual $c = \mathrm{mid}(\mathbf{x})$ is already near-optimal.
- **Division slope.** $(\mathbf{F}, \mathbf{S}) / (\mathbf{G}, \mathbf{T})$
  requires $0 \notin \mathbf{G}_c$; if $\mathbf{G}_c$ is thin and the
  division is valid at $c$ but $\mathbf{G} \ni 0$, the result is still
  meaningful as a slope but the *range* enclosure is $[-\infty, \infty]$
  (extended). Handle with decorations.
- **Slope vs AD-derivative.** Forward-mode AD evaluated with intervals gives
  $\mathbf{F}'(\mathbf{x})$. The slope is strictly smaller in general.
  Reverse mode also gives derivatives, not slopes. To get slopes you must
  implement the pair-based arithmetic explicitly; no AD framework does this
  for free.
- **Numerical degeneracy in the product slope.** When $\mathbf{F}_c$ is not
  exactly representable, the chosen convention
  ($\mathbf{S}_A \cdot \mathbf{G}_c + \mathbf{F} \cdot \mathbf{S}_B$)
  introduces a mixed term; in branch-and-bound this accumulates. Rump
  recommends using the *symmetric* convention
  $\tfrac{1}{2}(\mathbf{S}_A \cdot \mathbf{G}_c + \mathbf{F} \cdot \mathbf{S}_B) + \tfrac{1}{2}(\mathbf{S}_A \cdot \mathbf{G} + \mathbf{F}_c \cdot \mathbf{S}_B)$
  for best-case tightness, at double cost [2].
- **Integer powers.** $\mathbf{X}^n$ for small $n$ has a closed-form slope
  polynomial (see above); use it rather than deriving by $n - 1$
  applications of the product rule, which bloats the slope interval.

## References

1. R. Krawczyk, A. Neumaier, "Interval slopes for rational functions and
   associated centered forms", *SIAM J. Numer. Anal.* 22 (1985), 604–616.
   https://doi.org/10.1137/0722036
2. S. M. Rump, "Expansion and estimation of the range of nonlinear
   functions", *Mathematics of Computation* 65 (1996), 1503–1512.
   https://doi.org/10.1090/S0025-5718-96-00773-8
   (author preprint: https://www.tuhh.de/ti3/paper/rump/Ru96b.pdf)
3. S. M. Rump, "Fast verification of solutions of matrix equations",
   *Numer. Math.* 90 (2001), 755–773. https://doi.org/10.1007/PL00005483
4. A. Neumaier, *Interval Methods for Systems of Equations*, CUP, 1990,
   §5.3 (slopes).
5. L. V. Kolev, "Use of interval slopes for the irrational part of
   factorable functions", *Reliable Computing* 3 (1997), 83–93.
   https://doi.org/10.1023/A:1009930004273
6. H. Schichl, A. Neumaier, "Interval analysis on directed acyclic graphs
   for global optimization", *J. Global Optim.* 33 (2005), 541–562.
   https://doi.org/10.1007/s10898-005-0937-x
   (author preprint: https://www.mat.univie.ac.at/~neum/ms/daggo.pdf) [[preprint]](http://arnold-neumaier.at/ms/dag.pdf)

- PDF (local): http://arnold-neumaier.at/ms/dag.pdf
