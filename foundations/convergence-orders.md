# Convergence orders for inclusion forms

## Informal overview

"Order $\alpha$" means the excess width of an inclusion enclosure over the
true range shrinks like $\operatorname{wid}(\mathbf{x})^\alpha$ as the box
shrinks. Order 1 (natural extension) is the default [1]; order 2 (mean-value,
centered, slopes) is the standard improvement [5, 6, 7]; order $k+1$ is
achievable with Taylor models of order $k$ [8]. This page specifies the
theorems, the precise metric (Hausdorff vs excess), and how to verify the
order experimentally — the standard trap being that global convergence order
is a *worst-case* statement and local experiments on a specific box can see
any order from 0 (at a minimum of $f$) up to $\infty$ (at a root of a
high-order Taylor remainder). The page's pragmatic content: a recipe for
log-log regression on a subdivision sequence, and the warning that quadratic
convergence collapses to linear at stationary points of $f$ (the *cluster
effect*, treated separately under `cluster-problem/`).

## Detailed treatment

### Two metrics

Given an inclusion $\mathbf{F}(\mathbf{x}) \supseteq f(\mathbf{x})$, two
overestimation metrics are in use.

1. **Excess** (one-sided Hausdorff):

   $$q^*(\mathbf{F}(\mathbf{x}), f(\mathbf{x})) = \max(\underline{f(\mathbf{x})} - \underline{\mathbf{F}(\mathbf{x})},\; \overline{\mathbf{F}(\mathbf{x})} - \overline{f(\mathbf{x})}).$$

   Always non-negative because $\mathbf{F} \supseteq f$. This is what
   branch-and-bound cares about — the lower bound on $f$ is
   $\underline{\mathbf{F}(\mathbf{x})}$.

2. **Hausdorff** (two-sided):

   $$q(\mathbf{A}, \mathbf{B}) = \max(|\underline{A} - \underline{B}|,\; |\overline{A} - \overline{B}|).$$

   With $\mathbf{F} \supseteq f$,
   $q(\mathbf{F}(\mathbf{x}), f(\mathbf{x})) = q^*(\mathbf{F}(\mathbf{x}), f(\mathbf{x}))$.

Under subdivision the interesting quantity is the *excess* of the union:

$$q^*\Bigl(\bigcup_j \mathbf{F}(\mathbf{x}_j),\; f(\mathbf{x}_0)\Bigr)$$

which is bounded above by $\max_j q^*(\mathbf{F}(\mathbf{x}_j), f(\mathbf{x}_j))$
— the *pointwise* excess on the subdivision.

### Order-$\alpha$ convergence, formally

Following Neumaier (1990) §2.3 [3] and Moore–Kearfott–Cloud (2009) §6.2 [2]:

**Definition.** An inclusion function $\mathbf{F}$ for $f$ has **order
$\alpha$ convergence** on a domain $D$ if there is a constant $c$ such that
for every box $\mathbf{x} \subseteq D$,

$$q(\mathbf{F}(\mathbf{x}), f(\mathbf{x})) \;\leq\; c \cdot \operatorname{wid}(\mathbf{x})^\alpha.$$

(Here $\operatorname{wid}$ of a box is the max side length; some authors use
the sum.)

**Theorem (Moore [1]).** For a rational $f$, the natural extension has order 1.

**Theorem (Krawczyk–Nickel [5]).** For a $C^2$ function $f$, the mean-value
form $\mathbf{F}_m(\mathbf{x}) = f(m) + \mathbf{F}'(\mathbf{x}) \cdot (\mathbf{x} - m)$
with $m = \operatorname{mid}(\mathbf{x})$ has order 2.

**Theorem (Baumann [6]).** For the mean-value form, there is an *optimal
center* $m^*(\mathbf{x}) \in \mathbf{x}$ giving the smallest upper (resp.
lower) endpoint. Using $m^*$ preserves order 2 and achieves the smallest
possible constant over all choices of center; in general
$m^* \neq \operatorname{mid}(\mathbf{x})$. See mean-value-form page for the
formula.

**Theorem (Krawczyk–Neumaier slopes [7]).** Slopes deliver order 2 with a
constant no worse than the mean-value form, and at interior extrema of $f$
they still give a tight bound on the extremum's value (whereas mean-value
at $m = x^*$ with $\mathbf{F}'(\mathbf{x}) \ni 0$ degenerates).

**Theorem (Berz–Makino [8]).** A Taylor model of order $k$ with polynomial
part $P$ and remainder interval $I$ has range enclosure of order $k+1$,
provided the Taylor expansion converges on the domain and rounding is outward.

**Theorem (Garloff [9]).** The Bernstein form of a polynomial $p$ on a box
gives an enclosure with order-2 convergence (Hausdorff), and is *exact at
the vertices of $\mathbf{x}$*: the minimum and maximum of $p$ over
$\mathbf{x}$ both lie in the computed enclosure's endpoints up to rounding.

### Where the orders collapse

Order-2 forms degenerate to order 1 (and eventually to stall) at points where
$f$ has a local extremum. Specifically, at a minimiser $x^*$,

$$f(x) \approx f(x^*) + \tfrac{1}{2} (x - x^*)^\top H (x - x^*)$$

and every inclusion form is forced to over-estimate the lower endpoint by
$c \cdot \operatorname{wid}(\mathbf{x})^2$ for a geometry-dependent $c$. That
$O(w^2)$ looks like order 2 on $f$ but is order 2 *everywhere including the
minimum*, which means the *relative* accuracy at the minimum is bounded away
from 0 no matter how small $\mathbf{x}$ is. This is the cluster-effect
mechanism; the cluster-problem section covers it.

### Measuring the order empirically

Algorithm. Given an inclusion $\mathbf{F}$ and a known-tight enclosure
$\mathbf{F}_{\mathrm{ref}}$ (e.g. a very high-order Taylor model, or the
analytical range for a test function), and a starting box $\mathbf{x}_0$:

```
function measure_order(F, F_ref, x0, k_max):
    widths = []
    errors = []
    for k in 0 .. k_max:
        X = center_of(x0) ± wid(x0) * 2.0^(-k-1)    # shrink around a fixed point
        widths.append(wid(X))
        e = hausdorff(F(X), F_ref(X))
        errors.append(e)
    # Fit log(e) = α log(w) + log(c) by least squares
    α, logc = linreg(log.(widths), log.(errors))
    return α
```

Caveats:

- Subdivide *around a generic point* of $f$'s domain, not at a root or an
  extremum. Both distort the measurement (the ideal $f$ is locally constant
  near an extremum so the inclusion looks artificially tight).
- Pick the smallest box such that floating-point rounding error
  ($\sim \mathrm{ulp} \cdot \operatorname{mag}(\mathbf{F}(\mathbf{x}))$) is
  still below the overestimation you want to measure. Below that boundary
  rounding dominates and the empirical order saturates at 0.
- Average over several subdivisions rather than nested halvings; nested
  halvings can accidentally hit $x^2$ symmetries that make mean-value look
  better than it is.
- For Taylor models, the empirical order of the *range bound* is $k+1$ but
  the order of the *polynomial* part alone is unbounded — measure both.

### Pseudocode: Hausdorff distance on intervals

```
function q(A, B):
    return max(abs(A.lo - B.lo), abs(A.hi - B.hi))
```

### Worked example

Take $f(x) = x(1 - x)$ on $\mathbf{x} = [0.4, 0.6]$ (so
$\operatorname{mid} = 0.5$, $\operatorname{wid} = 0.2$). The true range is
$f(\mathbf{x}) = [f(0.4), f(0.5)] = [0.24, 0.25]$.

- **Natural extension:** $\mathbf{X}(1 - \mathbf{X}) = [0.4, 0.6] \cdot [0.4, 0.6] = [0.16, 0.36]$.
  Excess $0.11$. Width of enclosure $0.20$.
- **Mean-value at $m = 0.5$:** $f(m) = 0.25$, $f'(\mathbf{X}) = 1 - 2\mathbf{X} = [-0.2, 0.2]$,
  $\mathbf{F}_m(\mathbf{x}) = 0.25 + [-0.2, 0.2] \cdot [-0.1, 0.1] = 0.25 + [-0.02, 0.02] = [0.23, 0.27]$.
  Excess $0.02$. Width $0.04$.
- **Baumann-optimal:** $m^* = 0.5$ here (interior stationary point), so same
  as above.
- **Slope at $m = 0.5$:** the slope
  $s(x, 0.5) = (f(x) - f(0.5))/(x - 0.5) = 0.5 - x$, so
  $\mathbf{S}(\mathbf{x}, 0.5) = [-0.1, 0.1]$; same as derivative for this
  quadratic. In general slope $\subseteq$ derivative strictly.

Halve to $\mathbf{x} = [0.45, 0.55]$ ($\operatorname{wid} = 0.1$):

- Natural: $[0.2025, 0.3025]$, excess $0.055$. Ratio with
  $\operatorname{wid}$: $0.55$ — suggests order 1 (check with another halving).
- Mean-value: $0.25 + [-0.1, 0.1] \cdot [-0.05, 0.05] = [0.245, 0.255]$,
  excess $0.005$. Ratio $0.05$ — order 2.

### Sharp edges

- **Interior vs corner extrema.** Order-2 forms lose their advantage when the
  extremum sits on the boundary of $\mathbf{x}$: $\mathbf{F}'(\mathbf{x}) \ni 0$
  ruins the mean-value bound from that side. Slopes and monotonicity tests
  mitigate [7].
- **Higher order isn't free.** Taylor model of order $k$ costs $O(n^k)$ in
  the number of variables; Bernstein of total degree $d$ costs the same.
  Order 2 forms are the sweet spot for most solvers.
- **Overestimation can be *non-monotone* in subdivision depth** for certain
  forms that depend on the center (mean-value with $\operatorname{mid}$):
  splitting at $\operatorname{mid}$ sometimes *increases* total overestimation
  before it decreases. Baumann-optimal does not have this pathology [6].

## References

1. R. E. Moore, *Interval Analysis*, Prentice-Hall, 1966.
2. R. E. Moore, R. B. Kearfott, M. J. Cloud, *Introduction to Interval
   Analysis*, SIAM, 2009, §6. https://doi.org/10.1137/1.9780898717716
3. A. Neumaier, *Interval Methods for Systems of Equations*, CUP, 1990, §2.3.
4. G. Alefeld, J. Herzberger, *Introduction to Interval Computations*,
   Academic Press, 1983 (§5).
5. R. Krawczyk, K. Nickel, "Die zentrische Form in der Intervallarithmetik,
   ihre quadratische Konvergenz und ihre Inklusionsisotonie", *Computing* 28
   (1982), 117–137. https://doi.org/10.1007/BF02241740
6. E. Baumann, "Optimal centered forms", *BIT* 28 (1988), 80–87.
   https://doi.org/10.1007/BF01934696
7. R. Krawczyk, A. Neumaier, "Interval slopes for rational functions and
   associated centered forms", *SIAM J. Numer. Anal.* 22 (1985), 604–616.
   https://doi.org/10.1137/0722036
8. K. Makino, M. Berz, "Taylor models and other validated functional inclusion
   methods", *Int. J. Pure Appl. Math.* 4 (2003), 379–456.
   https://bt.pa.msu.edu/pub/papers/TMIJPAM03/TMIJPAM03.pdf
9. J. Garloff, "The Bernstein algorithm", *Interval Computations* 2 (1993),
   154–168. https://kops.uni-konstanz.de/handle/123456789/28001

