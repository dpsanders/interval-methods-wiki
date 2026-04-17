# Affine arithmetic (Stolfi–de Figueiredo)

## Informal overview

Affine arithmetic (AA) represents an uncertain quantity as an affine
combination of **noise symbols** $\varepsilon_i \in [-1, 1]$ [1, 2]:

$$\hat{x} = x_0 + x_1 \varepsilon_1 + x_2 \varepsilon_2 + \cdots + x_n \varepsilon_n.$$

Addition, subtraction, and multiplication by a scalar are exact (noise
symbols line up). Nonlinear operations introduce a *new* noise symbol to
absorb the linearisation error, so every $x \cdot y$, $\sqrt{x}$, $\exp(x)$
enlarges the representation by one symbol. The payoff is that correlated
subtraction $\hat{x} - \hat{x} = 0$ is *exact* — the whole dependency problem
of interval arithmetic vanishes as long as the nonlinear errors are small.
The cost is the representation grows linearly in the operation count;
ordinary branch-and-bound needs *condensation* (merging or dropping symbols).
The two canonical linearisation choices are **Chebyshev** (minimax error on
the range) and **min-range** (preserve monotonicity; smaller error on the
*image range* even if not the sup-norm optimum) [2]. For range bounding use
Chebyshev; for monotonicity-preserving contractors use min-range. The
classical failure: branching on a noise symbol does not split the box the
way splitting an interval-valued variable does — AA is not a drop-in
replacement for interval arithmetic in a branch-and-bound.

## Detailed treatment

### Affine form

An **affine form** over a universe of noise symbols $\{\varepsilon_i\}$ is a
finite-support affine combination

$$\hat{x} = x_0 + \sum_{i \in S(\hat{x})} x_i \varepsilon_i, \qquad \varepsilon_i \in [-1, 1], \quad x_i \in \mathbb{R}.$$

The *range* of $\hat{x}$ is the interval

$$\operatorname{range}(\hat{x}) = [x_0 - \operatorname{rad}(\hat{x}),\; x_0 + \operatorname{rad}(\hat{x})], \qquad \operatorname{rad}(\hat{x}) = \sum_i |x_i|.$$

Two affine forms are **correlated** if their support sets overlap; the
shared symbols encode joint dependencies.

Initially a variable $x \in [a, b]$ is represented by

$$\hat{x} = \tfrac{a + b}{2} + \tfrac{b - a}{2} \cdot \varepsilon_k$$

for a fresh symbol $\varepsilon_k$. Subsequent operations produce affine
forms on the shared symbol set plus new ones.

### Affine operations

Let $\hat{x} = x_0 + \sum x_i \varepsilon_i$ and
$\hat{y} = y_0 + \sum y_i \varepsilon_i$ (pad missing indices with 0
coefficient).

**Linear ops (exact).**

$$\alpha \hat{x} + \beta \hat{y} + \gamma = (\alpha x_0 + \beta y_0 + \gamma) + \sum_i (\alpha x_i + \beta y_i) \varepsilon_i.$$

**Multiplication (approximate).**

$$\hat{x} \cdot \hat{y} = x_0 y_0 + \sum_i (x_0 y_i + y_0 x_i) \varepsilon_i + \text{nonlinear term}.$$

The bilinear term $(\sum x_i \varepsilon_i)(\sum y_j \varepsilon_j)$ is
enclosed by a *new* symbol $\varepsilon_{k+1}$ with coefficient equal to an
upper bound on its magnitude:

$$\hat{x} \cdot \hat{y} = x_0 y_0 + \sum_i (x_0 y_i + y_0 x_i) \varepsilon_i + r_{\mathrm{nl}} \cdot \varepsilon_{k+1},$$

$$r_{\mathrm{nl}} = \operatorname{rad}(\hat{x} - x_0) \cdot \operatorname{rad}(\hat{y} - y_0) + \text{correction}.$$

Stolfi–de Figueiredo (2004) give an enclosure
$r_{\mathrm{nl}} = (\sum_i |x_i|)(\sum_i |y_i|) - |\sum_i x_i y_i|$ for the
product [2], which is strictly smaller than the $\operatorname{rad} \cdot \operatorname{rad}$
upper bound and accounts for the "self-correlated" cross term
$x_i y_i \varepsilon_i^2$. Implementations either use the simple bound or
track an additional affine term $\sum x_i y_i \varepsilon_i^2$ with
$\varepsilon_i^2 \in [0, 1]$ (which is asymmetric — noise symbols should be
centered — so the asymmetric part is subsumed into $x_0 y_0$'s constant).

**Elementary functions $\varphi$.** For monotonic $\varphi$ on
$\operatorname{range}(\hat{x})$:

1. Pick a linearisation $\varphi(t) \approx \alpha t + \beta$ on
   $\operatorname{range}(\hat{x}) = [a, b]$.
2. Let $E = \max_{t \in [a, b]} |\varphi(t) - \alpha t - \beta|$ (the
   linearisation error).
3. Return $\varphi(\hat{x}) = \alpha \hat{x} + \beta + E \cdot \varepsilon_{\mathrm{new}}$.

Two rules for $\alpha, \beta$:

- **Chebyshev / minimax**: choose $\alpha, \beta$ to minimise
  $\max |\varphi(t) - \alpha t - \beta|$ over $[a, b]$. For $C^2$-monotonic
  $\varphi$, this is the *chord approximation*
  $\alpha = (\varphi(b) - \varphi(a))/(b - a)$, $\beta$ picked so the error
  $\varphi(t) - \alpha t - \beta$ has equal magnitudes at the endpoints and
  the critical point; in Stolfi's original presentation
  $\beta = (\varphi(a) + \varphi(b))/2 - \alpha(a + b)/2 + (\text{error sign}) \cdot E/2$ [2].
- **Min-range**: choose $\alpha = \min_{[a,b]} \varphi'(t)$ (or max,
  depending on sign); this preserves
  $\operatorname{range}(\text{min-range } \hat{x}) \supseteq \varphi(\operatorname{range}(\hat{x}))$
  tightly on the *ends* at the cost of a worse sup-norm. Used when
  monotonicity of the affine form's range in the underlying variable is
  important (e.g. for McCormick-style relaxations or for contractors).

For $\varphi(t) = t^2$ on $[a, b]$ the two choices give different results;
the Chebyshev choice has linearisation error $(b - a)^2/8$, the min-range
has error $(b - a)^2 \cdot \max(a^2, b^2) / (\text{something})$ — typically
worse in sup-norm but better at the endpoints. The de Figueiredo–Stolfi
(2004) paper tabulates both for $\sqrt{\phantom{x}}$, $\exp$, $\log$, $x^2$,
$1/x$ [2].

### Division and reciprocal

$1/\hat{x}$ is nonlinear; use the Chebyshev or min-range chord on $1/t$
over $\operatorname{range}(\hat{x})$ (assuming
$0 \notin \operatorname{range}(\hat{x})$). Division
$\hat{x}/\hat{y} = \hat{x} \cdot (1/\hat{y})$ composes two new noise
symbols (one from reciprocal, one from product).

### Condensation

Long computations accumulate many noise symbols (every nonlinear op adds
one). Common strategies:

- **Hard cap + repack**: fix a maximum number of symbols $N$; when
  exceeded, sum the magnitudes of the smallest symbols into a single new
  $\varepsilon_{\mathrm{cap}}$ symbol. Efficient, loses correlation with
  the merged symbols.
- **Age-based**: merge symbols older than some threshold; preserves recent
  correlations that matter most for the current operation.
- **Sparse**: keep only symbols whose coefficient exceeds a magnitude
  threshold $\tau$; sweep the rest.

The paper by Vaccaro–Cañizares (2009) on AA for power-flow studies gives
practical condensation guidelines [5]; de Figueiredo–Stolfi (2004) §5 [2]
discusses the Chebyshev/min-range tradeoff's interaction with condensation.

### Range bounding vs inclusion function

Given an expression $f$ built from AA ops on a starting box $\mathbf{x}$,
the affine form $\hat{f} = \hat{f}(\varepsilon)$ has a range
$[f_0 - \operatorname{rad}, f_0 + \operatorname{rad}]$. The *inclusion* of
$f(\mathbf{x})$ is

$$f(\mathbf{x}) \subseteq \operatorname{range}(\hat{f}),$$

because every $x \in \mathbf{x}$ corresponds to some choice of
$\varepsilon_i$'s in $[-1, 1]$ on the initial variables, and the nonlinear
error symbols are over-approximated independently.

AA is thus an *inclusion function* with order-2 convergence when only
quadratic nonlinearities are present (the bilinear-error term shrinks like
$\operatorname{wid}(\mathbf{x})^2$), degrading to order 1 for higher-degree
nonlinearities that require wider Chebyshev approximations. In practice AA
sits between natural extension and mean-value in accuracy on individual
operations, but is *much* tighter on correlated expressions like $x - x$,
$x \cdot x - x^2$, $(x + y)^2 - x^2 - 2xy - y^2$.

### Relation to linear relaxation

AA is essentially a *linear relaxation* that tracks the uncertainty in a
lifted $\varepsilon$-space. Projecting back to the variable space gives an
interval enclosure (the range); keeping the full affine form and
*linearising a constraint* over it gives a linear programme, which is the
bridge to McCormick-style relaxations and RLT.

### Pseudocode

```
struct AffineForm:
    c        :: Float            # central value x_0
    terms    :: dict(symbol_id → Float)   # sparse {i: x_i}

function from_interval(X, fresh_id):
    c = 0.5 * (X.lo + X.hi)
    r = 0.5 * (X.hi - X.lo)
    return AffineForm(c, {fresh_id: r})

function rad(a):
    return sum(abs(v) for v in a.terms.values())

function range_of(a):
    return Interval(a.c - rad(a), a.c + rad(a))

function add(a, b):
    terms = a.terms.copy()
    for (id, v) in b.terms: terms[id] = terms.get(id, 0) + v
    return AffineForm(a.c + b.c, terms)

function scalar_mul(α, a):
    return AffineForm(α * a.c, { id : α*v for (id, v) in a.terms })

function mul(a, b, fresh_id):
    c = a.c * b.c
    new_terms = {}
    for (id, v) in a.terms: new_terms[id] = a.c * v        # cross terms
    for (id, v) in b.terms: new_terms[id] = new_terms.get(id, 0) + b.c * v
    # Nonlinear error (Stolfi–de Figueiredo tight bound)
    ra, rb = rad(a), rad(b)
    # Simple upper bound: ra * rb
    nl = ra * rb
    new_terms[fresh_id] = nl
    return AffineForm(c, new_terms)

function unary_chebyshev(φ, φ_deriv, a, fresh_id):
    X = range_of(a)
    α = (φ(X.hi) − φ(X.lo)) / (X.hi − X.lo)
    # Shift so that φ(t) − α t has mean error zero across the range
    tmax = point where φ'(t) = α     # exists for concave/convex φ
    zeta = 0.5 * (φ(X.lo) + φ(tmax) − α*(X.lo + tmax))
    β = zeta
    E = 0.5 * |φ(tmax) − α*tmax − β| + 0.5 * |φ(X.lo) − α*X.lo − β|   # equioscillation
    result = scalar_mul(α, a)
    result.c += β
    result.terms[fresh_id] = E
    return result
```

### Worked example

$f(x, y) = x \cdot y$ on $\mathbf{x} = [1, 2]$, $\mathbf{y} = [3, 4]$,
correlated via $y = x + 2$.

- Initial: $\hat{x} = 1.5 + 0.5 \varepsilon_1$, and *because of the
  correlation* $\hat{y} = \hat{x} + 2 = 3.5 + 0.5 \varepsilon_1$.
- Product: central $1.5 \cdot 3.5 = 5.25$; cross terms
  $1.5 \cdot 0.5 \varepsilon_1 + 3.5 \cdot 0.5 \varepsilon_1 = 2.5 \varepsilon_1$;
  nonlinear error $\operatorname{rad} \cdot \operatorname{rad} = 0.5 \cdot 0.5 = 0.25$,
  so new symbol $\varepsilon_2$ with coefficient $0.25$.
- Affine form: $5.25 + 2.5 \varepsilon_1 + 0.25 \varepsilon_2$. Range:
  $[5.25 - 2.75,\; 5.25 + 2.75] = [2.5, 8]$.
- True range (with $y = x + 2$, $x \in [1, 2]$): $x(x+2) = x^2 + 2x$ on
  $[1, 2]$, range $[3, 8]$.
- Excess: $0.5$ on the low side. Compare natural extension:
  $\mathbf{x} \cdot \mathbf{y} = [1, 2] \cdot [3, 4] = [3, 8]$ — AA is
  *worse* here because it discarded the monotonicity info at initial.

This illustrates the tradeoff: AA wins when correlations are the dominant
issue ($x - x$, $x^2 - x \cdot x$); NE wins when monotonicity is. Good
solvers take the intersection of both.

$f(x) = x - x$ on $\mathbf{x} = [1, 2]$:

- NE: $[1, 2] - [1, 2] = [-1, 1]$.
- AA: $\hat{x} = 1.5 + 0.5 \varepsilon_1$, $\hat{x} - \hat{x} = 0$, range
  $\{0\}$. Exact.

### Sharp edges

- **Symbol accounting.** Every nonlinear op mints a fresh symbol; in a DAG
  evaluator you must thread a global counter or a fresh-symbol generator
  through every node. Parallel evaluation needs a thread-safe generator.
- **Chebyshev vs min-range.** No single choice is always best. Min-range is
  the default in Comba–Stolfi (1993) for computer graphics (avoids visual
  artefacts at the endpoints) [1]; Chebyshev is the default in
  de Figueiredo–Stolfi (2004) for general range-bounding [2]. Some
  libraries pick per operation based on the current context.
- **Asymmetric linearisation error.** The Chebyshev choice is only
  symmetric if the function is convex or concave on $[a, b]$. For
  mixed-curvature functions (e.g. $\sin$ on $[-\pi, \pi]$) the symmetric
  error is coarse; a two-piece (asymmetric) representation with two new
  symbols is tighter but doubles the asymptotic growth rate.
- **No branching semantics.** Subdividing an interval
  $\mathbf{x} \to \mathbf{x}_1 \cup \mathbf{x}_2$ is straightforward.
  Subdividing an affine form is not: you cannot split $\varepsilon_1$ into
  $\varepsilon_1^{(1)}$ and $\varepsilon_1^{(2)}$ without losing the
  correlations with every form that also uses $\varepsilon_1$. Practical
  B&B with AA *rebuilds* the initial affine forms after each split.
- **Interaction with rounding.** Affine arithmetic over floating-point
  requires every coefficient operation to be outward-rounded; a single
  rounded-to-nearest sum in $\operatorname{rad}(\cdot)$ invalidates the
  enclosure. Gay–Rump (2002) give a careful rounding-aware AA [6].
- **Comba–Stolfi original bilinear bound.** The original 1993 paper's
  nonlinear-error term is $(\sum_i |x_i|)(\sum_i |y_i|)$, loose; the 2004
  paper's tighter bound
  $(\sum_i |x_i|)(\sum_i |y_i|) - |\sum_i x_i y_i|$ is a real improvement
  and is what modern libraries use [2].
- **Reduced affine arithmetic (RAA).** Messine (2002) proposed bounding
  the total nonlinear error in a single accumulator rather than minting a
  new symbol each op [4]. Weaker in principle but cheap; used in
  `affineArith` and IBEX-based relaxations.

## References

1. J. L. D. Comba, J. Stolfi, "Affine arithmetic and its applications to
   computer graphics", *Proceedings of SIBGRAPI '93*, 1993, 9–18.
   https://www.ic.unicamp.br/~stolfi/EXPORT/papers/by-tag/com-sto-93-sibgrapi.pdf
2. L. H. de Figueiredo, J. Stolfi, "Affine arithmetic: concepts and
   applications", *Numerical Algorithms* 37 (2004), 147–158.
   https://doi.org/10.1023/B:NUMA.0000049462.70970.b6
3. L. H. de Figueiredo, J. Stolfi, *Self-Validated Numerical Methods and
   Applications*, IMPA monograph 21, 1997.
   https://www.ic.unicamp.br/~stolfi/EXPORT/papers/by-tag/fig-sto-97-book.pdf
4. F. Messine, "Extensions of affine arithmetic: application to
   unconstrained global optimization", *J. Universal Comp. Sci.* 8 (2002),
   992–1015. https://doi.org/10.3217/jucs-008-11-0992
5. A. Vaccaro, C. A. Cañizares, "An affine arithmetic-based framework for
   uncertain power flow analysis", *IEEE Trans. Power Syst.* 24 (2009),
   1885–1896. https://doi.org/10.1109/TPWRS.2009.2030277
6. O. Gay, S. Rump, "Verification in the presence of numerical uncertainty
   using interval and affine arithmetic", SCAN 2002 preprint.
7. W. Tucker, *Validated Numerics*, Princeton University Press, 2011,
   §4.5.
   https://press.princeton.edu/books/hardcover/9780691147819/validated-numerics

