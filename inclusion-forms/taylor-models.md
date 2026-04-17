# Taylor models (Berz–Makino)

## Informal overview

A **Taylor model** on a box $\mathbf{x}$ with reference point $c \in \mathbf{x}$
is a pair $T = (P, I)$, where
$P(x) = \sum_{|\alpha| \leq k} a_\alpha (x - c)^\alpha$ is a polynomial of
total degree $\leq k$ with *exact* (usually floating-point) coefficients, and
$I$ is an interval containing the truncation and rounding error: for every
$x \in \mathbf{x}$, $f(x) \in P(x - c) + I$ [1, 2]. The polynomial part
absorbs the correlated information that plain interval arithmetic discards;
only the remainder $I$ is swept under the rug. Convergence is order $k+1$ in
$\operatorname{wid}(\mathbf{x})$, so a handful of polynomial terms can give
orders of magnitude less overestimation than a mean-value form. The cost is
arithmetic on multivariate polynomials — multiplication is $O(\binom{n+k}{k}^2)$
in the number of coefficients — and the delicate bookkeeping of how much of
the new-product error gets *swept* into $I$ vs kept as a polynomial term
(**sweeping**). Failure modes: the remainder $I$ *blows up* under long
compositions (remainder bloat), and the coefficient type must be
interval-valued to account for outward-rounded coefficient computations
(*coefficient-interval* Taylor models per Makino–Berz 2003 [2]).

## Detailed treatment

### Definition

Fix a box $\mathbf{x} \subseteq \mathbb{R}^n$, a reference point
$c \in \mathbf{x}$, and a max total degree $k \geq 0$. A **Taylor model of
order $k$** for $f : \mathbf{x} \to \mathbb{R}$ is a pair

$$T = (P, I), \qquad P(y) = \sum_{|\alpha| \leq k} a_\alpha y^\alpha, \quad y = x - c, \qquad I \in \mathbb{IR},$$

with the property

$$f(x) \in P(x - c) + I \qquad \text{for every } x \in \mathbf{x}.$$

In Berz–Makino's implementation (COSY INFINITY) and in Makino–Berz (2003) [2]
the coefficients $a_\alpha$ are *floating-point numbers*; the remainder $I$
picks up the coefficient round-off. In the later *coefficient-interval*
formulation (Makino–Berz 2003 §5 [2]) the coefficients are themselves thin
intervals, which is slightly more expensive but makes bookkeeping cleaner —
JuliaIntervals' `TaylorModels.jl` uses this.

For vector-valued $\mathbf{f} : \mathbf{x} \to \mathbb{R}^m$ a TM is a
component-wise tuple of scalar TMs.

### Arithmetic

Let $T_1 = (P_1, I_1)$, $T_2 = (P_2, I_2)$ enclose $f_1, f_2$ on the same
$\mathbf{x}, c$.

**Addition/subtraction.**

$$T_1 \pm T_2 = (P_1 \pm P_2,\; I_1 \pm I_2).$$

No sweeping. The polynomial degree is preserved.

**Multiplication.** Let $P_1 \cdot P_2 = P_{12} + R_{12}$ where $P_{12}$
contains the monomials of total degree $\leq k$ and $R_{12}$ the monomials
of total degree $k+1, \ldots, 2k$. Let $B(R_{12})$ be any enclosure of
$R_{12}$ on $\mathbf{x}$ (typically by interval-evaluating the high-degree
polynomial over the box, or by a Bernstein-form enclosure; in COSY by
interval bounds on each monomial with $y_i \in \mathbf{x}_i - c_i$). Let
$B(P_1), B(P_2)$ be enclosures of the polynomial parts.

$$T_1 \cdot T_2 = \bigl(P_{12},\; B(R_{12}) + B(P_1) \cdot I_2 + I_1 \cdot B(P_2) + I_1 \cdot I_2\bigr).$$

The cross terms $B(P_i) \cdot I_j$ are the **remainder propagation** that
makes TMs sharper than naive interval arithmetic: they use the full
polynomial enclosure of the other factor, not its interval hull.

**Elementary functions.** For $\varphi \in \{\exp, \log, \sin, \ldots\}$ and
$T = (P, I)$ enclosing $f$:

1. Let $\hat{f}(y) = \varphi(P(y) + I)$. Expand $\varphi$ as a Taylor
   polynomial of degree $k$ in the scalar variable $s = P(y) + I$ around
   $s_0 = a_0$ (the constant term of $P$):

   $$\varphi(s) = \sum_{j=0}^{k} \tfrac{\varphi^{(j)}(s_0)}{j!} (s - s_0)^j + R_\varphi(s;\, s_0,\, k).$$

2. Substitute $s - s_0 = (P - a_0)(y) + I$: this is a TM in its own right,
   $(P - a_0, I)$. Raising it to the $j$-th TM power gives a TM; summing
   gives the order-$k$ composite polynomial $Q(y)$ and an accumulated
   remainder $I_Q$.
3. The Taylor remainder $R_\varphi$ evaluated on the enclosing set
   $B(P) + I$ adds its own interval.
4. Result: $(Q, I_Q + R_\varphi)$ truncated to total degree $k$, with the
   swept high-degree tail added to the remainder.

This is known as the **Taylor model composition rule**; Berz–Makino (1998)
[1]; Makino–Berz (2003) §4 [2].

**Integration.** For $\int_a^x T(s)\, ds$, integrate $P$ symbolically
(raising degree to $k+1$; sweep the degree-$(k+1)$ terms into the
remainder) and multiply $I$ by the length $(x - a) \in \mathbf{x} - a$.
This gives a TM for the antiderivative. Used extensively for verified ODE
integration (Makino–Berz Taylor model methods; CAPD, JuliaIntervals) [4, 5].

### Sweeping

When a polynomial operation (product, composition) would produce monomials
of degree $> k$, they are *swept* into $I$ via an interval enclosure of the
sum-of-high-degree-monomials on $\mathbf{x}$. Two strategies:

1. **Horner/interval sweep**: evaluate each high-degree monomial on
   $\mathbf{x}$ with natural interval arithmetic and sum; cheap, wide.
2. **Bernstein sweep**: convert high-degree monomials to Bernstein
   coefficients; the enclosure is tight and the conversion is $O(k^n)$.
   Favourable only in low dimension $n$.

A *sweep threshold* $\tau$ sometimes sweeps *small* low-degree coefficients
into $I$ ($|a_\alpha| \leq \tau \Rightarrow$ absorb) to keep the polynomial
sparse. Lin–Stadtherr (2007) showed that an aggressive threshold helps in
long integrations by keeping the polynomial part manageable, at the price
of a slightly larger remainder [4, 5].

### Range bounding

To bound $f(\mathbf{x}) = P(\mathbf{x} - c) + I$, bound $P$ on the box
$\mathbf{x} - c$. The naive choice is interval evaluation of $P$ (order 2
via dependency on $y$ terms). Better choices:

- **Bernstein form** on the polynomial part: order-2 convergence and tight
  at vertices. Standard in rigorous global optimisation on TMs.
- **Linear dominated bounder** (Makino–Berz 2003 §6 [2]): separate the
  linear part $a_0 + \sum a_i y_i$ (tight because affine: range over box is
  exact), then add interval bounds on the quadratic-and-higher tail.
- **LDB + QFB** (linear dominated bounder + quadratic fast bounder):
  quadratic tail bounded by completing the square or eigenvalue enclosure
  of the Hessian matrix.

### Convergence order

**Theorem (Berz–Makino 1998 [1]).** A TM of order $k$ for a $C^{k+1}$
function, with remainder computed via the Lagrange form and outward-rounded
coefficients, has $q(T(\mathbf{x}) - I_{c+}, f(\mathbf{x})) = O(\operatorname{wid}(\mathbf{x})^{k+1})$,
where $T(\mathbf{x}) - I_{c+}$ denotes the enclosure of the polynomial part
plus remainder. The polynomial part alone converges to $f$ at order $k+1$;
the remainder is $O(\operatorname{wid}(\mathbf{x})^{k+1})$ if computed
tightly.

At *stationary points* of $f$, a TM of order $k$ still delivers order $k+1$
on the polynomial side — crucially, it does not degenerate the way
mean-value forms do.

### Pseudocode

```
struct TaylorModel:
    dim        :: Int             # n
    order      :: Int             # k
    coeffs     :: dict of α → Interval   # multi-index → coefficient
    rem        :: Interval               # remainder I
    center     :: Vector            # c
    domain     :: Box               # 𝐱

function TM_add(T1, T2):
    out_coeffs = merge(T1.coeffs, T2.coeffs, +)
    return TaylorModel(T1.dim, T1.order, out_coeffs, T1.rem + T2.rem,
                       T1.center, T1.domain)

function TM_mul(T1, T2):
    k = T1.order
    full = {}       # all monomials up to 2k
    for α in T1.coeffs, β in T2.coeffs:
        full[α+β] += T1.coeffs[α] * T2.coeffs[β]
    keep = { α : full[α] for α where |α| ≤ k }
    # Sweep high-degree part
    swept = Interval(0)
    for α in full where |α| > k:
        swept += full[α] * bound_monomial(α, T1.domain - T1.center)
    cross = bound_poly(T1) * T2.rem + T1.rem * bound_poly(T2) + T1.rem * T2.rem
    return TaylorModel(T1.dim, k, keep, swept + cross, T1.center, T1.domain)

function TM_exp(T):
    k = T.order
    s0 = T.coeffs[0]                            # constant term (an interval in coeff-interval TMs)
    U = T - s0                                  # TM with zero constant term
    result = TaylorModel.constant(exp(s0), T)   # zeroth term
    factorial = 1
    U_power = TaylorModel.constant(1, T)
    for j in 1..k:
        factorial *= j
        U_power = TM_mul(U_power, U)
        result = TM_add(result, scalar_mul(exp(s0)/factorial, U_power))
    # Add Taylor remainder of exp
    enclosure = bound_poly(T) + T.rem
    taylor_rem = exp(enclosure) * (enclosure - s0)^(k+1) / factorial(k+1)
    result.rem += taylor_rem
    return result
```

### Lin–Stadtherr: TMs for verified ODE

Lin–Stadtherr (2007 [4, 5]) developed an alternative TM-based verified ODE
integrator that emphasises:

- Separating the **shrink-wrap** (a linear transformation that keeps the
  polynomial part's *shape* stable under integration) from the remainder.
- Using a **QR preconditioner** on the Jacobian of the flow to avoid the
  coordinate-aligned remainder blow-up that plagues Berz–Makino's original
  integration scheme.
- A more aggressive sweep policy tuned for stiff dynamics.

The VNODE-LP and CAPD libraries implement variants; Nedialkov–Jackson
preconditioning [6] is closely related.

### Worked example

$f(x) = \sin(x)$ on $\mathbf{x} = [-0.1, 0.1]$, $c = 0$, order 3.

- Taylor polynomial: $P(y) = y - y^3/6$.
- Remainder: $|\sin^{(4)}(\xi)|/24 \cdot y^4 \leq 1/24 \cdot 0.1^4 \approx 4.17 \times 10^{-6}$.
- Enclosure on $\mathbf{x}$: $P(\mathbf{x})$ has range
  $[-0.1 + 0.1^3/6, 0.1 - 0.1^3/6] = [-0.0998\overline{3}, 0.0998\overline{3}]$.
- TM range: $P(\mathbf{x}) + I = [-0.0998\overline{3} - 4.17 \times 10^{-6},\; 0.0998\overline{3} + 4.17 \times 10^{-6}]$.
- True range of $\sin$:
  $[-\sin(0.1), \sin(0.1)] \approx [-0.099833417,\; 0.099833417]$.
- TM excess: $\sim 4 \times 10^{-6}$. Mean-value excess (derivative
  $[\cos(0.1), 1]$,
  $\mathbf{F}_m(\mathbf{x}, 0) = 0 + [\cos(0.1), 1] \cdot [-0.1, 0.1] = [-0.1, 0.1]$):
  excess $\sim 1.67 \times 10^{-4}$.
- TM with order 3 has about $40\times$ less excess than mean-value at this
  width.

### Sharp edges

- **Remainder bloat under composition.** Each elementary-function
  composition adds $O(\operatorname{wid}(\mathbf{x})^{k+1})$ to $I$, with a
  constant that can be large when the inner polynomial's range is close to
  a singularity ($\log$ near 0, $\tan$ near $\pi/2$). In long integrations,
  $I$ grows geometrically. Remedies: coordinate change (shrink-wrap),
  higher order, smaller box.
- **Coefficient vs interval-coefficient.** Berz–Makino's original uses
  floating-point coefficients; every coefficient-arithmetic op's round-off
  goes into $I$. Makino–Berz 2003 [2] showed that in long integrations the
  accumulated floating-point noise in the coefficients dominates $I$;
  interval coefficients move that noise to where it belongs.
- **Thin-coefficient trap.** Do not mix thin-coefficient TMs with
  interval-coefficient TMs without a careful audit; the sweep rules are
  subtly different.
- **Multi-index storage.** For $n = 10, k = 10$ there are
  $\binom{20}{10} \approx 184756$ monomials — too many for naive dense
  storage. Sparse storage (dict by multi-index) is standard; a *degree cap*
  plus a *coefficient magnitude cap* $\tau$ is the usual compromise.
- **Interval polynomial evaluation.** Evaluating $P(\mathbf{x})$ via Horner
  in $n$ variables is ambiguous: the choice of *evaluation order* affects
  the bound (dependency). Bernstein conversion breaks the tie at the cost
  of exponentiality in $n$.
- **Remainder interval at degenerate $c$.** If $c$ lies exactly on the
  boundary of $\mathbf{x}$, the enclosing set $\mathbf{x} - c$ for the
  remainder is one-sided ($[0, w]$), which is correct but gives
  non-symmetric remainders — some implementations assume symmetry and get
  it wrong at the boundary.
- **Not every arithmetic operation has an obvious TM rule.** $1/T$ with
  $T$'s polynomial reaching near zero on $\mathbf{x}$ is ill-conditioned;
  standard practice is to require $|T(c)| > \operatorname{diameter}(T)$
  before attempting the reciprocal. Abort early otherwise.

## References

1. M. Berz, K. Makino, "Verified integration of ODEs and flows using
   differential algebraic methods on high-order Taylor models", *Reliable
   Computing* 4 (1998), 361–369. https://doi.org/10.1023/A:1024467732637
2. K. Makino, M. Berz, "Taylor models and other validated functional
   inclusion methods", *Int. J. Pure Appl. Math.* 4 (2003), 379–456.
   Preprint: https://bt.pa.msu.edu/pub/papers/TMIJPAM03/TMIJPAM03.pdf
3. M. Berz, G. Hoffstätter, "Computation and application of Taylor
   polynomials with interval remainder bounds", *Reliable Computing* 4
   (1998), 83–97. https://doi.org/10.1023/A:1009958918582
4. Y. Lin, M. A. Stadtherr, "Validated solutions of initial value problems
   for parametric ODEs", *Appl. Numer. Math.* 57 (2007), 1145–1162.
   https://doi.org/10.1016/j.apnum.2006.10.006
5. Y. Lin, M. A. Stadtherr, "Deterministic global optimization of nonlinear
   dynamic systems", *AIChE J.* 53 (2007), 866–875.
   https://doi.org/10.1002/aic.11101
6. N. S. Nedialkov, K. Jackson, G. Corliss, "Validated solutions of initial
   value problems for ordinary differential equations", *Applied Mathematics
   and Computation* 105 (1999), 21–68.
   https://doi.org/10.1016/S0096-3003(98)10083-8
7. K. Makino, "Rigorous Analysis of Nonlinear Motion in Particle
   Accelerators", PhD thesis, Michigan State University, 1998.
   https://bt.pa.msu.edu/cgi-bin/display.pl?name=makinophd
8. M. Berz, COSY INFINITY software homepage and manual:
   https://bt.pa.msu.edu/index_cosy.htm
9. L. Benet, D. P. Sanders, `TaylorModels.jl`, JuliaIntervals:
   https://github.com/JuliaIntervals/TaylorModels.jl

