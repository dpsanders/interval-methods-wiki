# Bernstein form for polynomials

## Informal overview

For a polynomial $p$ of degree $d$ on $[0, 1]^n$, the **Bernstein
coefficients** $b_\alpha$ are the coordinates of $p$ in the Bernstein basis

$$B^d_\alpha(x) = \prod_i \binom{d_i}{\alpha_i} x_i^{\alpha_i} (1 - x_i)^{d_i - \alpha_i}.$$

The key property is the **range-enclosure property** [1, 2]:

$$\min_\alpha b_\alpha \;\leq\; p(x) \;\leq\; \max_\alpha b_\alpha \qquad \text{for every } x \in [0, 1]^n,$$

and the bounds are *tight at the vertices* (the Bernstein coefficients
indexed by extreme multi-indices equal the vertex values of $p$).
Converting a polynomial from monomial to Bernstein basis is a one-shot
$O(d^{n+1})$ operation per box; after that the bound is just a max-min
over the coefficient array. The classical failure modes: the coefficient
count explodes with dimension (curse of dimensionality), and the naive
conversion has catastrophic cancellation when the monomial coefficients
are large and mixed-sign [7]. Garloff's "Bernstein algorithm" [3] is the
standard subdivision-based global optimiser on top. Refinements include
tensorial (Smith–Garloff) vs total-degree (Garloff–Smith 2001 [5])
Bernstein expansions.

## Detailed treatment

### Univariate Bernstein basis

For $p(x) = \sum_{j=0}^d a_j x^j$ on $[0, 1]$, the Bernstein coefficients
$b_i, i = 0, \ldots, d$ are defined via

$$p(x) = \sum_{i=0}^d b_i \cdot \binom{d}{i} x^i (1 - x)^{d - i}.$$

Conversion from monomial to Bernstein:

$$b_i = \sum_{j=0}^i \frac{\binom{i}{j}}{\binom{d}{j}} \cdot a_j \qquad (i = 0, \ldots, d).$$

(Equivalent statement: the upper-triangular change-of-basis matrix.)
Conversely

$$a_j = \binom{d}{j} \sum_{i=0}^j (-1)^{j - i} \binom{j}{i} b_i.$$

**Range-enclosure property (Bernstein) [1].**

$$\min_i b_i \;\leq\; p(x) \;\leq\; \max_i b_i \qquad \text{for } x \in [0, 1],$$

with $b_0 = p(0)$ and $b_d = p(1)$ — so the bounds are *attained* at the
endpoints. The spread $\max_i b_i - \min_i b_i$ converges to
$\max_x p(x) - \min_x p(x)$ under subdivision: halving the box and
recomputing the Bernstein coefficients gives an enclosure with excess
$O(\operatorname{wid}^2)$, i.e. order 2 (Garloff 1986 [2]).

### Multivariate (tensorial) Bernstein

On a box $\mathbf{x} = [a_1, b_1] \times \cdots \times [a_n, b_n]$ mapped
to $[0, 1]^n$, a polynomial $p(x) = \sum_\alpha a_\alpha x^\alpha$ of
multi-degree $d = (d_1, \ldots, d_n)$ has tensorial Bernstein coefficients

$$b_\alpha = \sum_{\beta \leq \alpha} \prod_i \frac{\binom{\alpha_i}{\beta_i}}{\binom{d_i}{\beta_i}} \cdot a_\beta.$$

Range-enclosure: $\min_\alpha b_\alpha \leq p(x) \leq \max_\alpha b_\alpha$
on $[0, 1]^n$. Total coefficient count: $\prod_i (d_i + 1)$ — exponential
in $n$.

### Total-degree Bernstein (Garloff–Smith 2001 [5])

For dense polynomials of total degree $D$, the tensorial representation
over-allocates: one could use only the $\binom{n + D}{D}$ "total-degree"
coefficients. Garloff–Smith (2001) give the algorithm [5]. Two
complications:

1. The conversion to total-degree Bernstein loses the tensor structure
   that makes subdivision $O(n \cdot d^{n-1})$ per split — total-degree
   subdivision is $O(\binom{n + D}{D})$ per split.
2. The range-enclosure property still holds but the tightness constants
   are worse at the vertices: total-degree Bernstein coefficients only
   equal vertex values for full-degree corner coefficients, fewer of
   which exist.

Total-degree is favoured for $D$ much smaller than $n \cdot d_{\max}$.

### Subdivision (de Casteljau)

To evaluate Bernstein on $[0, t] \cup [t, 1]$ ($t \in (0, 1)$), use
de Casteljau's algorithm:

$$b^{(0)}_i = b_i \qquad \text{(original coefficients)}$$

$$b^{(k)}_i = (1 - t) b^{(k-1)}_i + t \cdot b^{(k-1)}_{i+1} \qquad \text{for } k = 1, \ldots, d \text{ and } i = 0, \ldots, d - k.$$

Then the Bernstein coefficients on $[0, t]$ are
$b^{(0)}_0, b^{(1)}_0, \ldots, b^{(d)}_0$ and on $[t, 1]$ are
$b^{(d)}_0, b^{(d-1)}_1, \ldots, b^{(0)}_d$. Cost $O(d^2)$ per subdivision
per variable; $O(d^{n+1})$ in $n$ dimensions. This is the engine of
Garloff's subdivision-based algorithm [3].

### Sweep and subdivision for global optimisation

Garloff's (1993) *Bernstein algorithm* for global optimisation of a
polynomial $p$ on $\mathbf{x}$ [3]:

```
Algorithm Bernstein-BB:
  Work list W ← { (𝐱_0, b_α on 𝐱_0) }.
  Best upper bound U ← max_α b_α.       (initial upper bound on min)
  while W not empty:
      Pick (𝐱, b) from W.
      lo_bound = min_α b.
      hi_bound = max_α b.
      if lo_bound ≥ U − ε: discard    # cannot improve
      if min and max both attained at an "interior" coefficient:
          (not possible; min/max are always at b_α with extreme α)
      if vertex values are close to lo_bound:
          U ← min(U, observed vertex value)
      if wid(𝐱) small enough: record lo_bound and continue
      Split 𝐱 at midpoint (or at argmin_α) using de Casteljau
      Push two halves with updated coefficients.
  return U
```

Garloff's *sweep* procedure tightens the enclosure without subdividing:
when two Bernstein coefficients on adjacent multi-indices $\alpha, \alpha + e_i$
differ by a small amount, they can be "swept" together into a lower-degree
representation on a sub-box — a kind of de Casteljau in reverse. The full
sweep reference is Garloff (1986, 1993) [2, 3] and Garloff–Smith (2001) [4].

### Convergence

**Theorem (Garloff 1986 [2]).** For a polynomial $p$ of degree $d$ on a
box $\mathbf{x}$, let $\mathbf{B}(\mathbf{x})$ denote the range-enclosing
interval $[\min_\alpha b_\alpha, \max_\alpha b_\alpha]$. Then

$$q(\mathbf{B}(\mathbf{x}), \operatorname{range}(p, \mathbf{x})) = O(\operatorname{wid}(\mathbf{x})^2).$$

Order 2. Moreover:

- **Vertex property.** $b_\alpha = p(\text{vertex}(\alpha))$ when $\alpha$
  is a vertex multi-index (components either $0$ or $d_i$). The minimum
  and maximum of $p$ on $\mathbf{x}$ are attained at critical points or
  vertices; vertex values always appear among the Bernstein coefficients
  exactly.
- **Sharpness on subdivision.** Subdividing and recomputing gives
  enclosure width that shrinks quadratically.

### Pseudocode: monomial → tensorial Bernstein

```
function mono_to_bernstein(a, d):    # 1D, a[0..d], returns b[0..d]
    b = copy(a)
    # b[i] = Σ_{j=0}^i C(i,j)/C(d,j) a[j] — compute by progressive scaling
    for j in 0..d:
        b[j] *= 1 / C(d, j)
    for k in 1..d:
        for i in d..k reverse:
            b[i] += b[i-1]    # builds prefix sums weighted binomially
    # (Pseudocode only — see Farouki–Rajan 1988 for a numerically stable implementation.)
    return b

function tensorial_bernstein(p, box):
    # p is a monomial coefficient array indexed by multi-index
    # First shift the polynomial so the box maps to [0,1]^n, then expand.
    q = shift_to_unit(p, box)
    b = q   # coefficient array
    for dim in 1..n:
        # Apply 1D conversion along dim
        b = apply_along_axis(b, dim, mono_to_bernstein_1D, d[dim])
    return b

function bernstein_bound(b):
    return Interval(min(b[α] for all α), max(b[α] for all α))
```

### Worked example

$p(x) = 1 - 5x + 6x^2 - x^3$ on $[0, 1]$, degree 3. Monomial
$a = (1, -5, 6, -1)$.

Convert to Bernstein:

- $b_0 = a_0 = 1$
- $b_1 = a_0 + a_1/3 = 1 - 5/3 = -2/3$
- $b_2 = a_0 + 2a_1/3 + a_2/3 = 1 - 10/3 + 2 = -1/3$
- $b_3 = a_0 + a_1 + a_2 + a_3 = 1 - 5 + 6 - 1 = 1$

Range enclosure: $[\min = -2/3,\; \max = 1]$.

Exact range of $p$ on $[0, 1]$: critical points
$p'(x) = -5 + 12x - 3x^2 = 0$, $x \approx 0.486$,
$p(0.486) \approx -0.631$. So true range $[-0.631, 1]$. Bernstein excess:
about $0.036$ on the low side.

Halve to $[0, 0.5]$: de Casteljau gives Bernstein coefficients
$(1, -1/3, -1/3, 0.125)$ (after some algebra). $\min = -1/3$, $\max = 1$.
On this half, true range is about $[-0.625, 1]$. Still loose on the min.

Halve again to $[0.25, 0.5]$: width halved, excess quartered (order 2).
The Bernstein bound asymptotes to the true range at rate
$O(\operatorname{wid}^2)$.

### Sharp edges

- **Coefficient count.** For $n = 8, d = 4$, tensorial Bernstein has
  $5^8 \approx 390\,000$ coefficients per box. Subdivision is prohibitive
  past $n \approx 6$ in the dense case.
- **Numerical stability of monomial → Bernstein.** The usual row-by-row
  algorithm is conditioned like a Vandermonde matrix: for $d = 20$ it
  loses $\sim 12$ digits. Farouki–Rajan (1988) give a stable alternative
  using the identity $\sum \binom{d}{j} B^d_j(x) = 1$ [7]. Prefer it for
  $d > 10$.
- **Shift to $[0, 1]^n$.** Polynomials on $\mathbf{x} = [a, b]^n$ must be
  transformed. The transformation is well-conditioned only if the box is
  far from the origin of the polynomial's monomial basis; for polynomials
  arising from Taylor expansion around a general $c$, the centered
  monomial basis is already close to Bernstein on the local box.
- **Vertex sharpness and min/max search.** Because Bernstein coefficients
  include vertex values, a B&B can always evaluate $p$ at $2^n$ vertices
  to refine the *upper bound* on the min; combining with the Bernstein
  lower bound is the key to proving optimality. Use IA on vertex
  evaluation for verified vertex values.
- **Mixed-sign coefficients and rounding.** The conversion formulas
  alternate signs (see inverse
  $a_j = \binom{d}{j} \sum (-1)^{j-i} \ldots$). Cancellation in outward
  rounding blows up the enclosure. Implementations that care (the
  Bernstein polytope optimiser of Smith, used in BARON's polynomial mode)
  use interval monomial coefficients throughout [8].
- **Total-degree vs tensorial.** Total-degree wins when
  $D \ll \sum d_i$. For a *sparse* polynomial (few monomials in the
  monomial basis) both representations are dense in the Bernstein basis;
  sparse Bernstein is hard. Recent work by Ray & Nataraj (2009) on the
  "implicit Bernstein form" addresses this partially [9].
- **Non-polynomial functions.** Bernstein is *polynomial-only*. For
  rational $p/q$ on a box where $q > 0$, one can use separate Bernstein
  enclosures of $p$ and $q$ and take the quotient; but the result is not
  a Bernstein form and loses order 2. For transcendentals, replace with a
  Taylor model of degree $d$ and then Bernstein-bound the polynomial part.

## References

1. G. T. Cargo, O. Shisha, "The Bernstein form of a polynomial", *J. Res.
   Nat. Bur. Standards B* 70B (1966), 79–81.
   https://nvlpubs.nist.gov/nistpubs/jres/70B/jresv70Bn1p79_A1b.pdf
2. J. Garloff, "Convergent bounds for the range of multivariate
   polynomials", in *Interval Mathematics 1985*, LNCS 212, 37–56,
   Springer, 1986. https://doi.org/10.1007/3-540-16437-5_4
3. J. Garloff, "The Bernstein algorithm", *Interval Computations* 2
   (1993), 154–168.
   https://kops.uni-konstanz.de/handle/123456789/28001
4. J. Garloff, A. P. Smith, "Solution of systems of polynomial equations
   by using Bernstein expansion", in *Symbolic Algebraic Methods and
   Verification Methods*, Springer, 2001, 87–97.
   https://doi.org/10.1007/978-3-7091-6280-4_9
5. J. Garloff, A. P. Smith, "Investigation of a subdivision based
   algorithm for solving systems of polynomial equations", *Nonlinear
   Analysis* 47 (2001), 167–178.
   https://doi.org/10.1016/S0362-546X(01)00166-3
6. R. T. Farouki, V. T. Rajan, "On the numerical condition of polynomials
   in Bernstein form", *Comput. Aided Geom. Design* 4 (1987), 191–216.
7. R. T. Farouki, V. T. Rajan, "Algorithms for polynomials in Bernstein
   form", *Comput. Aided Geom. Design* 5 (1988), 1–26.
   https://doi.org/10.1016/0167-8396(88)90016-7
8. A. P. Smith, "Fast construction of constant bound functions for
   sparse polynomials", *J. Global Optim.* 43 (2009), 445–458.
   https://doi.org/10.1007/s10898-007-9195-4
9. S. Ray, P. S. V. Nataraj, "An efficient algorithm for range
   computation of polynomials using the Bernstein form", *J. Global
   Optim.* 45 (2009), 403–426. https://doi.org/10.1007/s10898-008-9382-y
10. V. Stahl, "Interval methods for bounding the range of polynomials and
    solving systems of nonlinear equations", PhD thesis, Johannes Kepler
    Universität Linz, 1995.
    https://www.risc.jku.at/publications/download/risc_1466/
