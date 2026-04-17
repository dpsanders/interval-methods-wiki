# McCormick envelopes

## Informal overview

Natural interval extension gives you a box $F(\mathbf{X}) \supseteq
f(\mathbf{X})$. For global optimization you want a *lower bound* on
$\min_{\mathbf{x} \in \mathbf{X}} f(\mathbf{x})$ --- and the interval lower
endpoint is almost always loose, because it is a constant function of
$\mathbf{X}$ rather than a function of $\mathbf{x}$. McCormick's 1976 idea
[1]: instead of bounding $f$ by two constants, bound it above and below by
explicit **convex and concave functions** $f^{\mathrm{cv}}(\mathbf{x}) \le
f(\mathbf{x}) \le f^{\mathrm{cc}}(\mathbf{x})$ on $\mathbf{X}$. Then the
lower bound on the minimum is whatever a convex NLP solver returns for
$\min_{\mathbf{x} \in \mathbf{X}} f^{\mathrm{cv}}(\mathbf{x})$ --- typically
much tighter than the interval bound and, crucially, gets tighter as
$\mathbf{X}$ shrinks.

The trick that made this practical is that McCormick gave **propagation
rules** [1]: if you have convex/concave envelopes $u^{\mathrm{cv}},
u^{\mathrm{cc}}, v^{\mathrm{cv}}, v^{\mathrm{cc}}$ for sub-expressions $u$
and $v$, you can compute envelopes for $u + v$, $u \cdot v$, $u \circ
\varphi$ for monotone or convex/concave outer functions $\varphi$, etc.
This makes McCormick relaxations a form of *operator overloading*, closely
parallel in spirit to interval arithmetic or automatic differentiation:
every node in the expression DAG carries a tuple $(\mathbf{X},
f^{\mathrm{cv}}, f^{\mathrm{cc}}, \nabla f^{\mathrm{cv}}, \nabla
f^{\mathrm{cc}})$ instead of an interval. Scott, Stuber, and Barton's 2011
*generalized McCormick* paper [2] put the composition rule on solid
theoretical footing (previous treatments implicitly assumed
differentiability or extra structure) and that is the version implemented
in modern libraries --- MC++, EAGO.jl, and the McCormick backend in BARON.

McCormick is the tightest general-purpose relaxation family for factorable
functions: for bilinear terms $xy$ on a box it coincides with the
**convex/concave envelope** (the tightest possible convex/concave function
dominating $xy$), as proved by Al-Khayyal and Falk [3], and for the other
unary elementary functions it either *is* the envelope (by direct convex
analysis) or is within a known factor of it.

## Detailed treatment

### Bilinear envelopes (the core bricks)

For $x \in [\underline{x}, \overline{x}]$, $y \in [\underline{y},
\overline{y}]$, the convex envelope of $xy$ on the box is [1, 3]

$$(xy)^{\mathrm{cv}}(x, y) = \max\!\left(\underline{x}\,y + x\,\underline{y} - \underline{x}\,\underline{y},\; \overline{x}\,y + x\,\overline{y} - \overline{x}\,\overline{y}\right)$$

and the concave envelope is

$$(xy)^{\mathrm{cc}}(x, y) = \min\!\left(\overline{x}\,y + x\,\underline{y} - \overline{x}\,\underline{y},\; \underline{x}\,y + x\,\overline{y} - \underline{x}\,\overline{y}\right).$$

These are the *McCormick inequalities* (also the two-cut Sherali-Adams
inequalities --- see [RLT](rlt.md)). Each is the pointwise max / min of two
affine functions, so each relaxation is the support function of a polytope.
In LP-based branch-and-bound one adds all four linear inequalities to the
LP.

For the square $x^2$ on $[\underline{x}, \overline{x}]$:

$$(x^2)^{\mathrm{cv}}(x) = x^2, \qquad (x^2)^{\mathrm{cc}}(x) = (\underline{x} + \overline{x})\,x - \underline{x}\,\overline{x}.$$

For $1/x$ on $[\underline{x}, \overline{x}]$ with $\underline{x} > 0$, $1/x$
is convex so $(1/x)^{\mathrm{cv}}(x) = 1/x$; the concave envelope is the
chord through the endpoints $(\underline{x}, 1/\underline{x})$ and
$(\overline{x}, 1/\overline{x})$.

### The composition theorem

Let $f(\mathbf{x}) = F(u(\mathbf{x}))$ where $F : [\underline{z},
\overline{z}] \to \mathbb{R}$ is a univariate function with known envelopes
$F^{\mathrm{cv}}, F^{\mathrm{cc}}$ and $u : \mathbf{X} \to [\underline{z},
\overline{z}]$ has known envelopes $u^{\mathrm{cv}}, u^{\mathrm{cc}}$.
Define the midpoint-saturated arguments

$$\begin{aligned} z^{\min} &= \mathrm{med}\!\left(u^{\mathrm{cv}}(\mathbf{x}),\; u^{\mathrm{cc}}(\mathbf{x}),\; z^{\min,F}\right), \\ z^{\max} &= \mathrm{med}\!\left(u^{\mathrm{cv}}(\mathbf{x}),\; u^{\mathrm{cc}}(\mathbf{x}),\; z^{\max,F}\right), \end{aligned}$$

where $\mathrm{med}$ is the median and $z^{\min,F}, z^{\max,F}$ are
the minimizers of $F^{\mathrm{cv}}, F^{\mathrm{cc}}$ on $[\underline{z},
\overline{z}]$. Then

$$f^{\mathrm{cv}}(\mathbf{x}) = F^{\mathrm{cv}}(z^{\min}), \qquad f^{\mathrm{cc}}(\mathbf{x}) = F^{\mathrm{cc}}(z^{\max})$$

This is McCormick's original rule [1]. The subtlety that Scott-Stuber-Barton
[2] fixed is that the naive proof assumes $u^{\mathrm{cv}}, u^{\mathrm{cc}}$
are continuously differentiable or that the inner range is covered exactly;
in *generalized McCormick* they drop both assumptions, allowing $F$ to be
defined only on the *inner* box $[\underline{u}, \overline{u}] \supseteq
u(\mathbf{X})$ rather than requiring the outer user-specified
$[\underline{z}, \overline{z}]$. This matters when envelopes are composed
many times --- after several levels of nesting the natural inclusion box
for an intermediate variable is much larger than its true range, and
evaluating $F$ on the natural box can hit domain violations ($\log$ of a
possibly-negative enclosure, etc.). Generalized McCormick [2, §3] keeps the
relaxations well-defined by tightening the argument box before applying
the composition rule.

### Subgradient propagation

To use the envelopes inside an LP-based solver you need a *linear*
underestimator at a chosen reference point $\hat{\mathbf{x}}$, not just the
nonlinear envelope. Given subgradients $\mathbf{s}^{\mathrm{cv}} \in \partial
f^{\mathrm{cv}}(\hat{\mathbf{x}})$ and supergradients $\mathbf{s}^{\mathrm{cc}}
\in \partial(-f^{\mathrm{cc}})(\hat{\mathbf{x}})$ you get valid linear
under/overestimators

$$\begin{aligned} f(\mathbf{x}) &\ge f^{\mathrm{cv}}(\hat{\mathbf{x}}) + (\mathbf{s}^{\mathrm{cv}})^T (\mathbf{x} - \hat{\mathbf{x}}), \\ f(\mathbf{x}) &\le f^{\mathrm{cc}}(\hat{\mathbf{x}}) + (\mathbf{s}^{\mathrm{cc}})^T (\mathbf{x} - \hat{\mathbf{x}}). \end{aligned}$$

Mitsos, Chachuat, and Barton [4] extended the composition rule to propagate
subgradients alongside the envelope values, again via a chain rule --- each
binary and unary node in the DAG has an explicit subgradient update. This
is what makes operator-overloaded McCormick useful: one forward sweep
through the expression DAG gives you
$(\mathbf{X}, f^{\mathrm{cv}}(\hat{\mathbf{x}}), f^{\mathrm{cc}}(\hat{\mathbf{x}}),
\mathbf{s}^{\mathrm{cv}}(\hat{\mathbf{x}}), \mathbf{s}^{\mathrm{cc}}(\hat{\mathbf{x}}))$
for any query point $\hat{\mathbf{x}} \in \mathbf{X}$.

### Multivariate and tighter-than-McCormick envelopes

For trilinear terms $xyz$ and higher, the *actual* convex envelope on a box
is the edge-concave hull (computable by LP) and is strictly tighter than
iterated bilinear McCormick. Meyer and Floudas [5] gave closed forms for
trilinear envelopes. For general polynomials the envelope is NP-hard to
compute; Sherali-Adams RLT (see [rlt.md](rlt.md)) gives a polynomial-time
hierarchy that approaches the envelope as the RLT level grows. Tsoukalas
and Mitsos [6] generalized McCormick to multivariate outer functions.

Bompadre and Mitsos [7] proved that McCormick relaxations have
**second-order pointwise convergence**: the excess
$f^{\mathrm{cc}}(\hat{\mathbf{x}}) - f^{\mathrm{cv}}(\hat{\mathbf{x}})$
shrinks as $O(w(\mathbf{X})^2)$ where $w(\mathbf{X}) =
\mathrm{diam}(\mathbf{X})$, provided the composition depth is
bounded. This is the same order as mean-value and Taylor forms --- and it
is what feeds into the Wechsung-Schaber-Barton result [8] that McCormick-
based branch-and-bound does not suffer from the linear-order cluster
explosion (see [cluster-problem/remedies.md](../cluster-problem/remedies.md))
as long as the implementation returns envelope *values* rather than just
interval hulls.

### Implementation as operator overloading

Each variable / intermediate carries a record

```
type McCormick
    X   :: Interval       # enclosure of the range
    cv  :: Float64        # value of f^cv at a reference point x̂
    cc  :: Float64        # value of f^cc at x̂
    sub :: Vector{Float64}  # a subgradient of f^cv at x̂
    sup :: Vector{Float64}  # a subgradient of −f^cc at x̂
end
```

Binary operators are implemented by case analysis over signs. For $u \cdot
v$ there are four McCormick cuts; the pair $(f^{\mathrm{cv}},
f^{\mathrm{cc}})$ at $\hat{\mathbf{x}}$ is the max of two and the min of
two affine forms in $(u^{\mathrm{cv}}, u^{\mathrm{cc}}, v^{\mathrm{cv}},
v^{\mathrm{cc}})$, and the subgradient is picked from whichever cut is
active at $\hat{\mathbf{x}}$ [2, 4]. EAGO.jl (Wilhelm-Stuber) is the
MIT-licensed reference implementation in Julia; MC++ (Chachuat) is the C++
analogue under a non-MIT licence.

Book-keeping points:

- **Reference point.** $\hat{\mathbf{x}}$ is a parameter, usually the box
  midpoint. The envelopes are functions of $\hat{\mathbf{x}}$ through the
  chosen cut at each node. Evaluating at two different reference points
  gives two valid linear underestimators at those points.
- **Domain safety.** For $\log$, $\sqrt{\cdot}$, $1/x$, you must ensure
  $\mathbf{X} \subset \mathrm{domain}(f)$. Generalized McCormick [2]
  uses inclusion monotonicity of the inner envelopes to tighten the
  argument box before the outer function is evaluated.
- **Tightening from constraint propagation.** Any HC4 or box-consistency
  contraction of $\mathbf{X}$ tightens the envelopes; running a contractor
  pass before building the McCormick relaxation usually pays off.

### Relation to other relaxation families

- **alphaBB** (see [alpha-bb.md](alpha-bb.md)) adds a uniform quadratic
  term $-\sum_i \alpha_i (x_i - \underline{x}_i)(\overline{x}_i - x_i)$ to
  make an arbitrary twice-differentiable $f$ convex. It is strictly weaker
  than McCormick for factorable functions (McCormick uses structure;
  alphaBB treats $f$ as a black box with an interval Hessian) but applies
  to anything you can bound the Hessian of.
- **RLT** (Sherali-Adams, see [rlt.md](rlt.md)) generates cuts by
  multiplying bound factors $(x_i - \underline{x}_i)$ and $(\overline{x}_i
  - x_i)$ together and linearizing the resulting monomials. Level-1 RLT
  for bilinear terms reproduces McCormick [3].
- **Affine arithmetic** (see [affine-linearization.md](affine-linearization.md))
  is a different mechanism: it tracks a linear combination of noise symbols
  with a single aggregated error term, and collapses to an LP on the noise
  variables. Generally weaker than McCormick pointwise but cheaper to
  evaluate and naturally LP-ready.

## References

1. G.P. McCormick, "Computability of global solutions to factorable
   nonconvex programs: Part I --- Convex underestimating problems",
   *Mathematical Programming* 10(1), 147-175 (1976).
   [doi:10.1007/BF01580665](https://doi.org/10.1007/BF01580665). Original composition rules and bilinear
   envelopes.
2. J.K. Scott, M.D. Stuber, P.I. Barton, "Generalized McCormick
   relaxations", *J. Global Optim.* 51(4), 569-606 (2011).
   [doi:10.1007/s10898-011-9664-7](https://doi.org/10.1007/s10898-011-9664-7). Removes the inner-range assumption and
   gives sharper composition rules.
3. F.A. Al-Khayyal and J.E. Falk, "Jointly constrained biconvex
   programming", *Math. Oper. Res.* 8(2), 273-286 (1983).
   [doi:10.1287/moor](https://doi.org/10.1287/moor).8.2.273. Proves the McCormick bilinear inequalities
   define the convex hull of $\{(x, y, xy) : x \in [\underline{x},
   \overline{x}], y \in [\underline{y}, \overline{y}]\}$.
4. A. Mitsos, B. Chachuat, P.I. Barton, "McCormick-based relaxations of
   algorithms", *SIAM J. Optim.* 20(2), 573-601 (2009).
   [doi:10.1137/080717341](https://doi.org/10.1137/080717341). Subgradient propagation rules.
5. C.A. Meyer and C.A. Floudas, "Trilinear monomials with mixed sign
   domains: Facets of the convex and concave envelopes", *J. Global
   Optim.* 29(2), 125-155 (2004). [doi:10.1023/B:JOGO](https://doi.org/10.1023/B:JOGO).0000042112.92290.ac.
6. A. Tsoukalas and A. Mitsos, "Multivariate McCormick relaxations",
   *J. Global Optim.* 59(2-3), 633-662 (2014).
   [doi:10.1007/s10898-014-0176-0](https://doi.org/10.1007/s10898-014-0176-0).
7. A. Bompadre and A. Mitsos, "Convergence rate of McCormick relaxations",
   *J. Global Optim.* 52(1), 1-28 (2012). [doi:10.1007/s10898-011-9685-2](https://doi.org/10.1007/s10898-011-9685-2).
   Proves the $O(w^2)$ pointwise convergence.
8. A. Wechsung, S.D. Schaber, P.I. Barton, "The cluster problem revisited",
   *J. Global Optim.* 58(3), 429-438 (2014).
   [doi:10.1007/s10898-013-0059-9](https://doi.org/10.1007/s10898-013-0059-9). Uses [7] to establish the cluster-free
   property of McCormick-based spatial B&B.
9. K.A. Khan, H.A.J. Watson, P.I. Barton, "Differentiable McCormick
   relaxations", *J. Global Optim.* 67(4), 687-729 (2017).
   [doi:10.1007/s10898-016-0440-6](https://doi.org/10.1007/s10898-016-0440-6). Smoothed envelopes with continuous
   subgradients.
10. J. Najman and A. Mitsos, "Tighter McCormick relaxations through
    subgradient propagation", *J. Global Optim.* 75(3), 565-593 (2019).
    [doi:10.1007/s10898-019-00791-0](https://doi.org/10.1007/s10898-019-00791-0).

### Implementations

- **EAGO.jl** (MIT licence) --- Julia implementation of generalized
  McCormick with subgradient propagation. [github.com/PSORLab/EAGO.jl](https://github.com/PSORLab/EAGO.jl).
- **MC++** (Chachuat). C++ reference; non-MIT licence, so we work from the
  papers.

Local PDFs:
