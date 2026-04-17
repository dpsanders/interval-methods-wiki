# Linear relaxation via affine arithmetic

## Informal overview

An affine form tracks a variable as

$$\hat x = x_0 + \sum_k x_k \varepsilon_k, \qquad \varepsilon_k \in [-1, 1],$$

with one central value $x_0$, coefficients $x_k$ on independent "noise
symbols" $\varepsilon_k$ representing sources of uncertainty, and an
implicit "new symbol" introduced each time a nonlinear operation
(multiplication, $\sqrt{\cdot}$, $\log$, ...) is performed. Affine
arithmetic (Stolfi-de Figueiredo [1]) was invented to reduce the
dependency problem of interval arithmetic --- shared noise symbols cancel
across operations, so $x - x$ is exactly zero instead of $2\mathrm{rad}(x)$.

For relaxations the key observation is: **an affine form is already an
explicit linear function of $(\varepsilon_1, \ldots, \varepsilon_K)$**. So
the set

$$\left\lbrace x_0 + \sum_k x_k \varepsilon_k : \varepsilon_k \in [-1, 1] \right\rbrace$$

is a *zonotope* --- a polytope in the noise variables. If you represent
every intermediate of a computation as an affine form, at the end you
have a linear function of $(\boldsymbol\varepsilon, \boldsymbol\eta)$
(where $\boldsymbol\eta$ are the nonlinear-error symbols), and a bounding
inequality on $f(\mathbf{x})$ can be obtained by minimizing that linear
function over the box $[-1, 1]^{K + K'}$. That is an LP (in fact a sum of
absolute values), and Vu-Sam-Haroud-Schichl [2] and Messine [3] worked
out how to extend it to a full DAG-based LP relaxation of a factorable
function.

The payoff: compared with natural interval extension, linearized affine
arithmetic gives bounds that are *second-order* accurate on short-horizon
computations (excess $O(w^2)$ in the box width) because the linear
dependency information is preserved; compared with McCormick it is weaker
but cheaper, and produces *linear* inequalities ready for an LP without
any extra sub-gradient propagation work. In a branch-and-bound code, it
is the relaxation of choice when you want an LP lower bound quickly,
without paying for a full spatial-B&B LP relaxation [4].

Messine's "extended" affine arithmetics [3, 5] generalize the error-symbol
bookkeeping to retain *quadratic* terms in the $\varepsilon$ variables,
recovering (essentially) Taylor forms of order 2 while still ending in a
convex QP.

## Detailed treatment

### Affine forms and operations

Given two affine forms

$$\hat x = x_0 + \sum_k x_k \varepsilon_k, \qquad \hat y = y_0 + \sum_k y_k \varepsilon_k,$$

sharing the same noise symbol set, the linear operations are exact:

$$\begin{aligned} \hat x + \hat y &= (x_0 + y_0) + \sum_k (x_k + y_k) \varepsilon_k, \\ \alpha \hat x &= \alpha x_0 + \sum_k \alpha x_k \varepsilon_k. \end{aligned}$$

Nonlinear operations introduce a new symbol $\varepsilon_{\mathrm{new}} \in
[-1, 1]$ to represent the approximation error. For multiplication,

$$\hat x \hat y = x_0 y_0 + \sum_k (x_0 y_k + y_0 x_k) \varepsilon_k + \Big(\sum_k x_k \varepsilon_k\Big)\Big(\sum_k y_k \varepsilon_k\Big).$$

The first two terms are linear in $\boldsymbol\varepsilon$; the last is a
quadratic error term. The standard Stolfi-de Figueiredo bound [1] is

$$\left| \Big(\sum_k x_k \varepsilon_k\Big)\Big(\sum_k y_k \varepsilon_k\Big) \right| \le \Big(\sum_k |x_k|\Big) \cdot \Big(\sum_k |y_k|\Big),$$

so we add the aggregated term $(\sum |x_k|)(\sum |y_k|) \cdot
\varepsilon_{\mathrm{new}}$. The Kolev "revised affine form" [6] splits the
quadratic into a constant part $\tfrac{1}{2}\sum_k x_k y_k$ plus a
zero-mean error, cancelling more dependency. Rump and Kashiwagi [7] extend
and analyse this tighter variant.

For unary functions $\varphi(x)$ with $x \in [\underline{x},
\overline{x}]$, the standard device is a **Chebyshev / min-max affine
approximation** on the range of $\hat x$:

$$\varphi(x) \approx a x + b, \qquad |\varphi(x) - (ax + b)| \le \delta.$$

Best $a, b, \delta$ come from the Chebyshev theorem: $a = (\varphi(\overline{x})
- \varphi(\underline{x}))/(\overline{x} - \underline{x})$ (chord slope),
$b$ is chosen so the max error on $[\underline{x}, \overline{x}]$ is
attained with alternating signs, and $\delta$ is that max error [1]. The
resulting affine form is $\hat\varphi(\hat x) = a \hat x + b + \delta
\varepsilon_{\mathrm{new}}$.

### From affine form to LP bound

After propagating through the DAG of $f$, the output is

$$\hat f(\mathbf{x}) = f_0 + \sum_k f_k \varepsilon_k,$$

where $\varepsilon_k$ includes both the original input symbols (box width
/ 2 in each coordinate) and all the nonlinear error symbols. The obvious
vertex bound is

$$f(\mathbf{x}) \in \Big[\,f_0 - \sum_k |f_k|,\; f_0 + \sum_k |f_k|\,\Big].$$

For a *minimum* over a box, the better question is: what is the minimum
of $\hat f$ subject to the original input symbols being tied to the
decision variables $\mathbf{x}$ (i.e. $x_i = x_i^c + r_i \varepsilon_i$
for $\varepsilon_i \in [-1, 1]$), while the nonlinear-error symbols
remain free? That is the LP

$$\min \; f_0 + \sum_k f_k \varepsilon_k \quad \text{s.t.} \quad \varepsilon_k \in [-1, 1].$$

A trivial LP --- solution $\varepsilon_k = -\mathrm{sign}(f_k)$ ---
but the *structure* lets you add the input-coordinate coupling as linear
constraints on the input noise symbols, giving a real LP when you combine
the affine underestimator with box-constraint propagation.

Vu-Sam-Haroud-Schichl [2] showed how the affine arithmetic of a DAG
produces, at each node, a pair of linear under/overestimators on the
input box; the union of these forms an LP with one pair of linear
inequalities per node, whose feasible region is a zonotope tightly
enclosing the graph of $f$. This is the "linearization" core of the
constraint-based solvers in IBEX and realpaver that want an LP lower
bound without a fully explicit McCormick layer.

### Messine's polynomial / extended affine arithmetic

Messine [3] observed that the main loss of information in affine
arithmetic is the replacement of quadratic-in-$\boldsymbol\varepsilon$
terms by a single $\varepsilon_{\mathrm{new}}$. Retaining the quadratics
gives a form

$$\hat x = x_0 + \sum_k x_k \varepsilon_k + \sum_{k \le l} x_{kl} \varepsilon_k \varepsilon_l,$$

with $\varepsilon_k \in [-1, 1]$. Multiplication of two such forms
produces quartic-in-$\boldsymbol\varepsilon$ terms, which one collapses
back to quadratic by aggregation. The resulting bounds are **second-
order** in the box width for any composition, matching Taylor forms of
order 2 [3, 5].

Messine [5] gave the product formula for affine forms sharing only some
symbols, and a "noise-symbol condensation" procedure to keep the active
symbol vector bounded. Without condensation, the number of symbols grows
linearly in the number of nonlinear operations.

### Relation to Taylor models and McCormick

- **Taylor models (order 1).** The mean-value form
  $f(\mathbf{x}) \in f(\mathbf{x}_0) + [\nabla f] (\mathbf{X})(\mathbf{x} -
  \mathbf{x}_0)$ is essentially an affine form with no nonlinear error,
  with interval-valued gradient coefficients. Bounds are comparable.
- **Taylor models (order $\ge 2$).** Strictly tighter than affine
  arithmetic because the second-order terms are retained with their
  $\boldsymbol\varepsilon$-dependence, not compressed into a single
  aggregated error. Messine's polynomial affine arithmetic [3] is a
  convex-hull-preserving subclass of order-2 Taylor models.
- **McCormick.** Generally tighter than affine arithmetic on factorable
  functions, but requires explicit envelope formulas and subgradient
  propagation. Affine arithmetic is cheaper and gives an LP directly.

### Plugging into branch-and-bound

The standard recipe (Vu-Schichl-Sam-Haroud [2], realpaver, Ninin-Messine-
Hansen [4]):

1. Run constraint propagation (HC4, box consistency) to contract the
   current box.
2. Initialize each input coordinate as an affine form
   $x_i = x_i^c + r_i \varepsilon_i$.
3. Forward-sweep the expression DAG, maintaining affine forms.
4. At the root of the objective DAG, read out the affine form
   $\hat f(\mathbf{x}) = f_0 + \sum_k f_k \varepsilon_k$.
5. Minimize $\hat f$ subject to $\varepsilon_k \in [-1, 1]$. The solution
   $f_0 - \sum |f_k|$ is a valid lower bound on $f$ over $\mathbf{X}$.
6. For constraints $g_j(\mathbf{x}) \le 0$, forward-sweep to get
   $\hat g_j(\mathbf{x}) = g_{j0} + \sum_k g_{jk} \varepsilon_k$, and add
   $\hat g_j \le 0$ as a linear inequality in the noise variables. The
   combined LP gives a tighter lower bound than step 5.
7. Read reduced costs from the LP; translate back to the input
   coordinates to get new variable bounds; feed back to step 1.

This is the skeleton of Ninin-Messine-Hansen [4].

### Common pitfalls

- **Symbol tracking.** A naive implementation reallocates the symbol
  vector on every operation. Efficient implementations store the symbol
  set as a sorted list of (index, coefficient) pairs, merge on the fly,
  and periodically prune symbols whose coefficient has fallen below a
  tolerance.
- **Nonlinear approximation error.** The Chebyshev bound on
  $\varphi(\hat x)$ is tight for one step but accumulates geometrically
  across a deep DAG. Messine's polynomial arithmetic [3] and the revised
  affine arithmetic of Kolev [6] / Rump-Kashiwagi [7] dampen the
  accumulation.
- **Outward rounding.** The LP lower bound is valid only if every
  floating-point operation in the symbol arithmetic rounds outward.
  Rump-Kashiwagi [7] documents the rounding rules.

## References

1. J. Stolfi and L.H. de Figueiredo, "Self-Validated Numerical Methods
   and Applications", Brazilian Math Colloquium monograph (1997). See
   also their 2004 summary: L.H. de Figueiredo and J. Stolfi, "Affine
   arithmetic: concepts and applications", *Numer. Algorithms* 37(1-4),
   147-158 (2004). [doi:10.1023/B:NUMA](https://doi.org/10.1023/B:NUMA).0000049462.70970.b6.
2. X.-H. Vu, D. Sam-Haroud, H. Schichl, "Interval propagation and search
   on directed acyclic graphs for numerical constraint solving",
   *J. Global Optim.* 45(4), 499-531 (2009).
   [doi:10.1007/s10898-008-9386-7](https://doi.org/10.1007/s10898-008-9386-7). DAG-LP-linearization framework.
3. F. Messine, "Extensions of affine arithmetic: application to
   unconstrained global optimization", *J. Universal Computer Science*
   8(11), 992-1015 (2002). [doi:10.3217/jucs-008-11-0992](https://doi.org/10.3217/jucs-008-11-0992).
4. J. Ninin, F. Messine, P. Hansen, "A reliable affine relaxation method
   for global optimization", *4OR* 13(3), 247-277 (2015).
   [doi:10.1007/s10288-014-0269-0](https://doi.org/10.1007/s10288-014-0269-0). Full spatial B&B with affine LP
   relaxations.
5. F. Messine, "Deterministic global optimization using interval
   constraint propagation techniques", *RAIRO Oper. Res.* 38(4), 277-293
   (2004). [doi:10.1051/ro:2004026](https://doi.org/10.1051/ro:2004026). Higher-order extensions.
6. L. Kolev, "An improved interval linearization for solving nonlinear
   problems", *Numer. Algorithms* 37(1-4), 213-224 (2004).
   [doi:10.1023/B:NUMA](https://doi.org/10.1023/B:NUMA).0000049470.76558.be. The "revised affine form"
   product formula.
7. S.M. Rump and M. Kashiwagi, "Implementation and improvements of affine
   arithmetic", *Nonlinear Theory and Its Applications* 6(3), 341-359
   (2015). [doi:10.1587/nolta](https://doi.org/10.1587/nolta).6.341. Quality of rounding and nonlinear
   approximation.
8. H. Schichl and A. Neumaier, "Interval analysis on directed acyclic
   graphs for global optimization", *J. Global Optim.* 33(4), 541-562
   (2005). [doi:10.1007/s10898-005-0937-x](https://doi.org/10.1007/s10898-005-0937-x). Companion DAG-propagation
   framework; handles reduced-cost tightening from LP relaxations. [[preprint]](http://arnold-neumaier.at/ms/dag.pdf)
9. A. Baharev, F. Domes, A. Neumaier, "A robust approach for finding all
   well-separated solutions of sparse systems of nonlinear equations",
   *Numer. Algorithms* 76(1), 163-189 (2017).
   [doi:10.1007/s11075-016-0249-x](https://doi.org/10.1007/s11075-016-0249-x). Affine-based LPs inside a systematic
   search for CSPs.

### Implementations

- **AffineArithmetic.jl** / **IntervalAffineArithmetic.jl** (Julia; MIT)
  --- operator-overloaded affine form with noise-symbol bookkeeping.
  MIT-licensed; safe to read.
- **realpaver** (Granvilliers-Benhamou) --- linearization-based LP
  relaxation. LGPL; read papers only.
- **IBEX** --- non-MIT, read papers only.

Local PDFs:
- `http://arnold-neumaier.at/ms/dag.pdf` [8]
