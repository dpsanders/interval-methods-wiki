# Remedies for the cluster problem

## Informal overview

There are three mechanisms that cut the cluster:

1. **Higher-order inclusion forms.** Use centered forms with interval
   Hessians, Taylor models of degree $\ge 2$, slopes, McCormick relaxations
   (with Bompadre-Mitsos convergence [7]), or any method whose pointwise
   excess on a box of width $w$ is $O(w^2)$ rather than $O(w)$. Near a
   strict minimum the surviving ring then has radius $O(w)$ rather than
   $O(\sqrt{w})$, and the cluster count stabilizes at a dimension-dependent
   constant independent of $w$ instead of exploding [1, 2, 3]. This is the
   single most important change.
2. **Verification certificates.** Once the incumbent is good enough, apply a
   Krawczyk or Hansen-Sengupta test at a tiny box near the best-so-far
   point: if it certifies existence-and-uniqueness of a root of $\nabla f =
   \mathbf{0}$ inside the test box, the surrounding cluster is *provably*
   redundant and can be deleted wholesale [4, 5].
3. **Exclusion regions.** Schichl-Neumaier [4] construct a region around a
   certified solution inside which *no other solution can exist*. Every box
   intersecting the exclusion region is discarded.

The standard modern strategy is (1) + (2): run B&B with a second-order
inclusion form and run a verification pass at every candidate box whose
midpoint looks like a local minimum. Problems up to $n \sim 20$ become
routine; beyond that dimension you need structural reductions (sparsity,
decomposition, constraint-based shaving) on top [3, §15; 6].

## Detailed treatment

### Higher-order inclusion forms

Four families give order-2 pointwise excess:

- **Centered form with interval Hessian.** $F(\mathbf{X}) = f(\mathbf{c}) +
  \nabla f(\mathbf{c}) \cdot (\mathbf{X} - \mathbf{c}) + \tfrac{1}{2}(\mathbf{X}
  - \mathbf{c})^T [H](\mathbf{X})(\mathbf{X} - \mathbf{c})$ with $\mathbf{c}
  = \mathrm{mid}(\mathbf{X})$. Excess at the minimizer is $O(w^2)$
  because $\nabla f(\mathbf{x}^*) = \mathbf{0}$. Costs one Hessian
  evaluation per box [3, §15].
- **Taylor models (order $\ge 2$).** Evaluate a polynomial model of degree
  $d$ plus a remainder interval; at $d = 2$ the excess at a strict minimum
  is $O(w^2)$ and at $d = k$ it is $O(w^{k+1})$ generically. Makino-Berz
  [8] (COSY INFINITY, non-MIT). `TaylorModels.jl` is the MIT-licensed
  Julia implementation.
- **Slopes.** Krawczyk-Neumaier and Rump slopes: $f(\mathbf{x}) =
  f(\mathbf{c}) + s(\mathbf{x}, \mathbf{c}) \cdot (\mathbf{x} - \mathbf{c})$
  where the slope matrix is computed by operator overloading. Order-2
  excess without symbolic differentiation or Hessian evaluation [4, §1].
- **McCormick relaxations with Bompadre-Mitsos convergence.** Envelopes
  $f^{\mathrm{cv}}, f^{\mathrm{cc}}$ with pointwise gap $O(w^2)$ [7]. Used as
  the LP lower bound inside branch-and-bound (see
  [../relaxations/mccormick.md](../relaxations/mccormick.md)). Wechsung-
  Schaber-Barton [1] show this is the key fact that makes McCormick-based
  spatial B&B cluster-free.

The Neumaier $s$-parameterization [3, §15] shows that the cluster-size
progression is

$$N(\epsilon) \sim (\text{const}/\epsilon)^{n/2} \; (s=0) \; \to \; \text{const}^n \; (s=1) \; \to \; (\text{const}\cdot \epsilon)^{n/2} \; (s=2),$$

saturating once the overestimation order reaches $s = 2$ (i.e., $\Delta =
O(\epsilon^3)$) for strict minima with nondegenerate Hessian [3, 4]. Beyond
that, higher order only tightens constants.

### Krawczyk existence / uniqueness

For an unconstrained optimum, the first-order optimality condition is
$\nabla f(\mathbf{x}^*) = \mathbf{0}$. Apply the Krawczyk operator [9, §1]

$$K(\mathbf{X}, \mathbf{c}) = \mathbf{c} - Y \nabla f(\mathbf{c}) + (I - Y [\nabla^2 f] (\mathbf{X}))(\mathbf{X} - \mathbf{c})$$

with $\mathbf{c} = \mathrm{mid}(\mathbf{X})$ and $Y$ an approximate
inverse of $\nabla^2 f(\mathbf{c})$. If $K(\mathbf{X}, \mathbf{c}) \subset
\mathrm{int}(\mathbf{X})$, the Moore-Krawczyk existence+uniqueness
theorem guarantees exactly one solution of $\nabla f(\mathbf{x}) =
\mathbf{0}$ in $\mathbf{X}$ and convergence of the Newton iteration from
any starting point. Combined with a positive-definiteness check on
$[\nabla^2 f] (\mathbf{X})$, this certifies that $\mathbf{X}$ contains a
unique local minimum [4, §2; 5].

This is the "one verified tight box displaces the whole cluster"
mechanism. Combined with a good upper bound $f(\tilde{\mathbf{x}})$, any
live box with $\underline{F}(\mathbf{X}) > f(\tilde{\mathbf{x}})$ is
immediately discarded.

### Exclusion regions (Schichl-Neumaier)

Schichl-Neumaier [4] construct an *exclusion region* $E(\tilde{\mathbf{x}})$
around a certified solution with the property that $F(\mathbf{x}) =
\mathbf{0}$ has *no other* solution in $E(\tilde{\mathbf{x}})$. The region is
built from a componentwise Krawczyk-with-slopes inequality (their Theorems
4.2 and 4.3) that extends the classical Kantorovich-Deuflhard-Heindl
semilocal existence result. Any live box intersecting $E(\tilde{\mathbf{x}})$
is discarded.

Explicitly, for a second-order slope-bound vector $\overline{B}_k \ge B_k$
on the reference box, setting $\mathbf{w} = (I - B_0)\mathbf{v}$ and
$\mathbf{a} = \sum v_k \overline{B}_k \mathbf{v}$, one gets the scalar
discriminant $D_j = w_j^2 - 4 a_j \overline{b}_j$. When $D_j > 0$ for all
$j$, Schichl-Neumaier define eigenvalues $\lambda_j^e = (w_j + \sqrt{D_j})/(2
a_j)$ and $\lambda_j^i = \overline{b}_j / (a_j \lambda_j^e)$, and the
inclusion/exclusion boxes are
$\mathbf{x}^i = [\mathbf{z} - \lambda^i \mathbf{v}, \mathbf{z} + \lambda^i
\mathbf{v}]$ and $\mathbf{x}^e = [\mathbf{z} - \lambda^e \mathbf{v},
\mathbf{z} + \lambda^e \mathbf{v}]$ (their eqns.(24)-(27),(33),(34) [4]).
This is a componentwise analogue of Kantorovich's theorem, proved to be
"best possible in some cases" in [4, §8]; the refinement over the classical
Krawczyk/Kantorovich exclusion boxes is substantial in their numerical
examples.

### Peeling and "backboxing"

Kahan-style peeling [10] and van Iwaarden's backboxing [3, §15] are
iterative shrinking/verification strategies that apply Krawczyk on
progressively smaller test boxes, retaining the verified core as an
exclusion region and discarding everything around it. Neumaier's
presentation [3, §15, "Backboxing"] gives the recursive box-doubling
scheme $\mathbf{x}^{l+1} = 2\mathbf{x}^{l} \ominus \mathbf{z}^l$ that
enlarges the exclusion region as far as the reduction operators allow.

### Multiple-precision-aided verification

When the candidate minimum is near the representation limit of double
precision, the Krawczyk test degenerates because $[\nabla^2 f] (\mathbf{X})$
has entries with width comparable to the diagonal magnitude. The fix (Rump
[11]) is to use 128-bit or arbitrary-precision arithmetic on the critical
Hessian inversion and Krawczyk multiplication, while keeping the outer
loop in double precision. `MPFI` and `DoubleFloats.jl` provide the
infrastructure.

### Monotonicity and concavity tests

A *monotonicity test* discards any box on which $0 \notin [\partial f /
\partial x_i](\mathbf{X})$: the function is monotone in $x_i$ on the box,
so the minimum is on a boundary face. In dimensions $n \ge 5$ this is
essential: the cluster of first kind lives in the region where all
gradients straddle zero, and the monotonicity test eliminates the boundary
boxes that inflate the volume. Kearfott's GlobSol [6] uses it
aggressively; Araya-Trombettoni-Neveu [12] extend it into modern
contractor codes.

A *concavity test* checks $[\nabla^2 f] (\mathbf{X})$ for failure of positive
semidefiniteness (e.g. negative diagonal or Gershgorin disks extending
below zero); on an unconstrained problem a box where $\nabla^2 f$ is
guaranteed negative-definite in some direction cannot contain a local
minimum.

### Second-order inclusion forms (Baumann, Neumaier)

Baumann [13] and Neumaier's "Taylor-form" analysis [3, §15] give explicit
formulae for inclusion forms of convergence order 2 that use one Hessian
evaluation per box and are cheaper than full Taylor models. The
Kearfott-Du univariate Table 2 [14] showing constant $N = 2$ for the
centered second-order form on $f(x) = (x-1)^2$ verifies this empirically:
at tolerances $10^{-2}$ through $10^{-7}$, the second-order inclusion
keeps exactly 2 boxes across all resolutions, whereas the natural
extension at order 1 grows from 22 to 8192.

### Constrained problems

For constrained NLPs, Neumaier [3, §15] notes that the cluster analysis
goes through with $n$ replaced by $n - a$, where $a$ is the maximal number
of constraints active at the solution with linearly independent gradients.
Kearfott's *Rigorous Global Search* [6] handles the Karush-Kuhn-Tucker
system via interval Newton methods on the KKT conditions; the Schichl-
Neumaier exclusion machinery [4] generalizes directly from $F = \mathbf{0}$
to the KKT system.

### Practical recipe

1. Use a **second-order inclusion form** for the objective bound (slopes
   are the cheapest; McCormick the tightest when $f$ is factorable) [3, 7].
2. Maintain the **best upper bound** with a local NLP solver run on every
   "promising" box [3, §13].
3. Apply the **Krawczyk test** (or Hansen-Sengupta) after any upper-bound
   improvement; install the verified box as an exclusion region [4, 5].
4. Use **monotonicity + Gershgorin concavity** tests on every box before
   bisecting [6, 12].
5. Switch to **multiple precision** on the critical verification step if
   the candidate minimum's Hessian is nearly singular [11].

Every production interval-B&B code that hits the $n \ge 8$ regime without
exploding uses all five.

## References

1. A. Wechsung, S.D. Schaber, P.I. Barton, "The cluster problem revisited",
   *J. Global Optim.* 58(3), 429-438 (2014).
   [doi:10.1007/s10898-013-0059-9](https://doi.org/10.1007/s10898-013-0059-9).
2. K. Du and R.B. Kearfott, "The cluster problem in multivariate global
   optimization", *J. Global Optim.* 5(3), 253-265 (1994).
   [doi:10.1007/BF01096455](https://doi.org/10.1007/BF01096455).
3. A. Neumaier, "Complete search in continuous global optimization and
   constraint satisfaction", *Acta Numerica* 13, 271-369 (2004).
   [doi:10.1017/S0962492904000194](https://doi.org/10.1017/S0962492904000194). Sections 13-15 cover the cluster
   remedies.
4. H. Schichl and A. Neumaier, "Exclusion regions for systems of
   equations", *SIAM J. Numer. Anal.* 42(1), 383-408 (2005).
   [doi:10.1137/S0036142902418023](https://doi.org/10.1137/S0036142902418023). The main paper for exclusion regions;
   refines Krawczyk and Kantorovich-style tests. [[preprint]](http://arnold-neumaier.at/ms/excl.pdf)
5. S.M. Rump, "Verification methods: Rigorous results using floating-point
   arithmetic", *Acta Numerica* 19, 287-449 (2010).
   [doi:10.1017/S096249291000005X](https://doi.org/10.1017/S096249291000005X). Full reference for Krawczyk /
   Hansen-Sengupta and epsilon-inflation.
6. R.B. Kearfott, *Rigorous Global Search: Continuous Problems*, Kluwer
   (1996). The GlobSol book; cluster-aware B&B with KKT verification.
7. A. Bompadre and A. Mitsos, "Convergence rate of McCormick relaxations",
   *J. Global Optim.* 52(1), 1-28 (2012). [doi:10.1007/s10898-011-9685-2](https://doi.org/10.1007/s10898-011-9685-2).
8. K. Makino and M. Berz, "Efficient control of the dependency problem
   based on Taylor model methods", *Reliable Computing* 5(1), 3-12 (1999).
   [doi:10.1023/A:1026485406803](https://doi.org/10.1023/A:1026485406803).
9. A. Neumaier, *Interval Methods for Systems of Equations*, Cambridge
   (1990). Krawczyk operator theory.
10. W. Kahan, "A more complete interval arithmetic", Lecture notes, Univ. of
    Michigan (1968). Peeling and early existence-verification ideas.
11. S.M. Rump, "INTLAB - INTerval LABoratory", in T. Csendes (ed.),
    *Developments in Reliable Computing*, Kluwer (1999). Verification
    routines; multiple-precision-aided Krawczyk.
12. I. Araya, G. Trombettoni, B. Neveu, "Exploiting monotonicity in
    interval constraint propagation", *Proc. AAAI* (2010) and *Constraints*
    18(1), 110-141 (2013). Monotonicity in modern contractor codes.
13. E. Baumann, "Optimal centered forms", *BIT* 28(1), 80-87 (1988).
    [doi:10.1007/BF01934696](https://doi.org/10.1007/BF01934696).
14. R.B. Kearfott and K. Du, "The cluster problem in global optimization:
    the univariate case", *Computing Suppl.* 9, 117-127 (1993). [[preprint]](https://interval.louisiana.edu/preprints/multcluster.pdf)
15. H. Schichl, M.C. Markot, A. Neumaier, "Exclusion regions for
    optimization problems", *J. Global Optim.* 59(2-3), 569-595 (2014).
    [doi:10.1007/s10898-014-0145-7](https://doi.org/10.1007/s10898-014-0145-7). Extends [4] from equation-solving to
    bound-constrained and general optimization.
16. E. Hansen and G.W. Walster, *Global Optimization Using Interval
    Analysis* (2nd ed.), Marcel Dekker (2004). Chapter 12 on the cluster
    problem.
17. A. Schobel and D. Scholz, "The theoretical and empirical rate of
    convergence for geometric branch-and-bound methods", *J. Global Optim.*
    48(3), 473-495 (2010). [doi:10.1007/s10898-009-9502-3](https://doi.org/10.1007/s10898-009-9502-3).

Local PDFs:
- `https://interval.louisiana.edu/preprints/multcluster.pdf` [2]
- `http://arnold-neumaier.at/ms/glopt03.pdf` [3]
- `http://arnold-neumaier.at/ms/excl.pdf` [4]
- `https://www.tuhh.de/ti3/paper/rump/Ru10.pdf` [5]
- `https://interval.louisiana.edu/preprints/uniclust.pdf` [14]
- `http://arnold-neumaier.at/ms/exclopt.pdf` [15]
