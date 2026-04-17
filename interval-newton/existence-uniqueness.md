# Existence, uniqueness, and $\varepsilon$-inflation

## Informal overview

An interval Newton operator is not just a contractor: the strict
inclusion $N(\mathbf{X}) \subset \mathrm{int}(\mathbf{X})$ is, in
the hands of Brouwer's or the contraction mapping theorem, a
**machine-checkable existence certificate** for a root of $\mathbf{f}$
in $\mathbf{X}$ [1, 9]. With slightly more --- an $H$-matrix condition
on $I - \mathbf{C}\, \mathbf{F}'(\mathbf{X})$, or $0 \notin
\mathbf{F}'(\mathbf{X})$ in one dimension --- it upgrades to
**existence and uniqueness** [1, 8]. These are the certificates that
let interval solvers say "yes, there is exactly one root in this ball,
and here is an enclosure of it".

Two classical alternatives widen the set of verifiable problems:
Kahan's univariate test uses only $\mathbf{f}$ at the endpoints [3];
Miranda's theorem relaxes the inclusion condition to a componentwise
sign test on the boundary of $\mathbf{X}$ [2]; Borsuk's antipodal
theorem (Frommer--Lang) certifies existence in high-symmetry cases
where Miranda fails [7]. For *finding* an enclosure in the first
place, Rump's $\varepsilon$-inflation [4] starts from a floating-point
approximation $\tilde{x}$, inflates it by a small multiple of its
distance to the previous iterate, applies one Krawczyk (or
Hansen--Sengupta) step, and checks inclusion --- when it works, it is
one to three iterations of effort and produces a verified enclosure
to full machine precision [6]. This is the inner-loop
"verify-after-Newton" pattern baked into INTLAB [5].

## Detailed treatment

### 1. Moore's existence and uniqueness test

**Theorem** (Moore 1977 [1]; Neumaier 1990 Thm 5.1.8 [8]; Rump 2010
Thm 13.3 [6]). Let $N(\mathbf{X}, \mathbf{c}) = \mathbf{c} -
\mathbf{C}\, \mathbf{f}(\mathbf{c}) + (I - \mathbf{C}\,
\mathbf{F}'(\mathbf{X}))(\mathbf{X} - \mathbf{c})$ be the Krawczyk
operator with real non-singular preconditioner $\mathbf{C}$ and
$\mathbf{c} \in \mathbf{X}$. If

$$N(\mathbf{X}, \mathbf{c}) \subset \mathrm{int}(\mathbf{X}),$$

then

* $\mathbf{f}$ has at least one zero in $\mathbf{X}$ (Brouwer: the map
  $g(\mathbf{x}) = \mathbf{x} - \mathbf{C}\, \mathbf{f}(\mathbf{x})$
  maps $\mathbf{X}$ into itself, is continuous, so has a fixed point,
  and the fixed point is a zero of $\mathbf{f}$) [1, 6].
* If furthermore the spectral radius $\rho(|I - \mathbf{C}\,
  \mathbf{F}'(\mathbf{X})|) < 1$ (equivalently $I - \mathbf{C}\,
  \mathbf{F}'(\mathbf{X})$ is an $H$-contraction, equivalently
  $\mathbf{F}'(\mathbf{X})$ has $\mathbf{C}$-preconditioned comparison
  matrix that is an $M$-matrix), then the zero is **unique** in
  $\mathbf{X}$ and $g$ is a contraction, and the Krawczyk (or
  Hansen--Sengupta) iteration converges quadratically [8].

This is the gold standard. Every modern verified nonlinear solver
produces this pair of certificates [6, 12]. Schichl and Neumaier
(2005) [12] prove refinements that enlarge the certified uniqueness
region for the same underlying Krawczyk-with-slopes operator.

### 2. Kahan's interval-arithmetic test (univariate)

For $f : \mathbb{R} \to \mathbb{R}$, Kahan's existence test [3] needs
no derivative:

**If $f(\underline{x}) \cdot f(\overline{x}) < 0$ and an interval
enclosure $\mathbf{F}'(\mathbf{X})$ does not contain zero**, then $f$
has exactly one zero in $\mathbf{X} = [\underline{x}, \overline{x}]$.

The sign test is a discrete Brouwer / intermediate-value statement;
monotonicity via $0 \notin \mathbf{F}'(\mathbf{X})$ upgrades to
uniqueness [3, 8]. This is often the cheapest univariate check and is
useful as a first-pass before invoking the full operator.

### 3. Miranda's theorem (multivariate, no derivative)

**Theorem** (Miranda 1940, interval version in Moore--Kioustelidis
1980 [2]; see also Frommer, Hoxha and Lang 2007 [10]). Let $\mathbf{X}
= [\underline{x}_1, \overline{x}_1] \times \cdots \times
[\underline{x}_n, \overline{x}_n]$ and $\mathbf{f} : \mathbf{X} \to
\mathbb{R}^n$ continuous. If for each $i = 1, \dots, n$

$$f_i(\mathbf{x}) \leq 0 \text{ for all } \mathbf{x} \in \mathbf{X} \text{ with } x_i = \underline{x}_i, \qquad f_i(\mathbf{x}) \geq 0 \text{ for all } \mathbf{x} \in \mathbf{X} \text{ with } x_i = \overline{x}_i,$$

(or with all signs reversed), then $\mathbf{f}$ has a zero in
$\mathbf{X}$.

This is a componentwise intermediate-value theorem on the faces of the
box. In interval arithmetic one checks $\mathbf{F}_i(\text{face}_i^-)
\leq 0$ and $\mathbf{F}_i(\text{face}_i^+) \geq 0$ by evaluating $f_i$
on each of the $2n$ faces --- $2n$ calls of $\mathbf{F}_i$ on boxes of
dimension $n - 1$ [2, 11]. Miranda provides existence without a
linear system, without a preconditioner, and without any derivative
information; but gives no uniqueness. It is useful when the Newton
operator fails its inclusion test but an existence certificate is
still wanted (e.g. in continuation methods for curves of solutions).

### 4. Borsuk-based existence (Frommer--Lang 2005)

When $\mathbf{f}$ has symmetry $\mathbf{f}(-\mathbf{x}) =
-\mathbf{f}(\mathbf{x})$ (or more generally $\mathbf{x} \mapsto
-\mathbf{x}$ maps the boundary in a Borsuk-admissible way), Borsuk's
antipodal theorem gives existence even when Miranda fails. Frommer and
Lang (2005) [7] derive a computable interval test:

**Theorem** (Frommer--Lang [7]). If $\mathbf{X}$ is symmetric around
the origin and for every $\mathbf{x} \in \partial \mathbf{X}$ the
vectors $\mathbf{f}(\mathbf{x})$ and $\mathbf{f}(-\mathbf{x})$ are not
antiparallel (checkable by an interval sign / angle test on the
boundary), then $\mathbf{f}$ has a zero in $\mathbf{X}$.

In practice the antiparallel check decomposes into a pair of
componentwise sign conditions on the $2n$ faces, similar in cost to
Miranda's test [7, 10]. Borsuk catches existence in problems where
the winding number is odd but the Miranda orientation test fails ---
e.g. for certain bifurcation problems.

### 5. Rump's $\varepsilon$-inflation + Krawczyk

The standard INTLAB pattern for verifying a single isolated root
once a floating-point approximation $\tilde{\mathbf{x}}$ is in hand
(Rump 1983 [4]; INTLAB `verifynlss` [5, 6]):

```
function verify(f, F', x_approx; max_iter=10, epsilon_0=1e-6)
    X = x_approx ± epsilon_0               # thin interval around x_approx
    X_prev = X
    for k = 1 : max_iter
        # ε-inflation:
        r   = rad(X_prev)
        eps = 0.1 * r + realmin             # small inflation factor
        X   = mid(X_prev) + [-1,1] * (r + eps)
        # one Krawczyk step:
        c   = mid(X)
        Jm  = mid(F'(X))
        C   = inv(Jm)
        K   = c - C*F({c}) + (I - C*F'(X)) * (X - c)
        if K ⊂ int(X):
            return VERIFIED, K              # unique zero in K
        end
        X_prev = K
    end
    return FAILED
end
```

Rationale [4, 6]:

* The inflation ensures that if the true zero is slightly outside the
  current thin interval --- e.g. because $\tilde{\mathbf{x}}$ was good
  only to machine precision while rounding fattened $\mathbf{F}'$ ---
  the next Krawczyk image still has a chance of landing strictly
  inside.
* The inflation factor $0.1 \cdot r + \mathrm{realmin}$ is deliberately
  small: if inflation has to grow aggressively the problem is probably
  non-isolated (near-cluster, near-singular), and failing fast is
  better than running ten iterations to no effect [12].
* **Convergence behaviour.** When the test succeeds, it does so within
  1--3 iterations. The output $\mathbf{K}$ is an interval whose width
  is $O(u)$ where $u$ is the unit roundoff --- this is the "result to
  full machine accuracy" that INTLAB advertises [5, 6].

### 6. Interaction with branch-and-bound

Inside a global solver the existence/uniqueness machinery plays a
specific role [9]:

1. The B&B driver splits until each leaf box passes a test
   (Krawczyk/HS/GS inclusion, Miranda, or Kahan).
2. A **certified leaf** is removed from the work queue and passed to
   an *inner* Rump-inflation loop that refines the enclosure to
   machine precision [6].
3. **Uncertified leaves** below the target tolerance are returned as
   "possible-root" boxes; the caller can decide whether to invest
   more bisection effort.

The two-phase split between "certify" and "refine" is what lets
rigorous solvers return answers at $\varepsilon = 10^{-15}$ without
having to bisect to radius $10^{-15}$ --- once inclusion is detected,
refinement is linear in the number of correct bits [6, 9].

**Exclusion regions.** Schichl and Neumaier (2005) [12] take the
Krawczyk-with-slopes existence/uniqueness theorems one step further:
after certifying a zero in $\mathbf{X}$ they construct an *exclusion
box* around the zero that provably contains no *other* zero, which
kills the "cluster effect" (many small subboxes being generated near a
well-conditioned root). This is the backboxing strategy now used by
GlobSol and COCONUT.

### 7. Common failure modes

* **Singular roots / multiple roots.** Interval Newton cannot certify
  uniqueness (and in fact cannot contract) near a multiple root:
  $\mathbf{F}'(\mathbf{X})$ contains zero on every neighbourhood, so
  the Moore operator never produces a strict inclusion [6, 8].
  Remedies: use a deflated system, enclose the multiplicity separately
  (Rump 2010 §13.2--13.3 on multiple zeros [6]), or use a
  topological-degree test (Miranda/Borsuk) [10] to at least certify
  existence of a cluster.
* **Non-isolated components.** On a curve of solutions, any box
  intersecting the curve contains infinitely many roots; no uniqueness
  certificate exists. One then moves to *parametric* interval Newton
  on a chart of the curve.
* **Badly scaled problems.** $\mathbf{C} =
  \mathrm{mid}(\mathbf{F}')^{-1}$ may be numerically garbage
  when the midpoint Jacobian is ill-conditioned. Scaling of
  $\mathbf{x}$ and $\mathbf{f}$ before entering the operator is
  mandatory on real-world problems [9].

## References

1. Moore, R. E. (1977). A test for existence of solutions to nonlinear
   systems. *SIAM J. Numer. Anal.* 14, 611--615.
   [doi:10.1137/0714040](https://doi.org/10.1137/0714040)
2. Moore, R. E. and Kioustelidis, J. B. (1980). A simple test for
   accuracy of approximate solutions to nonlinear (or linear) systems.
   *SIAM J. Numer. Anal.* 17, 521--529.
   [doi:10.1137/0717044](https://doi.org/10.1137/0717044)
3. Kahan, W. M. (1968). A more complete interval arithmetic. Lecture
   notes, U. Michigan. Kahan's univariate test.
4. Rump, S. M. (1983). Solving algebraic problems with high accuracy.
   In U. Kulisch and W. Miranker, eds., *A New Approach to Scientific
   Computation*, Academic Press, 51--120. $\varepsilon$-inflation
   idea, INTLAB ancestor.
5. Rump, S. M. (1999). INTLAB --- INTerval LABoratory. In T. Csendes,
   ed., *Developments in Reliable Computing*, Kluwer, 77--104.
   [doi:10.1007/978-94-017-1247-7_7](https://doi.org/10.1007/978-94-017-1247-7_7)
6. Rump, S. M. (2010). Verification methods: rigorous results using
   floating-point arithmetic. *Acta Numerica* 19, 287--449. §13;
   Theorem 13.3 is Krawczyk existence/uniqueness; Algorithm 13.4 is
   `verifynlss`; §13.2--13.3 cover multiple zeros.
   [doi:10.1017/S096249291000005X](https://doi.org/10.1017/S096249291000005X) [[preprint]](https://www.tuhh.de/ti3/paper/rump/Ru10.pdf)
7. Frommer, A. and Lang, B. (2005). Existence tests for solutions of
   nonlinear equations using Borsuk's theorem. *SIAM J. Numer. Anal.*
   43, 1348--1361. [doi:10.1137/S0036142903438788](https://doi.org/10.1137/S0036142903438788)
8. Neumaier, A. (1990). *Interval Methods for Systems of Equations*.
   Cambridge University Press. §5.1--5.7; Thm 5.1.8 is Moore's
   existence/uniqueness; §5.6 the spectral-radius form.
9. Kearfott, R. B. (1996). *Rigorous Global Search: Continuous
   Problems*. Kluwer. Ch. 6 on existence/uniqueness inside GlobSol.
   [doi:10.1007/978-1-4757-2495-0](https://doi.org/10.1007/978-1-4757-2495-0)
10. Frommer, A., Hoxha, F., and Lang, B. (2007). Proving the existence
    of zeros using the topological degree and interval arithmetic.
    *J. Comput. Appl. Math.* 199, 397--402.
    [doi:10.1016/j.cam.2005.08.049](https://doi.org/10.1016/j.cam.2005.08.049)
11. Alefeld, G., Frommer, A., Heindl, G., and Mayer, J. (2004). On the
    existence theorems of Kantorovich, Moore and Miranda. *Computing
    Supp.* 15, 21--33.
    [doi:10.1007/978-3-7091-0651-1_2](https://doi.org/10.1007/978-3-7091-0651-1_2)
12. Schichl, H. and Neumaier, A. (2005). Exclusion regions for systems
    of equations. *SIAM J. Numer. Anal.* 42(1), 383--408. Krawczyk-
    and Kantorovich-based uniqueness/exclusion refinements that
    eliminate the cluster effect.
    [doi:10.1137/S0036142902418898](https://doi.org/10.1137/S0036142902418898) [[preprint]](http://arnold-neumaier.at/ms/excl.pdf)

Local PDFs:

* [rump-2010-acta-numerica.pdf](https://www.tuhh.de/ti3/paper/rump/Ru10.pdf)
  --- reference [6]; Thm 13.3 and Algorithm 13.4 are the
  Krawczyk-plus-$\varepsilon$-inflation verification pattern. §13.1
  introduces "exclusion regions" referencing [12].
* [schichl-neumaier-2005-exclusion-regions.pdf](http://arnold-neumaier.at/ms/excl.pdf)
  --- reference [12]; the introduction reviews Krawczyk uniqueness
  (Neumaier 1990 Ch. 5) and Kantorovich (Ortega--Rheinboldt Thm
  12.6.1), then refines the Shen--Neumaier Krawczyk-with-slopes
  existence region.
* [schichl-markot-neumaier-exclopt.pdf](http://arnold-neumaier.at/ms/exclopt.pdf)
  --- follow-up on exclusion regions inside optimisation.
* [kearfott-1996-interval-newton-survey.pdf](https://interval.louisiana.edu/preprints/survey.pdf)
  --- reference [9] (Kearfott 1996 survey).
