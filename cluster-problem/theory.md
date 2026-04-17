# The cluster problem: theory

## Informal overview

The cluster problem was named and first analysed by Kearfott and Du in the
univariate case [1] and extended to the multivariate case by Du and Kearfott
[2]. They showed that for unconstrained branch-and-bound with the midpoint
test, using an order-$\alpha$ inclusion function (in the sense
$w(F(\mathbf{X})) - w(f(\mathbf{X})) \le K\,w(\mathbf{X})^{\alpha}$), the
number of boxes of width $\epsilon$ surrounding a strict interior minimizer
that cannot be eliminated is bounded above by

$$N = \left\lbrace 2 \left\lfloor \sqrt{\tfrac{2K}{\lambda_{\min}}} \cdot \sqrt{\epsilon^{\alpha - 2}} \right\rfloor + 1 \right\rbrace^{n}$$

(Du-Kearfott Theorem 1 [2]) --- severe for $\alpha < 2$, constant in
$\epsilon$ for $\alpha = 2$, and vanishing for $\alpha > 2$. Neumaier [3,
Section 15] cast this in a wider setting of complete search, parameterizing
by $s$: if the objective can be bounded over a width-$\epsilon$ box with
accuracy $\Delta = K\epsilon^{s+1}$ for $s \le 2$, then the number of
uneliminated boxes is proportional to $(\text{const}/\epsilon)^{n/2}/\sqrt{\det
\hat H}$ for $s = 0$, $\sqrt{\text{const}^n/\det \hat H}$ for $s = 1$
(constant in $\epsilon$ but still exponential in $n$), and $\sqrt{(\text{const}\cdot
\epsilon)^n/\det \hat H}$ for $s = 2$ (guaranteed small as $\epsilon \to
0$). Schichl and Neumaier [4] proved the analogous $C^n/\det F'(\mathbf{x}^*)$
vs $(C\epsilon)^n/\det F'(\mathbf{x}^*)$ dichotomy for the equation-solving
cluster and showed that the quadratic approximation property ($k = 2$) is
the minimum needed to avoid the cluster.

The recent Wechsung-Schaber-Barton (2014) paper "The cluster problem
revisited" [5] is the modern update for optimization: it distinguishes
*clusters of first kind* (from failing to exclude a subbox containing the
minimizer) and *of second kind* (from failing to exclude a subbox that
does not contain the minimizer but whose inclusion interval still crosses
the cutoff) and gives sharper, separately-tracked bounds. Their main
contribution is showing McCormick envelopes (Bompadre-Mitsos [6]) provide
the same $k = 2$ convergence enjoyed by centered / Taylor-2 forms, and hence
no cluster of first kind in the $\epsilon \to 0$ limit.

## Detailed treatment

### Setting and hypotheses

Assume:

- $f : D \to \mathbb{R}$ is twice continuously differentiable on an open
  set $D \subseteq \mathbb{R}^n$, and $\mathbf{X}^0 \subset D$ is a closed
  initial box.
- $\mathbf{x}^* \in \mathrm{int}(\mathbf{X}^0)$ is a strict local
  minimum with $\nabla f(\mathbf{x}^*) = \mathbf{0}$ and
  $H := \nabla^2 f(\mathbf{x}^*) \succeq \mu I$ with $\mu > 0$.
- $F : \mathbb{IX}^0 \to \mathbb{IR}$ is an inclusion function for $f$ on
  subboxes of $\mathbf{X}^0$ with **pointwise convergence order**
  $\alpha \ge 1$ in the Kearfott-Du sense:
  $$w(F(\mathbf{X})) - w(f(\mathbf{X})) \le K \cdot w(\mathbf{X})^{\alpha}$$
  for all sufficiently small $\mathbf{X} \subseteq \mathbf{X}^0$, with
  $w(\mathbf{X}) = \max_i w(\mathbf{X}_i)$ [1, 2].
- The branch-and-bound algorithm is Moore-Skelboe with the midpoint test:
  evaluate $F(\mathbf{X})$; discard if $\underline{F}(\mathbf{X}) > \tilde
  f$ for the current incumbent $\tilde f$, otherwise bisect.

### The sufficient rejection condition

Du-Kearfott [2, eq.(5)] give the sufficient condition for the midpoint test
to reject $\mathbf{X}^{(1)}$:

$$w(F(\mathbf{X}^{(1)})) - w(f(\mathbf{X}^{(1)})) \le \underline{f(\mathbf{X}^{(1)})} - f(\mathbf{x}^+),$$

where $\mathbf{x}^+$ is the incumbent. Combining with the convergence-order
bound and a Taylor expansion at $\mathbf{x}^*$ gives the surviving-box
geometry below.

### The first-kind bound: boxes near $\mathbf{x}^*$

In the Kearfott-Du ring analysis [2], a typical surviving point in the
cluster at distance $n_r \epsilon$ from $\mathbf{x}^*$ in the infinity norm
satisfies

$$f(\mathbf{x}^* + n_r \epsilon \,\mathbf{p}) - f(\mathbf{x}^*) = \tfrac{1}{2}(n_r \epsilon)^2 \,\mathbf{p}^T G(\xi) \mathbf{p}$$

(Du-Kearfott eq.(8) [2]), using $\nabla f(\mathbf{x}^*) = \mathbf{0}$.
Combined with the convergence-order bound $K \epsilon^{\alpha} \le
\tfrac{1}{2} \lambda_{1,0} (n_r \epsilon)^2$, this gives the surviving-ring
radius index

$$n_r \ge \sqrt{\tfrac{2K}{\lambda_{1,0}}} \cdot \sqrt{\epsilon^{\alpha - 2}}$$

and hence the count

$$N = \left\lbrace 2 \left\lfloor \sqrt{\tfrac{2K}{\lambda_{1,0}}} \sqrt{\epsilon^{\alpha - 2}} \right\rfloor + 1 \right\rbrace^{n} \tag{$\star$}$$

(Du-Kearfott Theorem 1 [2]).

**Case $\alpha = 1$ (natural interval extension).** Here $\sqrt{\epsilon^{\alpha
- 2}} = \epsilon^{-1/2}$, so $n_r = \Theta(\epsilon^{-1/2})$. The cluster
has radius $\Theta(\sqrt{\epsilon})$ in every direction. The box count from
$(\star)$ scales as $\epsilon^{-n/2}$ --- Kearfott-Du's severe cluster.

**Case $\alpha = 2$ (centered form, Taylor order $\ge 2$ with Hessian,
slopes, McCormick with Bompadre-Mitsos [6]).** Now $\sqrt{\epsilon^{\alpha
- 2}} = 1$ and $(\star)$ becomes

$$N = \left\lbrace 2 \lfloor \sqrt{2K/\lambda_{1,0}} \rfloor + 1 \right\rbrace^{n},$$

independent of $\epsilon$. The cluster is a *constant number of boxes*
along each coordinate direction (Kearfott-Du Corollary 2(2), [1]). The
constant $\sqrt{2K/\lambda_{1,0}}$ is ratio-of-excess-to-Hessian-condition
and can be large.

**Case $\alpha > 2$.** For sufficiently small $\epsilon$, the floor in
$(\star)$ evaluates to 0 and $N = 1$: no cluster at all
(Kearfott-Du Corollary 2(3), [1]).

### Neumaier's $s$-parameterization

Neumaier [3, Section 15] reparameterizes. If the *overestimation* of the
function value itself (not the width excess) on a box of diameter $\epsilon$
is $\Delta = K\epsilon^{s+1}$ with $s \le 2$, then the volume of the
uneliminated ellipsoidal region is proportional to $\sqrt{(2\Delta)^n/\det
\hat H}$, and the number of surviving $\epsilon$-boxes is proportional to

$$\begin{cases} (\text{const}/\epsilon)^{n/2} / \sqrt{\det \hat H} & \text{if } s = 0, \\ \sqrt{\text{const}^n / \det \hat H} & \text{if } s = 1, \\ \sqrt{(\text{const} \cdot \epsilon)^n / \det \hat H} & \text{if } s = 2. \end{cases}$$

The important feature of the $s = 1$ case is that it is *$\epsilon$-
independent but exponential in $n$* --- a constant cluster in $\epsilon$
whose constant may be astronomically large in high dimension and poorly-
conditioned problems [3]. For $s = 2$ the cluster vanishes with $\epsilon$.

### The $w^{-n(1-1/k)}$ form in the broader literature

The Wechsung-Schaber-Barton paper [5] and the secondary accounting in [3]
sometimes report the cluster size as $O(w^{-n(1-1/k)})$ where $k$ is the
*convergence order in Kearfott-Du's sense minus 1* (or a conjugate
parameter). The equivalence is: at fixed resolution $w$, the surviving
count goes like $w^{-n/k}$ (corresponding to our $\epsilon^{n(\alpha -
2)/2}$ above with $k = 2/(2-\alpha)$); the total work to drive the gap to
$\epsilon$ sums to $O(w^{-n(1-1/k)})$. Confusion about which counting is
being used is the main source of disagreement about the precise exponents
in the cluster literature --- always check whether the paper is counting
survivors at resolution $w$ or total work to tolerance $w$.

### Second-kind clusters (Wechsung-Schaber-Barton)

Wechsung-Schaber-Barton [5] distinguish:

- **First-kind cluster:** boxes containing (or close to containing)
  $\mathbf{x}^*$ --- the analysis above.
- **Second-kind cluster:** boxes that do *not* straddle $\mathbf{x}^*$ but
  still have $\underline{F}(\mathbf{X}) \le \tilde f$ because the inclusion
  is loose enough that its lower bound drops below the incumbent even at
  some distance. For forms whose excess vanishes at the minimizer (e.g.
  Taylor forms centered at $\mathbf{x}^*$), the second-kind bound is
  stronger than the first-kind, and only the first-kind cluster matters
  asymptotically. For forms whose excess is uniformly $O(w^k)$ the two
  bounds coincide up to constants.

### Non-strict minimizers and degenerate Hessians

If $\nabla^2 f(\mathbf{x}^*)$ has a zero eigenvalue, the quadratic lower
bound $(\mu/2)\,d^2$ becomes $(\mu/2)\,d^{2p}$ with $p > 1$ in the
degenerate direction. Kearfott-Du [1, Remark 2] work out the univariate
case: if $f''(x^*) = 0$ and $f'''(x^*) > 0$, there is still a severe cluster
for $\alpha < 3$ instead of $\alpha < 2$. In the multivariate case, the
cluster size in a degenerate direction scales as $\epsilon^{(\alpha-2p)/(2p)}$
in each such coordinate. Strict minima with nondegenerate Hessian are the
best case.

### Why order-$\alpha$-1 forms *inevitably* have a cluster

Consider $f(\mathbf{x}) = \|\mathbf{x}\|^2$ and the mean-value form centered
at the midpoint $\mathbf{c}$ of a box $\mathbf{X} = [\mathbf{c} -
\tfrac{w}{2}\mathbf{1}, \mathbf{c} + \tfrac{w}{2}\mathbf{1}]$:

$$F_{\text{MV}}(\mathbf{X}) = f(\mathbf{c}) + \nabla f(\mathbf{c}) \cdot (\mathbf{X} - \mathbf{c}) \ni \|\mathbf{c}\|^2 + 2\sum_i c_i \cdot [-w/2, w/2].$$

The lower bound is $\|\mathbf{c}\|^2 - w\|\mathbf{c}\|_1$. This is negative
(below the true minimum 0) for any $\mathbf{c}$ with $\|\mathbf{c}\|^2 <
w\|\mathbf{c}\|_1$, which includes a neighbourhood of the origin of radius
$\Theta(\sqrt{w})$.

### Why order-2 forms do not

Centered form at $\mathbf{c}$ with second-order slope:

$$F_{\text{CF}}(\mathbf{X}) = f(\mathbf{c}) + \nabla f(\mathbf{c}) \cdot (\mathbf{X} - \mathbf{c}) + \tfrac{1}{2}[\mathbf{X} - \mathbf{c}]^T [H](\mathbf{X})[\mathbf{X} - \mathbf{c}],$$

where $[H]$ is an interval enclosure of $\nabla^2 f$ on $\mathbf{X}$. For
$f(\mathbf{x}) = \|\mathbf{x}\|^2$, $[H] = 2I$ exactly, so

$$F_{\text{CF}}(\mathbf{X}) = \|\mathbf{c}\|^2 + 2\mathbf{c}\cdot(\mathbf{X} - \mathbf{c}) + \|\mathbf{X} - \mathbf{c}\|^2 \ge 0.$$

The lower bound is exactly 0 when $\mathbf{c}$ is at the origin, and
strictly positive otherwise --- no cluster of first kind.

### Connection to the tolerance cutoff

All of the above assumes $\tilde f = f(\mathbf{x}^*)$. In practice the
cutoff is $\tilde f = f(\tilde{\mathbf{x}})$ for some incumbent
$\tilde{\mathbf{x}}$ with $f(\tilde{\mathbf{x}}) \ge f(\mathbf{x}^*)$. The
surviving set expands to

$$d \le \sqrt{2(K w^{\alpha} + \tilde f - f(\mathbf{x}^*)) / \mu},$$

so if the incumbent is not yet tight ($\tilde f - f(\mathbf{x}^*) \gg K
w^{\alpha}$) the cluster is *larger* than the pure inclusion-form bound.
This is why good upper-bound heuristics (run a local solver at the midpoint
before you process a box) are important: every bit of incumbent improvement
cuts the cluster radius multiplicatively [3, §12].

## References

1. R.B. Kearfott and K. Du, "The cluster problem in global optimization:
   the univariate case", *Computing Suppl.* 9, 117-127 (1993). Original
   identification of the cluster; proves the trichotomy ($\alpha < 2$
   severe, $\alpha = 2$ constant $N > 1$, $\alpha > 2$ no cluster) via
   Theorem 1 and Corollary 2. [[preprint]](https://interval.louisiana.edu/preprints/multcluster.pdf)
2. K. Du and R.B. Kearfott, "The cluster problem in multivariate global
   optimization", *J. Global Optim.* 5(3), 253-265 (1994).
   [doi:10.1007/BF01096455](https://doi.org/10.1007/BF01096455). Multivariate generalization with the explicit
   bound $N = \{2\lfloor\sqrt{2K/\lambda_{1,0}}\sqrt{\epsilon^{\alpha-2}}\rfloor+1\}^n$
   (their eq.(7)).
3. A. Neumaier, "Complete search in continuous global optimization and
   constraint satisfaction", *Acta Numerica* 13, 271-369 (2004).
   [doi:10.1017/S0962492904000194](https://doi.org/10.1017/S0962492904000194). Section 15 is the canonical reference for
   the cluster problem in the wider setting; gives the $s$-parameter
   accounting.
4. H. Schichl and A. Neumaier, "Exclusion regions for systems of equations",
   *SIAM J. Numer. Anal.* 42(1), 383-408 (2005).
   [doi:10.1137/S0036142902418023](https://doi.org/10.1137/S0036142902418023). Proves the $k = 1$ vs $k = 2$ dichotomy
   for equation-solving clusters ($C^n/\det F'(\mathbf{x}^*)$ constant in
   $\epsilon$ but exponential in $n$ at $k=1$; $(C\epsilon)^n/\det
   F'(\mathbf{x}^*)$ at $k=2$). [[preprint]](http://arnold-neumaier.at/ms/excl.pdf)
5. A. Wechsung, S.D. Schaber, P.I. Barton, "The cluster problem revisited",
   *J. Global Optim.* 58(3), 429-438 (2014).
   [doi:10.1007/s10898-013-0059-9](https://doi.org/10.1007/s10898-013-0059-9). Separates first-kind from second-kind
   clusters; extends the analysis to convex-relaxation-based branch-and-
   bound using the Bompadre-Mitsos [6] order-2 result.
6. A. Bompadre and A. Mitsos, "Convergence rate of McCormick relaxations",
   *J. Global Optim.* 52(1), 1-28 (2012). [doi:10.1007/s10898-011-9685-2](https://doi.org/10.1007/s10898-011-9685-2).
   Proves the $O(w^2)$ pointwise convergence of McCormick envelopes that
   underpins [5].
7. T. Csendes and D. Ratz, "Subdivision direction selection in interval
   methods for global optimization", *SIAM J. Numer. Anal.* 34(3), 922-938
   (1997). Shows that bisection strategy can change the cluster constants
   but not the exponents.
8. A. Neumaier, *Interval Methods for Systems of Equations*, Cambridge
   (1990). Background on inclusion-form excess analysis; the $w(F(\mathbf{X}))
   - w(f(\mathbf{X})) \le K w^{\alpha}$ formalism.
9. H. Ratschek and J. Rokne, *New Computer Methods for Global Optimization*,
   Ellis Horwood (1988). Pre-1994 convergence analysis for interval global
   optimization; precursor of the cluster analysis.

Local PDFs:
- `https://interval.louisiana.edu/preprints/uniclust.pdf` [1]
- `https://interval.louisiana.edu/preprints/multcluster.pdf` [2]
- `http://arnold-neumaier.at/ms/glopt03.pdf` [3]
- `http://arnold-neumaier.at/ms/excl.pdf` [4]
