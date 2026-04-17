# alphaBB convex underestimators

## Informal overview

alphaBB ("alpha branch-and-bound") is Floudas and co-workers' strategy for
building a convex underestimator of an arbitrary twice-differentiable $f$
on a box $\mathbf{X}$, without requiring factorable structure [1, 2, 3].
The recipe is one line: for sufficiently large $\alpha_i \ge 0$,

$$f^{U}(\mathbf{x}) = f(\mathbf{x}) - \sum_i \alpha_i (x_i - \underline{x}_i)(\overline{x}_i - x_i)$$

is convex on $\mathbf{X}$ and coincides with $f$ on the box corners. So
$\min f^{U}(\mathbf{x})$ is a lower bound on $\min f(\mathbf{x})$, and the
bound gets tighter as the box shrinks (the quadratic term is $O(w^2)$ on a
box of width $w$).

The whole game is *choosing $\alpha$*. The scalar form $\alpha_i \equiv
\alpha$ works if the interval Hessian $[H](\mathbf{X}) \supseteq
\{\nabla^2 f(\mathbf{x}) : \mathbf{x} \in \mathbf{X}\}$ has a lower
spectral bound $\lambda_{\min}(H) \ge -2\alpha$. In the vector form, each
$\alpha_i$ is chosen so that the symmetric matrix
$\nabla^2 f(\mathbf{x}) + 2\mathrm{diag}(\alpha)$ is positive
semidefinite for every $\mathbf{x} \in \mathbf{X}$ --- then $f^{U}$ is
convex [2, §2].

The two pieces of mathematics in alphaBB:

1. Enclose the interval Hessian --- for twice-differentiable $f$ this means
   doing interval arithmetic on the second-derivative DAG [2, §4].
2. Bound the minimum eigenvalue of a symmetric interval matrix from below
   --- cheaply. Exact computation is NP-hard (Rohn [4]), so alphaBB uses
   Gershgorin, scaled-Gershgorin (Adjiman-Androulakis-Floudas [2]), Hertz's
   vertex bound [5], or Neumaier's E-matrix decomposition.

alphaBB is the standard relaxation when the function is genuinely
non-factorable (signal-handling, machine-learning losses, molecular
energies with exp/log/sigmoid terms) or when you want a uniform treatment
of constraints in a general NLP. When the function *is* factorable,
McCormick is usually tighter term-by-term.

## Detailed treatment

### The alphaBB underestimator

Let $\mathbf{X} = [\underline{\mathbf{x}}, \overline{\mathbf{x}}] \subset
\mathbb{R}^n$. For parameters $\alpha = (\alpha_1, \ldots, \alpha_n) \ge 0$
define

$$\varphi(\mathbf{x}; \alpha) = \sum_i \alpha_i (x_i - \underline{x}_i)(\overline{x}_i - x_i).$$

Each term is a nonnegative concave quadratic vanishing at $x_i =
\underline{x}_i$ and $x_i = \overline{x}_i$, with maximum
$\alpha_i (\overline{x}_i - \underline{x}_i)^2 / 4$ at the midpoint. The
Hessian of $-\varphi$ is $2\mathrm{diag}(\alpha)$. Define the
underestimator

$$f^{U}(\mathbf{x}) = f(\mathbf{x}) - \varphi(\mathbf{x}; \alpha).$$

Then:

- $f^{U}(\mathbf{x}) \le f(\mathbf{x})$ on $\mathbf{X}$ because $\varphi
  \ge 0$.
- $f^{U}(\mathbf{x}) = f(\mathbf{x})$ at every corner of $\mathbf{X}$
  (because $\varphi$ vanishes there).
- $\max_{\mathbf{x} \in \mathbf{X}} (f(\mathbf{x}) - f^{U}(\mathbf{x}))
  \le \sum_i \alpha_i (\overline{x}_i - \underline{x}_i)^2 / 4$ --- so the
  lower-bound gap has quadratic-in-width excess, hence second-order
  convergence of the lower bound as the box shrinks [2, Prop. 2].
- $\nabla^2 f^{U}(\mathbf{x}) = \nabla^2 f(\mathbf{x}) +
  2\mathrm{diag}(\alpha)$. Hence $f^{U}$ is convex on $\mathbf{X}$
  iff $\nabla^2 f(\mathbf{x}) + 2\mathrm{diag}(\alpha) \succeq 0$
  for every $\mathbf{x} \in \mathbf{X}$.

The last condition is what the whole paper is about.

### Bounding the interval Hessian

Given the expression DAG for $f$, forward-mode interval AD produces an
interval matrix $[H](\mathbf{X}) \in \mathbb{IR}^{n \times n}$ with
$[H](\mathbf{X}) \supseteq \{\nabla^2 f(\mathbf{x}) : \mathbf{x} \in
\mathbf{X}\}$. Three things matter [2, §4]:

- **Symmetry.** $\nabla^2 f$ is symmetric; the interval enclosure need not
  be. Before bounding eigenvalues, symmetrize by $H^{\mathrm{sym}} = (H +
  H^T)/2$ entrywise. Otherwise Gershgorin doubles its pessimism.
- **Dependency blow-up.** Evaluating $\nabla^2 f$ symbolically and then
  computing interval images gives wider entries than necessary. Reverse-
  mode AD for the Hessian, with slopes or second-order Taylor models, is
  the standard improvement.
- **Cost.** Full $[H](\mathbf{X})$ is $O(n^2)$ entries --- fine because
  alphaBB is already matrix-bounded.

### Spectral bounds: Gershgorin, scaled Gershgorin, Hertz, E-matrix

**Gershgorin.** For a symmetric interval matrix $[H]$ with diagonal
enclosures $[h_{ii}]$ and off-diagonals $[h_{ij}]$,

$$\lambda_{\min}([H]) \ge \min_i \Big( \underline{h}_{ii} - \sum_{j \neq i} \max(|\underline{h}_{ij}|, |\overline{h}_{ij}|) \Big).$$

Setting $\alpha = \max(0, -\lambda_{\min}/2)$ (scalar) gives a valid, cheap
bound at $O(n^2)$ cost. Loose for Hessians with entries of very different
magnitudes.

**Scaled Gershgorin** [2, §4.2]. Choose a scaling $\mathbf{d} > 0$ and
bound

$$\lambda_{\min}([H]) \ge \min_i \Big( \underline{h}_{ii} - \frac{1}{d_i} \sum_{j \neq i} d_j \max(|\underline{h}_{ij}|, |\overline{h}_{ij}|) \Big).$$

Adjiman-Androulakis-Floudas [2] show the best choice of $\mathbf{d}$
solves an LP; in practice $d_i = \overline{x}_i - \underline{x}_i$ works
well. Default in alphaBB codes.

**Hertz / Rohn vertex bound** [5, 4]. Hertz: the extreme eigenvalues of a
symmetric interval matrix are attained at a *vertex* (each entry at an
endpoint). Checking all $2^{n(n+1)/2}$ vertices is NP-hard, but two
cleverly chosen sign-pattern vertices give provably sharp bounds for
matrices with sign-definite off-diagonals. Used in alphaBB as a
tightening pass when Gershgorin is too loose.

**E-matrix / Neumaier decomposition.** Write $[H] = H^c + [-R, R]$ where
$H^c$ is the midpoint matrix and $R \ge 0$ is the radius matrix. Then

$$\lambda_{\min}([H]) \ge \lambda_{\min}(H^c) - \rho(R),$$

where $\rho(R)$ is the spectral radius of $R$. Both pieces are real
eigenvalue problems; $\rho(R)$ can be bounded by the Perron-Frobenius
eigenvalue of $R$ or, more cheaply, by $\max_i \sum_j |r_{ij}|$. Typically
the tightest of the four except for special structure.

**Vector $\alpha$ from PSD constraints.** To compute a *vector* $\alpha$
directly, form the SDP

$$\min \sum_i \alpha_i \cdot (\overline{x}_i - \underline{x}_i)^2 \quad \text{s.t.} \quad H^c + 2\mathrm{diag}(\alpha) - R \succeq 0, \quad \alpha \ge 0.$$

This gives the tightest vector $\alpha$; in practice alphaBB codes solve a
Gershgorin-style LP relaxation instead [2, §4.4].

### Properties of the relaxation

Let $w = \max_i (\overline{x}_i - \underline{x}_i)$. Then

$$\max_{\mathbf{x} \in \mathbf{X}} |f(\mathbf{x}) - f^{U}(\mathbf{x})| \le \frac{n w^2}{4} \cdot \|\alpha\|_\infty,$$

so the lower-bound gap is $O(w^2)$ --- second-order convergent, matching
McCormick and mean-value forms [2]. Subdivision of $\mathbf{X}$ also
decreases $\alpha$ (the interval Hessian tightens on the subbox),
typically making the gap decrease *faster* than $w^2$ in the later stages
of a B&B run.

alphaBB is **not** guaranteed to give the convex envelope --- it is a
particular convex function that happens to underestimate $f$. On factorable
problems (bilinear, polynomial, multilinear) McCormick / RLT are typically
strictly tighter at the same cost. alphaBB's advantage is universality:
it works on any $C^2$ function with a computable interval Hessian.

### Algorithmic layer

In a branch-and-bound loop, alphaBB computes per box:

1. Evaluate the interval Hessian $[H](\mathbf{X})$ with symbolic / AD
   Hessian code.
2. Compute an $\alpha$ (scalar or vector) via Gershgorin / scaled
   Gershgorin / E-matrix.
3. Solve the convex NLP $\min_{\mathbf{x} \in \mathbf{X}}
   f^{U}(\mathbf{x}; \alpha)$ (typically by a barrier method). Its optimum
   is a valid lower bound.
4. If the lower bound is above the current incumbent, discard the box;
   otherwise bisect.

The convex NLP in step 3 can be replaced by the weaker but cheaper *linear*
subgradient underestimator at the box midpoint --- that gives a plain LP
relaxation at the cost of a constant factor in the gap.

### Constrained NLPs

For general NLPs $\min f(\mathbf{x})$ subject to $\mathbf{g}(\mathbf{x})
\le 0, \mathbf{h}(\mathbf{x}) = 0$, the full alphaBB algorithm [2]
underestimates *each* nonconvex inequality constraint by its own
$g_j^{U}(\mathbf{x}) = g_j(\mathbf{x}) - \varphi(\mathbf{x}; \alpha^{(j)})$
(using a separate $\alpha^{(j)}$ per constraint via its own interval
Hessian) and convexifies equalities by splitting $h_j = 0$ into two
inequalities. This produces a convex relaxation of the full NLP at each
node.

### Generalizations

Skjal, Westerlund, Misener, and Floudas [6] generalize to allow off-
diagonal quadratic corrections $\alpha_{ij}(x_i - \underline{x}_i)(x_j -
\underline{x}_j)$, giving tighter per-node underestimators at the same
$O(w^2)$ convergence order.

### What alphaBB is not good for

- Problems with large *interval Hessian overestimation* --- e.g. many
  applications of the chain rule with no dependency reduction. Gershgorin
  is dominated by spurious width and $\alpha$ blows up.
- Sparse problems where only a handful of $\partial^2 f / \partial x_i
  \partial x_j$ are nonzero: the SDP approach gives very tight vector
  $\alpha$, but the cheap Gershgorin bound is wasteful.
- Problems where $f$ has a known tight convex envelope (multilinear
  polynomials, trigonometric products on small boxes) --- use McCormick /
  RLT instead.

## References

1. C.D. Maranas and C.A. Floudas, "Global minimum potential energy
   conformations of small molecules", *J. Global Optim.* 4(2), 135-170
   (1994). [doi:10.1007/BF01096720](https://doi.org/10.1007/BF01096720). Introduces the $\alpha \sum (x_i -
   \underline{x}_i)(\overline{x}_i - x_i)$ underestimator for polynomial
   energy surfaces.
2. C.S. Adjiman, S. Dallwig, C.A. Floudas, A. Neumaier, "A global
   optimization method, alphaBB, for general twice-differentiable
   constrained NLPs --- I. Theoretical advances", *Computers & Chem.
   Eng.* 22(9), 1137-1158 (1998). [doi:10.1016/S0098-1354(98](https://doi.org/10.1016/S0098-1354(98))00027-1.
   Main alphaBB paper with scalar and vector $\alpha$, Gershgorin /
   scaled-Gershgorin / Hertz / E-matrix bounds.
3. C.S. Adjiman, I.P. Androulakis, C.A. Floudas, "A global optimization
   method, alphaBB, for general twice-differentiable constrained NLPs ---
   II. Implementation and computational results", *Comp. & Chem. Eng.*
   22(9), 1159-1179 (1998). [doi:10.1016/S0098-1354(98](https://doi.org/10.1016/S0098-1354(98))00218-X. Benchmarks
   and implementation details.
4. J. Rohn, "Positive definiteness and stability of interval matrices",
   *SIAM J. Matrix Anal. Appl.* 15(1), 175-184 (1994).
   [doi:10.1137/S0895479891219216](https://doi.org/10.1137/S0895479891219216). NP-hardness of min-eigenvalue and
   vertex characterizations.
5. D. Hertz, "The extreme eigenvalues and stability of real symmetric
   interval matrices", *IEEE Trans. Auto. Control* 37(4), 532-535 (1992).
   [doi:10.1109/9](https://doi.org/10.1109/9).126593. Vertex-based eigenvalue bound.
6. A. Skjal, T. Westerlund, R. Misener, C.A. Floudas, "A generalization
   of the classical alphaBB convex underestimation via diagonal and
   nondiagonal quadratic terms", *J. Optim. Theory Appl.* 154(2),
   462-490 (2012). [doi:10.1007/s10957-012-0033-6](https://doi.org/10.1007/s10957-012-0033-6).
7. I.P. Androulakis, C.D. Maranas, C.A. Floudas, "alphaBB: a global
   optimization method for general constrained nonconvex problems",
   *J. Global Optim.* 7(4), 337-363 (1995). [doi:10.1007/BF01099647](https://doi.org/10.1007/BF01099647).
   Earlier exposition, box-constrained version.
8. C.A. Meyer and C.A. Floudas, "Convex envelopes for edge-concave
   functions", *Math. Prog.* 103(2), 207-224 (2005).
   [doi:10.1007/s10107-005-0580-9](https://doi.org/10.1007/s10107-005-0580-9). Sometimes combined with alphaBB on
   multilinear subproblems.
9. C.A. Floudas, *Deterministic Global Optimization: Theory, Methods,
   and Applications*, Kluwer (2000). Book-length treatment.

### Implementations

BARON, ANTIGONE, and Couenne include alphaBB-style underestimators. None
are MIT licensed; we work from the papers.

Local PDFs: none of the alphaBB primary sources are currently in
`../../pdfs/`; analysis relies on the published papers cited above.
