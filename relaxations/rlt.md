# Reformulation-Linearization Technique (RLT)

## Informal overview

The Reformulation-Linearization Technique of Sherali and co-authors [1, 2]
is the systematic generalization of the McCormick bilinear inequalities.
The observation is this: on a box $x_i \in [\underline{x}_i,
\overline{x}_i]$ you have $2n$ *bound factors*

$$f_i^L(\mathbf{x}) := x_i - \underline{x}_i \ge 0, \qquad f_i^U(\mathbf{x}) := \overline{x}_i - x_i \ge 0.$$

Their products are nonnegative polynomials --- so any *product* of bound
factors is a valid polynomial inequality on the box. RLT takes the finite
family of all such products up to some degree $d$, expands them as
polynomials in $\mathbf{x}$, then **linearizes** each monomial
$\mathbf{x}^{\boldsymbol\alpha}$ (with $|\boldsymbol\alpha| > 1$) by
introducing a new variable $w_{\boldsymbol\alpha}$. The resulting
constraints are *linear* in $(\mathbf{x}, \mathbf{w})$ and form an LP
relaxation of the original polynomial program.

Level-1 (degree-2) RLT on pairwise products reproduces McCormick's four
bilinear inequalities. Higher levels tighten the relaxation at the price
of exponentially many extra variables $w_{\boldsymbol\alpha}$ and
inequalities. Sherali and Adams [1] proved that in the binary 0-1 case
the RLT hierarchy closes to the convex hull at level $n$ --- the classical
"lift and project" result. For continuous polynomial programs Sherali and
Tuncbilek [2] showed that the RLT hierarchy converges to the globally
optimal value as the level increases, and gave the first B&B algorithm
using level-2 RLT on arbitrary polynomial objectives.

In practice one uses level-1 RLT (McCormick) as the default, level-2 RLT
on selected trilinear / quadratic-times-linear terms, and relies on the
**constraint-multiplier** variant (products of constraints with bound
factors [2]) as the main higher-order tightening. Modern MILP/MINLP
solvers --- BARON, ANTIGONE, SCIP, Couenne --- use RLT cuts both for
polynomial problems and as cut-generators for general factorable
formulations.

## Detailed treatment

### Level-1 RLT on a box

Multiply pairs of bound factors:

$$\begin{aligned} (x_i - \underline{x}_i)(x_j - \underline{x}_j) &\ge 0, \\ (x_i - \underline{x}_i)(\overline{x}_j - x_j) &\ge 0, \\ (\overline{x}_i - x_i)(x_j - \underline{x}_j) &\ge 0, \\ (\overline{x}_i - x_i)(\overline{x}_j - x_j) &\ge 0. \end{aligned}$$

Expand each product and introduce the linearization variable $w_{ij} = x_i
x_j$. The four inequalities become

$$\begin{aligned} w_{ij} - \underline{x}_i x_j - \underline{x}_j x_i + \underline{x}_i \underline{x}_j &\ge 0, \\ -w_{ij} + \overline{x}_i x_j + \underline{x}_j x_i - \overline{x}_i \underline{x}_j &\ge 0, \\ -w_{ij} + \underline{x}_i x_j + \overline{x}_j x_i - \underline{x}_i \overline{x}_j &\ge 0, \\ w_{ij} - \overline{x}_i x_j - \overline{x}_j x_i + \overline{x}_i \overline{x}_j &\ge 0. \end{aligned}$$

The first and fourth say $w_{ij} \ge \max(\underline{x}_i x_j +
\underline{x}_j x_i - \underline{x}_i \underline{x}_j,\; \overline{x}_i
x_j + \overline{x}_j x_i - \overline{x}_i \overline{x}_j)$ --- exactly the
McCormick convex envelope [3]. The other two are the concave envelope.

Al-Khayyal and Falk [3] proved that these four inequalities together with
$x_i \in [\underline{x}_i, \overline{x}_i]$ define the convex hull of
$\{(x_i, x_j, x_i x_j) : x_i, x_j \text{ in their box}\}$, so level-1 RLT
is **tight** for isolated bilinear terms. Tightness breaks as soon as
multiple bilinear terms share variables --- then the projection of the
level-1 RLT polytope onto $(x_1, \ldots, x_n, x_i x_j, \ldots)$ is not the
convex hull of the joint feasible set, and level-2 (or product-with-
constraints) tightening improves it.

### General RLT on polynomial programs

For a polynomial program

$$\min \; p(\mathbf{x}) \quad \text{s.t.} \quad g_k(\mathbf{x}) \le 0,\; \mathbf{x} \in [\underline{\mathbf{x}}, \overline{\mathbf{x}}],$$

level-$d$ RLT does the following [2]:

1. **Generate.** For each ordered pair $(\boldsymbol\alpha,
   \boldsymbol\beta)$ of multi-indices with $|\boldsymbol\alpha| +
   |\boldsymbol\beta| \le d$, form the product
   $(\mathbf{x} - \underline{\mathbf{x}})^{\boldsymbol\alpha} \cdot
   (\overline{\mathbf{x}} - \mathbf{x})^{\boldsymbol\beta} \ge 0$.
   Also multiply each constraint $g_k(\mathbf{x})$ by each bound factor of
   degree $\le d - \deg(g_k)$.
2. **Expand.** Each generated product is a polynomial identity in
   $\mathbf{x}$.
3. **Linearize.** Introduce a new variable $w_{\boldsymbol\alpha}$ for
   every distinct monomial $\mathbf{x}^{\boldsymbol\alpha}$ with
   $|\boldsymbol\alpha| > 1$ that appears. Substitute
   $\mathbf{x}^{\boldsymbol\alpha} \to w_{\boldsymbol\alpha}$ in every
   generated inequality.

The feasible region of the linearized system, projected back to
$\mathbf{x}$, is a convex outer approximation of the original feasible
set. The objective is linearized the same way, giving an LP relaxation

$$\min \; \langle \mathbf{c}, (\mathbf{x}, \mathbf{w}) \rangle \quad \text{s.t.} \quad A (\mathbf{x}, \mathbf{w}) \le \mathbf{b},\; \mathbf{x} \in [\underline{\mathbf{x}}, \overline{\mathbf{x}}].$$

**Sherali-Tuncbilek (1992) convergence** [2]. For a polynomial program of
degree $\delta$, level-$\delta$ RLT plus bound-factor-times-constraint
products gives a relaxation whose LP optimum converges to the global
optimum as the box is subdivided, and matches the convex envelope on
isolated bilinear terms.

### Sherali-Adams for 0-1 programs

Specializing $\underline{x} = 0, \overline{x} = 1$ gives the Sherali-Adams
hierarchy for 0-1 integer programming (with the identities $x_i^2 = x_i$
replacing $w_{ii} = x_i$). Level-$n$ closes the hierarchy to the integer
hull [1]. Lasserre's SDP hierarchy [4] is a stronger SOS analogue; RLT is
LP-only and scales to larger problems.

### Constraint-factor RLT

Multiply a nonlinear constraint $g(\mathbf{x}) \le 0$ by a bound factor
$(x_j - \underline{x}_j) \ge 0$:

$$g(\mathbf{x}) \cdot (x_j - \underline{x}_j) \le 0.$$

Expand and linearize. Especially useful when $g$ is polynomial or contains
bilinear terms; the expansion introduces new monomials that can be reused
across constraints. Sherali calls this "factorable RLT"; sometimes it
tightens the LP more than adding higher-level pure bound-factor products
[2, §3].

### Higher-order extensions

- **Sherali-Tuncbilek level-2** [2]. Triple products
  $(\mathbf{x} - \underline{\mathbf{x}})^{\boldsymbol\alpha}
  (\overline{\mathbf{x}} - \mathbf{x})^{\boldsymbol\beta} \cdot
  g(\mathbf{x})$ with $|\boldsymbol\alpha| + |\boldsymbol\beta| = 2$.
  Tightens trilinear envelopes substantially.
- **Bao, Sahinidis, Tawarmalani** [5] gave a scheme generating only the
  *violated* RLT cuts at each LP node --- vital because the full RLT
  system is exponential.
- **Anstreicher** [6] compares RLT with SDP for QCQP and quantifies when
  SDP is strictly tighter.
- **Multi-term RLT** (Ruiz-Grossmann [7]) tightens bilinear relaxations
  when multiple bilinear terms share variables.

### Interaction with interval / contractor methods

RLT lives on the *LP* side of spatial branch-and-bound. The interval /
contractor side (HC4, shaving, Mohc) tightens the box before the LP is
built; the LP then produces a dual lower bound and possibly a new primal
iterate. Good spatial-B&B codes (BARON, Couenne, ANTIGONE) iterate:

1. Contract the box with interval-based operators.
2. Build the level-1 (or level-2) RLT LP.
3. Solve the LP; update the lower bound.
4. Read out variable reductions from the LP dual (reduced-cost-based
   tightening) and feed them back to step 1.
5. If nothing contracts further, branch.

Domes and Neumaier [9, 10] developed RLT-style linear and parabolic
relaxations specifically for quadratic constraints in the COCONUT
framework, with emphasis on rigorous (outward-rounded) LP bounds and on
reduced-cost-based tightening. Their QuadRel [9] constructs tight linear
or parabolic outer approximations for each quadratic constraint, and their
LinearCSP [10] gives rigorous filtering using linear relaxations. RLT-
tightened LPs are the main source of nontrivial lower bounds in modern
spatial B&B; interval arithmetic alone is not competitive on problems
with more than $\sim\!20$ variables unless combined with some form of
relaxation LP.

### Cost

Level-1 RLT introduces $O(n^2)$ new $w_{ij}$ variables and $O(n^2)$ new
constraints --- cheap. Level-2 introduces $O(n^3)$ terms and $O(n^3)$
constraints --- already tight at $n \sim 50$. In practice implementations
cap the level at 1 or 2 and selectively add higher-order cuts only on the
"critical" variables the branching rule has identified as contributing to
the gap.

## References

1. H.D. Sherali and W.P. Adams, "A hierarchy of relaxations between the
   continuous and convex hull representations for zero-one programming
   problems", *SIAM J. Discrete Math.* 3(3), 411-430 (1990).
   [doi:10.1137/0403036](https://doi.org/10.1137/0403036). Original RLT for 0-1 programs.
2. H.D. Sherali and C.H. Tuncbilek, "A global optimization algorithm for
   polynomial programming problems using a Reformulation-Linearization
   Technique", *J. Global Optim.* 2(1), 101-112 (1992).
   [doi:10.1007/BF00121304](https://doi.org/10.1007/BF00121304). The continuous-polynomial version.
3. F.A. Al-Khayyal and J.E. Falk, "Jointly constrained biconvex
   programming", *Math. Oper. Res.* 8(2), 273-286 (1983).
   [doi:10.1287/moor](https://doi.org/10.1287/moor).8.2.273. The four bilinear McCormick inequalities
   are the convex hull of $\{(x, y, xy)\}$ on a box.
4. J.B. Lasserre, "Global optimization with polynomials and the problem
   of moments", *SIAM J. Optim.* 11(3), 796-817 (2001).
   [doi:10.1137/S1052623400366802](https://doi.org/10.1137/S1052623400366802). SOS / moment hierarchy --- an SDP
   counterpart to RLT, strictly stronger at the same level but far more
   expensive.
5. X. Bao, N.V. Sahinidis, M. Tawarmalani, "Multiterm polyhedral
   relaxations for nonconvex quadratically constrained quadratic
   programs", *Optim. Methods Softw.* 24(4-5), 485-504 (2009).
   [doi:10.1080/10556780902971236](https://doi.org/10.1080/10556780902971236).
6. K.M. Anstreicher, "Semidefinite programming versus the reformulation-
   linearization technique for nonconvex quadratically constrained
   quadratic programming", *J. Global Optim.* 43(2-3), 471-484 (2009).
   [doi:10.1007/s10898-008-9372-0](https://doi.org/10.1007/s10898-008-9372-0).
7. J.P. Ruiz and I.E. Grossmann, "Using redundancy to strengthen the
   relaxation for the global optimization of MINLP problems",
   *Comp. & Chem. Eng.* 49, 70-84 (2013).
   [doi:10.1016/j](https://doi.org/10.1016/j).compchemeng.2012.09.013.
8. M. Tawarmalani and N.V. Sahinidis, "Global optimization of mixed-
   integer nonlinear programs: a theoretical and computational study",
   *Math. Prog.* 99(3), 563-591 (2004). [doi:10.1007/s10107-003-0467-6](https://doi.org/10.1007/s10107-003-0467-6).
   The RLT infrastructure inside BARON.
9. F. Domes and A. Neumaier, "Linear and parabolic relaxations for
   quadratic constraints", *J. Global Optim.* 50(3), 543-574 (2011).
   [doi:10.1007/s10898-010-9615-8](https://doi.org/10.1007/s10898-010-9615-8). Rigorous outer approximations for
   quadratic constraints used in COCONUT. [[preprint]](http://arnold-neumaier.at/ms/QuadRel.pdf)
10. F. Domes and A. Neumaier, "Rigorous filtering using linear
    relaxations", *J. Global Optim.* 53(3), 441-473 (2012).
    [doi:10.1007/s10898-011-9722-1](https://doi.org/10.1007/s10898-011-9722-1). Outward-rounded LP-based box reduction. [[preprint]](http://arnold-neumaier.at/ms/linearcsp.pdf)
11. H.D. Sherali and W.P. Adams, *A Reformulation-Linearization Technique
    for Solving Discrete and Continuous Nonconvex Problems*, Kluwer
    (1999). Book-length reference.

### Implementations

BARON (Sahinidis-Tawarmalani), ANTIGONE (Misener-Floudas), Couenne
(Belotti et al.) and SCIP all use RLT cuts. None is MIT-licensed; we work
from the papers.

Local PDFs:
- `http://arnold-neumaier.at/ms/QuadRel.pdf` [9]
- `http://arnold-neumaier.at/ms/linearcsp.pdf` [10]
- `http://arnold-neumaier.at/ms/Aggregate.pdf` (Domes-Neumaier
  aggregation techniques, related methodology)
- `http://arnold-neumaier.at/ms/UnionsCP.pdf` (unions of boxes in the
  Domes-Neumaier CSP framework)
