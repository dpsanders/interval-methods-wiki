# The cluster problem (informal overview)

## What you see in practice

Run Moore-Skelboe on a smooth unconstrained problem whose minimum lies at an
interior point with a non-degenerate Hessian. You expect that, as the box
list is refined, the algorithm homes in on one tiny box around $\mathbf{x}^*$
and discards the rest. What you actually see --- once the width is small
enough that you are in the quadratic-model regime of the objective --- is a
**cloud of small boxes that cannot be eliminated**, all with lower bounds
slightly below the incumbent $f(\mathbf{x}^*)$. This cloud is the **cluster**.
Its size grows rapidly with dimension; on a 10-D quadratic the cluster can
hold thousands of boxes at a width $w$ where you'd naively expect one [1, 2].

The cause is not a bug in the bisection or selection strategies --- it is
arithmetic. For a box $\mathbf{X}$ of width $w = \mathrm{diam}(\mathbf{X})$
near a strict local minimum $\mathbf{x}^*$, an inclusion function $F$ of
pointwise convergence order $\alpha$ has excess [1]

$$w(F(\mathbf{X})) - w(f(\mathbf{X})) \le K \, w^{\alpha}.$$

For natural interval extension $\alpha = 1$: the inclusion's excess shrinks
only linearly in $w$. Meanwhile $f_{\min}(\mathbf{X}) - f(\mathbf{x}^*) =
O(w^2)$ near the minimizer because $\nabla f(\mathbf{x}^*) = \mathbf{0}$ and
the leading behaviour is quadratic. So the box's computed lower bound
$\underline{F}(\mathbf{X})$ sits *below* the incumbent by an amount of order
$w$, and the midpoint cutoff test $\underline{F}(\mathbf{X}) > \tilde f$
fails.

Which boxes fail? All those in a ring of thickness $O(\sqrt{w})$ around the
minimizer. Kearfott and Du [1, 2] showed the resulting trichotomy (their
Corollary 2, univariate; Theorem 1, multivariate):

- $\alpha < 2$: **severe cluster** --- the number of surviving boxes grows
  without bound as $w \to 0$.
- $\alpha = 2$: **constant cluster** --- $N = \left(2\lfloor \sqrt{2K/\lambda_{\min}}\,\rfloor + 1\right)^n$
  boxes (independent of $w$, but potentially large).
- $\alpha > 2$: **no cluster** --- for small enough $w$, exactly one box
  survives near $\mathbf{x}^*$.

Neumaier [3, §15] recasts this in terms of how accurately $f$ is bounded on a
narrow box: if the overestimation is $O(w^{s+1})$, the number of surviving
boxes behaves as

$$N(w) \sim \begin{cases} \big(\text{const}/w\big)^{n/2}/\sqrt{\det \hat H} & s = 0, \\[2pt] \sqrt{\text{const}^n/\det \hat H} & s = 1, \\[2pt] \sqrt{(\text{const}\cdot w)^n/\det \hat H} & s = 2, \end{cases}$$

where $\hat H = \nabla^2 f(\mathbf{x}^*)$. For $s = 1$ (centered / mean-value
forms, Jacobian-only information) the number is $w$-independent but grows
*exponentially in dimension*. For $s = 2$ (Hessian information used) the
cluster shrinks to zero with $w$. This is the "second-order information"
threshold that every modern rigorous global optimizer crosses.

## Why this is fundamentally different from the dependency problem

The dependency problem --- $f(\mathbf{X}) = \mathbf{X} - \mathbf{X}$ giving
$[-w, w]$ instead of $0$ --- is a *pointwise* widening that can often be
repaired by rewriting the expression (Horner form, centered form, symbolic
factoring). The cluster problem is a *dimensional* phenomenon [3, §15]: even
with the sharpest possible pointwise excess of fixed order, the *volume* of
boxes near the minimizer that the cutoff test cannot eliminate scales
unfavourably with $n$. You cannot fix it by rewriting $f$. You fix it by:

1. Using an inclusion form that sees the Hessian (Taylor order 2, slopes,
   McCormick with Bompadre-Mitsos order-2 convergence, centered forms using
   interval Hessians) so the pointwise excess at the minimizer is $O(w^2)$
   or $O(w^3)$ [3, §15; 4].
2. Introducing a test that *excludes* boxes using information about the
   minimizer (Krawczyk existence/uniqueness, exclusion regions a la
   Schichl-Neumaier [4], monotonicity of $\nabla f$ via centered form). The
   "backboxing" and verified-region approaches live here.
3. Switching to a convex relaxation that is tight at $\mathbf{x}^*$
   (McCormick, alphaBB, RLT) so the LP lower bound matches $f(\mathbf{x}^*)$
   to order $w^2$.

The common conceptual thread: the excess of the inclusion form at the
minimizer must decrease *faster* than $w \cdot \|\nabla f\|$ does. Since
$\nabla f(\mathbf{x}^*) = \mathbf{0}$, the slope of the excess around the
minimizer is what controls the cluster radius, and that slope is only
suppressed by forms that see second-order information [3, 4].

## Pictures worth keeping in mind

- **1-D parabola.** For $f(x) = (x-1)^2$ on $\mathbf{X} = [0, 2]$, natural
  extension $F(\mathbf{X}) = \mathbf{X}^2 - 2\mathbf{X} + 1$ gives a lower
  bound below zero on a ring of adjacent intervals around $x^* = 1$, and
  Kearfott-Du's Table 1 shows the surviving count growing as $\epsilon'$
  shrinks (64, 256, 724, 2048, 8192 at tolerances $10^{-3}, \dots, 10^{-6}$
  from $\mathbf{X} = [0,2]$) [1]. The second-order form $F(\mathbf{X}) =
  f(c) + f'(c)(\mathbf{X}-c) + \tfrac{1}{2}f''(c)(\mathbf{X}-c)^2$ gives
  constant $N = 2$ across the same tolerances (their Table 2) [1].
- **2-D Rosenbrock-style valley.** The valley floor is along a curve. A
  first-order inclusion form evaluates each box as if the function were
  constant plus a linear perturbation; the lower bound is pessimistic by
  $O(w)$ along the curve, so every box on the valley floor survives. The
  multivariate count (Du-Kearfott Theorem 1 [2]) scales as
  $\{2\lfloor\sqrt{2K/\lambda_{1,0}}\,\sqrt{\epsilon^{\alpha-2}}\rfloor + 1\}^n$.

## Quantitative flavour

Let $f : \mathbb{R}^n \to \mathbb{R}$ have a strict local minimum at
$\mathbf{x}^*$ with $\nabla^2 f(\mathbf{x}^*) \succeq \mu I$ for some $\mu >
0$. Let $F$ be an inclusion function with pointwise convergence order
$\alpha \ge 1$: $w(F(\mathbf{X})) - w(f(\mathbf{X})) \le K \, w^{\alpha}$ on
boxes of width $w$. Cut off at the true minimum $\tilde f = f(\mathbf{x}^*)$.

Du-Kearfott [2, Theorem 1] bound the number of surviving boxes of width
$\epsilon = w$ in the cluster around an interior minimizer at a vertex of
the subdivision by

$$N = \left\lbrace 2 \left\lfloor \sqrt{\tfrac{2K}{\lambda_{\min}}} \cdot \sqrt{\epsilon^{\alpha - 2}} \right\rfloor + 1 \right\rbrace^{n}.$$

For $\alpha = 1$ this grows as $\epsilon^{-n/2}$ (severe cluster). For $\alpha
= 2$ the radical is constant and $N$ is a dimension-dependent constant. For
$\alpha > 2$ the radical tends to 0 and for small enough $\epsilon$ only the
central box survives.

The equivalent $O(w^{-n(1 - 1/k)})$ phrasing that appears in the Wechsung-
Schaber-Barton [5] "total work" accounting counts all boxes the branch-and-
bound processes en route to tolerance $w$; the two countings are related by
a geometric sum over bisection levels and agree up to log factors when the
tolerance is matched to the inclusion order.

## The punchline

- **Order-1 inclusion forms (natural extension).** Severe cluster:
  $\epsilon^{-n/2}$ surviving boxes at resolution $\epsilon$. Not usable
  alone in dimensions above about 5 [1, 2].
- **Order-2 inclusion forms (centered form, Taylor-2, slopes, McCormick
  with Bompadre-Mitsos convergence).** Constant cluster as $w \to 0$; size
  depends on condition of $\nabla^2 f(\mathbf{x}^*)$. Dimension-exponential
  constant but not $w$-growing [2, 3].
- **Krawczyk verification + exclusion regions.** Side-step the cluster by
  *proving* uniqueness in a neighbourhood of $\mathbf{x}^*$ once the
  incumbent becomes sufficiently good, removing the surrounding boxes from
  the list without needing pointwise tighter bounds [4].

The rest of this section: [theory.md](theory.md) derives the exponents and
the formal convergence-order argument; [remedies.md](remedies.md) surveys
the higher-order forms and verification strategies used in practice.

## References

1. R.B. Kearfott and K. Du, "The cluster problem in global optimization:
   the univariate case", *Computing Suppl.* 9, 117-127 (1993). Univariate
   trichotomy at orders $\alpha < 2$, $\alpha = 2$, $\alpha > 2$; explicit
   bound $N = \lfloor\sqrt{2K/\mu_1}\sqrt{\epsilon^{\alpha-2}}\rfloor + 1$
   for interior minima at a subdivision vertex. [[preprint]](https://interval.louisiana.edu/preprints/multcluster.pdf)
2. K. Du and R.B. Kearfott, "The cluster problem in multivariate global
   optimization", *J. Global Optim.* 5(3), 253-265 (1994).
   [doi:10.1007/BF01096455](https://doi.org/10.1007/BF01096455). Multivariate generalization with
   $N = \{2\lfloor\sqrt{2K/\lambda_{1,0}}\sqrt{\epsilon^{\alpha-2}}\rfloor+1\}^n$.
3. A. Neumaier, "Complete search in continuous global optimization and
   constraint satisfaction", *Acta Numerica* 13, 271-369 (2004).
   [doi:10.1017/S0962492904000194](https://doi.org/10.1017/S0962492904000194). Section 15 analyses the cluster with
   parameter $s$: overestimation $O(w^{s+1})$ gives $(\text{const})^{n/2}$
   at $s=0$, dimension-exponential but $w$-independent at $s=1$, vanishes
   as $w^{n/2}$ at $s=2$.
4. H. Schichl and A. Neumaier, "Exclusion regions for systems of equations",
   *SIAM J. Numer. Anal.* 42(1), 383-408 (2005).
   [doi:10.1137/S0036142902418023](https://doi.org/10.1137/S0036142902418023). Section 3 gives the $k=1$ vs $k=2$
   cluster-size comparison ($C^n/\det F'(\mathbf{x}^*)$ vs
   $(C\epsilon)^n/\det F'(\mathbf{x}^*)$) and builds the exclusion-region
   remedy. [[preprint]](http://arnold-neumaier.at/ms/excl.pdf)
5. A. Wechsung, S.D. Schaber, P.I. Barton, "The cluster problem revisited",
   *J. Global Optim.* 58(3), 429-438 (2014).
   [doi:10.1007/s10898-013-0059-9](https://doi.org/10.1007/s10898-013-0059-9). Sharpens the analysis for convex
   relaxations (including McCormick) and separates first-kind from second-
   kind clusters.

Local PDFs:
- `https://interval.louisiana.edu/preprints/uniclust.pdf` - Kearfott-Du univariate [1]
- `https://interval.louisiana.edu/preprints/multcluster.pdf` - Du-Kearfott multivariate [2]
- `http://arnold-neumaier.at/ms/glopt03.pdf` - Neumaier Acta Numerica [3]
- `http://arnold-neumaier.at/ms/excl.pdf` - Schichl-Neumaier [4]
